// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.

use numpy::{PyArray1, PyArray2, PyArrayMethods};
use otoquant_ion_core::{parse_qasm, qtm};
use pyo3::exceptions::{PyMemoryError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::alloc::{Layout, alloc_zeroed};
use std::sync::atomic::{AtomicPtr, Ordering};
use std::sync::{Arc, Mutex};

fn err(e: String) -> PyErr {
    PyValueError::new_err(e)
}

/// Run `f` without the GIL on the worker threads of this process. A forked child (multiprocessing on Linux) inherits a pool
/// whose threads do not exist there and would wait for them forever, so every process makes its own. No lock: a child could
/// inherit it locked. A pool is never freed, because dropping the pool of the parent process would wait for its threads.
fn work<T: Send>(py: Python<'_>, f: impl FnOnce() -> T + Send) -> PyResult<T> {
    static POOL: AtomicPtr<(u32, ThreadPool)> = AtomicPtr::new(std::ptr::null_mut());
    py.detach(|| {
        let pid = std::process::id();
        // SAFETY: the pointer is null or comes from Box::into_raw below and is never freed
        let own = |p: *mut (u32, ThreadPool)| unsafe { p.as_ref() }.filter(|p| p.0 == pid);
        let old = POOL.load(Ordering::Acquire);
        let pool = match own(old) {
            Some(p) => p,
            None => {
                let pool =
                    ThreadPoolBuilder::new().build().map_err(|e| PyRuntimeError::new_err(format!("cannot start worker threads: {e}")))?;
                let new = Box::into_raw(Box::new((pid, pool)));
                match POOL.compare_exchange(old, new, Ordering::AcqRel, Ordering::Acquire) {
                    // SAFETY: as above
                    Ok(_) => unsafe { &*new },
                    Err(first) => {
                        // another thread of this process was first: use its pool. SAFETY: `new` was never shared
                        drop(unsafe { Box::from_raw(new) });
                        own(first).expect("a pool of this process")
                    }
                }
            }
        };
        Ok(pool.1.install(f))
    })
}

/// `n` > 0 zero bytes. A request that does not fit is a MemoryError, not the end of the process.
fn zeroed(n: usize) -> PyResult<Vec<u8>> {
    let layout = Layout::array::<u8>(n).map_err(|_| err("too many shots".into()))?;
    // SAFETY: the layout is not empty; the block is initialized, belongs to the global allocator and has the layout of a
    // Vec<u8> with capacity n
    unsafe {
        let p = alloc_zeroed(layout);
        if p.is_null() {
            Err(PyMemoryError::new_err(format!("no memory for a result of {n} bytes")))
        } else {
            Ok(Vec::from_raw_parts(p, n, n))
        }
    }
}

/// reference_bits(qasm): (outcome, deterministic) per measurement from a noiseless tableau run (for debugging).
#[pyfunction]
fn reference_bits(py: Python<'_>, qasm: &str) -> PyResult<Vec<(bool, bool)>> {
    let circ = parse_qasm(qasm).map_err(err)?;
    py.detach(|| otoquant_ion_core::frame::reference_with_determinism(&circ)).map_err(err)
}

/// run(qasm, model_json, shots, seed) -> uint8 (shots, n_cbits): Clifford circuit with the documented
/// Quantinuum-style noise model, PECOS semantics.
#[pyfunction]
fn run<'py>(py: Python<'py>, qasm: &str, model_json: &str, shots: usize, seed: u64) -> PyResult<Bound<'py, PyArray2<u8>>> {
    Sampler::new(py, qasm, model_json)?.sample(py, shots, seed, false)
}

/// Fraction of shots that need the per-shot tableau.
#[pyfunction]
fn exact_fraction(py: Python<'_>, qasm: &str, model_json: &str, shots: usize, seed: u64) -> PyResult<f64> {
    let circ = parse_qasm(qasm).map_err(err)?;
    let m = qtm::QtmModel::from_json(model_json).map_err(err)?;
    work(py, || qtm::exact_fraction(&circ, &m, shots, seed))?.map_err(err)
}

/// run_packed(qasm, model_json, shots, seed) -> uint8 (shots, ceil(n_cbits / 8)), least significant bit first
/// (numpy.unpackbits(..., axis=1, count=n_cbits, bitorder="little") gives run's array).
#[pyfunction]
fn run_packed<'py>(py: Python<'py>, qasm: &str, model_json: &str, shots: usize, seed: u64) -> PyResult<Bound<'py, PyArray2<u8>>> {
    Sampler::new(py, qasm, model_json)?.sample(py, shots, seed, true)
}

/// Sampler(qasm, model_json).sample(shots, seed, packed=False): the circuit is prepared once. Same shots as run /
/// run_packed with the same seed. The memory of one released result (1 to 256 MiB) is kept for the next call and given back
/// with the sampler.
#[pyclass(frozen)]
struct Sampler {
    s: qtm::Sampler,
    spare: Spare,
}

type Spare = Arc<Mutex<Vec<u8>>>;

/// Owner of a result's memory: hands it back when the last array on it is gone.
#[pyclass(frozen)]
struct Shots {
    mem: Mutex<Vec<u8>>,
    spare: Spare,
}

impl Drop for Shots {
    fn drop(&mut self) {
        if let (Ok(m), Ok(mut s)) = (self.mem.get_mut(), self.spare.try_lock())
            && m.len() > s.len()
            && m.len() <= 256 << 20
        {
            *s = std::mem::take(m);
        }
    }
}

#[pymethods]
impl Sampler {
    #[new]
    fn new(py: Python<'_>, qasm: &str, model_json: &str) -> PyResult<Self> {
        let circ = parse_qasm(qasm).map_err(err)?;
        let m = qtm::QtmModel::from_json(model_json).map_err(err)?;
        Ok(Sampler { spare: Spare::default(), s: work(py, || qtm::Sampler::new(&circ, &m))?.map_err(err)? })
    }
    #[pyo3(signature = (shots, seed, packed=false))]
    fn sample<'py>(&self, py: Python<'py>, shots: usize, seed: u64, packed: bool) -> PyResult<Bound<'py, PyArray2<u8>>> {
        let row = self.s.row_bytes(packed);
        let need = shots.checked_mul(row).filter(|&n| isize::try_from(n.max(shots)).is_ok()).ok_or_else(|| err("too many shots".into()))?;
        if need < 1 << 20 {
            let out = work(py, || self.s.sample(shots, seed, packed))?;
            return PyArray1::from_vec(py, out).reshape([shots, row]);
        }
        let mem = work(py, || -> PyResult<Vec<u8>> {
            let mut mem = self.spare.try_lock().map(|mut s| std::mem::take(&mut *s)).unwrap_or_default();
            if mem.len() < need || mem.len() / 2 > need {
                drop(mem);
                mem = zeroed(need)?;
            }
            self.s.sample_into(&mut mem[..need], seed, packed);
            Ok(mem)
        })??;
        let at = mem.as_ptr();
        let owner = Bound::new(py, Shots { mem: Mutex::new(mem), spare: self.spare.clone() })?;
        // SAFETY: `need` initialized bytes at `at`; the vector is never resized or read again and lives as long as `owner`,
        // which the array keeps alive
        unsafe {
            let view = numpy::ndarray::ArrayView2::from_shape_ptr([shots, row], at);
            Ok(PyArray2::borrow_from_array(&view, owner.into_any()))
        }
    }
}

/// (certified, covered shots, shots with their own reference run, per-shot tableau shots)
#[pyfunction]
fn route(py: Python<'_>, qasm: &str, model_json: &str, shots: usize, seed: u64) -> PyResult<(bool, usize, usize, usize)> {
    let circ = parse_qasm(qasm).map_err(err)?;
    let m = qtm::QtmModel::from_json(model_json).map_err(err)?;
    work(py, || qtm::route_stats(&circ, &m, shots, seed))?.map_err(err)
}

/// (shots with a non-Pauli event, deterministic outcomes checked, mismatches)
#[pyfunction]
#[pyo3(signature = (qasm, model_json, shots, seed, spoil=false))]
fn replay_check(py: Python<'_>, qasm: &str, model_json: &str, shots: usize, seed: u64, spoil: bool) -> PyResult<(usize, usize, usize)> {
    let circ = parse_qasm(qasm).map_err(err)?;
    let m = qtm::QtmModel::from_json(model_json).map_err(err)?;
    work(py, || qtm::replay_check(&circ, &m, shots, seed, spoil))?.map_err(err)
}

#[pymodule]
fn otoquant_ion(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<Sampler>()?;
    m.add_function(wrap_pyfunction!(reference_bits, m)?)?;
    m.add_function(wrap_pyfunction!(run, m)?)?;
    m.add_function(wrap_pyfunction!(exact_fraction, m)?)?;
    m.add_function(wrap_pyfunction!(run_packed, m)?)?;
    m.add_function(wrap_pyfunction!(route, m)?)?;
    m.add_function(wrap_pyfunction!(replay_check, m)?)?;
    Ok(())
}
