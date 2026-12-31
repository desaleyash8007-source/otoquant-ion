// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
//! Circuit IR and OpenQASM 2.0 subset parser.
//!
//! Gate conventions (all up to global phase unless stated):
//!  rx(t)=exp(-i t/2 X), ry(t)=exp(-i t/2 Y), rz(t)=exp(-i t/2 Z), s=diag(1,i), sdg=diag(1,-i)
//!  rzz(t)=exp(-i t/2 Z(x)Z); ZZ = rzz(pi/2) = exp(-i pi/4 Z(x)Z)  (Quantinuum native ZZ / pytket ZZMax).
//! Anything that is not understood is an error, never skipped. Only `include` lines are ignored: the gates are built in.

use std::collections::HashMap;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum G1 {
    H,
    X,
    Y,
    Z,
    S,
    Sdg,
    Rx(f64),
    Ry(f64),
    Rz(f64),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Op {
    G1(G1, usize),
    Cx(usize, usize),
    /// Quantinuum native ZZ = RZZ(pi/2)
    Zz(usize, usize),
    Rzz(f64, usize, usize),
    Measure(usize, usize),
    Reset(usize),
    Barrier,
}

#[derive(Clone, Debug, Default)]
pub struct Circuit {
    pub n_qubits: usize,
    pub n_cbits: usize,
    pub ops: Vec<Op>,
}

/// The reference run needs about 4 n^2 bytes: 1 GiB at this size.
pub const MAX_QUBITS: usize = 16_384;
pub const MAX_CBITS: usize = 1 << 26;
/// Largest angle in radians. Above it a double is too coarse to tell multiples of pi/2 apart safely.
const MAX_ANGLE: f64 = 1e6;
/// Nesting limit of an angle expression (the parser is recursive).
const MAX_DEPTH: usize = 200;

// ---------- expression parser ----------
struct Ex<'a> {
    s: &'a [u8],
    i: usize,
    depth: usize,
}
impl<'a> Ex<'a> {
    fn ws(&mut self) {
        while self.i < self.s.len() && (self.s[self.i] as char).is_whitespace() {
            self.i += 1;
        }
    }
    fn expr(&mut self) -> Result<f64, String> {
        let mut v = self.term()?;
        loop {
            self.ws();
            match self.s.get(self.i) {
                Some(b'+') => {
                    self.i += 1;
                    v += self.term()?
                }
                Some(b'-') => {
                    self.i += 1;
                    v -= self.term()?
                }
                _ => return Ok(v),
            }
        }
    }
    fn term(&mut self) -> Result<f64, String> {
        let mut v = self.unary()?;
        loop {
            self.ws();
            match self.s.get(self.i) {
                Some(b'*') => {
                    self.i += 1;
                    v *= self.unary()?
                }
                Some(b'/') => {
                    self.i += 1;
                    v /= self.unary()?
                }
                _ => return Ok(v),
            }
        }
    }
    /// Every recursion passes here.
    fn unary(&mut self) -> Result<f64, String> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err("angle expression is nested too deeply".into());
        }
        let v = self.signed();
        self.depth -= 1;
        v
    }
    fn signed(&mut self) -> Result<f64, String> {
        self.ws();
        match self.s.get(self.i) {
            Some(b'-') => {
                self.i += 1;
                Ok(-self.unary()?)
            }
            Some(b'+') => {
                self.i += 1;
                self.unary()
            }
            _ => self.atom(),
        }
    }
    fn atom(&mut self) -> Result<f64, String> {
        self.ws();
        match self.s.get(self.i) {
            Some(b'(') => {
                self.i += 1;
                let v = self.expr()?;
                self.ws();
                if self.s.get(self.i) != Some(&b')') {
                    return Err("expected ')' in expression".into());
                }
                self.i += 1;
                Ok(v)
            }
            Some(c) if c.is_ascii_digit() || *c == b'.' => {
                let st = self.i;
                while self.i < self.s.len() {
                    let c = self.s[self.i];
                    if c.is_ascii_digit() || c == b'.' {
                        self.i += 1;
                    } else if (c == b'e' || c == b'E') && self.i > st {
                        self.i += 1;
                        if matches!(self.s.get(self.i), Some(b'+') | Some(b'-')) {
                            self.i += 1;
                        }
                    } else {
                        break;
                    }
                }
                std::str::from_utf8(&self.s[st..self.i]).unwrap().parse::<f64>().map_err(|e| format!("bad number: {e}"))
            }
            Some(c) if c.is_ascii_alphabetic() => {
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i].is_ascii_alphanumeric() {
                    self.i += 1;
                }
                let w = std::str::from_utf8(&self.s[st..self.i]).unwrap();
                if w == "pi" { Ok(PI) } else { Err(format!("unknown identifier '{w}' in expression")) }
            }
            _ => Err("bad expression".into()),
        }
    }
}

pub fn eval_expr(s: &str) -> Result<f64, String> {
    let mut e = Ex { s: s.as_bytes(), i: 0, depth: 0 };
    let v = e.expr()?;
    e.ws();
    if e.i != s.len() {
        return Err(format!("trailing junk in expression '{s}'"));
    }
    if !v.is_finite() || v.abs() > MAX_ANGLE {
        return Err(format!("angle '{}' is not a number between -{MAX_ANGLE} and {MAX_ANGLE}", s.trim()));
    }
    Ok(v)
}

// ---------- QASM ----------
struct Reg {
    off: usize,
    size: usize,
}

/// "name[number]" -> (name, number); None if it has no '['.
fn indexed(a: &str) -> Result<Option<(&str, usize)>, String> {
    let bad = || format!("expected name[number], got '{a}'");
    let Some((name, rest)) = a.split_once('[') else { return Ok(None) };
    let idx = rest.trim_end().strip_suffix(']').ok_or_else(bad)?;
    Ok(Some((name.trim(), idx.trim().parse().map_err(|_| bad())?)))
}

fn is_name(s: &str) -> bool {
    s.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') && s.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
}

fn parse_arg(a: &str, regs: &HashMap<String, Reg>, what: &str) -> Result<Vec<usize>, String> {
    let a = a.trim();
    if let Some((name, idx)) = indexed(a)? {
        let r = regs.get(name).ok_or_else(|| format!("unknown {what} register '{name}'"))?;
        if idx >= r.size {
            return Err(format!("index {idx} out of range for {what} register '{name}'"));
        }
        Ok(vec![r.off + idx])
    } else {
        let r = regs.get(a).ok_or_else(|| format!("unknown {what} register '{a}'"))?;
        Ok((r.off..r.off + r.size).collect())
    }
}

/// split on commas not inside parentheses
fn split_commas(s: &str) -> Vec<&str> {
    let mut out = vec![];
    let mut depth = 0;
    let mut st = 0;
    for (i, c) in s.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            ',' if depth == 0 => {
                out.push(&s[st..i]);
                st = i + 1;
            }
            _ => {}
        }
    }
    out.push(&s[st..]);
    out
}

pub fn parse_qasm(src: &str) -> Result<Circuit, String> {
    let mut clean = String::new();
    for line in src.lines() {
        let l = match line.find("//") {
            Some(p) => &line[..p],
            None => line,
        };
        clean.push_str(l);
        clean.push(' ');
    }
    let mut qregs: HashMap<String, Reg> = HashMap::new();
    let mut cregs: HashMap<String, Reg> = HashMap::new();
    let mut c = Circuit::default();
    let mut seen_header = false;
    if !clean.trim().is_empty() && !clean.trim_end().ends_with(';') {
        return Err("the last statement has no ';' (is the text cut off?)".into());
    }
    for stmt in clean.split(';') {
        let st = stmt.trim();
        if st.is_empty() {
            continue;
        }
        let (kw, rest) = match st.find(|ch: char| ch.is_whitespace() || ch == '(' || ch == '[') {
            Some(p) => (&st[..p], st[p..].trim()),
            None => (st, ""),
        };
        match kw {
            "OPENQASM" => {
                if rest != "2.0" {
                    return Err(format!("unsupported OPENQASM version '{rest}'"));
                }
                seen_header = true;
            }
            "include" => {}
            "qreg" | "creg" => {
                let (name, size) = indexed(rest)?.ok_or_else(|| format!("{kw} needs name[size], got '{rest}'"))?;
                if !is_name(name) {
                    return Err(format!("bad register name '{name}'"));
                }
                if qregs.contains_key(name) || cregs.contains_key(name) {
                    return Err(format!("register '{name}' is declared twice"));
                }
                let (regs, total, max, what) = if kw == "qreg" {
                    (&mut qregs, &mut c.n_qubits, MAX_QUBITS, "qubits")
                } else {
                    (&mut cregs, &mut c.n_cbits, MAX_CBITS, "classical bits")
                };
                let off = *total;
                *total = off.checked_add(size).filter(|&n| n <= max).ok_or_else(|| format!("too many {what} (the limit is {max})"))?;
                regs.insert(name.to_string(), Reg { off, size });
            }
            "barrier" => {
                if !rest.is_empty() {
                    for a in split_commas(rest) {
                        parse_arg(a, &qregs, "quantum")?;
                    }
                }
                c.ops.push(Op::Barrier)
            }
            "measure" => {
                let p = rest.find("->").ok_or("measure needs '->'")?;
                let q = parse_arg(&rest[..p], &qregs, "quantum")?;
                let b = parse_arg(&rest[p + 2..], &cregs, "classical")?;
                if q.len() != b.len() {
                    return Err("measure register size mismatch".into());
                }
                for (qq, bb) in q.iter().zip(b.iter()) {
                    c.ops.push(Op::Measure(*qq, *bb));
                }
            }
            "reset" => {
                for q in parse_arg(rest, &qregs, "quantum")? {
                    c.ops.push(Op::Reset(q));
                }
            }
            "gate" | "opaque" | "if" => return Err(format!("unsupported QASM statement '{kw}'")),
            name => {
                let (params, args_s) = if rest.starts_with('(') {
                    let mut depth = 0;
                    let mut end = None;
                    for (i, ch) in rest.char_indices() {
                        if ch == '(' {
                            depth += 1
                        } else if ch == ')' {
                            depth -= 1;
                            if depth == 0 {
                                end = Some(i);
                                break;
                            }
                        }
                    }
                    let e = end.ok_or("unbalanced parentheses")?;
                    let ps: Result<Vec<f64>, String> = split_commas(&rest[1..e]).into_iter().map(eval_expr).collect();
                    (ps?, rest[e + 1..].trim())
                } else {
                    (vec![], rest)
                };
                let args: Vec<Vec<usize>> =
                    split_commas(args_s).into_iter().map(|a| parse_arg(a, &qregs, "quantum")).collect::<Result<_, _>>()?;
                let lname = name.to_ascii_lowercase();
                let need_p = |n: usize| -> Result<(), String> {
                    if params.len() == n { Ok(()) } else { Err(format!("gate '{name}' needs {n} parameter(s)")) }
                };
                let one = |g: G1, c: &mut Circuit, args: &Vec<Vec<usize>>| -> Result<(), String> {
                    if args.len() != 1 {
                        return Err(format!("gate '{name}' takes 1 qubit"));
                    }
                    for &q in &args[0] {
                        c.ops.push(Op::G1(g, q));
                    }
                    Ok(())
                };
                match lname.as_str() {
                    "h" => {
                        need_p(0)?;
                        one(G1::H, &mut c, &args)?
                    }
                    "x" => {
                        need_p(0)?;
                        one(G1::X, &mut c, &args)?
                    }
                    "y" => {
                        need_p(0)?;
                        one(G1::Y, &mut c, &args)?
                    }
                    "z" => {
                        need_p(0)?;
                        one(G1::Z, &mut c, &args)?
                    }
                    "s" => {
                        need_p(0)?;
                        one(G1::S, &mut c, &args)?
                    }
                    "sdg" => {
                        need_p(0)?;
                        one(G1::Sdg, &mut c, &args)?
                    }
                    "rx" => {
                        need_p(1)?;
                        one(G1::Rx(params[0]), &mut c, &args)?
                    }
                    "ry" => {
                        need_p(1)?;
                        one(G1::Ry(params[0]), &mut c, &args)?
                    }
                    "rz" => {
                        need_p(1)?;
                        one(G1::Rz(params[0]), &mut c, &args)?
                    }
                    "cx" | "zz" | "rzz" => {
                        need_p(if lname == "rzz" { 1 } else { 0 })?;
                        if args.len() != 2 {
                            return Err(format!("gate '{name}' takes 2 qubits"));
                        }
                        let (a, b) = (&args[0], &args[1]);
                        let n = a.len().max(b.len());
                        if !(a.len() == n || a.len() == 1) || !(b.len() == n || b.len() == 1) {
                            return Err("register size mismatch in 2-qubit gate".into());
                        }
                        for i in 0..n {
                            let qa = if a.len() == 1 { a[0] } else { a[i] };
                            let qb = if b.len() == 1 { b[0] } else { b[i] };
                            if qa == qb {
                                return Err(format!("gate '{name}' on the same qubit twice"));
                            }
                            c.ops.push(match lname.as_str() {
                                "cx" => Op::Cx(qa, qb),
                                "zz" => Op::Zz(qa, qb),
                                _ => Op::Rzz(params[0], qa, qb),
                            });
                        }
                    }
                    _ => return Err(format!("unknown gate '{name}' (not in the supported subset)")),
                }
            }
        }
    }
    if !seen_header {
        return Err("missing 'OPENQASM 2.0;' header".into());
    }
    Ok(c)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parse_basic() {
        let c = parse_qasm("OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[3];creg c[3];\nh q[0]; cx q[0],q[1]; ZZ q[1],q[2]; rzz(pi/2) q[0],q[2]; ry(-0.5*pi) q[1];\nbarrier q;\nmeasure q -> c;").unwrap();
        assert_eq!(c.n_qubits, 3);
        assert_eq!(c.ops.len(), 5 + 1 + 3);
        assert_eq!(c.ops[3], Op::Rzz(PI / 2.0, 0, 2));
    }
    #[test]
    fn unknown_gate_is_error() {
        assert!(parse_qasm("OPENQASM 2.0;qreg q[1];t q[0];").is_err());
        assert!(parse_qasm("OPENQASM 2.0;qreg q[1];rx q[0];").is_err());
        assert!(parse_qasm("OPENQASM 2.0;qreg q[1];h q[1];").is_err());
        assert!(parse_qasm("OPENQASM 2.0;qreg q[1];if(c==1) x q[0];").is_err());
    }
    #[test]
    fn malformed_input_is_an_error() {
        let deep = format!("qreg q[1];rz({}pi{}) q[0];", "(".repeat(100_000), ")".repeat(100_000));
        let minus = format!("qreg q[1];rz({}pi) q[0];", "-".repeat(100_000));
        for s in [
            "qreg q]2[;",
            "qreg q[2;",
            "qreg q[2] x;",
            "qreg [2];",
            "qreg 2q[2];",
            "qreg q[-1];",
            "qreg q;",
            "qreg q[2];qreg q[3];",
            "qreg q[2];creg q[2];",
            "qreg q[16385];",
            "qreg a[16384];qreg b[1];",
            "qreg q[18446744073709551615];qreg r[2];",
            "creg c[99999999999];",
            "qreg q[2];h q]0[;",
            "qreg q[2];h q[0]x;",
            "qreg q[2];h q[0;",
            "qreg q[2];h q[0]",
            "qreg q[2];h;",
            "qreg q[2];barrier q[2];",
            "qreg q[2];barrier r;",
            "qreg q[1];rz(1/0) q[0];",
            "qreg q[1];rz(0/0) q[0];",
            "qreg q[1];rz(1e400*pi) q[0];",
            "qreg q[1];rz(1e9*pi) q[0];",
            "qreg q[1];rz() q[0];",
            "qreg q[1];rz(pi q[0];",
            &deep,
            &minus,
        ] {
            assert!(parse_qasm(&format!("OPENQASM 2.0;{s}")).is_err(), "{}", &s[..s.len().min(60)]);
        }
        let c = parse_qasm("OPENQASM 2.0;qreg q[2];qreg _r1[1];creg c[2];barrier;barrier q[0],_r1;rz( ((-(pi))) ) q[1];measure q -> c;")
            .unwrap();
        assert_eq!((c.n_qubits, c.n_cbits, c.ops.len()), (3, 2, 5));
    }
    #[test]
    fn expr() {
        assert!((eval_expr("-pi/4+2*(1+1)").unwrap() - (-PI / 4.0 + 4.0)).abs() < 1e-15);
    }
}
