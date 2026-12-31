# Extra test, 26 Dec 2026: Stim built from source for the CPU (written before any timing of that build)
Why: the race of 25/26 Dec used Stim's official wheel. After it we found that the official 1.16.0 wheels (Windows and Linux) carry no AVX2 code (SSE2 at most). Experts will ask about a source build.
This is a separate test. It does not change, repeat or replace any row of the race, and its numbers are never put in one ratio with HP numbers.
- Machine: Acer i7-12650H, WSL2 Ubuntu-24.04, one thread. Owner's other programs may run; no build or test of ours does.
- Tools: ours = the raced Linux wheel; wheel = the raced stim 1.16.0 wheel; native = stim v1.16.0 source (archive hash checked by Ellis's build: be54b3ef...), its own CMake, Release, default flags (-march=native), g++ 13.3.
- Both Stim tools are Stim's circuit measurement sampler (compile_sampler, bit_packed=True). Stim's detector sampler and detector-error-model sampler are not tested: they give another kind of output.
- 11 race circuits, pauli noise, packed records, frozen race25 worker.py and tools.py.
- Gate: ours against native, 50,000 shots, same statistic and limit as the race. Any FAIL stops the test.
- Timing: 5 rounds, order rotating, fresh process per run, 3 s of call time. Verdict words as in the race. One run, no repeats.
- All 11 rows are reported whichever way they go. If any row against native is not FASTER, the Stim claim is changed to say so.
