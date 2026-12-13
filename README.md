# PC-005403 · A universal upper bound on Ingleton violation

The certified inequality is

```math
400\ \mathrm{Ing}+61\ H(ABCD)\geq 0.
```

The normalized violation is at most **61/400 = 0.1525**. This improves on 185/1212 by 17/121200 and on 19/124 by 9/12400. Each of four relabeled blocks uses eight conditional copy steps. The certificate gives an upper bound, not an exact value for the supremum.

## Verify

From this directory, with Python 3.10 or later:

```sh
python3 -B verify.py
python3 -BO verify.py
python3 -BOO verify.py
python3 -B verify.py --checker /path/to/tests/run_check.py
```

The first three commands use only the Python standard library. The last also runs the official wrapper in isolated mode with a temporary log directory and compares the exact verdict. A different directory containing `certificate.json` may be passed as a positional argument.

| Property | Value |
|:---|:---|
| Submission | `submission/certificate.json` |
| Size | 60,307 bytes |
| Blocks / variables per block / terms | 4 / 14 / 2,464 |
| Integer coefficients (s, c) | (1600, 244) |
| Official verdict | `valid: true`, `milestone: L3`, `exact_objective: 61/400` |
| SHA-256 | `c3f6d18f0d3cebf988127a242d82c504624e66fbb603d1827a81b4dfd42de657` |

`Proof.md` gives the conditional sampling argument, the complete copy program and the reduced coefficient vector. `log.md` describes discovery and exact extraction.

## Regenerate

The search is separate from verification. The focused replay used Python 3.13.13, NumPy 2.5.5, SciPy 1.18.1, highspy 1.16.1 and python-flint 0.9.0. Run from the package root:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B scratch/branch.py
python3 -B verify.py scratch/nested
cmp scratch/nested/certificate.json submission/certificate.json
```

The replay constructs the proof without reading the submitted file. Different LP bases can produce different valid integer proofs; `cmp` checks byte identity for the recorded run. `scratch/lp.py` reconstructs the four-step baseline and `scratch/focus.py` reconstructs the earlier seven-step bound.
