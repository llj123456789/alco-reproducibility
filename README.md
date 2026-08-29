
# Exact arithmetic checks for four-generated numerical semigroups

This repository contains the verification code used in the paper  
*The Presentation-Cardinality Conjecture for Four-Generated Numerical Semigroups*.

It regenerates and checks the finite profile lists, congruence tables, determinant reductions, and Cramer-rule exclusions that appear in the manuscript.

All proof-related checks are done with exact integer arithmetic.  
There are no random seeds, floating-point comparisons, or numerical optimizers involved.

---

## What is in this repository?

### Python scripts

- `python/verify_hand_tables.py`  
  Verifies the finite congruence tables in the branch where there is no full-support boundary point.

- `python/verify_full_hand_tables.py`  
  Checks the full-support Cramer computations and the two-corner inequalities.  
  If you run it with `--verbose --cramer-only`, it prints all three replacement determinants for every admissible value of `k`.

- `python/q0_finite_certificate.py`  
  Exhaustively computes the finite residual profiles in the branch without full support.

- `python/q1_run_residual_deformations.py`  
  Driver script for the residual-profile computations.

- `python/q1_core_optimize.py`, `python/q1_optimize.py`, and `python/q1_exact_profiles.py`  
  Exact lower-bound and split-envelope routines.

### C++ certificates

- `cpp/q0_diagonal_certificate.cpp`  
  Arithmetic certificate for the diagonal tail.

- `cpp/q1_exhaustive_deformations.cpp`  
  Exhaustive full-support deformation certificate.

---

## Environment

The recorded run used:

- Windows
- Python 3.8.20
- MinGW-w64 `g++` 8.1.0 in C++17 mode
- TeX Live 2025

The proof scripts themselves only use the Python standard library.  
NumPy and Matplotlib are only needed if you want to regenerate the figures.

---

## How to run everything

From the repository root, in PowerShell:

```powershell
python python/verify_hand_tables.py
python python/verify_full_hand_tables.py
python python/q0_finite_certificate.py

g++ -O3 -std=c++17 cpp/q0_diagonal_certificate.cpp -o cpp/q0_diagonal_certificate.exe
cpp/q0_diagonal_certificate.exe 3

g++ -O3 -std=c++17 cpp/q1_exhaustive_deformations.cpp -o python/q1_exhaustive_deformations.exe

python python/q1_run_residual_deformations.py

python figures/make_figures.py
```

---

## Short Cramer-only audit

If you only want to check the Cramer-rule part in detail, run:

```powershell
python python/verify_full_hand_tables.py --cramer-only --verbose
```

This prints the three replacement determinants for each admissible `k`, which makes the exclusion step easier to inspect by hand.
```
