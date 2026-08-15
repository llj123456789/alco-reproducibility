# Exact-arithmetic reproducibility package

This repository accompanies *The Presentation-Cardinality Conjecture for
Four-Generated Numerical Semigroups*. It regenerates the finite profile
lists, congruence tables, determinant reductions, and Cramer-rule exclusions
used in the manuscript. Every proof check uses integer arithmetic. No random
seed, floating-point comparison, or numerical optimizer is involved.

## Contents

- `python/verify_hand_tables.py`: finite congruence tables in the branch
  without a full-support boundary point.
- `python/verify_full_hand_tables.py`: full-support Cramer checks and the
  two-corner inequalities. The optional `--verbose --cramer-only` mode prints
  all three replacement determinants for every admissible value of `k`.
- `python/q0_finite_certificate.py`: exhaustive finite residual profiles in
  the branch without full support.
- `cpp/q0_diagonal_certificate.cpp`: diagonal-tail arithmetic certificate.
- `cpp/q1_exhaustive_deformations.cpp`: exhaustive full-support deformation
  certificate.
- `python/q1_run_residual_deformations.py`: residual-profile driver.
- `python/q1_core_optimize.py`, `python/q1_optimize.py`, and
  `python/q1_exact_profiles.py`: exact lower-bound and split-envelope routines.


## Environment

The recorded run used Windows, Python 3.8.20 from the `CCST` conda
environment, MinGW-w64 g++ 8.1.0 in C++17 mode, and TeX Live 2025. The proof
scripts use only the Python standard library; NumPy and Matplotlib are needed
only to regenerate the figures.

## Commands

Run from the repository root in PowerShell:

```powershell
conda activate CCST
python python/verify_hand_tables.py
python python/verify_full_hand_tables.py
python python/q0_finite_certificate.py
g++ -O3 -std=c++17 cpp/q0_diagonal_certificate.cpp -o cpp/q0_diagonal_certificate.exe
cpp/q0_diagonal_certificate.exe 3
g++ -O3 -std=c++17 cpp/q1_exhaustive_deformations.cpp -o python/q1_exhaustive_deformations.exe
python python/q1_run_residual_deformations.py
python figures/make_figures.py
```

For the short Cramer-only audit:

```powershell
python python/verify_full_hand_tables.py --cramer-only --verbose
```

The two exhaustive shape certificates are the long-running commands. The
small table and Cramer audits can be run independently.


