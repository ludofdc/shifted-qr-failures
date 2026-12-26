# Failures of the shifted QR algorithm

**Author:** Ludovico Fecia di Cossato
MATH-GA.2043 Scientific Computing, NYU Courant, Fall 2026

**Full report:** [report/report.pdf](report/report.pdf)

## Description

The code implements the explicit shifted QR algorithm in complex arithmetic.
A matrix A can be reduced to Hessenberg form via Householder reflections (`hessenberg_form`).
The QR iteration (`qr_algorithm`) takes a Hessenberg matrix and drives it to upper triangular form via similarity transformations using Givens rotations.
At each step a shift is introduced in different ways (Rayleigh, Wilkinson, Wilkinson+exceptional), 
the eigenvalue closest to the shift ends up on the last diagonal entry, it is stored and the matrix is deflated.

Experiment E0 validates the full pipeline (Hessenberg reduction followed by the QR iteration
with the Wilkinson shift) on random real matrices, comparing the computed eigenvalues with
`LinearAlgebra.eigvals`. This is needed because E1 and E2 only use matrices that are
already in Hessenberg form, so they never actually call `hessenberg_form`.

Experiment E1 studies whether and how fast the algorithm converges with each shift strategy
on pathological matrices: the swap matrix, the cyclic permutations P_n (n = 3, 4, 6),
and a random complex Hessenberg matrix for comparison.

Experiment E2 studies whether a small perturbation helps the algorithm escape these failures:
it measures the number of QR steps needed for P_n + εE, with E a random complex Hessenberg
matrix of norm 1, as ε varies.

## Requirements

- Julia 1.12.7
- Packages (exact versions are pinned in `Manifest.toml`):
  - Plots v1.41.11
  - Statistics v1.11.5 (standard library)
  - LinearAlgebra v1.12.0 (standard library)
  - Random v1.11.0 (standard library)
  - Test v1.11.0 (standard library)
- Results obtained on: MacBook Air M4, macOS Tahoe 26.6.2

## Reproducing the results

```bash
git clone https://github.com/ludofdc/shifted-qr-failures.git
cd shifted-qr-failures
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. RUNME.jl
```

`Pkg.instantiate()` installs the exact versions of packages listed in `Manifest.toml`, needed only once.
It can take a few minutes.
`RUNME.jl` runs the whole project and writes all figures to `figures/` and all tables to `results/`, inside the repository. 
It takes less than a minute.


## Outputs

| File | Report |
|---|---|
| `figures/fig1_<matrix>_<strategy>.pdf` | Figure 1 (P3 and random matrix) |
| `figures/fig2_P3.pdf`, `fig2_P4.pdf`, `fig2_P6.pdf` | Figure 2 |
| `figures/fig3_<matrix>_<strategy>.pdf` | Figure 3 (appendix: swap, P4, P6) |
| `results/table0_validation.txt` | E0 validation, Section 3 |
| `results/table1_e1.txt`      | Table 1 |
| `results/table1b_rates.txt`  | Table 2 |
| `results/table2_e2.txt`      | data plotted in Figure 2 |
| `results/table2b_slopes.txt` | Table 3 |

All random number generators are seeded explicitly to guarantee reproducibility: 
`Xoshiro(n)` for the nxn matrix for E0.
`Xoshiro(1)` for the random Hessenberg matrix for E1.
`Xoshiro(seed)` with seed from 1 to 21 for the perturbation matrices used in E2.

## Repository layout

```
src/            the method (module ShiftedQR): one file per component
experiments/    one script per experiment (E0, E1, E2)
figures/        created by RUNME.jl (not in the repository)
results/        created by RUNME.jl (not in the repository)
RUNME.jl        runs every experiment
```