# MATLAB Code for "Matrix splitting iterative methods for solving Sylvester-like absolute value matrix equation"

This directory contains the MATLAB code accompanying the paper *Matrix splitting iterative methods for solving Sylvester-like absolute value matrix equation*, 

The code implements the unified framework of structure-preserving matrix splitting methods for the SAVME

|           |   |          |
| --------- | - | -------- |
| $$AXB + C | X | D = E,$$ |

covering five families of algorithms: left-side single-step, right-side single-step, left-side two-step multisplitting, right-side two-step multisplitting, and two-step alternating. All methods operate at the $n \times n$ matrix level and never form the $n^2 \times n^2$ vectorized system.

## Environment

- MATLAB R2018b for Windows
- No toolboxes required (base MATLAB only)

## File Structure

| File                  | Purpose                                                                                                                                                                            |
| --------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `build_ex.m`          | Constructs the test matrices of Example 1 (tridiagonal $M_A, N_A, M_B, N_B$ with parameter $q$)                                                                                    |
| `savme_solve.m`       | Unified driver for all sixteen matrix splitting methods plus Picard-GS. Solves the SAVME with exact inner solves and returns IT, CPU, RES, flag                                    |
| `savme_inexact.m`     | L-GS method with deliberately perturbed inner solves (Theorem 2.3, inexact variant)                                                                                                |
| `theory_quantities.m` | Computes the spectral quantities $\gamma$, $\tau$, $\theta$, $\rho(T)$, $\|T^t\|_2$, and the minimal inner step count $S$ for each method                                          |
| `run_ex1.m`           | Example 1: main experiment ($n = 10, 20, 50, 100, 200, 500, 1000$), all methods, $\omega$-search, timing. Produces Tables 1–4                                                      |
| `run_ex1_theory.m`    | Example 1: spectral verification table ($\rho$, $\|T^2\|_2$, $S$) for $n = 100$ and $n = 1000$. Produces Table t:theory                                                            |
| `run_ex2.m`           | Example 2: robustness with respect to data and initial guess ($n = 200$, four settings, 20 random seeds) plus the inexact inner-solve test. Produces Table 6 and the inexact table |
| `run_ex3.m`           | Example 3: large-scale comparison ($n = 1000, 2000$) with Picard-GS. Produces Table 5                                                                                              |
| `make_figs.m`         | Generates all four figures (eigenvalue spectra, convergence histories, CPU time vs. $n$)                                                                                           |
| `figs/`               | Output PDF figures: `fig_spectra.pdf`, `fig_hist100.pdf`, `fig_hist1000.pdf`, `fig_cost.pdf`                                                                                       |

## Running the Experiments

Run each script from this directory in MATLAB (or via the command line):

```matlab
>> run_ex1          % Example 1: Tables 1-4
>> run_ex1_theory    % Example 1: Table t:theory
>> run_ex2          % Example 2: Table 6 + inexact table
>> run_ex3          % Example 3: Table 5
>> make_figs        % All four figures
```

`run_ex1.m` caches the optimal $\omega$ values in `ex1_tab.mat`. The remaining scripts read this file when available and fall back to default parameters otherwise, so they can be run independently.

## Methods Implemented

`build_ex.m` + `savme_solve.m` support the following method names:

| Family                             | Methods                      |
| ---------------------------------- | ---------------------------- |
| Left-side single-step              | L-J, L-GS, L-SOR, L-SSOR     |
| Right-side single-step             | R-J, R-GS, R-SOR, R-SSOR     |
| Left-side two-step multisplitting  | LT-SOR, LT-HSS               |
| Right-side two-step multisplitting | RT-SOR, RT-HSS               |
| Two-step alternating               | TA-J, TA-GS, TA-SOR, TA-SSOR |
| Baseline (vectorized)              | Picard-GS                    |

For SOR-, SSOR-, and HSS-type methods, the relaxation parameter $\omega$ is searched on a grid and refined locally to minimize the iteration count.

## Reproducibility

All experiments use fixed random seeds (`rng(1)` for Example 1 and 3, `rng(2026)` for Example 2). The inexact test in Example 2 uses `rng(555)`. Results are reproducible on the same MATLAB version and hardware.

>
