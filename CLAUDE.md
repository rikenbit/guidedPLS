# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Build & Test Commands

```bash
# Install package locally
R CMD INSTALL .

# Run all tests via devtools
Rscript -e 'devtools::test()'

# Run a single test file
Rscript -e 'devtools::test(filter="sparse")'

# Full R CMD check
R CMD build . && R CMD check guidedPLS_*.tar.gz

# Load package in development mode (no install needed)
Rscript -e 'devtools::load_all(".")'
```

## Architecture

An R package for supervised dimensionality reduction via guided partial least squares.

### Core algorithm (guidedPLS)

The main function `guidedPLS(X1, X2, Y1, Y2, k)` computes metadata-guided cross-covariance between two datasets:

1. **Input**: X1 (n1 x p1), X2 (n2 x p2) data matrices; Y1 (n1 x k), Y2 (n2 x k) metadata matrices
2. **Init** (`.initguidedPLS`): Row-standardize X and Y, compute cross-product `YX = scale(t(Y) %*% X)` (M is not built here)
3. **SVD** of M = t(YX1) %*% YX2 (p1 x p2), selected by `solver`:
   - `"qr"` (`.qrCrossSVD`): thin QR of t(YX1), t(YX2) (pivots undone), SVD of the small core R1 t(R2); M is never formed
   - `"svd"`: `svd(.crossMatrix(YX1, YX2))` (v1.2.1 computation); `"irlba"`: `irlba(.crossMatrix(...), k)`
   - `"auto"` (`.selectSolverguidedPLS`): fullrank=FALSE -> irlba; fullrank=TRUE -> qr if K < p1 and K < p2, else svd
   - `.initguidedPLS()` returns only YX1, YX2; M is built only by `.crossMatrix()` (svd/irlba)
4. Project X onto loadings for scores

Two modes: default SVD-based and SUMCOR-based CCA (`sumcor=TRUE`, requires iTensor >= 1.0.6; an explicit `solver` is an error there).

### aggrPCA (v1.3.0, `R/aggrPCA.R`)

Metadata-aggregated PCA, a comparison method with the same inputs (Y must be uncentered 0/1, one-hot or multi-hot). Category means -> centre by unweighted mean of means -> divide by Frobenius norm b -> SVD of [B1 B2] -> truncate L to k columns -> projection P (`"unit"`: unit-norm columns; `"ls"`: L (L^T L)^-1 via SVD of L). Scores (X P - 1 mu^T P) / b keep sparse X sparse. Categories matched by name, one-sided/empty ones dropped with a warning.

### Old-vs-new comparison and benchmark (`dev/`, excluded by .Rbuildignore)

- `dev/compare_versions/run_compare.sh [BASE_REF] [WORKDIR]`: installs the old ref and the working tree in separate temporary libraries, runs both on the same RDS inputs in separate `Rscript --vanilla` processes, and compares with sign/rotation alignment (`compare_lib.R`); `controls.R` checks the comparator with positive/negative controls. Set `RSCRIPT`/`RCMD` to choose R.
- `dev/benchmark/bench.R <lib> <outdir> [reps]`: timings (median) and peak RSS per method in separate processes.

### Sparse matrix support (v1.2.0)

X1/X2 accept `Matrix::dgCMatrix`. The sparse path avoids materializing the dense row-centered matrix using the identity `X_c %*% Y = X %*% Y - mu * (1^T Y)`. Helper functions in `guidedPLS-internal.R`:

- `.crossprod_row_standardized(X, Y_std)` — computes `t(Y_std) %*% row_standardize(X)` without densifying X
- `.tcrossprod_row_centered(X, Y_c)` — computes `t(row_center(X)) %*% Y_c` without densifying X
- `.row_mean_sd(X)` — row means/sds via `rowMeans(X)` and `rowSums(X^2)` (both sparse-safe)

SUMCOR mode still densifies X because it needs p x p covariance matrices.

### Function organization

Each algorithm follows the pattern: `.check*()` for input validation, `.init*()` for preprocessing, then the main function body. Internal functions use dot-prefix naming.

### Test structure

Tests are in `tests/testthat/` and registered in `tests/testthat.R`. Test files must be added to `testthat.R` manually. Tests validate output dimensions and numerical equivalence (e.g., sparse vs dense paths at tolerance 1e-8). SUMCOR tests are conditional on iTensor being installed. `test_guidedPLS_qr.R` and `test_aggrPCA.R` compare against independent small reference implementations (sign-aligned; null components and tie blocks are checked by subspace/residual, not by value).
