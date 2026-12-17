[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7758578.svg)](https://doi.org/10.5281/zenodo.7758578)
[![CRAN_Status_Badge](http://www.r-pkg.org/badges/version/guidedPLS)](
https://cran.r-project.org/package=guidedPLS)
[![Downloads](https://cranlogs.r-pkg.org/badges/guidedPLS)](https://CRAN.R-project.org/package=guidedPLS)
[![Total Downloads](https://cranlogs.r-pkg.org/badges/grand-total/guidedPLS?color=orange)](https://CRAN.R-project.org/package=guidedPLS)
[![:name status badge](https://rikenbit.r-universe.dev/badges/:name)](https://rikenbit.r-universe.dev)
[![:registry status badge](https://rikenbit.r-universe.dev/badges/:registry)](https://rikenbit.r-universe.dev)
[![:total status badge](https://rikenbit.r-universe.dev/badges/:total)](https://rikenbit.r-universe.dev)
[![guidedPLS status badge](https://rikenbit.r-universe.dev/badges/guidedPLS)](https://rikenbit.r-universe.dev)
![GitHub Actions](https://github.com/rikenbit/guidedPLS/actions/workflows/build_test_push.yml/badge.svg)

# guidedPLS
R package for supervised dimensional reduction by guided partial least squares

## Installation

======
~~~~
git clone https://github.com/rikenbit/guidedPLS/
R CMD INSTALL guidedPLS
~~~~
or type the code below in the R console window
~~~~
library(devtools)
devtools::install_github("rikenbit/guidedPLS")
~~~~

## Sparse matrix support (v1.2.0)

`guidedPLS()` accepts `Matrix::dgCMatrix` (sparse matrices) for `X1` and `X2`.
This is particularly useful for single-cell data (scRNA-seq, scATAC-seq) where feature matrices are large and sparse.

Internally, the row-centered cross-product is computed without materializing the dense centered matrix, using the identity:

```
X_centered %*% Y = X %*% Y - mu * (1^T Y)
```

where `mu` is the vector of row means and `1^T Y = colSums(Y)`.
Only the small `k x p` result matrix is dense, keeping memory usage proportional to the number of non-zero entries.

## Exact QR solver for guided-PLS (v1.3.0)

`guidedPLS()` needs the singular pairs of `M = t(YX1) %*% YX2` (p1 x p2), where `YX1` (K x p1) and `YX2` (K x p2) are the metadata-aggregated, standardized cross-products.
The new `solver = "qr"` computes the same singular pairs without forming `M`:

```
t(YX1) = Q1 R1,  t(YX2) = Q2 R2               (thin QR; pivots undone)
C = R1 t(R2) = Uc diag(d) t(Vc)               (min(p1,K) x min(p2,K) core)
u = Q1 Uc,  v = Q2 Vc
```

After `YX1` and `YX2` are computed, this takes O((p1+p2) K^2 + K^3) time and O((p1+p2) K + K^2) working memory.
The aggregation of X by Y and the projection of the samples are the same for all solvers.

```r
fit  <- guidedPLS(X1, X2, Y1, Y2, k = 2)                   # auto
fast <- guidedPLS(X1, X2, Y1, Y2, k = 2, solver = "qr")    # exact, no p1 x p2 matrix
ref  <- guidedPLS(X1, X2, Y1, Y2, k = 2, solver = "svd")   # exact, v1.2.1 computation
```

- `solver = "auto"` (default): `fullrank = FALSE` -> `"irlba"` (as before); `fullrank = TRUE` (default) -> `"qr"` if K < p1 and K < p2, otherwise `"svd"`.
- Singular vectors are unique only up to sign (and up to rotation within tied singular values). Compared with v1.2.1, the signs of loadings and scores can flip (together for the two datasets). Components with a zero singular value, e.g. the K-th one with the default `k` (the rank is at most K - 1), are an arbitrary null-space basis and differ between solvers. Use `solver = "svd"` to reproduce the v1.2.1 computation.

## Metadata-aggregated PCA (v1.3.0)

`aggrPCA()` is a comparison method for two datasets that share only metadata categories.
The category means of each dataset are centered by their unweighted mean and divided by their Frobenius norm, concatenated along the features, and decomposed by SVD.
The samples are projected with unit-norm loadings (`proj = "unit"`) or the least-squares projection (`proj = "ls"`).
Y must be an uncentered 0/1 (one-hot or multi-hot) matrix, e.g. `dummyMatrix(y, center = FALSE)`.

```r
data <- toyModel("Easy")
gpls    <- guidedPLS(data$X1, data$X2, data$Y1_dummy, data$Y2_dummy, k = 2)
aggr    <- aggrPCA(data$X1, data$X2, data$Y1_dummy, data$Y2_dummy, k = 2)
aggr_ls <- aggrPCA(data$X1, data$X2, data$Y1_dummy, data$Y2_dummy, k = 2, proj = "ls")
```

`aggrPCA()` is not related to the single-dataset `guidedPCA()` despite the similar name.

guided-PLS uses the singular pairs of the cross-product of the aggregated matrices, and aggrPCA uses the principal components of the concatenated, block-normalized category means; their preprocessing and objectives differ.

## References
======
- **Sparse Partial Least Squares (sPLS)/Sparse Partial Least Squares Discriminant Analysis (sPLS-DA)**
  - Lê Cao, et al. A Sparse PLS for Variable Selection when Integrating Omics Data. Statistical Applications in Genetics and Molecular Biology, 7(1), 2008
- **Guided Principal Component Analysis (guided-PCA)**
  - Reese S E, et al. A new statistic for identifying batch effects in high-throughput genomic data that uses guided principal component analysis. Bioinformatics, 29(22), 2877-2883, 2013
- **Multiset Canonical Correlations Analysis**
  - Nielsen A A. Multiset Canonical Correlations Analysis and Multispectral, Truly Multitemporal Remote Sensing Data. IEEE Transactions on Image Processing, 11(3), 293-305, 2002

## Contributing

If you have suggestions for how `guidedPLS` could be improved, or want to report a bug, open an issue! We'd love all and any contributions.

For more, check out the [Contributing Guide](CONTRIBUTING.md).

## Authors
- Koki Tsuyuzaki
