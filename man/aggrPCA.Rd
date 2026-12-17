\name{aggrPCA}
\alias{aggrPCA}

\title{
Metadata-aggregated PCA (aggregated PCA)
}
\description{
Two data matrices X1 and X2 that share no samples and no features are projected into a common low-dimensional space through shared metadata categories. The category means of each group are centered and normalized per group, concatenated across the features of both groups, and decomposed by PCA (SVD). The samples are then projected with either a unit-norm ("unit") or a least-squares ("ls") projection.
}
\usage{
aggrPCA(X1, X2, Y1, Y2, k = NULL, proj = c("unit", "ls"), verbose = FALSE)
}

\arguments{
\item{X1}{
Numeric matrix (samples x features, n1 x p1). A dense matrix or a sparse Matrix (e.g. dgCMatrix).
}
\item{X2}{
Numeric matrix (samples x features, n2 x p2). n2 and p2 can differ from n1 and p1. A dense or sparse matrix.
}
\item{Y1}{
Uncentered 0/1 indicator matrix (n1 x categories) of X1. Both one-hot and multi-hot matrices are accepted; for example, the day and the grafting status of a sample can be coded as two concatenated one-hot blocks. Negative entries are an error (use dummyMatrix(y, center = FALSE), not the centered default of dummyMatrix()).
}
\item{Y2}{
Uncentered 0/1 indicator matrix (n2 x categories) of X2.
}
\item{k}{
The number of components. With NULL (Default), the largest number of leading components for which the selected projection is defined in both groups, up to the numerical rank of the aggregated matrix.
}
\item{proj}{
Projection of the samples: "unit" (Default) or "ls". See Details.
}
\item{verbose}{
Verbose option (Default: FALSE)
}
}

\details{
Categories are matched by column name if both Y1 and Y2 have column names (duplicated names are an error), and by position otherwise (then Y1 and Y2 must have the same number of columns in the same order). A category that is missing from one group, or that has no sample in one group, is removed from the aggregation and the decomposition of both groups with a warning; see the categories element of the output. At least two shared categories are needed. All samples are scored, in the original row order.

For each group m (1 and 2), with n the number of samples per category:
\preformatted{
A_m  = diag(1 / n) t(Y_m) X_m       # category means (K x p_m)
mu_m = colMeans(A_m)                 # unweighted mean of the category means
Ac_m = A_m - 1 mu_m^T
b_m  = ||Ac_m||_F                    # block normalization (scalar)
B_m  = Ac_m / b_m
}
No feature-wise standardization and no further scaling of the output scores is applied. The economy SVD [B_1, B_2] = V diag(d) t(L) gives the loadings L, which are split into L_1 (p1 x k) and L_2 (p2 x k) after keeping the first k columns. The projection matrices are
\preformatted{
unit: P_m = L_m diag(1 / ||l_mj||)          (unit-norm columns)
ls  : P_m = L_m (L_m^T L_m)^{-1}            (least-squares projection)
}
where L_m is truncated to k columns BEFORE P_m is computed, so with proj = "ls" the leading columns of P_m (and the scores) can change with k. The ls projection is computed from the thin SVD of L_m and is not renormalized. Sample scores are ((X_m - 1 mu_m^T) / b_m) P_m, computed as (X_m P_m - 1 (mu_m^T P_m)) / b_m without forming the centered X_m (sparse X_m stays sparse), and the category centroids are B_m P_m (scoreYX1, scoreYX2), which equal the category means of the sample scores.

With proj = "ls", the category centroids of the two groups coincide (B_m P_m = V diag(d)) if all non-zero components are kept and L_1 and L_2 both have full column rank. With fewer components, or with multi-hot Y whose blocks have different ranks, this is not guaranteed. The coincidence is a property of the fit on the shared categories and says nothing about the prediction of unseen data.

Numerical tolerances: the numerical rank of [B_1, B_2] counts the singular values larger than max(K, p1 + p2) * .Machine$double.eps * d[1]. With proj = "unit", a loading column with norm <= max(p_m, k) * .Machine$double.eps is treated as zero. With proj = "ls", L_m is column-rank deficient if its smallest singular value is <= max(p_m, k) * .Machine$double.eps. If an explicit k exceeds the rank or the projection is undefined, an error gives the reason and the admissible range. No ridge term is added and no component is silently removed.

Relation to guided-PLS: \code{\link{guidedPLS}} uses the singular pairs of the cross-product of the (standardized) metadata-aggregated matrices of the two groups, whereas aggrPCA uses the principal components of the centered and block-normalized category means of both groups concatenated along the features. The preprocessing and the objective functions differ in general.

Cost: the aggregation t(Y_m) X_m costs O(nnz(X_m) K); the SVD of the K x (p1 + p2) matrix costs O((p1 + p2) K^2) time and O((p1 + p2) K) memory; the projection of the samples costs O(nnz(X_m) k).
}

\value{
A list with
  scoreX1: Sample scores of X1 (n1 x k)
  scoreX2: Sample scores of X2 (n2 x k)
  scoreYX1: Category centroids B_1 P_1 (used categories x k)
  scoreYX2: Category centroids B_2 P_2 (used categories x k)
  L1, L2: Loading blocks of the joint PCA, first k columns (p1 x k, p2 x k)
  P1, P2: Projection matrices actually applied to the samples (p1 x k, p2 x k)
  mu1, mu2: Unweighted means of the category means (length p1, p2)
  b1, b2: Block normalization factors
  d: All singular values of [B_1, B_2]
  k: Number of components
  proj: Projection ("unit" or "ls")
  rank: Numerical rank of [B_1, B_2]
  categories: data.frame with the category name, the number (sum of Y) of samples in each group, whether it was used, and the reason for exclusion
}

\author{Koki Tsuyuzaki}
\seealso{\code{\link{guidedPLS}}, \code{\link{dummyMatrix}}.
\code{\link{guidedPCA}} has a similar name but is a different method: it analyzes a single data matrix X with its metadata Y (covariance between X and Y), whereas aggrPCA integrates two data matrices that share neither samples nor features through shared metadata categories.}

\examples{
data <- toyModel("Easy")
# Uncentered one-hot metadata (3 categories)
Y1 <- data$Y1_dummy
Y2 <- data$Y2_dummy

# guided-PLS and the two projections of aggregated PCA, k = 2
gpls <- guidedPLS(data$X1, data$X2, Y1, Y2, k=2)
aggr <- aggrPCA(data$X1, data$X2, Y1, Y2, k=2, proj="unit")
aggr_ls <- aggrPCA(data$X1, data$X2, Y1, Y2, k=2, proj="ls")

# With all non-zero components (k = K - 1 = 2), the LS centroids coincide
all.equal(aggr_ls$scoreYX1, aggr_ls$scoreYX2)

# Metadata from a vector: use center = FALSE
y1 <- rep(1:3, c(50, 20, 30))
Y1b <- dummyMatrix(y1, center = FALSE)
}
\keyword{methods}
