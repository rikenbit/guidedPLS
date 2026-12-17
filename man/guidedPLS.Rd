\name{guidedPLS}
\docType{methods}
\alias{guidedPLS}

\title{
Guided Partial Least Squares (guided-PLS)
}
\description{
Four matrices X1, X2, Y1, and Y2 are required.
X1 and Y1 are supposed to share the rows,
X2 and Y2 are supposed to share the rows,
and Y1 and Y2 are supposed to share the columns.
}
\usage{
guidedPLS(X1, X2, Y1, Y2, k=.minDim(X1, X2, Y1, Y2),
    cortest=FALSE, fullrank=TRUE, sumcor=FALSE, lambda=1e-6, verbose=FALSE,
    solver=c("auto", "qr", "svd", "irlba"))
}

\arguments{
\item{X1}{
The input matrix which has N-rows and M-columns.
}
\item{Y1}{
The input matrix which has N-rows and L-columns.
}
\item{X2}{
The input matrix which has O-rows and P-columns.
}
\item{Y2}{
The input matrix which has O-rows and L-columns.
}
\item{k}{
The number of low-dimension (k < \{N, M, L, O\}, Default: .minDim(X1, X2, Y1, Y2))
}
\item{cortest}{
If cortest is set as TRUE, t-test of correlation coefficient is performed (Default: FALSE)
}
\item{fullrank}{
If fullrank is set as TRUE, an exact (full) SVD is computed (solver "qr" or "svd"), otherwise the truncated SVD of irlba is used (Default: TRUE). Only used by solver="auto"; see Details.
}
\item{sumcor}{
If sumcor is set as TRUE, SUMCOR-based CCA using generalized eigenvalue decomposition is performed instead of SVD-based approach. This maximizes Tr(W1^T X1^T Y1 Y2^T X2 W2) subject to W1^T X1^T X1 W1 = I and W2^T X2^T X2 W2 = I (Default: FALSE). Requires the iTensor package (>= 1.0.6).
}
\item{lambda}{
Regularization parameter for numerical stability in SUMCOR-based CCA. Only used when sumcor=TRUE (Default: 1e-6). Larger values provide more regularization.
}
\item{verbose}{
Verbose option (Default: FALSE). With TRUE, the selected solver is also printed.
}
\item{solver}{
Method for the SVD of the cross-product matrix M = t(YX1) \%*\% YX2 (Default: "auto"). "qr": exact thin-QR method that never forms M; "svd": exact SVD of the explicit M (the method of guidedPLS <= 1.2.1 with fullrank=TRUE); "irlba": truncated SVD of the explicit M by irlba (fullrank=FALSE). "auto" chooses "irlba" if fullrank=FALSE, and otherwise "qr" if K < p1 and K < p2 and "svd" if not. Not used with sumcor=TRUE. See Details.
}
}

\details{
YX1 (K x p1) and YX2 (K x p2) are the cross-products t(Y) \%*\% X of the row-standardized X and Y, with each column then standardized across the K metadata columns. guided-PLS uses the singular pairs of M = t(YX1) \%*\% YX2 (p1 x p2).

The "qr" solver computes the same singular pairs without forming M. With the thin QR decompositions t(YX1) = Q1 R1 and t(YX2) = Q2 R2 (column pivots are undone so that R1 and R2 keep the original metadata column order), M = Q1 (R1 t(R2)) t(Q2). The SVD of the small core C = R1 t(R2) = Uc diag(d) t(Vc), which is min(p1, K) x min(p2, K), gives u = Q1 Uc and v = Q2 Vc. The Q factors are applied as Householder reflections. After YX1 and YX2 are computed, this takes O((p1 + p2) K^2 + K^3) time and O((p1 + p2) K + K^2) working memory, whereas "svd" needs the p1 x p2 matrix M and its full SVD. The computation of YX1 and YX2 from X and Y, and the projection of the samples (scoreX1, scoreX2), are the same for all solvers.

Solver selection: "auto" maps fullrank=FALSE to "irlba" as before. With fullrank=TRUE (the default), "auto" uses "qr" when the number of metadata columns K is smaller than both p1 and p2, and "svd" otherwise. An explicit solver is always used. It is an error only when fullrank is also given explicitly and contradicts it (fullrank=TRUE with "irlba", or fullrank=FALSE with "qr" or "svd"). sumcor=TRUE uses the SUMCOR-based CCA (iTensor) and cannot be combined with an explicit solver other than "auto".

Non-uniqueness: singular vectors are defined only up to sign, and up to a rotation within tied singular values. "qr" and "svd" give the same singular values and, for distinct non-zero singular values, the same loadings and scores up to a common sign of the left and right vectors (the signs of the outputs can therefore change compared with guidedPLS <= 1.2.1). Because each column of YX is centered across the K rows, the rank of M is at most K - 1. Components with a (numerically) zero singular value, for example the K-th one with the default k, have arbitrary loadings in the null space, and the two solvers return different but equally valid vectors and scores for them. Columns are never dropped and no noise is added. To reproduce the computation of guidedPLS <= 1.2.1 exactly, use solver="svd" (fullrank=TRUE) or fullrank=FALSE (irlba).
}

\value{
  res: list with d (k singular values), u (p1 x k) and v (p2 x k); for solver="irlba" the object of irlba()
  loadingYX1: Loading vector to project X1 to lower dimension via Y1 (M times k).
  loadingYX2: Loading vector to project X2 to lower dimension via Y2 (P times k).
  scoreX1: Projected X1 (N times k)
  scoreX2: Projected X2 (O times k)
  scoreYX1: Projected YX1 (L times k)
  scoreYX2: Projected YX2 (L times k)
  corYX1: Correlation Coefficient (Default: NULL)
  corYX2: Correlation Coefficient (Default: NULL)
  pvalYX1: P-value vector of corYX1 (Default: NULL)
  pvalYX2: P-value vector of corYX2 (Default: NULL)
  qvalYX1: Q-value vector of BH method against pvalYX1 (Default: NULL)
  qvalYX2: Q-value vector of BH method against pvalYX2 (Default: NULL)
}

\references{
Le Cao, et al. (2008). A Sparse PLS for Variable Selection when Integrating Omics Data. \emph{Statistical Applications in Genetics and Molecular Biology}, 7(1)

Reese S E, et al. (2013). A new statistic for identifying batch effects in high-throughput genomic data that uses guided principal component analysis. \emph{Bioinformatics}, 29(22), 2877-2883
}
\author{Koki Tsuyuzaki}
\seealso{\code{\link{aggrPCA}}}

\examples{
# Test data
data <- toyModel()

# Simple usage
out <- guidedPLS(X1=data$X1, X2=data$X2, Y1=data$Y1, Y2=data$Y2, k=4)

# Solvers: exact QR method (default here), explicit M, truncated SVD
fast <- guidedPLS(data$X1, data$X2, data$Y1, data$Y2, k=2, solver="qr")
ref <- guidedPLS(data$X1, data$X2, data$Y1, data$Y2, k=2, solver="svd")
all.equal(fast$res$d, ref$res$d)
}
\keyword{methods}