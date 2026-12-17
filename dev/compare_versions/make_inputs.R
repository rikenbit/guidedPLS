# Generate the fixed inputs for the old-vs-new guidedPLS comparison ONCE.
# Usage: Rscript --vanilla make_inputs.R <out.rds>
# The same RDS is then given to every version (see run_compare.sh).
args <- commandArgs(trailingOnly=TRUE)
out <- args[1]
suppressPackageStartupMessages(library(Matrix))
set.seed(20261217)

onehot <- function(z, K){
    Y <- matrix(0, length(z), K)
    Y[cbind(seq_along(z), z)] <- 1
    Y
}
# Continuous random data (as in tests/testthat/test_guidedPLS.R)
rand_case <- function(n1, n2, p1, p2, K){
    list(X1=matrix(runif(n1 * p1), n1, p1), X2=matrix(runif(n2 * p2), n2, p2),
         Y1=matrix(runif(n1 * K), n1, K), Y2=matrix(runif(n2 * K), n2, K))
}
# Category-structured data with one-hot Y
struct_case <- function(n1k, n2k, p1, p2, signal=2, noise=1){
    K <- length(n1k)
    z1 <- rep(seq_len(K), n1k); z2 <- rep(seq_len(K), n2k)
    M1 <- matrix(rnorm(K * p1, sd=signal), K, p1)
    M2 <- matrix(rnorm(K * p2, sd=signal), K, p2)
    X1 <- M1[z1, ] + matrix(rnorm(length(z1) * p1, sd=noise), length(z1), p1)
    X2 <- M2[z2, ] + matrix(rnorm(length(z2) * p2, sd=noise), length(z2), p2)
    list(X1=X1, X2=X2, Y1=onehot(z1, K), Y2=onehot(z2, K), z1=z1, z2=z2)
}
# Exactly tied singular values: balanced, permutation-symmetric design
tied_case <- function(K=4, m=5, nk=3, eps=0){
    z <- rep(seq_len(K), each=nk)
    blk <- function(m){
        X <- matrix(0, length(z), K * m)
        for(c in seq_len(K)) X[z == c, (c - 1) * m + seq_len(m)] <- 1
        X
    }
    X1 <- blk(m); X2 <- blk(m + 1)
    if(eps > 0){
        X1 <- X1 + matrix(rnorm(length(X1), sd=eps), nrow(X1))
        X2 <- X2 + matrix(rnorm(length(X2), sd=eps), nrow(X2))
    }
    list(X1=X1, X2=X2, Y1=onehot(z, K), Y2=onehot(z, K))
}
name_all <- function(d){
    rownames(d$X1) <- paste0("s1_", seq_len(nrow(d$X1)))
    rownames(d$X2) <- paste0("s2_", seq_len(nrow(d$X2)))
    colnames(d$X1) <- paste0("f1_", seq_len(ncol(d$X1)))
    colnames(d$X2) <- paste0("f2_", seq_len(ncol(d$X2)))
    colnames(d$Y1) <- colnames(d$Y2) <- paste0("c", seq_len(ncol(d$Y1)))
    d
}

cases <- list()
# 1. random continuous Y, k=3 (+ default k, + cortest)
d <- rand_case(30, 25, 40, 35, 5)
cases$rand <- c(d, list(ks=list(k3=3, kdef=NULL), cortest=TRUE))
# 2. one-hot, imbalanced, named dimnames, k=1/2/default
d <- name_all(struct_case(c(12, 5, 8, 20), c(6, 15, 10, 9), 60, 45))
cases$onehot_named <- c(d[c("X1", "X2", "Y1", "Y2")],
    list(ks=list(k1=1, k2=2, kdef=NULL), cortest=TRUE))
# 3. rectangular, different n/p, collinear categories only in group 1
#    (different QR pivots on the two sides)
d <- struct_case(c(10, 10, 10, 10, 10), c(7, 9, 11, 13, 6), 80, 30)
# categories 2 and 3 identical in group 1 (former category-3 samples are
# moved to category 4 so that no row of Y1 is all zero)
d$Y1[d$z1 == 3, 4] <- 1
d$Y1[, 3] <- d$Y1[, 2]
cases$rect_pivot <- c(d[c("X1", "X2", "Y1", "Y2")],
    list(ks=list(k1=1, k3=3, kdef=NULL), cortest=TRUE))
# 4. mixed sparse/dense and sparse/sparse
sp <- function(n, p, dens){
    X <- matrix(0, n, p); nz <- sample(n * p, round(dens * n * p))
    X[nz] <- rpois(length(nz), 3) + 1
    X
}
z1 <- rep(1:4, c(10, 8, 12, 10)); z2 <- rep(1:4, c(9, 9, 9, 9))
Xs1 <- sp(40, 120, 0.1); Xs2 <- sp(36, 90, 0.15)
cases$sparse_mixed <- list(X1=Matrix(Xs1, sparse=TRUE), X2=Xs2,
    Y1=onehot(z1, 4), Y2=onehot(z2, 4), ks=list(k2=2, kdef=NULL),
    cortest=TRUE)
cases$sparse_both <- list(X1=Matrix(Xs1, sparse=TRUE),
    X2=Matrix(Xs2, sparse=TRUE), Y1=onehot(z1, 4), Y2=onehot(z2, 4),
    ks=list(k2=2, k3=3), cortest=FALSE)
# 5. tied singular values (exact) and nearly tied
d <- tied_case(K=4, m=5, nk=3)
cases$tied <- c(d, list(ks=list(k2=2, k3=3), cortest=TRUE))
d <- tied_case(K=4, m=5, nk=3, eps=1e-9)
cases$near_tied <- c(d, list(ks=list(k2=2, k3=3), cortest=FALSE))
# 6. K >= p (auto -> direct SVD; explicit QR with p1 < K)
d <- rand_case(20, 18, 4, 9, 6)
cases$small_p <- c(d, list(ks=list(k2=2, kdef=NULL), cortest=FALSE))
# 7. moderately high-dimensional
d <- struct_case(c(25, 25, 25, 25, 25), c(20, 30, 20, 30, 20), 1000, 800)
cases$highdim <- c(d[c("X1", "X2", "Y1", "Y2")],
    list(ks=list(k3=3), cortest=FALSE))
# 8. toyModel("Easy") from the package (generated with the old version's
#    code, which is identical in both versions; stored here as data)
easy <- local({
    X1 <- matrix(rpois(100 * 300, lambda=1), nrow=100, ncol=300)
    X1[1:50, 1:50] <- rpois(50*50, lambda=100)
    X1[51:70, 51:100] <- rpois(20*50, lambda=200)
    X1[71:100, 151:170] <- rpois(30*20, lambda=150)
    Y1 <- matrix(rpois(100 * 50, lambda=1), nrow=100, ncol=50)
    Y1[1:50, 1:10] <- rpois(50*10, lambda=100)
    Y1[51:70, 11:25] <- rpois(20*15, lambda=200)
    Y1[71:100, 26:50] <- rpois(30*25, lambda=150)
    X2 <- matrix(rpois(200 * 150, lambda=1), nrow=200, ncol=150)
    X2[1:120, 1:20] <- rpois(120*20, lambda=100)
    X2[121:150, 21:50] <- rpois(30*30, lambda=200)
    X2[151:200, 51:70] <- rpois(50*20, lambda=150)
    Y2 <- matrix(rpois(200 * 50, lambda=1), nrow=200, ncol=50)
    Y2[1:120, 1:10] <- rpois(120*10, lambda=100)
    Y2[121:150, 11:25] <- rpois(30*15, lambda=200)
    Y2[151:200, 26:50] <- rpois(50*25, lambda=150)
    list(X1=X1, X2=X2, Y1=Y1, Y2=Y2,
         Y1d=onehot(rep(1:3, c(50, 20, 30)), 3),
         Y2d=onehot(rep(1:3, c(120, 30, 50)), 3))
})
cases$toy_dummy <- list(X1=easy$X1, X2=easy$X2, Y1=easy$Y1d, Y2=easy$Y2d,
    ks=list(k2=2, kdef=NULL), cortest=TRUE)
cases$toy_Y50 <- list(X1=easy$X1, X2=easy$X2, Y1=easy$Y1, Y2=easy$Y2,
    ks=list(k4=4), cortest=FALSE)

# 9. weak but nonzero contrast in nearly collinear metadata (one side only):
#    LINPACK qr.qy() would drop the reflector of the weak direction
mix <- function(a, b) rbind(a + b, a - b, -a + b, -a - b)
Xw <- mix(c(1, 1, -1, -1), c(1, -1, 1, -1))
gw <- c(1, 1, -2) / sqrt(3); fw <- c(1, -1, 0)
cases$weak_contrast <- list(X1=Xw, X2=Xw, Y1=mix(gw, 1e-8 * fw),
    Y2=mix(gw, fw), ks=list(k2=2), cortest=FALSE)
cases$weak_contrast_swap <- list(X1=Xw, X2=Xw, Y1=mix(gw, fw),
    Y2=mix(gw, 1e-8 * fw), ks=list(k2=2), cortest=FALSE)

saveRDS(list(seed=20261217, cases=cases), out)
cat("wrote", out, ":", length(cases), "cases\n")
