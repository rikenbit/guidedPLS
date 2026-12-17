# Exact QR solver of guidedPLS() against an independent direct SVD

library(Matrix)

# ---- Independent small reference ------------------------------------------
# guided-PLS preprocessing written from scratch: row-standardise X and Y,
# t(Y) X, then standardise every column over the K rows; M = t(G1) G2
.ref_G <- function(X, Y){
    X <- as.matrix(X)
    rs <- function(A) t(apply(A, 1, function(r) (r - mean(r)) / sd(r)))
    G <- crossprod(rs(Y), rs(X))
    apply(G, 2, function(g) (g - mean(g)) / sd(g))
}
.ref_fit <- function(X1, X2, Y1, Y2){
    G1 <- .ref_G(X1, Y1); G2 <- .ref_G(X2, Y2)
    s <- svd(crossprod(G1, G2))
    list(G1=G1, G2=G2, d=s$d, u=s$u, v=s$v)
}
# Elementwise tolerance |a - b| <= atol + rtol * max(|a|, |b|)
.close <- function(a, b, atol=1e-10, rtol=1e-8){
    a <- as.matrix(a); b <- as.matrix(b)
    identical(dim(a), dim(b)) &&
        all(abs(a - b) <= atol + rtol * pmax(abs(a), abs(b)))
}
# Common sign per component from the left AND right loadings
.signs <- function(u_ref, v_ref, u, v){
    sign(colSums(u_ref * u) + colSums(v_ref * v))
}
.onehot <- function(z, K){
    Y <- matrix(0, length(z), K); Y[cbind(seq_along(z), z)] <- 1; Y
}
.struct_data <- function(n1k, n2k, p1, p2, seed){
    set.seed(seed)
    K <- length(n1k)
    z1 <- rep(seq_len(K), n1k); z2 <- rep(seq_len(K), n2k)
    X1 <- matrix(rnorm(K * p1, sd=2), K, p1)[z1, ] +
        matrix(rnorm(length(z1) * p1), length(z1), p1)
    X2 <- matrix(rnorm(K * p2, sd=2), K, p2)[z2, ] +
        matrix(rnorm(length(z2) * p2), length(z2), p2)
    list(X1=X1, X2=X2, Y1=.onehot(z1, K), Y2=.onehot(z2, K))
}
# Check a fit against the reference on the separated non-zero components
.check_against_ref <- function(out, ref, X1, X2, comps){
    s <- .signs(ref$u[, comps, drop=FALSE], ref$v[, comps, drop=FALSE],
        out$loadingYX1[, comps, drop=FALSE], out$loadingYX2[, comps, drop=FALSE])
    al <- function(A) sweep(A[, comps, drop=FALSE], 2, s, "*")
    expect_true(.close(out$res$d[comps], ref$d[comps]))
    expect_true(.close(al(out$loadingYX1), ref$u[, comps, drop=FALSE]))
    expect_true(.close(al(out$loadingYX2), ref$v[, comps, drop=FALSE]))
    expect_true(.close(al(out$res$u), ref$u[, comps, drop=FALSE]))
    expect_true(.close(al(out$res$v), ref$v[, comps, drop=FALSE]))
    expect_true(.close(al(out$scoreX1),
        as.matrix(X1 %*% ref$u[, comps, drop=FALSE])))
    expect_true(.close(al(out$scoreX2),
        as.matrix(X2 %*% ref$v[, comps, drop=FALSE])))
    expect_true(.close(al(out$scoreYX1), ref$G1 %*% ref$u[, comps, drop=FALSE]))
    expect_true(.close(al(out$scoreYX2), ref$G2 %*% ref$v[, comps, drop=FALSE]))
    invisible(s)
}

# ---- Data ------------------------------------------------------------------
set.seed(1)
X1 <- matrix(runif(30 * 40), 30, 40)
X2 <- matrix(runif(25 * 35), 25, 35)
Y1 <- matrix(runif(30 * 5), 30, 5)
Y2 <- matrix(runif(25 * 5), 25, 5)
ref <- .ref_fit(X1, X2, Y1, Y2)

test_that("QR solver matches an independent direct SVD (k = 1, 3)", {
    for(k in c(1, 3)){
        out <- guidedPLS(X1, X2, Y1, Y2, k=k, solver="qr")
        expect_equal(dim(out$res$u), c(ncol(X1), k))
        expect_equal(dim(out$res$v), c(ncol(X2), k))
        expect_equal(length(out$res$d), k)
        expect_equal(dim(out$scoreX1), c(nrow(X1), k))
        expect_equal(dim(out$scoreYX2), c(ncol(Y2), k))
        .check_against_ref(out, ref, X1, X2, seq_len(k))
    }
})

test_that("auto equals qr when K < p1, p2, and svd is the same SVD", {
    a <- guidedPLS(X1, X2, Y1, Y2, k=3)
    q <- guidedPLS(X1, X2, Y1, Y2, k=3, solver="qr")
    expect_identical(a, q)
    s <- guidedPLS(X1, X2, Y1, Y2, k=3, solver="svd")
    .check_against_ref(s, ref, X1, X2, 1:3)
})

test_that("default k: the null component is valid but not compared by value", {
    out <- guidedPLS(X1, X2, Y1, Y2, solver="qr")
    k <- length(out$res$d)
    expect_equal(k, 5)
    # rank(G) <= K - 1, so the K-th singular value is numerically zero
    tau0 <- max(ncol(X1), ncol(X2), ncol(Y1)) * .Machine$double.eps * ref$d[1]
    expect_true(ref$d[5] <= tau0)
    expect_true(out$res$d[5] <= tau0)
    .check_against_ref(out, ref, X1, X2, 1:4)
    # orthonormal loadings and small singular-pair residuals for all columns
    U <- out$loadingYX1; V <- out$loadingYX2
    expect_true(max(abs(crossprod(U) - diag(k))) < 1e-10)
    expect_true(max(abs(crossprod(V) - diag(k))) < 1e-10)
    r1 <- crossprod(ref$G1, ref$G2 %*% V) - sweep(U, 2, out$res$d, "*")
    r2 <- crossprod(ref$G2, ref$G1 %*% U) - sweep(V, 2, out$res$d, "*")
    expect_true(max(abs(r1), abs(r2)) / ref$d[1] < 1e-10)
})

test_that("cortest: signed correlations, p-values and BH q-values", {
    out <- guidedPLS(X1, X2, Y1, Y2, k=3, cortest=TRUE, solver="qr")
    s <- .signs(ref$u[, 1:3], ref$v[, 1:3], out$loadingYX1, out$loadingYX2)
    S1 <- ref$G1 %*% ref$u[, 1:3]; S2 <- ref$G2 %*% ref$v[, 1:3]
    cor1 <- cor(ref$G1, S2); cor2 <- cor(ref$G2, S1)
    p1 <- sapply(1:3, function(i) apply(ref$G1, 2, function(x)
        cor.test(x, S2[, i])$p.value))
    p2 <- sapply(1:3, function(i) apply(ref$G2, 2, function(x)
        cor.test(x, S1[, i])$p.value))
    expect_true(.close(sweep(out$corYX1, 2, s, "*"), cor1))
    expect_true(.close(sweep(out$corYX2, 2, s, "*"), cor2))
    expect_true(.close(out$pvalYX1, p1))
    expect_true(.close(out$pvalYX2, p2))
    expect_true(.close(out$qvalYX1, apply(p1, 2, p.adjust, "BH")))
    expect_true(.close(out$qvalYX2, apply(p2, 2, p.adjust, "BH")))
})

test_that("collinear categories give different QR pivots on the two sides", {
    d <- .struct_data(c(10, 10, 10, 10, 10), c(7, 9, 11, 13, 6), 60, 30, 2)
    z3 <- d$Y1[, 3] == 1
    d$Y1[z3, 4] <- 1
    d$Y1[, 3] <- d$Y1[, 2]    # categories 2 and 3 identical in group 1 only
    int <- guidedPLS:::.initguidedPLS(d$X1, d$X2, d$Y1, d$Y2, FALSE)
    piv1 <- qr(t(int$YX1))$pivot; piv2 <- qr(t(int$YX2))$pivot
    expect_false(identical(piv1, piv2))
    r <- .ref_fit(d$X1, d$X2, d$Y1, d$Y2)
    for(k in c(1, 3)){
        out <- guidedPLS(d$X1, d$X2, d$Y1, d$Y2, k=k, solver="qr")
        .check_against_ref(out, r, d$X1, d$X2, seq_len(k))
    }
})

test_that("rectangular inputs with p1 < K (explicit qr) and auto -> svd", {
    set.seed(3)
    A1 <- matrix(runif(20 * 4), 20, 4); A2 <- matrix(runif(18 * 9), 18, 9)
    B1 <- matrix(runif(20 * 6), 20, 6); B2 <- matrix(runif(18 * 6), 18, 6)
    r <- .ref_fit(A1, A2, B1, B2)
    q <- guidedPLS(A1, A2, B1, B2, k=2, solver="qr")
    .check_against_ref(q, r, A1, A2, 1:2)
    a <- guidedPLS(A1, A2, B1, B2, k=2)
    s <- guidedPLS(A1, A2, B1, B2, k=2, solver="svd")
    expect_identical(a, s)
})

test_that("dense, sparse and mixed inputs give the same QR result", {
    set.seed(4)
    D1 <- matrix(rpois(40 * 120, 0.2), 40, 120)
    D2 <- matrix(rpois(36 * 90, 0.3), 36, 90)
    D1[cbind(1:40, 1:40)] <- 1; D2[cbind(1:36, 1:36)] <- 1   # no zero rows
    W1 <- .onehot(rep(1:4, c(10, 8, 12, 10)), 4)
    W2 <- .onehot(rep(1:4, 9), 4)
    S1 <- Matrix(D1, sparse=TRUE); S2 <- Matrix(D2, sparse=TRUE)
    dd <- guidedPLS(D1, D2, W1, W2, k=3, solver="qr")
    sm <- guidedPLS(S1, D2, W1, W2, k=3, solver="qr")
    ss <- guidedPLS(S1, S2, W1, W2, k=3)
    r <- .ref_fit(D1, D2, W1, W2)
    for(o in list(dd, sm, ss)){
        .check_against_ref(o, r, D1, D2, 1:3)
        expect_true(is.matrix(o$scoreX1) && is.matrix(o$scoreX2))
    }
})

test_that("tied singular values: subspaces, reconstruction and residuals", {
    K <- 4; z <- rep(seq_len(K), each=3)
    blk <- function(m){
        X <- matrix(0, length(z), K * m)
        for(c in seq_len(K)) X[z == c, (c - 1) * m + seq_len(m)] <- 1
        X
    }
    T1 <- blk(5); T2 <- blk(6); TY <- .onehot(z, K)
    r <- .ref_fit(T1, T2, TY, TY)
    # three equal non-zero singular values, then a zero one
    expect_true(diff(range(r$d[1:3])) / r$d[1] < 1e-10)
    out <- guidedPLS(T1, T2, TY, TY, k=3, solver="qr")
    expect_true(.close(out$res$d, r$d[1:3]))
    # same left/right subspaces (principal angles ~ 0)
    cosang <- function(A, B) svd(crossprod(qr.Q(qr(A)), qr.Q(qr(B))))$d
    expect_true(min(cosang(out$loadingYX1, r$u[, 1:3])) > 1 - 1e-10)
    expect_true(min(cosang(out$loadingYX2, r$v[, 1:3])) > 1 - 1e-10)
    # reconstruction of the block and singular-pair residuals
    rec <- out$loadingYX1 %*% (out$res$d * t(out$loadingYX2))
    expect_true(.close(rec, r$u[, 1:3] %*% (r$d[1:3] * t(r$v[, 1:3]))))
    res1 <- crossprod(r$G1, r$G2 %*% out$loadingYX2) -
        sweep(out$loadingYX1, 2, out$res$d, "*")
    expect_true(max(abs(res1)) / r$d[1] < 1e-10)
})

test_that("auto uses QR and never builds the p1 x p2 matrix", {
    ns <- asNamespace("guidedPLS")
    cnt <- new.env(); cnt$M <- 0L; cnt$QR <- 0L
    suppressMessages({
        trace(".crossMatrix", where=ns, print=FALSE,
            tracer=bquote(assign("M", .(cnt)$M + 1L, envir=.(cnt))))
        trace(".qrCrossSVD", where=ns, print=FALSE,
            tracer=bquote(assign("QR", .(cnt)$QR + 1L, envir=.(cnt))))
    })
    on.exit(suppressMessages({
        untrace(".crossMatrix", where=ns); untrace(".qrCrossSVD", where=ns)
    }))
    reset <- function(){ cnt$M <- 0L; cnt$QR <- 0L }
    reset(); guidedPLS(X1, X2, Y1, Y2, k=2)
    expect_equal(c(cnt$M, cnt$QR), c(0L, 1L))
    reset(); guidedPLS(X1, X2, Y1, Y2, k=2, solver="svd")
    expect_equal(c(cnt$M, cnt$QR), c(1L, 0L))
    reset(); guidedPLS(X1, X2, Y1, Y2, k=2, fullrank=FALSE)
    expect_equal(c(cnt$M, cnt$QR), c(1L, 0L))
    reset(); suppressWarnings(guidedPLS(X1, X2, Y1, Y2, k=2, solver="irlba"))
    expect_equal(c(cnt$M, cnt$QR), c(1L, 0L))
    # .initguidedPLS no longer returns M
    expect_equal(names(guidedPLS:::.initguidedPLS(X1, X2, Y1, Y2, FALSE)),
        c("YX1", "YX2"))
})

test_that("verbose reports the selected solver", {
    out <- capture.output(guidedPLS(X1, X2, Y1, Y2, k=2, verbose=TRUE))
    expect_true(any(grepl("auto -> qr", out)))
    expect_true(any(grepl("solver: qr", out)))
})

test_that("solver / fullrank / sumcor combinations", {
    expect_error(guidedPLS(X1, X2, Y1, Y2, k=2, fullrank=TRUE,
        solver="irlba"), "truncated")
    expect_error(guidedPLS(X1, X2, Y1, Y2, k=2, fullrank=FALSE,
        solver="qr"), "exact")
    expect_error(guidedPLS(X1, X2, Y1, Y2, k=2, fullrank=FALSE,
        solver="svd"), "exact")
    expect_error(guidedPLS(X1, X2, Y1, Y2, k=2, solver="foo"))
    expect_error(guidedPLS(X1, X2, Y1, Y2, k=2, sumcor=TRUE,
        solver="qr"), "sumcor")
    # explicit solver without explicit fullrank: no conflict
    expect_equal(length(guidedPLS(X1, X2, Y1, Y2, k=2,
        solver="svd")$res$d), 2)
    o <- suppressWarnings(guidedPLS(X1, X2, Y1, Y2, k=2, solver="irlba"))
    expect_true(all(c("iter", "mprod") %in% names(o$res)))
    # fullrank=TRUE with an exact solver is consistent
    expect_equal(length(guidedPLS(X1, X2, Y1, Y2, k=2, fullrank=TRUE,
        solver="qr")$res$d), 2)
})

test_that("positional arguments and fullrank=FALSE keep their meaning", {
    a <- guidedPLS(X1, X2, Y1, Y2, 2, FALSE, TRUE)
    b <- guidedPLS(X1, X2, Y1, Y2, k=2, cortest=FALSE, fullrank=TRUE)
    expect_identical(a, b)
    set.seed(10); i1 <- suppressWarnings(guidedPLS(X1, X2, Y1, Y2, 2, FALSE, FALSE))
    set.seed(10); i2 <- suppressWarnings(guidedPLS(X1, X2, Y1, Y2, k=2,
        solver="irlba"))
    expect_identical(i1, i2)
    .check_against_ref(i1, ref, X1, X2, 1:2)
})

test_that("k = 1 keeps matrices in every solver", {
    for(s in c("qr", "svd")){
        o <- guidedPLS(X1, X2, Y1, Y2, k=1, solver=s)
        expect_true(is.matrix(o$res$u) && is.matrix(o$res$v))
        expect_equal(dim(o$res$u), c(ncol(X1), 1))
        expect_equal(dim(o$loadingYX2), c(ncol(X2), 1))
    }
})

test_that("SUMCOR path is unchanged and accepts the default solver", {
    skip_if_not_installed("iTensor", minimum_version="1.0.6")
    a <- guidedPLS(X1, X2, Y1, Y2, k=2, sumcor=TRUE)
    b <- guidedPLS(X1, X2, Y1, Y2, k=2, sumcor=TRUE, solver="auto")
    expect_identical(a, b)
    expect_equal(dim(a$loadingYX1), c(ncol(X1), 2))
})

test_that("QR preserves a small, nonzero contrast in nearly collinear metadata", {
    mix <- function(a, b) rbind(a+b, a-b, -a+b, -a-b)
    X <- mix(c(1,1,-1,-1), c(1,-1,1,-1))
    g <- c(1,1,-2) / sqrt(3)
    f <- c(1,-1,0)
    A <- mix(g, 1e-8*f)
    B <- mix(g, f)
    for (swap in c(FALSE, TRUE)) {
        Y1 <- if (swap) B else A
        Y2 <- if (swap) A else B
        ref <- guidedPLS(X, X, Y1, Y2, k=2, solver="svd")
        expect_true(ref$res$d[2] > 1e-9 * ref$res$d[1])
        for (s in c("auto", "qr")) {
            fit <- guidedPLS(X, X, Y1, Y2, k=2, solver=s)
            # A single sign per pair, even for the weak component.
            sign_pair <- sign(colSums(ref$res$u * fit$res$u) +
                              colSums(ref$res$v * fit$res$v))
            expect_true(all(abs(sign_pair) == 1))
            expect_true(max(abs(fit$res$d / ref$res$d - 1)) < 1e-6)
            for (nm in c("loadingYX1", "loadingYX2", "scoreX1", "scoreX2")) {
                aligned <- sweep(fit[[nm]], 2L, sign_pair, "*")
                expect_true(max(abs(aligned - ref[[nm]])) < 1e-6)
            }
        }
    }
})
