# aggrPCA() against an independent small reference

library(Matrix)

# ---- Independent reference (loops, tapply, solve) -------------------------
.ref_aggr <- function(X1, X2, Y1, Y2, k, proj){
    agg <- function(X, Y){
        A <- t(sapply(seq_len(ncol(Y)), function(c){
            w <- Y[, c]
            colSums(X * w) / sum(w)
        }))
        mu <- colMeans(A)
        Ac <- A - matrix(mu, nrow(A), ncol(A), byrow=TRUE)
        b <- sqrt(sum(Ac^2))
        list(B=Ac / b, mu=mu, b=b)
    }
    a1 <- agg(as.matrix(X1), Y1); a2 <- agg(as.matrix(X2), Y2)
    s <- svd(cbind(a1$B, a2$B))
    p1 <- ncol(X1)
    L1 <- s$v[seq_len(p1), seq_len(k), drop=FALSE]
    L2 <- s$v[-seq_len(p1), seq_len(k), drop=FALSE]
    P <- function(L) if(proj == "unit"){
        L %*% diag(1 / sqrt(colSums(L^2)), ncol(L))
    }else{
        L %*% solve(crossprod(L))
    }
    P1 <- P(L1); P2 <- P(L2)
    sc <- function(X, a, P){
        Xt <- (as.matrix(X) - matrix(a$mu, nrow(X), ncol(X), byrow=TRUE)) / a$b
        Xt %*% P
    }
    list(L1=L1, L2=L2, P1=P1, P2=P2, d=s$d, mu1=a1$mu, mu2=a2$mu,
        b1=a1$b, b2=a2$b, B1=a1$B, B2=a2$B,
        scoreX1=sc(X1, a1, P1), scoreX2=sc(X2, a2, P2),
        scoreYX1=a1$B %*% P1, scoreYX2=a2$B %*% P2)
}
.close <- function(a, b, atol=1e-10, rtol=1e-8){
    a <- unname(as.matrix(a)); b <- unname(as.matrix(b))
    identical(dim(a), dim(b)) &&
        all(abs(a - b) <= atol + rtol * pmax(abs(a), abs(b)))
}
# Common sign per component from the stacked loading [L1; L2]
.check_ref <- function(out, r){
    s <- sign(colSums(r$L1 * out$L1) + colSums(r$L2 * out$L2))
    al <- function(A) sweep(unname(as.matrix(A)), 2, s, "*")
    k <- out$k
    expect_true(.close(out$d[seq_len(k)], r$d[seq_len(k)]))
    expect_true(.close(al(out$L1), r$L1))
    expect_true(.close(al(out$L2), r$L2))
    expect_true(.close(al(out$P1), r$P1))
    expect_true(.close(al(out$P2), r$P2))
    expect_true(.close(al(out$scoreX1), r$scoreX1))
    expect_true(.close(al(out$scoreX2), r$scoreX2))
    expect_true(.close(al(out$scoreYX1), r$scoreYX1))
    expect_true(.close(al(out$scoreYX2), r$scoreYX2))
    expect_true(.close(out$mu1, r$mu1) && .close(out$mu2, r$mu2))
    expect_true(.close(out$b1, r$b1) && .close(out$b2, r$b2))
}
# Category means of the sample scores (weighted by Y) must equal B P
.check_centroids <- function(out, X1, X2, Y1, Y2){
    cm <- function(S, Y) sweep(crossprod(Y, S), 1, colSums(Y), "/")
    expect_true(.close(cm(out$scoreX1, Y1), out$scoreYX1))
    expect_true(.close(cm(out$scoreX2, Y2), out$scoreYX2))
}
.onehot <- function(z, K){
    Y <- matrix(0, length(z), K); Y[cbind(seq_along(z), z)] <- 1; Y
}
.make <- function(n1k, n2k, p1, p2, seed, noise=1){
    set.seed(seed)
    K <- length(n1k)
    z1 <- rep(seq_len(K), n1k); z2 <- rep(seq_len(K), n2k)
    X1 <- matrix(rnorm(K * p1, sd=2), K, p1)[z1, ] +
        matrix(rnorm(length(z1) * p1, sd=noise), length(z1), p1)
    X2 <- matrix(rnorm(K * p2, sd=2), K, p2)[z2, ] +
        matrix(rnorm(length(z2) * p2, sd=noise), length(z2), p2)
    list(X1=X1, X2=X2, Y1=.onehot(z1, K), Y2=.onehot(z2, K), K=K)
}

d <- .make(c(15, 4, 9, 22), c(5, 18, 10, 7), 30, 24, seed=1)

test_that("unit and ls projections match the reference (imbalanced, k = 1..3)", {
    for(proj in c("unit", "ls")){
        for(k in 1:3){
            out <- aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=k, proj=proj)
            expect_equal(out$k, k)
            expect_equal(out$proj, proj)
            expect_equal(dim(out$scoreX1), c(nrow(d$X1), k))
            expect_equal(dim(out$scoreX2), c(nrow(d$X2), k))
            expect_equal(dim(out$P1), c(ncol(d$X1), k))
            expect_equal(dim(out$scoreYX1), c(d$K, k))
            .check_ref(out, .ref_aggr(d$X1, d$X2, d$Y1, d$Y2, k, proj))
            .check_centroids(out, d$X1, d$X2, d$Y1, d$Y2)
        }
    }
})

test_that("unit P has unit-norm columns; ls P = L (L^T L)^{-1}", {
    u <- aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=2, proj="unit")
    expect_true(.close(colSums(u$P1^2), c(1, 1)))
    l <- aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=2, proj="ls")
    expect_true(.close(l$P1, l$L1 %*% solve(crossprod(l$L1))))
    expect_true(.close(crossprod(l$L2, l$P2), diag(2)))
})

test_that("LS centroids coincide across groups when all non-zero comps are kept", {
    l <- aggrPCA(d$X1, d$X2, d$Y1, d$Y2, proj="ls")
    expect_equal(l$k, d$K - 1)
    expect_equal(l$rank, d$K - 1)
    expect_true(.close(l$scoreYX1, l$scoreYX2))
    u <- aggrPCA(d$X1, d$X2, d$Y1, d$Y2, proj="unit")
    expect_false(.close(u$scoreYX1, u$scoreYX2, atol=1e-6, rtol=0))
    # truncated LS: no coincidence guaranteed, but equal to a re-solve at k
    l2 <- aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=2, proj="ls")
    .check_ref(l2, .ref_aggr(d$X1, d$X2, d$Y1, d$Y2, 2, "ls"))
    expect_false(.close(l2$P1, l$P1[, 1:2]))
})

test_that("multi-hot Y (day + graft) is accepted", {
    set.seed(5)
    n <- 36
    day <- rep(1:3, each=12); graft <- rep(rep(1:2, each=6), 3)
    Ym <- cbind(.onehot(day, 3), .onehot(graft, 2))
    colnames(Ym) <- c("d0", "d1", "d2", "graft", "intact")
    Xa <- matrix(rnorm(n * 20), n, 20) + Ym %*% matrix(rnorm(5 * 20, sd=3), 5)
    Xb <- matrix(rnorm(n * 15), n, 15) + Ym %*% matrix(rnorm(5 * 15, sd=3), 5)
    for(proj in c("unit", "ls")){
        out <- aggrPCA(Xa, Xb, Ym, Ym, k=2, proj=proj)
        .check_ref(out, .ref_aggr(Xa, Xb, Ym, Ym, 2, proj))
        .check_centroids(out, Xa, Xb, Ym, Ym)
        expect_equal(rownames(out$scoreYX1), colnames(Ym))
    }
})

test_that("Y columns are matched by name", {
    Y1 <- d$Y1; Y2 <- d$Y2
    colnames(Y1) <- colnames(Y2) <- c("a", "b", "c", "e")
    perm <- c(3, 1, 4, 2)
    a <- aggrPCA(d$X1, d$X2, Y1, Y2, k=2)
    b <- aggrPCA(d$X1, d$X2, Y1, Y2[, perm], k=2)
    expect_identical(a$scoreX1, b$scoreX1)
    expect_identical(a$scoreX2, b$scoreX2)
    expect_identical(a$scoreYX2, b$scoreYX2)
})

test_that("empty and one-sided categories are excluded with a warning", {
    Y1 <- cbind(d$Y1, 0); Y2 <- cbind(d$Y2, 0)
    Y2[1:3, ] <- 0; Y2[1:3, 5] <- 1          # category 5 empty in group 1
    colnames(Y1) <- colnames(Y2) <- paste0("c", 1:5)
    expect_warning(out <- aggrPCA(d$X1, d$X2, Y1, Y2, k=2), "c5")
    expect_equal(out$categories$used, c(TRUE, TRUE, TRUE, TRUE, FALSE))
    expect_equal(out$categories$reason[5], "empty in Y1")
    ref <- .ref_aggr(d$X1, d$X2, Y1[, 1:4], Y2[, 1:4], 2, "unit")
    .check_ref(out, ref)
    # all samples are scored, in the original row order
    expect_equal(nrow(out$scoreX2), nrow(d$X2))
    # category present in one group only
    Y1b <- d$Y1; Y2b <- cbind(d$Y2[, 1:3], 0, d$Y2[, 4])
    colnames(Y1b) <- c("a", "b", "c", "e")
    colnames(Y2b) <- c("a", "b", "c", "x", "e")
    Y2b[1, ] <- 0; Y2b[1, 4] <- 1
    expect_warning(o2 <- aggrPCA(d$X1, d$X2, Y1b, Y2b, k=2),
        "absent from Y1")
    expect_equal(rownames(o2$scoreYX1), c("a", "b", "c", "e"))
    .check_ref(o2, .ref_aggr(d$X1, d$X2, Y1b, Y2b[, c(1, 2, 3, 5)], 2, "unit"))
})

test_that("LS rank deficiency: k = NULL stops early, explicit k errors", {
    # group 1 category means span 2 dimensions, group 2 span 3
    set.seed(7)
    K <- 4; z <- rep(1:K, each=5); Y <- .onehot(z, K)
    M1 <- matrix(rnorm(2 * 12), 2) ; C1 <- matrix(rnorm(K * 2), K)
    X1 <- (C1 %*% M1)[z, ]
    X2 <- matrix(rnorm(K * 10, sd=2), K, 10)[z, ] + matrix(rnorm(20 * 10), 20)
    u <- aggrPCA(X1, X2, Y, Y, proj="unit")
    expect_equal(u$rank, 3); expect_equal(u$k, 3)
    l <- aggrPCA(X1, X2, Y, Y, proj="ls")
    expect_true(l$k < 3)
    expect_error(aggrPCA(X1, X2, Y, Y, k=3, proj="ls"), "rank")
    expect_error(aggrPCA(X1, X2, Y, Y, k=4, proj="unit"),
        "exceeds the numerical rank")
})

test_that("zero-variance features and sparse X", {
    X1 <- d$X1; X1[, 1] <- 5                # constant feature
    out <- aggrPCA(X1, d$X2, d$Y1, d$Y2, k=2)
    expect_true(all(abs(out$L1[1, ]) < 1e-12))
    .check_ref(out, .ref_aggr(X1, d$X2, d$Y1, d$Y2, 2, "unit"))
    Z <- matrix(1, nrow(d$X1), ncol(d$X1))
    expect_error(aggrPCA(Z, d$X2, d$Y1, d$Y2, k=1), "do not vary")
    set.seed(8)
    D1 <- matrix(rpois(nrow(d$X1) * 50, 0.3), nrow(d$X1)) * (d$Y1 %*% 1:4)[, 1]
    S1 <- Matrix(D1, sparse=TRUE)
    for(proj in c("unit", "ls")){
        a <- aggrPCA(D1, d$X2, d$Y1, d$Y2, k=2, proj=proj)
        b <- aggrPCA(S1, d$X2, d$Y1, d$Y2, k=2, proj=proj)
        expect_true(is.matrix(b$scoreX1))
        expect_true(.close(a$scoreX1, b$scoreX1))
        expect_true(.close(a$scoreX2, b$scoreX2))
        .check_ref(b, .ref_aggr(D1, d$X2, d$Y1, d$Y2, 2, proj))
    }
})

test_that("names are kept", {
    X1 <- d$X1; X2 <- d$X2; Y1 <- d$Y1; Y2 <- d$Y2
    rownames(X1) <- paste0("s", seq_len(nrow(X1)))
    colnames(X1) <- paste0("g", seq_len(ncol(X1)))
    colnames(Y1) <- colnames(Y2) <- c("a", "b", "c", "e")
    out <- aggrPCA(X1, X2, Y1, Y2, k=2)
    expect_equal(rownames(out$scoreX1), rownames(X1))
    expect_equal(rownames(out$P1), colnames(X1))
    expect_equal(names(out$mu1), colnames(X1))
    expect_equal(rownames(out$scoreYX2), c("a", "b", "c", "e"))
    expect_equal(colnames(out$scoreX1), c("PC1", "PC2"))
    expect_true(all(c("scoreX1", "scoreX2", "scoreYX1", "scoreYX2", "L1",
        "L2", "P1", "P2", "mu1", "mu2", "b1", "b2", "d", "k", "proj",
        "categories") %in% names(out)))
})

test_that("input errors are explained", {
    expect_error(aggrPCA(d$X1, d$X2, dummyMatrix(rep(1:4, c(15, 4, 9, 22))),
        d$Y2), "center = FALSE")
    expect_error(aggrPCA(d$X1, d$X2, d$Y1[-1, ], d$Y2), "nrow")
    Y1 <- d$Y1; colnames(Y1) <- c("a", "a", "b", "c")
    expect_error(aggrPCA(d$X1, d$X2, Y1, d$Y2), "duplicated")
    Y1 <- d$Y1; colnames(Y1) <- c("a", "b", "c", "e")
    expect_error(aggrPCA(d$X1, d$X2, Y1, d$Y2), "Only one")
    expect_error(aggrPCA(d$X1, d$X2, d$Y1, d$Y2[, 1:3]), "different numbers")
    expect_error(aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=0), "positive integer")
    expect_error(aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=1.5), "positive integer")
    X <- d$X1; X[1, 1] <- NA
    expect_error(aggrPCA(X, d$X2, d$Y1, d$Y2), "NA")
    Ya <- matrix(0, nrow(d$X1), 2); Ya[, 1] <- 1
    Yb <- matrix(0, nrow(d$X2), 2); Yb[, 1] <- 1
    expect_error(suppressWarnings(aggrPCA(d$X1, d$X2, Ya, Yb)), "at least 2")
    expect_error(aggrPCA(d$X1, d$X2, d$Y1, d$Y2, proj="foo"))
})

test_that("toyModel example runs for guidedPLS and both aggrPCA projections", {
    set.seed(123)
    toy <- toyModel("Easy")
    g <- guidedPLS(toy$X1, toy$X2, toy$Y1_dummy, toy$Y2_dummy, k=2)
    u <- aggrPCA(toy$X1, toy$X2, toy$Y1_dummy, toy$Y2_dummy, k=2)
    l <- aggrPCA(toy$X1, toy$X2, toy$Y1_dummy, toy$Y2_dummy, k=2, proj="ls")
    expect_equal(dim(g$scoreX1), c(100, 2))
    expect_equal(dim(u$scoreX1), c(100, 2))
    expect_true(.close(l$scoreYX1, l$scoreYX2))
})

test_that("LS requires full column rank even when a block is wide", {
    Y <- diag(3)
    small <- matrix(c(-1, 0, 1), ncol=1)
    large <- diag(3)
    for (swap in c(FALSE, TRUE)) {
        X1 <- if (swap) small else large
        X2 <- if (swap) large else small
        fit <- aggrPCA(X1, X2, Y, Y, proj="ls")
        expect_equal(fit$rank, 2)
        expect_equal(fit$k, 1)
        expect_error(aggrPCA(X1, X2, Y, Y, k=2, proj="ls"), "column-rank")
        expect_true(max(abs(crossprod(fit$L1, fit$P1) - diag(1))) < 1e-12)
        expect_true(max(abs(crossprod(fit$L2, fit$P2) - diag(1))) < 1e-12)
    }
})
