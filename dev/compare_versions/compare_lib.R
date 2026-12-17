# Comparator for guidedPLS outputs that allows for floating-point error and
# for the non-uniqueness of the SVD (sign, rotation within tied singular
# values, null space). Used by compare.R and controls.R.
#
# Rules (fixed before looking at the results):
#   * names, list structure, dims, dimnames: exact
#   * numbers: |new - old| <= ATOL + RTOL * max(|old|, |new|) elementwise
#   * zero singular values: d <= TAU0 = max(p1, p2, K) * eps * max(d)
#     (same threshold for both versions); null components are checked for
#     smallness, orthonormality and singular-pair residuals, never by value
#   * tie blocks: consecutive non-null d with gap <= GAP * d1
#   * alignment: one common orthogonal transform per block from the stacked
#     left and right loadings [u; v] (orthogonal Procrustes); for a block of
#     size 1 this is the sign of <u_old,u_new> + <v_old,v_new>. The SAME
#     transform is applied to u, v, loadings, scores and signed correlations.
#   * correlations / p / q: compared directly for singleton components; for
#     tie blocks they are recomputed in each basis and checked for
#     self-consistency (they are basis dependent).
ATOL <- 1e-10
RTOL <- 1e-8
GAP <- 1e-6
TAU0_FACTOR <- function(p1, p2, K) max(p1, p2, K) * .Machine$double.eps

# Independent reference of the guided-PLS preprocessing (row standardise
# X and Y, t(Y) X, then standardise each column over the K rows)
ref_G <- function(X, Y){
    X <- as.matrix(X)
    rs <- function(A) t(apply(A, 1, function(r) (r - mean(r)) / sd(r)))
    G <- crossprod(rs(Y), rs(X))
    apply(G, 2, function(g) (g - mean(g)) / sd(g))
}
ref_svd <- function(G1, G2) svd(crossprod(G1, G2))

num_cmp <- function(a, b, atol=ATOL, rtol=RTOL){
    a <- as.matrix(a); b <- as.matrix(b)
    if(!identical(dim(a), dim(b))){
        return(list(ok=FALSE, max_abs=NA, rel_fro=NA, n=0,
            note=sprintf("dim %s vs %s", paste(dim(a), collapse="x"),
                paste(dim(b), collapse="x"))))
    }
    na_same <- identical(as.vector(is.na(a)), as.vector(is.na(b)))
    keep <- !is.na(a) & !is.na(b)
    fin <- all(is.finite(a[keep])) && all(is.finite(b[keep]))
    dif <- abs(a[keep] - b[keep])
    lim <- atol + rtol * pmax(abs(a[keep]), abs(b[keep]))
    ok <- na_same && fin && all(dif <= lim)
    nrm <- sqrt(sum(a[keep]^2))
    list(ok=ok, n=sum(keep),
        max_abs=if(length(dif)) max(dif) else 0,
        rel_fro=if(nrm > 0) sqrt(sum(dif^2)) / nrm else sqrt(sum(dif^2)),
        note=paste(c(if(!na_same) "NA positions differ",
            if(!fin) "non-finite values"), collapse="; "))
}

# Structure: names (recursively for res), dims, dimnames
struct_cmp <- function(old, new){
    notes <- character(0); intended <- character(0)
    if(!identical(names(old), names(new))){
        notes <- c(notes, sprintf("names: [%s] vs [%s]",
            paste(names(old), collapse=","), paste(names(new), collapse=",")))
    }
    if(!identical(names(old$res), names(new$res))){
        notes <- c(notes, sprintf("res names: [%s] vs [%s]",
            paste(names(old$res), collapse=","),
            paste(names(new$res), collapse=",")))
    }
    chk <- function(nm, a, b){
        if(is.null(a) && is.null(b)) return()
        if(is.null(dim(a)) && is.matrix(b) && ncol(b) == 1 &&
            length(a) == nrow(b) && nm %in% c("res$u", "res$v")){
            intended <<- c(intended, sprintf(
                "%s: old drops to a vector (length %d), new is %dx1 (drop=FALSE)",
                nm, length(a), nrow(b)))
            return()
        }
        if(!identical(dim(a), dim(b))){
            notes <<- c(notes, sprintf("%s dim %s vs %s", nm,
                paste(dim(a), collapse="x"), paste(dim(b), collapse="x")))
        }
        if(!identical(dimnames(a), dimnames(b))){
            notes <<- c(notes, sprintf("%s dimnames differ", nm))
        }
        if(!identical(class(a), class(b))){
            notes <<- c(notes, sprintf("%s class %s vs %s", nm,
                paste(class(a), collapse="/"), paste(class(b), collapse="/")))
        }
    }
    for(nm in setdiff(intersect(names(old), names(new)), "res")){
        chk(nm, old[[nm]], new[[nm]])
    }
    for(nm in intersect(names(old$res), names(new$res))){
        chk(paste0("res$", nm), old$res[[nm]], new$res[[nm]])
    }
    list(ok=length(notes) == 0, notes=notes, intended=intended)
}

# Component classification from the reference spectrum
classify <- function(dref, k, p1, p2, K){
    tau0 <- TAU0_FACTOR(p1, p2, K) * max(dref)
    nonnull <- dref > tau0
    blocks <- list(); j <- 1
    while(j <= k){
        if(!nonnull[j]){ j <- j + 1; next }
        J <- j
        while(J[length(J)] < length(dref) && nonnull[J[length(J)] + 1] &&
            dref[J[length(J)]] - dref[J[length(J)] + 1] <= GAP * dref[1]){
            J <- c(J, J[length(J)] + 1)
        }
        blocks[[length(blocks) + 1]] <- J
        j <- max(J) + 1
    }
    split <- unlist(lapply(blocks, function(J) if(max(J) > k) J[J <= k]))
    blocks <- lapply(blocks, function(J) J[J <= k])
    blocks <- blocks[vapply(blocks, function(J) !all(J %in% split), TRUE)]
    list(tau0=tau0, null=which(!nonnull[seq_len(k)]), split=split,
        blocks=blocks)
}

as_mat <- function(x) if(is.null(dim(x))) matrix(x, ncol=1) else x

# Common orthogonal transform T (k x k, block diagonal) mapping new -> old
align_T <- function(old, new, cls, k){
    Tm <- diag(k)
    Uo <- as_mat(old$loadingYX1); Vo <- as_mat(old$loadingYX2)
    Un <- as_mat(new$loadingYX1); Vn <- as_mat(new$loadingYX2)
    for(J in cls$blocks){
        A <- rbind(Un[, J, drop=FALSE], Vn[, J, drop=FALSE])
        B <- rbind(Uo[, J, drop=FALSE], Vo[, J, drop=FALSE])
        s <- svd(crossprod(A, B))
        Tm[J, J] <- s$u %*% t(s$v)
    }
    Tm
}

# Principal angles (max, radians) between the column spaces of two blocks
max_angle <- function(A, B){
    qa <- qr.Q(qr(A)); qb <- qr.Q(qr(B))
    s <- pmin(1, svd(crossprod(qa, qb))$d)
    max(acos(s))
}

# Singular-pair residuals ||G1^T G2 v - d u|| / d1 and orthonormality,
# with M applied implicitly
pair_check <- function(fit, G1, G2, dmax){
    U <- as_mat(fit$loadingYX1); V <- as_mat(fit$loadingYX2)
    d <- fit$res$d
    r1 <- crossprod(G1, G2 %*% V) - sweep(U, 2, d, "*")
    r2 <- crossprod(G2, G1 %*% U) - sweep(V, 2, d, "*")
    list(resid=max(sqrt(colSums(r1^2)), sqrt(colSums(r2^2))) / dmax,
        orth=max(abs(crossprod(U) - diag(ncol(U))),
            abs(crossprod(V) - diag(ncol(V)))))
}

# Correlations recomputed from a basis (for tie blocks)
recompute_cor <- function(fit, G1, G2, cols){
    S1 <- G1 %*% as_mat(fit$loadingYX1); S2 <- G2 %*% as_mat(fit$loadingYX2)
    out <- list(cor1=fit$corYX1[, cols, drop=FALSE] -
        cor(G1, S2[, cols, drop=FALSE]),
        cor2=fit$corYX2[, cols, drop=FALSE] - cor(G2, S1[, cols, drop=FALSE]))
    max(abs(unlist(out)))
}

# Main comparison of one pair of guidedPLS outputs
compare_fit <- function(old, new, inp, label, align=TRUE, pair_tol=1e-8,
    structure=TRUE){
    G1 <- ref_G(inp$X1, inp$Y1); G2 <- ref_G(inp$X2, inp$Y2)
    dref <- ref_svd(G1, G2)$d
    k <- length(new$res$d)
    p1 <- ncol(inp$X1); p2 <- ncol(inp$X2); K <- ncol(inp$Y1)
    cls <- classify(dref, k, p1, p2, K)
    rows <- list()
    add <- function(output, r, correction, note=""){
        rows[[length(rows) + 1]] <<- data.frame(comparison=label,
            output=output, n=r$n, max_abs=r$max_abs, rel_fro=r$rel_fro,
            status=ifelse(r$ok, "PASS", "FAIL"), correction=correction,
            note=paste(c(r$note[nzchar(r$note)], note[nzchar(note)]),
                collapse="; "), stringsAsFactors=FALSE)
    }
    if(structure){
        st <- struct_cmp(old, new)
        rows[[1]] <- data.frame(comparison=label, output="structure", n=NA,
            max_abs=NA, rel_fro=NA, status=ifelse(st$ok, "PASS", "FAIL"),
            correction="none", note=paste(c(st$notes, st$intended),
                collapse="; "), stringsAsFactors=FALSE)
    }
    excl <- sort(unique(c(cls$null, cls$split)))
    keep <- setdiff(seq_len(k), excl)
    Tm <- if(align) align_T(old, new, cls, k) else diag(k)
    corr_txt <- if(!align) "none" else if(any(lengths(cls$blocks) > 1))
        "sign+rotation" else "sign"
    if(align && isTRUE(all.equal(Tm, diag(k), tolerance=0))){
        corr_txt <- paste(corr_txt, "(T = I)")
    }else if(align && all(abs(Tm[abs(Tm) > 0]) == 1)){
        corr_txt <- paste0(corr_txt, sprintf(" (flipped: %s)",
            paste(which(diag(Tm) < 0), collapse=",")))
    }
    excl_txt <- c(if(length(cls$null)) sprintf("null comps %s excluded",
        paste(cls$null, collapse=",")), if(length(cls$split))
        sprintf("comps %s excluded (tie group split by k)",
        paste(cls$split, collapse=",")))
    excl_txt <- paste(excl_txt, collapse="; ")
    # singular values: no correction
    add("res$d", num_cmp(old$res$d[keep], new$res$d[keep]), "none", excl_txt)
    # aligned matrices
    ap <- function(x) as_mat(x) %*% Tm
    for(nm in c("loadingYX1", "loadingYX2", "scoreX1", "scoreX2",
        "scoreYX1", "scoreYX2")){
        add(nm, num_cmp(as_mat(old[[nm]])[, keep, drop=FALSE],
            ap(new[[nm]])[, keep, drop=FALSE]), corr_txt, excl_txt)
    }
    add("res$u", num_cmp(as_mat(old$res$u)[, keep, drop=FALSE],
        ap(new$res$u)[, keep, drop=FALSE]), corr_txt, excl_txt)
    add("res$v", num_cmp(as_mat(old$res$v)[, keep, drop=FALSE],
        ap(new$res$v)[, keep, drop=FALSE]), corr_txt, excl_txt)
    # extra irlba fields
    for(nm in setdiff(intersect(names(old$res), names(new$res)),
        c("d", "u", "v"))){
        add(paste0("res$", nm), num_cmp(old$res[[nm]], new$res[[nm]]),
            "none")
    }
    # correlations / p / q
    single <- unlist(cls$blocks[lengths(cls$blocks) == 1])
    if(!is.null(old$corYX1) || !is.null(new$corYX1)){
        sg <- diag(Tm)[single]
        for(nm in c("corYX1", "corYX2")){
            add(nm, num_cmp(old[[nm]][, single, drop=FALSE],
                sweep(new[[nm]][, single, drop=FALSE], 2, sg, "*")),
                if(align) "sign" else "none", "singleton components")
        }
        for(nm in c("pvalYX1", "pvalYX2", "qvalYX1", "qvalYX2")){
            add(nm, num_cmp(old[[nm]][, single, drop=FALSE],
                new[[nm]][, single, drop=FALSE]), "none",
                "singleton components")
        }
        tb <- unlist(cls$blocks[lengths(cls$blocks) > 1])
        if(length(tb)){
            e_old <- recompute_cor(old, G1, G2, tb)
            e_new <- recompute_cor(new, G1, G2, tb)
            add("cor (tie blocks, recomputed per basis)",
                list(ok=max(e_old, e_new) <= 1e-8, n=length(tb),
                    max_abs=max(e_old, e_new), rel_fro=NA, note=""),
                "basis-specific", sprintf("comps %s", paste(tb, collapse=",")))
        }
    }else{
        for(nm in c("corYX1", "corYX2", "pvalYX1", "pvalYX2", "qvalYX1",
            "qvalYX2")){
            if(!identical(old[[nm]], new[[nm]])){
                add(nm, list(ok=FALSE, n=0, max_abs=NA, rel_fro=NA,
                    note="NULL in one version only"), "none")
            }
        }
    }
    # tie blocks: subspace angles and block reconstruction
    for(J in cls$blocks[lengths(cls$blocks) > 1]){
        ang <- max(max_angle(as_mat(old$loadingYX1)[, J], as_mat(new$loadingYX1)[, J]),
            max_angle(as_mat(old$loadingYX2)[, J], as_mat(new$loadingYX2)[, J]))
        rec <- function(f) as_mat(f$loadingYX1)[, J] %*%
            (f$res$d[J] * t(as_mat(f$loadingYX2)[, J]))
        r <- num_cmp(rec(old), rec(new))
        add(sprintf("tie block %s: subspace angle / reconstruction",
            paste(J, collapse=",")), list(ok=ang < 1e-6 && r$ok, n=r$n,
            max_abs=r$max_abs, rel_fro=r$rel_fro, note=sprintf(
            "max principal angle %.2e rad", ang)), "rotation-invariant")
    }
    # singular pairs / orthonormality / null components, both versions
    for(w in c("old", "new")){
        f <- if(w == "old") old else new
        pc <- pair_check(f, G1, G2, max(dref))
        nd <- if(length(cls$null)) max(f$res$d[cls$null]) / max(dref) else 0
        add(sprintf("%s: singular pairs (tol %.0e) + orthonormality%s", w,
            pair_tol,
            if(length(cls$null)) " + null comps" else ""),
            list(ok=pc$resid <= pair_tol && pc$orth <= 1e-8 &&
                nd <= 100 * TAU0_FACTOR(p1, p2, K), n=k,
                max_abs=max(pc$resid, pc$orth), rel_fro=NA,
                note=sprintf("resid/d1=%.1e, orth=%.1e%s", pc$resid, pc$orth,
                    if(length(cls$null)) sprintf(", null d/d1=%.1e", nd)
                    else "")), "rotation-invariant")
    }
    out <- do.call(rbind, rows)
    attr(out, "classes") <- cls
    out
}

# Reference "fit" from an independent direct SVD (same output layout)
ref_fit <- function(inp, k, cortest){
    G1 <- ref_G(inp$X1, inp$Y1); G2 <- ref_G(inp$X2, inp$Y2)
    s <- ref_svd(G1, G2)
    U <- s$u[, seq_len(k), drop=FALSE]; V <- s$v[, seq_len(k), drop=FALSE]
    f <- list(res=list(d=s$d[seq_len(k)], u=U, v=V), loadingYX1=U,
        loadingYX2=V, scoreX1=as.matrix(inp$X1 %*% U),
        scoreX2=as.matrix(inp$X2 %*% V), scoreYX1=G1 %*% U, scoreYX2=G2 %*% V)
    if(cortest){
        f$corYX1 <- cor(G1, f$scoreYX2); f$corYX2 <- cor(G2, f$scoreYX1)
        pv <- function(G, S) sapply(seq_len(k), function(i)
            apply(G, 2, function(x) cor.test(x, S[, i])$p.value))
        f$pvalYX1 <- matrix(pv(G1, f$scoreYX2), ncol=k)
        f$pvalYX2 <- matrix(pv(G2, f$scoreYX1), ncol=k)
        f$qvalYX1 <- apply(f$pvalYX1, 2, p.adjust, "BH")
        f$qvalYX2 <- apply(f$pvalYX2, 2, p.adjust, "BH")
    }
    f
}

# Plain comparison without any alignment (used for sumcor, identical code)
compare_plain <- function(old, new, label){
    st <- struct_cmp(old, new)
    rows <- list(data.frame(comparison=label, output="structure", n=NA,
        max_abs=NA, rel_fro=NA, status=ifelse(st$ok, "PASS", "FAIL"),
        correction="none", note=paste(c(st$notes, st$intended), collapse="; "),
        stringsAsFactors=FALSE))
    flat <- function(f) c(list(`res$d`=f$res$d, `res$u`=f$res$u,
        `res$v`=f$res$v), f[setdiff(names(f), "res")])
    fo <- flat(old); fn <- flat(new)
    for(nm in names(fo)){
        if(is.null(fo[[nm]]) && is.null(fn[[nm]])) next
        r <- num_cmp(fo[[nm]], fn[[nm]])
        rows[[length(rows) + 1]] <- data.frame(comparison=label, output=nm,
            n=r$n, max_abs=r$max_abs, rel_fro=r$rel_fro,
            status=ifelse(r$ok, "PASS", "FAIL"), correction="none",
            note=r$note, stringsAsFactors=FALSE)
    }
    do.call(rbind, rows)
}
