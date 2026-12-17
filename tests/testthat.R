library("testthat")
library("guidedPLS")

options(testthat.use_colours = FALSE)

# Basic usage
# test_file() does not stop on failures, so collect the results and stop
# at the end; otherwise R CMD check would report OK despite failing tests
res <- list()
res[[length(res) + 1]] <- test_file("testthat/test_PLSSVD.R")
res[[length(res) + 1]] <- test_file("testthat/test_sPLSDA.R")
res[[length(res) + 1]] <- test_file("testthat/test_guidedPLS.R")
res[[length(res) + 1]] <- test_file("testthat/test_toyModel.R")
res[[length(res) + 1]] <- test_file("testthat/test_guidedPCA.R")
res[[length(res) + 1]] <- test_file("testthat/test_sparse.R")
res[[length(res) + 1]] <- test_file("testthat/test_guidedPLS_qr.R")
res[[length(res) + 1]] <- test_file("testthat/test_aggrPCA.R")

res <- do.call(rbind, lapply(res, as.data.frame))
n_fail <- sum(res$failed) + sum(res$error)
if (n_fail > 0) {
    stop(n_fail, " test(s) failed or raised an error")
}
