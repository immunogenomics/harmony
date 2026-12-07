test_that("Harmony rejects missing batch labels before fitting", {
    set.seed(12)
    pca <- matrix(rnorm(300), nrow = 100)
    labels <- rep(c("one", "two"), 50)
    meta <- data.frame(batch = labels, condition = rev(labels), unused = NA)
    fit <- function(meta_data, vars_use = NULL) {
        RunHarmony(pca, meta_data, vars_use, nclust = 2L, max_iter = 1L,
                   lambda = 1, verbose = FALSE,
                   .options = harmony_options(block.size = 0.2))
    }
    expect_equal(dim(fit(meta, "batch")), dim(pca))
    meta$batch[3] <- NA
    meta$condition[5] <- NA
    expect_error(fit(meta, c("batch", "condition")),
                 "Missing values in batch variables: batch, condition")
    expect_error(fit(meta$batch), "Missing values in batch variables: batch_variable")
})
