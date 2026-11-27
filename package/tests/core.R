library(harmonyEMA)
RhpcBLASctl::blas_set_num_threads(1L)
RhpcBLASctl::omp_set_num_threads(1L)

assert_equal <- function(actual, expected, label, tolerance = 2e-5) {
    result <- all.equal(actual, expected, tolerance = tolerance,
                        check.attributes = TRUE)
    if (!isTRUE(result)) stop(label, ": ", paste(result, collapse = "; "))
}
assert_error <- function(expr) {
    result <- tryCatch({force(expr); NULL}, error = identity)
    stopifnot(inherits(result, "error"))
}

reference <- readRDS(file.path("fixtures", "frozen-reference.rds"))
assert_equal(harmony_options(), reference$options_default, "default options", 0)
exact_matches <- 0L
for (name in names(reference$cases)) {
    case <- reference$cases[[name]]
    set.seed(17)
    x <- matrix(rnorm(case$n * case$p), case$n, case$p)
    if (isTRUE(case$zero)) x[] <- 0
    meta <- data.frame(batch = rep(c("a", "b", "c"), length.out = case$n),
                       donor = rep(c("d1", "d2"), length.out = case$n))
    phi <- rbind(t(model.matrix(~ 0 + batch, meta)),
                 t(model.matrix(~ 0 + donor, meta)))
    if (isTRUE(case$transpose)) x <- t(x)
    settings <- utils::modifyList(list(cluster.method = case$method,
        emeans.epochs = 2L, max.iter.cluster = 2L, epsilon.cluster = -Inf),
        case$options)
    set.seed(case$seed)
    fit <- RunHarmony(x, meta, c("batch", "donor"),
        nclust = if (is.null(case$nclust)) 4L else case$nclust,
        max_iter = 3L, early_stop = identical(case$method, "emeans") &&
            identical(settings$epsilon.harmony, Inf),
        return_object = TRUE, verbose = FALSE, ncores = 1L,
        .options = do.call(harmony_options, settings))
    actual <- list(z = fit$getZcorr(), R = fit$R, Y = fit$Y, O = fit$O, E = fit$E,
                   objective = fit$objective_harmony, rounds = fit$kmeans_rounds)
    # Original and init-only modes are unchanged; full EMA is intentionally new.
    if (case$method != "emeans") {
        assert_equal(actual, reference$outputs[[name]], paste("legacy fit", name))
        if (identical(actual, reference$outputs[[name]])) exact_matches <- exact_matches + 1L
    }
    stopifnot(all(is.finite(actual$z)), min(actual$R) >= 0)
    assert_equal(colSums(actual$R), rep(1, case$n), paste(name, "probabilities"))
    assert_equal(actual$O, unname(actual$R %*% t(phi)), paste(name, "observed batches"))
    assert_equal(actual$E, unname(rowSums(actual$R) %o% rowMeans(phi)),
                 paste(name, "expected batches"))
}

for (bad in list(0, -1, NA_real_, Inf, 1.5, c(2, 3), "2")) {
    assert_error(harmony_options(emeans.epochs = bad))
    assert_error(harmony_options(emeans.batch.size = bad))
    assert_error(harmony_options(emeans.soft.batch.size = bad))
    assert_error(harmony_options(max.iter.cluster = bad))
}
for (bad in list(0, -1, 1.1, NA_real_, Inf, c(0.1, 0.2))) {
    assert_error(harmony_options(emeans.learning.rate = bad))
    assert_error(harmony_options(emeans.init.learning.rate = bad))
    assert_error(harmony_options(block.size = bad))
}
for (bad in list(-1, 1.1, NA_real_, Inf, c(0.1, 0.2))) {
    assert_error(harmony_options(emeans.lr.floor = bad))
    assert_error(harmony_options(emeans.revive.threshold = bad))
    assert_error(harmony_options(emeans.split.jitter = bad))
}
assert_error(harmony_options(emeans.revive.interval = 1.5))

set.seed(23)
x <- matrix(rnorm(90 * 5), 90, 5,
            dimnames = list(paste0("cell", 1:90), paste0("PC", 1:5)))
meta <- data.frame(batch = rep(c("a", "b", "c"), 30))
opts <- harmony_options(cluster.method = "emeans_init", emeans.epochs = 2L)
run <- function(data, metadata = meta, ...) RunHarmony(data, metadata, "batch",
    nclust = 4L, max_iter = 2L, verbose = FALSE, .options = opts, ...)
set.seed(31); out <- run(x)
set.seed(31); transposed <- run(t(x))
set.seed(31); by_vector <- run(x, meta$batch)
assert_equal(out, transposed, "matrix orientation", 0)
assert_equal(out, by_vector, "vector metadata", 0)
stopifnot(identical(dimnames(out), dimnames(x)))
assert_error(run(x, sigma = 0))
assert_error(run(x, meta[-1, , drop = FALSE]))
x[1, 1] <- NA_real_
assert_error(run(x))

data("cell_lines_small", package = "harmonyEMA")
stopifnot(nrow(cell_lines_small$meta_data) == 300L)

# A full soft batch has no residual batch prior after its old mass is removed.
set.seed(42)
x <- matrix(rnorm(42 * 5), 42, 5)
fit <- RunHarmony(x, rep(c("a", "b", "c"), 14), nclust = 4, max_iter = 0,
    return_object = TRUE, verbose = FALSE,
    .options = harmony_options(max.iter.cluster = 1, emeans.epochs = 2,
                              emeans.batch.size = 1000))
normalized <- t(x / sqrt(rowSums(x ^ 2)))
logits <- -2 * (1 - t(fit$Y) %*% normalized) / 0.1
weights <- exp(sweep(logits, 2, apply(logits, 2, max)))
weights <- sweep(weights, 2, colSums(weights), "/")
centers <- normalized %*% t(weights)
centers <- sweep(centers, 2, sqrt(colSums(centers ^ 2)), "/")
fit$cluster_cpp()
final_logits <- -2*(1-t(centers)%*%normalized)/0.1
refined <- exp(sweep(final_logits,2,apply(final_logits,2,max)))
refined <- sweep(refined,2,colSums(refined),"/")
assert_equal(fit$R, refined, "finalized full-batch soft assignments")
stopifnot(fit$adaptive_finalization_passes==1L)
assert_equal(fit$Y, centers, "full-batch soft centers")

cat("PASS:", length(reference$cases), "cases: legacy parity, full-EMA invariants, API and invalid inputs\n")
cat("Exactly identical frozen-reference outputs:", exact_matches, "/", length(reference$cases), "\n")
