library(harmonyEMA)
RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)
set.seed(41)
x <- matrix(rnorm(180 * 10), 180, 10)
meta <- data.frame(batch=rep(letters[1:3], 60))

# These cases fail under the old full-EMA displacement override: without a
# correction its diagnostic displacement is Inf, regardless of the objective.
cases <- list(
    list(old=100, new=98, threshold=.01, expected=FALSE),
    list(old=100, new=99, threshold=.01, expected=FALSE),
    list(old=100, new=99.5, threshold=.01, expected=TRUE),
    list(old=100, new=101, threshold=.01, expected=TRUE),
    list(old=100, new=99.5, threshold=.001, expected=FALSE),
    list(old=100, new=99.5, threshold=.02, expected=TRUE),
    list(old=-100, new=-102, threshold=.01, expected=FALSE),
    list(old=-100, new=-99, threshold=.01, expected=TRUE))
for (method in c('harmony','emeans_init','emeans')) {
    for (case in cases) {
        set.seed(1)
        fit <- RunHarmony(x, meta, 'batch', nclust=6, max_iter=0,
            early_stop=TRUE, return_object=TRUE, ncores=1, verbose=FALSE,
            .options=harmony_options(cluster.method=method, epsilon.harmony=case$threshold))
        fit$objective_harmony <- c(case$old,case$new)
        stopifnot(identical(fit$check_convergence(1L),case$expected))
    }
    # Disabling early stopping must override even an increasing objective.
    fit <- RunHarmony(x, meta, 'batch', nclust=6, max_iter=0,
        early_stop=FALSE, return_object=TRUE, ncores=1, verbose=FALSE,
        .options=harmony_options(cluster.method=method))
    fit$objective_harmony <- c(100,101)
    stopifnot(!fit$check_convergence(1L))
}
# Disabled outer stopping preserves the requested rounds, independently of
# the unchanged inner stopping rule. No round number is hard-coded in the fix.
for (limit in c(2L,3L,5L)) {
    set.seed(1)
    fit <- RunHarmony(x,meta,'batch',nclust=6,max_iter=limit,early_stop=FALSE,
        return_object=TRUE,ncores=1,verbose=FALSE)
    stopifnot(length(fit$kmeans_rounds)==limit)
}
fit <- integrate_embeddings(x,meta,'batch',seed=1,nclust=6,max_iter=3)
stopifnot(identical(fit$diagnostics$stopping_rule,'Harmony objective relative improvement'))
cat('PASS: outer objective thresholds, strict boundary, signed increases, disabled stopping, variable caps and public metadata\n')
