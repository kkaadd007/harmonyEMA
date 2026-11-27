library(harmonyEMA)
RhpcBLASctl::blas_set_num_threads(1L)
RhpcBLASctl::omp_set_num_threads(1L)
error <- function(expr) stopifnot(inherits(tryCatch({force(expr); NULL}, error=identity), "error"))
set.seed(734)
x <- matrix(rnorm(120 * 6), 120, 6,
    dimnames=list(paste0("cell", 1:120), paste0("PC", 1:6)))
meta <- data.frame(batch=rep(letters[1:3],40), row.names=rownames(x))
original_rng <- .Random.seed
for (method in c("harmony", "emeans_init", "emeans")) {
    opts <- harmony_options(cluster.method=method, max.iter.cluster=3,
        epsilon.cluster=-Inf, emeans.epochs=2, emeans.batch.size=19)
    fit <- integrate_embeddings(x,meta,"batch", method=method, seed=43,
        nclust=4, max_iter=3, early_stop=FALSE, .options=opts)
    stopifnot(identical(original_rng,.Random.seed),
        identical(dimnames(fit$embeddings),dimnames(x)),
        identical(fit$history$clustering_epochs, c(0L,3L,3L,3L)),
        nrow(fit$epochs)==10L, fit$diagnostics$outer_iterations==3L,
        !fit$diagnostics$stopped_before_limit, fit$diagnostics$elapsed_seconds>=0)
    set.seed(43)
    ref <- RunHarmony(x,meta,"batch", nclust=4, max_iter=3,
        early_stop=FALSE, return_object=TRUE, verbose=FALSE, .options=opts)
    stopifnot(identical(unname(fit$embeddings),t(ref$getZcorr())),
        identical(fit$history$objective, as.numeric(ref$objective_harmony)),
        identical(fit$epochs$objective, as.numeric(ref$objective_kmeans)))
    assign(".Random.seed",original_rng,.GlobalEnv)
    path <- tempfile(fileext=".rds")
    saveRDS(fit,path); stopifnot(identical(fit,readRDS(path))); unlink(path)
}
# Different stop rule, same explicit reporting; no ARI assertion.
opts <- harmony_options(cluster.method="emeans", epsilon.harmony=Inf)
fit <- integrate_embeddings(x,meta,"batch", nclust=4, max_iter=3,.options=opts)
stopifnot(fit$diagnostics$outer_iterations==1, fit$diagnostics$stopped_before_limit)
fit0 <- integrate_embeddings(x,meta,"batch", max_iter=0)
stopifnot(nrow(fit0$history)==1L, nrow(fit0$epochs)==1L,
    fit0$diagnostics$clustering_epochs==0, !fit0$diagnostics$stopped_before_limit)
# Row alignment, missing labels and option conflicts must fail before native code.
error(integrate_embeddings(x,meta[120:1,,drop=FALSE],"batch"))
error(integrate_embeddings(x,meta[-1,,drop=FALSE],"batch"))
bad <- meta; bad$batch[1] <- NA; error(integrate_embeddings(x,bad,"batch"))
bad <- meta; bad$batch[] <- "only"; error(integrate_embeddings(x,bad,"batch"))
bad <- x; bad[1,1] <- NaN; error(integrate_embeddings(bad,meta,"batch"))
error(integrate_embeddings(x,meta,"missing"))
error(integrate_embeddings(x,meta,c("batch","batch")))
error(integrate_embeddings(x,meta,"batch",max_iter=-1))
error(integrate_embeddings(x,meta,"batch",early_stop=NA))
error(integrate_embeddings(x,meta,"batch",seed=1.5))
error(integrate_embeddings(x,meta,"batch",sigma=0))
error(integrate_embeddings(x,meta,"batch",nclust=121))
error(integrate_embeddings(x,meta,"batch",theta=-1))
error(integrate_embeddings(x,meta,"batch",lambda=Inf))
error(integrate_embeddings(x,meta,"batch",.options=harmony_options(cluster.method="harmony")))
stopifnot(identical(original_rng,.Random.seed))
# Positional metadata remains supported when it has automatic row names.
unnamed <- meta; rownames(unnamed) <- NULL
fit <- integrate_embeddings(x,unnamed,"batch", max_iter=1)
stopifnot(identical(dimnames(fit$embeddings),dimnames(x)))
# Error after entering the engine still restores the seed.
opts <- harmony_options(); opts$alpha <- "invalid"
error(integrate_embeddings(x,meta,"batch",.options=opts))
stopifnot(identical(original_rng,.Random.seed))
rm(".Random.seed",envir=.GlobalEnv)
invisible(integrate_embeddings(x,meta,"batch",max_iter=1))
stopifnot(!exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
set.seed(12)
stream_fit <- integrate_embeddings(x,meta,"batch",seed=NULL,max_iter=1)
stream_state <- .Random.seed
set.seed(12)
stream_ref <- RunHarmony(x,meta,"batch",max_iter=1,verbose=FALSE)
stopifnot(identical(stream_state,.Random.seed),
    identical(stream_fit$embeddings,stream_ref))
cat("PASS: all methods match native API; histories, persistence, RNG and invalid inputs\n")

data(cell_lines_small)
example_fit <- integrate_embeddings(as.matrix(cell_lines_small$scaled_pcs),
    cell_lines_small$meta_data, "dataset", max_iter=2, early_stop=FALSE)
stopifnot(nrow(example_fit$embeddings)==300L)
