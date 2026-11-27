#' Integrate cell embeddings and retain a portable run record
#'
#' A matrix-only interface to the research candidate engine. No expression
#' normalization, PCA, clustering-label evaluation or file I/O is performed.
#' @param embeddings Numeric matrix with cells in rows and components in columns.
#' @param meta_data Data frame in the same cell order as embeddings.
#' @param vars_use Character vector of categorical batch columns to correct.
#' @param method One of emeans (EMA initialization and soft EMA updates),
#'   emeans_init (EMA initialization only), or harmony (original backend).
#' @param seed Nonnegative integer seed, or NULL to use the caller's RNG stream.
#'   A supplied seed restores the caller's RNG state even if fitting fails.
#' @param nclust Number of clusters; NULL uses the frozen default.
#' @param max_iter Maximum number of outer correction rounds, including zero.
#' @param early_stop Whether to enable the backend's outer stopping rule.
#' @param ncores Number of BLAS/OpenMP threads requested by the engine.
#' @param theta,sigma,lambda See [RunHarmony.default()].
#' @param .options NULL or [harmony_options()]. Its cluster.method must match method.
#' @param verbose Whether to print the engine's progress messages.
#' @return An object of class harmony_ema_result. It contains embeddings,
#'   history (outer rounds), epochs (clustering objective after each epoch),
#'   diagnostics, settings and software. It has no native external pointer and
#'   can be saved with saveRDS. Timings cover the RunHarmony call only, including
#'   initialization and correction, but excluding input checks and result copying.
#' @details Row names are checked when both inputs supply explicit cell names;
#'   metadata is never silently reordered. Otherwise rows are matched by position.
#'   The candidate soft EMA backend permits inner stopping. Every backend uses
#'   Harmony's signed relative objective improvement for outer stopping.
#'   An objective increase also satisfies this native rule. ARI is not used.
#' @export
#' @examples
#' data(cell_lines_small)
#' fit <- integrate_embeddings(as.matrix(cell_lines_small$scaled_pcs),
#'     cell_lines_small$meta_data, "dataset", seed = 1,
#'     max_iter = 2, early_stop = FALSE)
#' fit
#' head(fit$history)
integrate_embeddings <- function(embeddings, meta_data, vars_use,
    method = c("emeans", "emeans_init", "harmony"), seed = 1L,
    nclust = NULL, max_iter = 10L, early_stop = TRUE, ncores = 1L,
    theta = NULL, sigma = 0.1, lambda = NULL, .options = NULL,
    verbose = FALSE) {
    method <- match.arg(method)
    validate_embedding_inputs(embeddings, meta_data, vars_use)
    check_count(seed, "seed", nullable = TRUE, allow_zero = TRUE)
    check_count(max_iter, "max_iter", allow_zero = TRUE)
    check_count(ncores, "ncores")
    for (flag in c("early_stop", "verbose")) {
        value <- get(flag)
        if (!is.logical(value) || length(value) != 1L || is.na(value))
            stop(flag, " must be TRUE or FALSE", call. = FALSE)
    }
    if (is.null(nclust)) nclust <- max(1L, min(round(nrow(embeddings) / 30), 100L))
    check_count(nclust, "nclust")
    if (nclust > nrow(embeddings)) stop("nclust exceeds cell count", call. = FALSE)
    if (!is.numeric(sigma) || !length(sigma) %in% c(1L, nclust) ||
        any(!is.finite(sigma)) || any(sigma <= 0))
        stop("sigma must be positive, with length 1 or nclust", call. = FALSE)
    if (!is.null(theta) && (!is.numeric(theta) || length(theta) != length(vars_use) ||
        any(!is.finite(theta)) || any(theta < 0)))
        stop("theta must be nonnegative, with one value per batch column", call. = FALSE)
    if (!is.null(lambda) && (!is.numeric(lambda) ||
        !length(lambda) %in% c(1L, length(vars_use)) ||
        any(!is.finite(lambda)) || any(lambda <= 0)))
        stop("lambda must be NULL or positive, scalar or per batch column", call. = FALSE)
    if (is.null(.options)) .options <- harmony_options(cluster.method = method)
    if (!inherits(.options, "harmony_options") ||
        !identical(.options$cluster.method, method))
        stop(".options must come from harmony_options() with matching cluster.method", call. = FALSE)
    check_count(.options$max.iter.cluster, "max.iter.cluster")

    if (!is.null(seed)) {
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
        on.exit({
            if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
            else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
                rm(".Random.seed", envir = .GlobalEnv)
        }, add = TRUE)
        set.seed(seed)
    }
    start <- proc.time()
    model <- RunHarmony.default(embeddings, meta_data, vars_use,
        theta = theta, sigma = sigma, lambda = lambda, nclust = nclust,
        max_iter = max_iter, early_stop = early_stop, ncores = ncores,
        return_object = TRUE, verbose = verbose, .options = .options)
    elapsed <- proc.time() - start
    corrected <- t(model$getZcorr())
    dimnames(corrected) <- dimnames(embeddings)
    if (!all(is.finite(corrected))) stop("The engine returned non-finite embeddings", call. = FALSE)
    rounds <- as.integer(model$kmeans_rounds)
    outer <- as.numeric(model$objective_harmony)
    objectives <- as.numeric(model$objective_kmeans)
    if (length(outer) != length(rounds) + 1L ||
        length(objectives) != sum(rounds) + 1L)
        stop("Unexpected engine history lengths", call. = FALSE)
    history <- data.frame(outer_iteration = seq.int(0L, length(rounds)),
        clustering_epochs = c(0L, rounds),
        cumulative_clustering_epochs = c(0L, cumsum(rounds)),
        objective = outer)
    epochs <- data.frame(clustering_epoch = seq.int(0L, sum(rounds)),
        outer_iteration = c(0L, rep(seq_along(rounds), rounds)),
        objective = objectives,
        distance = as.numeric(model$objective_kmeans_dist),
        entropy = as.numeric(model$objective_kmeans_entropy),
        diversity = as.numeric(model$objective_kmeans_cross))
    structure(list(embeddings = corrected, history = history, epochs = epochs,
        diagnostics = list(elapsed_seconds = unname(elapsed[["elapsed"]]),
            cpu_seconds = unname(elapsed[["user.self"]] + elapsed[["sys.self"]]),
            outer_iterations = length(rounds), clustering_epochs = sum(rounds),
            stopped_before_limit = length(rounds) < max_iter,
            stopping_rule = if (!early_stop) "outer stopping disabled" else
                "Harmony objective relative improvement",
            initialization_epoch_budget = if (method == "harmony") 10L else .options$emeans.epochs),
        settings = list(method = method, seed = seed, nclust = nclust,
            max_iter = max_iter, early_stop = early_stop, ncores = ncores,
            theta = theta, sigma = sigma, lambda = lambda,
            vars_use = vars_use, options = .options),
        software = list(package = "harmonyEMA",
            version = as.character(utils::packageVersion("harmonyEMA")),
            r_version = R.version.string, platform = R.version$platform,
            rng_kind = RNGkind())), class = "harmony_ema_result")
}

validate_embedding_inputs <- function(embeddings, meta_data, vars_use) {
    if (!is.matrix(embeddings) || !is.numeric(embeddings) ||
        nrow(embeddings) < 2L || ncol(embeddings) < 1L ||
        any(!is.finite(embeddings)))
        stop("embeddings must be a finite numeric cells-by-components matrix", call. = FALSE)
    if (!is.data.frame(meta_data) || nrow(meta_data) != nrow(embeddings))
        stop("meta_data must have one row per cell", call. = FALSE)
    if (!is.character(vars_use) || !length(vars_use) || anyNA(vars_use) ||
        anyDuplicated(vars_use) || any(!vars_use %in% names(meta_data)))
        stop("vars_use must name distinct columns of meta_data", call. = FALSE)
    cell_names <- rownames(embeddings)
    if (!is.null(cell_names) && (anyNA(cell_names) || anyDuplicated(cell_names)))
        stop("embedding cell names must be unique and nonmissing", call. = FALSE)
    if (!is.null(cell_names) && .row_names_info(meta_data, 1L) > 0L &&
        !identical(cell_names, rownames(meta_data)))
        stop("Cell names/order differ; align metadata explicitly before fitting", call. = FALSE)
    for (name in vars_use) {
        values <- meta_data[[name]]
        if (!is.atomic(values) || anyNA(values) || any(!nzchar(as.character(values))) ||
            length(unique(values)) < 2L)
            stop("Batch column ", name, " needs at least two nonmissing levels", call. = FALSE)
    }
    invisible(NULL)
}

#' @rdname integrate_embeddings
#' @param x An object returned by integrate_embeddings.
#' @param ... Unused.
#' @export
print.harmony_ema_result <- function(x, ...) {
    cat("harmonyEMA ", x$software$version, " | ", x$settings$method, "\n", sep = "")
    cat(nrow(x$embeddings), "cells x", ncol(x$embeddings), "components\n")
    cat(x$diagnostics$outer_iterations, "outer rounds;",
        x$diagnostics$clustering_epochs, "clustering epochs;",
        format(round(x$diagnostics$elapsed_seconds, 3)), "seconds\n")
    cat("Outer stopping:", x$diagnostics$stopping_rule, "\n")
    invisible(x)
}
