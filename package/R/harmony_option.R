#' Set advanced parameters for RunHarmony
#' @param alpha When setting lambda = NULL and use lambda estimation mode, 
#'     lambda would be determined by the expected number of cells assuming 
#'     idependece between batches and clusters. i.e., lambda = alpha * expected
#'     number of cells, default 0.2 and alpha should be 0 < alpha < 1
#' @param tau Protection against overclustering small datasets with 
#'     large ones. `tau` is the expected number of cells per cluster.
#' @param block.size What proportion of cells to update during clustering. 
#'     Between 0 to 1, default 0.05. Larger values may be faster but less 
#'     accurate.
#' @param max.iter.cluster Maximum number of rounds to run clustering 
#'     at each round of Harmony.
#' @param epsilon.cluster Convergence tolerance for clustering round 
#'     of Harmony. Set to -Inf to never stop early.
#' @param epsilon.harmony Convergence tolerance for Harmony. Set to -Inf to
#'     never stop early. Used only when `early_stop = TRUE`;
#'     `early_stop = FALSE` overrides this threshold.
#' @param batch.prop.cutoff During the integration step, if a batch
#'     has less of the specified proportion in a harmony cluster it
#'     will be excluded from the integration step. For example,
#'     batch.prop.cutoff=0.01 and a batch has less than 1/100 of its
#'     cells soft-assigned to a cluster this batch won't participating
#'     in the correction step for the particular batch.
#' @param cluster.method Clustering backend: "emeans" (default in this
#'     package, preserving the frozen defaults) uses a soft, batch-aware EMA adaptation; "harmony"
#'     runs the original algorithm; "emeans_init" changes initialization only.
#'     The candidate emeans backend runs up to max.iter.cluster epochs, uses
#'     epsilon.cluster for inner stopping and ignores block.size. All backends
#'     interpret epsilon.harmony as signed relative objective improvement.
#'     An objective increase can also trigger this Harmony-compatible rule.
#' @param emeans.epochs Positive integer number of e-means initialization epochs.
#' @param emeans.batch.size Positive integer mini-batch size, or NULL for
#'     the empirical e-means batch law. Applies to initialization and soft EMA.
#' @param emeans.soft.batch.size Optional batch-size override for soft EMA only.
#' @param emeans.learning.rate Optional peak EMA rate in (0,1] for soft updates.
#'     NULL uses the empirical law, which depends on batch size.
#' @param emeans.init.learning.rate Optional peak rate for initialization only.
#' @param emeans.lr.floor Soft cosine schedule final/peak ratio in [0,1].
#' @param emeans.schedule Soft-update schedule: cosine (default) or constant.
#' @param emeans.revive.interval Initialization revival interval; 0 disables it.
#' @param emeans.revive.threshold Initialization low-mass threshold relative to
#'     mean cluster mass, between 0 and 1.
#' @param emeans.split.jitter Relative coordinate perturbation when splitting
#'     initializer donor clusters, between 0 and 1.
#' @returns Return a list for `.options` argument of `RunHarmony`
#' @export
#' @examples
#' ## If want to set max.iter.cluster to be 100, do
#' \dontrun{
#' RunHarmony(data_meta, meta_data, vars_use,
#'               .options = harmony_options(max.iter.cluster = 100))
#' }
#' 
harmony_options <- function(
  alpha = 0.2,
  tau = 0,
  block.size = 0.05,
  max.iter.cluster = 4,
  epsilon.cluster = 1e-3,
  epsilon.harmony = 1e-2,
  batch.prop.cutoff = 1e-5,
  cluster.method = c("emeans", "harmony", "emeans_init"),
  emeans.epochs = 5L,
  emeans.batch.size = NULL,
  emeans.soft.batch.size = NULL,
  emeans.learning.rate = NULL,
  emeans.init.learning.rate = NULL,
  emeans.lr.floor = 0.1,
  emeans.schedule = c("cosine", "constant"),
  emeans.revive.interval = 5L,
  emeans.revive.threshold = 0.1,
  emeans.split.jitter = 1 / 128) {
    
    block.size <- validate_block.size(block.size)
    cluster.method <- match.arg(cluster.method)
    check_count(emeans.epochs, "emeans.epochs")
    check_count(emeans.batch.size, "emeans.batch.size", nullable = TRUE)
    check_count(emeans.soft.batch.size, "emeans.soft.batch.size", nullable = TRUE)
    if (cluster.method == "emeans") check_count(max.iter.cluster, "max.iter.cluster")
    check_rate(emeans.learning.rate, "emeans.learning.rate", nullable = TRUE)
    check_rate(emeans.init.learning.rate, "emeans.init.learning.rate", nullable = TRUE)
    check_rate(emeans.lr.floor, "emeans.lr.floor", allow_zero = TRUE)
    emeans.schedule <- match.arg(emeans.schedule)
    check_count(emeans.revive.interval, "emeans.revive.interval", allow_zero = TRUE)
    check_rate(emeans.revive.threshold, "emeans.revive.threshold", allow_zero = TRUE)
    check_rate(emeans.split.jitter, "emeans.split.jitter", allow_zero = TRUE)
    
    out <- list(
        alpha = alpha,
        tau = tau,
        block.size = block.size,
        max.iter.cluster = max.iter.cluster,
        epsilon.cluster = epsilon.cluster,
        epsilon.harmony = epsilon.harmony,
        batch.prop.cutoff = batch.prop.cutoff,
        cluster.method = cluster.method,
        emeans.epochs = as.integer(emeans.epochs),
        emeans.batch.size = if (is.null(emeans.batch.size)) 0L else as.integer(emeans.batch.size),
        emeans.controls = list(
            soft_batch_size = if (is.null(emeans.soft.batch.size)) 0L else as.integer(emeans.soft.batch.size),
            learning_rate = if (is.null(emeans.learning.rate)) -1 else emeans.learning.rate,
            init_learning_rate = if (is.null(emeans.init.learning.rate)) -1 else emeans.init.learning.rate,
            lr_floor = emeans.lr.floor,
            cosine = emeans.schedule == "cosine",
            revive_interval = as.integer(emeans.revive.interval),
            revive_threshold = emeans.revive.threshold,
            split_jitter = emeans.split.jitter)
    )
    out <- structure(out, class = "harmony_options")
    return(out)
}

## Validate functions -----------------------------------------------------------
check_count <- function(value, name, nullable = FALSE, allow_zero = FALSE) {
    if (nullable && is.null(value)) return(invisible(NULL))
    valid <- is.numeric(value) && length(value) == 1L && is.finite(value) &&
        value >= if (allow_zero) 0 else 1
    if (!valid || value > .Machine$integer.max || value != floor(value)) {
        range <- if (allow_zero) "a nonnegative integer" else "a positive integer"
        stop(name, " must be ", if (nullable) "NULL or ", range, call. = FALSE)
    }
    invisible(NULL)
}

check_rate <- function(value, name, nullable = FALSE, allow_zero = FALSE) {
    if (nullable && is.null(value)) return(invisible(NULL))
    valid <- is.numeric(value) && length(value) == 1L && is.finite(value) &&
        value <= 1 && (if (allow_zero) value >= 0 else value > 0)
    if (!valid) {
        range <- if (allow_zero) "[0, 1]" else "(0, 1]"
        stop(name, " must be ", if (nullable) "NULL or ", "in ", range, call. = FALSE)
    }
    invisible(NULL)
}

validate_block.size <- function(block.size) {
    check_rate(block.size, "block.size")
    return(block.size)
}


#' @importFrom methods hasArg
check_legacy_args <- function(...) {
    all.args = list(...)    
    legarg <- c("do_pca", "npcs", "tau", "block.size",
                "max.iter.harmony", "max.iter.cluster",
                "epsilon.cluster", "epsilon.harmony")
    for(arg in names(all.args)) {
        if (arg %in% legarg) {
            legacy_error(arg)
            all.args[[arg]] = NULL
        }
    }
    if(length(all.args) > 0){
        stop(paste("Argument", names(all.args),"is unhandled. Please refer to the documentation for the valid harmony options!\n"))
    }
}




legacy_error <- function(param) {
    common_warn <- paste0(
        "Error: The parameter ", param, " has been dropped from the RunHarmony API. ",
        "It will be ignored for this function call ",
        "and please remove parameter ", param, " in future function calls. ",
        "Advanced users can set value of parameter ", param,
        " by using parameter .options and function harmony_options()."
    )
    do_pca_npcs_warn <- paste0(
        "Error: The parameters ", "do_pca and npcs", " have been dropped from the RunHarmony API. ",
        "They will be ignored for this function call ",
        "and please remove parameters ", "do_pca and npcs",
        " and pass to harmony cell_embeddings directly."
    )
    max.iter.harmony_warn <- paste0(
        "Error: The parameter ", "max.iter.harmony ",
        "is replaced with parameter ", "max_iter. ",
        "It will be ignored for this function call ",
        "and please use parameter ", "max_iter ", "in future function calls."
    )
    epsilon.harmony_warn <- paste0(
        "Error: The parameter ", "epsilon.harmony", " has been dropped from the RunHarmony API. ",
        "It will be ignored for this function call ",
        "and please remove parameter ", "epsilon.harmony",
        " in future function calls. ",
        "If users want to control if harmony would stop early or not, ",
        "use parameter ", "early_stop. ",
        "Advanced users can set value of parameter ", "epsilon.harmony",
        " by using parameter .options and function harmony_options()."
    )


    if (param %in% c("tau", "block.size", "max.iter.cluster",
                     "epsilon.cluster")) {
        warn_str <- common_warn
    }
    if (param %in% c("do_pca", "npcs")) {
        warn_str <- do_pca_npcs_warn
    }
    if (param == "max.iter.harmony") {
        warn_str <- max.iter.harmony_warn
    }
    if (param == "epsilon.harmony") {
        warn_str <- epsilon.harmony_warn
    }
    stop(warn_str)
}
