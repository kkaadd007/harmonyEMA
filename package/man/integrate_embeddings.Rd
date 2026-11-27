\name{integrate_embeddings}
\alias{integrate_embeddings}
\alias{print.harmony_ema_result}
\title{Integrate cell embeddings and retain a portable run record}
\usage{
integrate_embeddings(embeddings, meta_data, vars_use,
  method = c("emeans", "emeans_init", "harmony"), seed = 1L,
  nclust = NULL, max_iter = 10L, early_stop = TRUE, ncores = 1L,
  theta = NULL, sigma = 0.1, lambda = NULL, .options = NULL,
  verbose = FALSE)
\method{print}{harmony_ema_result}(x, ...)
}
\arguments{
\item{embeddings}{Finite numeric matrix with cells in rows, components in columns.}
\item{meta_data}{Data frame in exactly the same cell order.}
\item{vars_use}{Distinct names of categorical batch columns to correct.}
\item{method}{emeans: EMA initialization plus soft EMA; emeans_init: EMA
initialization only; harmony: original backend.}
\item{seed}{Nonnegative integer or NULL. A supplied seed restores the caller's
RNG state, including on errors. NULL uses the caller's stream.}
\item{nclust}{Cluster count, or NULL for the frozen default.}
\item{max_iter}{Maximum outer rounds, a nonnegative integer.}
\item{early_stop}{Enable the backend-specific outer stopping rule.}
\item{ncores}{Number of requested BLAS/OpenMP threads.}
\item{theta, sigma, lambda}{See \code{\link{RunHarmony.default}}.}
\item{.options}{NULL or \code{\link{harmony_options}} with cluster.method
matching method.}
\item{verbose}{Print engine progress.}
\item{x}{A harmony_ema_result.}
\item{...}{Unused.}
}
\description{A matrix-only interface to the research candidate engine with input
validation, local random seed, actual iteration counts and a serializable result.}
\details{No expression normalization, PCA, label evaluation or file I/O is
performed. Explicit row names must match when both inputs provide them;
otherwise rows correspond by position. Metadata is never silently reordered.
Each correction column needs at least two nonmissing levels.

The candidate soft EMA backend permits inner early stopping. All methods use
Harmony's signed relative objective improvement for outer stopping. An objective
increase also satisfies this native rule. No stopping rule evaluates ARI.
Disabling outer stopping does not disable original Harmony inner stopping;
use epsilon.cluster = -Inf for a fixed inner budget.

Timing covers the RunHarmony call, including initialization and correction,
but excludes input checks and subsequent result copying. Epoch histories
record objectives after clustering, not after the regression correction.
Initialization is not counted in cumulative clustering epochs.
}
\value{A harmony_ema_result list with embeddings, history (outer rounds),
epochs (clustering epochs), diagnostics (time and counts), settings and software.
Both history tables include row zero for initialization. diagnostics includes
stopped_before_limit, which is not a biological-quality assertion. There are
no per-epoch times and no native external pointers; saveRDS is supported.
The print method returns x invisibly.}
\examples{
data(cell_lines_small)
fit <- integrate_embeddings(as.matrix(cell_lines_small$scaled_pcs),
  cell_lines_small$meta_data, "dataset", seed = 1,
  max_iter = 2, early_stop = FALSE)
fit
head(fit$history)
}
