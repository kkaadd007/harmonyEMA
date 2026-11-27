\docType{package}
\name{harmonyEMA}
\alias{harmonyEMA}
\alias{harmonyEMA-package}
\title{Harmony Integration with E-Means and Soft EMA}
\description{
An independent package derived from the frozen Harmony/e-means research fork.
It provides e-means initialization and optional batch-aware soft EMA updates
alongside the original Harmony clustering mode.
}
\details{
Use \code{harmonyEMA::RunHarmony} to integrate cell embeddings, Seurat objects,
or SingleCellExperiment objects. Select \code{emeans_init}, \code{emeans}, or
\code{harmony} with \code{harmony_options(cluster.method = ...)}.
The frozen default remains \code{emeans}.
}
\seealso{\code{\link{RunHarmony}}, \code{\link{harmony_options}}}
\keyword{package}
