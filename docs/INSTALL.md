# Installation

## Install from GitHub

```r
# Install remotes once
install.packages("remotes")

# Install harmonyEMA and its required R package dependencies
remotes::install_github("kkaadd007/harmonyEMA/package")

library(harmonyEMA)
```

Repository: <https://github.com/kkaadd007/harmonyEMA>.
The R package source is in `package/`, so keep `/package` in the installation
address. Seurat and SingleCellExperiment are optional and should be installed
separately when using those interfaces.

## Install from a local source archive

Use R >= 4.2 with a C++17 compiler and R source-package build tools. The frozen package lists these non-base dependencies:

```r
deps <- c(
    "Rcpp", "RcppArmadillo", "RcppProgress", "dplyr", "cowplot",
    "ggplot2", "Matrix", "tibble", "rlang", "RhpcBLASctl"
)
```

In an online R environment, install missing dependencies from a CRAN mirror suitable for that R version:

```r
missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
```

Then, from repository root:

```r
install.packages("releases/harmonyEMA_0.3.0.9002.tar.gz", repos = NULL, type = "source")
stopifnot(as.character(packageVersion("harmonyEMA")) == "0.3.0.9002")
source("examples/matrix_example.R")
```

For source-tree development, the package directory is `package/`:

```bash
R CMD INSTALL package
```

The archived source tarball reproduces the installed experimental package identity. Building a new archive may produce different archive metadata even when its numerical sources are unchanged. Pin both a repository tag and an archive hash for paper benchmarks.

Seurat and SingleCellExperiment are optional and need separate installation for those interfaces. The retained Seurat example is a template requiring an existing object with PCA and a batch metadata column. It was not executed in the archived matrix-only validation environment.

If dependencies cannot be installed in an offline environment, use its existing compatible R library or prepare dependencies separately. This repository does not contain an offline R environment.
