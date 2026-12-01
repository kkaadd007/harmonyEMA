# harmonyEMA

An R package for batch correction of single-cell embeddings using
e-means initialization and soft EMA updates.

Research preview: **0.3.0.9002**.

## Installation

Requires **R >= 4.2** and a **C++17 compiler**.
Windows users need [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
matching their R version.

```r
# Install remotes once
install.packages("remotes")

# Install harmonyEMA
remotes::install_github("kkaadd007/Fengkai-Liu/package")
```

## Quick start

Run the included 300-cell example without downloading external data:

```r
library(harmonyEMA)

data("cell_lines_small", package = "harmonyEMA")

fit <- integrate_embeddings(
  embeddings = as.matrix(cell_lines_small$scaled_pcs),
  meta_data = cell_lines_small$meta_data,
  vars_use = "dataset",
  method = "emeans",
  seed = 1
)

# Corrected embeddings
corrected_pca <- fit$embeddings

# Iteration history
fit$history

# Save the result
saveRDS(fit, "harmonyEMA_result.rds")
```

## Use your own data

Provide:

- A numeric embedding matrix with **cells in rows** and **components in columns**.
- Metadata in the **same cell order** as the embedding matrix.
- A batch column specified through `vars_use`.

For example:

```r
fit <- integrate_embeddings(
  embeddings = pca_matrix,
  meta_data = metadata,
  vars_use = "batch",
  method = "emeans",
  seed = 1
)
```

Replace `pca_matrix`, `metadata`, and `"batch"` with your own data
and batch column name.

Expression normalization, variable-gene selection, and PCA should
be completed before running harmonyEMA.

## Documentation

- [Installation guide](docs/INSTALL.md)
- [Algorithm description](docs/algorithm_zh.md)
- [Validation](docs/VALIDATION.md)
- [Release notes](docs/RELEASE_NOTES.md)

## License and attribution

harmonyEMA is an unofficial derivative of
[Harmony](https://github.com/immunogenomics/harmony),
incorporating adaptations of the e-means method.

Distributed under **GPL-3**.
See [NOTICE](NOTICE.md) and [LICENSE](LICENSE) for attribution
and license details.

## Contact

Fengkai Liu / 刘丰恺  
Email: kkaadd007@outlook.com
