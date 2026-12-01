[README.md](https://github.com/user-attachments/files/35679997/README.md)
# harmonyEMA

An R package for batch correction of single-cell embeddings using e-means initialization and memory-guided soft EMA updates within the Harmony framework.

**Research preview: 0.3.0.9002.**

## Installation

Requires **R >= 4.2**, a **C++17 compiler**, and R source-package build tools. Windows users need [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching their R version.

```r
install.packages("remotes")  # Run once
remotes::install_github("kkaadd007/harmonyEMA/package")
```

The package source is in `package/`, so keep `/package` in the installation address. See the [installation guide](docs/INSTALL.md) for local archive installation and optional Seurat/SingleCellExperiment dependencies.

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

corrected_pca <- fit$embeddings
fit$history
saveRDS(fit, "harmonyEMA_result.rds")
```

For your own data, provide a **cells-by-components numeric matrix**, such as PCA coordinates, and metadata in the **same cell order**. Set `vars_use` to your categorical batch column, which must contain at least two nonmissing levels. Complete expression preprocessing and PCA before integration.

## Method and results

The selected figures below are from the accompanying manuscript. Benchmarks compare **harmonyEMA 0.3.0.9002** with the independently installed **official Harmony v2.0.5** under the reported experimental conditions. Click a figure to view it at full resolution.

### Method overview

E-means initialization and memory-guided soft clustering feed into Harmony's retained mixture-of-experts correction. Historical soft statistics are adapted between correction rounds, and final memberships are refreshed before correction.

[![HarmonyEMA workflow: PCA and batch inputs, initialization, soft clustering, memory updates, correction and output.](docs/figures/fig1-method-overview.png)](docs/figures/fig1-method-overview.png)

*Manuscript Figure 1. Conceptual workflow.*

### Integration time

Mean integration time was **17.9-73.6% lower across the six reported settings**. For one million OneK1K cells, the reported means were **477.9 s** for HarmonyEMA and **1,809.8 s** for official Harmony. Each setting uses three paired seeds. These are native-stopping endpoint comparisons, rather than times to a shared biological-quality threshold.

[![Paired integration times for Harmony and HarmonyEMA across six benchmark settings, with three seeds per method.](docs/figures/fig2-integration-time.png)](docs/figures/fig2-integration-time.png)

*Manuscript Figure 2. Each panel has its own logarithmic time axis. Timings exclude preprocessing and quality evaluation; panels a-d and e-f use the timing protocols described in the manuscript.*

### Integration quality

Quality was evaluated on a shared **8,000-cell panel per dataset**. Local neighborhood purity increased across all six settings, while global clustering agreement showed dataset-dependent tradeoffs, including lower ARI. Each heatmap value is the mean HarmonyEMA score minus the mean official Harmony score across three seeds, in the original metric units.

[![Integration quality differences across six settings for ARI, NMI, silhouette, connectivity and neighborhood purity.](docs/figures/fig3-integration-quality.png)](docs/figures/fig3-integration-quality.png)

*Manuscript Figure 3. All displayed measures favor higher values. Positive and negative differences are shown together; metrics are not combined into a composite score.*

<details>
<summary><strong>Multi-tissue visualization: Tabula Sapiens 2.0</strong></summary>

The same 8,000 evaluation cells from seed 1 are shown after integration of the 1,136,218-cell atlas. Columns show tissue, cell-type annotation and donor; rows compare official Harmony and HarmonyEMA.

[![Tabula Sapiens UMAP panels colored by tissue, cell type and donor for official Harmony and HarmonyEMA.](docs/figures/fig6-tabula-sapiens-umap.png)](docs/figures/fig6-tabula-sapiens-umap.png)

*Manuscript Figure 6. UMAPs were fitted independently using the same settings. Positions and distances across the two projections are not directly comparable. This visualization provides qualitative context; quality comparisons use the quantitative metrics above.*

</details>

## Functions

| Function | Purpose |
| --- | --- |
| `integrate_embeddings()` | Integrate a matrix and return corrected embeddings, histories and run information. |
| `RunHarmony()` | Integrate a matrix, Seurat object or SingleCellExperiment object. |
| `harmony_options()` | Configure the backend and advanced clustering parameters. |

The default mode is `"emeans"`. Modes `"emeans_init"` and `"harmony"` provide initialization-only and retained-backend controls. See the [algorithm description](docs/algorithm_zh.md) for details.

## Documentation

- [Installation](docs/INSTALL.md)
- [Algorithm description](docs/algorithm_zh.md)
- [Software validation](docs/VALIDATION.md)
- [Release notes](docs/RELEASE_NOTES.md)
- [Provenance](docs/PROVENANCE.md)

## Paper
 This repository contains the code for our preprint:
 **Memory-guided soft clustering for efficient single-cell integration with HarmonyEMA**
 > This is a preprint and has not been peer-reviewed.
 - bioRxiv: https://www.biorxiv.org/content/10.64898/2026.11.29.769963v1
 - DOI: https://doi.org/10.64898/2026.11.29.769963
 Citation:
@article {liu2026.11.29.769963,
	author = {liu, fengkai and Cui, Xiyuan},
	title = {Memory-guided soft clustering for efficient single-cell integration with HarmonyEMA},
	elocation-id = {2026.11.29.769963},
	year = {2026},
	doi = {10.64898/2026.11.29.769963},
	publisher = {Cold Spring Harbor Laboratory},
	abstract = {Integrating increasingly large single-cell atlases requires efficient optimization while retaining biologically useful structure. We introduce HarmonyEMA, an R/C++ implementation that adapts exponential moving average (EMA) mini-batch updates to Harmony{\textquoteright}s batch-aware soft clustering. The method combines e-means initialization, weighted soft statistics, guarded memory across correction rounds and a final responsibility refresh before mixture-of-experts regression. We analyzed 102 fits spanning large-scale benchmarks, a 24-setting component analysis and a multi-tissue validation. Compared with official Harmony v2.0.5 under matched outer stopping rules and iteration caps, HarmonyEMA reduced mean integration time in all six benchmark settings, with reductions of 17.9-73.6\%. For one million OneK1K cells, mean time decreased from 1,809.8 to 477.9 seconds; for one million Human Lung Cell Atlas cells, it decreased from 2,070.2 to 1,415.3 seconds. Cell-weighted neighborhood purity increased in all six settings. Global clustering agreement showed a dataset-dependent tradeoff: OneK1K adjusted Rand index changed from 0.501 to 0.472, while type silhouette and local purity were similar. In 1,136,218 Tabula Sapiens 2.0 cells, HarmonyEMA satisfied the native stopping rule for all three seeds, compared with two for official Harmony v2.0.5. These results support memory-guided soft clustering as a practical optimization strategy for atlas-scale integration within the Harmony framework.Competing Interest StatementThe authors have declared no competing interest.},
	URL = {https://www.biorxiv.org/content/early/2026/12/01/2026.11.29.769963},
	eprint = {https://www.biorxiv.org/content/early/2026/12/01/2026.11.29.769963.full.pdf},
	journal = {bioRxiv}
}

## License

An unofficial Harmony derivative distributed under **GPL-3**. See [LICENSE](LICENSE) and [NOTICE](NOTICE.md) for license and attribution details.

## Contact

Fengkai Liu / 刘丰恺: <kkaadd007@outlook.com>
