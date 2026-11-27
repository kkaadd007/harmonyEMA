# harmonyEMA

**Research preview · frozen R package 0.3.0.9002 · GPL-3**

An experimental Harmony derivative for integrating single-cell embeddings with e-means initialization and soft exponential moving average updates.

This repository is a software preview. Large-scale benchmarking is ongoing. A complete benchmark collection and manuscript are planned; no general speed, memory, or quality superiority is claimed by this preview.

这是 **研究预览版**：可以先公开软件，等待剩余实验完成后再加入完整结果、图表和论文链接。

## What is included

| Path | Contents |
| --- | --- |
| `package/` | Exact, unchanged R package source corresponding to the frozen install archive |
| `releases/harmonyEMA_0.3.0.9002.tar.gz` | Installable source archive matching the server benchmark package |
| `examples/` | Runnable matrix example and an optional Seurat template |
| `docs/` | Current algorithm description, provenance, installation and release notes |
| `validation/` | Validation records carried forward from the frozen release |
| `benchmarks/README.md` | Benchmark scope and the plan for adding completed results |

The R package lives in **`package/`**, rather than at repository root, so that the original experimental package remains byte-for-byte intact while current repository documentation is kept separate.

## Requirements

- R >= 4.2.0.
- A C++17 compiler and the platform's R source-package build tools.
- R dependencies listed in `package/DESCRIPTION`.

The preview ships source code; it does not bundle R, a compiler, or a preconfigured environment. See [installation](docs/INSTALL.md).

## Install the frozen package

From the repository directory, in an R environment with the required dependencies installed:

```r
install.packages(
    "releases/harmonyEMA_0.3.0.9002.tar.gz",
    repos = NULL,
    type = "source"
)
library(harmonyEMA)
packageVersion("harmonyEMA")
```

Archive SHA-256:

```text
23bd97b2be20dfa687e2ebc7a3728cbe91e0d0aef0b155c26a9c370c7f590a67
```

The expected installed version is `0.3.0.9002`. To install directly from a future GitHub repository, replace the account placeholder and use `subdir = "package"`:

```r
# Replace YOUR_ACCOUNT with the actual GitHub account after publication.
remotes::install_github("YOUR_ACCOUNT/harmonyEMA", subdir = "package")
```

## Quick start

The bundled 300-cell example was retained from upstream Harmony. No external dataset is required for this example.

```r
library(harmonyEMA)
data("cell_lines_small", package = "harmonyEMA")

pca <- as.matrix(cell_lines_small$scaled_pcs)
metadata <- cell_lines_small$meta_data

fit <- harmonyEMA::integrate_embeddings(
    embeddings = pca,
    meta_data = metadata,
    vars_use = "dataset",
    method = "emeans",
    seed = 1,
    early_stop = TRUE,
    ncores = 1
)

corrected_pca <- fit$embeddings
fit$history
fit$epochs
fit$diagnostics
saveRDS(fit, "harmonyEMA_result.rds")
```

Run the complete example from the repository directory:

```r
source("examples/matrix_example.R")
```

For real data, supply a **cells × components** matrix and metadata in the same cell order. Raw-expression normalization, variable-gene selection and PCA are outside this package. The matrix interface checks explicitly named cells and does not silently reorder metadata.

## Backends and stopping

| `method` | Scope |
| --- | --- |
| `harmony` | Retained research-fork Harmony backend |
| `emeans_init` | e-means initialization, followed by the retained clustering backend |
| `emeans` | e-means initialization and the full candidate soft EMA update path |

The default outer cap is 10 and the inner cap is 4. Actual iteration counts may be smaller. Outer stopping uses the Harmony-compatible signed relative objective improvement rule with default threshold 0.01; an objective increase can also satisfy that rule. This stopping condition is not a guarantee of biological-quality convergence. ARI does not guide optimization or stopping.

The `emeans` candidate retains cross-round EMA state, approximate coordinate transport, continuous bounded annealing, guarded recovery and a final assignment refresh. Finalization work must be included when measuring runtime and assignment passes. See [algorithm scope](docs/algorithm_zh.md).

For a strict comparison against an official Harmony release, install the official **`harmony`** package separately; this package's retained backend is not advertised as a clean official distribution.

## Validation and benchmark status

The archived release check reports **0 ERROR, 0 WARNING, 1 NOTE**. The NOTE concerned unavailable optional Seurat and SingleCellExperiment packages. The matrix example and the package tests were executed in that recorded environment. Optional Seurat/SCE interfaces were not executed there. See [validation scope](docs/VALIDATION.md).

The public preview does not include the incomplete large-scale benchmark collection or unpublished performance figures. Completed results can be added later together with protocols, package hashes, seed-level tables and reproduction code. See [benchmark plan](benchmarks/README.md).

## License, provenance and citation

This is an **unofficial Harmony derivative**, distributed under GPL-3. Upstream authorship, source notices and the bundled example attribution are retained. Harmony and the published e-means method are not claimed as inventions of this project. See [NOTICE](NOTICE.md), [provenance](docs/PROVENANCE.md) and the full [license](LICENSE).

Please identify this software by package version and, after publication, by the GitHub tag or software archive DOI. This is a scholarly citation request, not an additional license restriction. The package's internal citation/notice files contain historical 0.2.0 text retained with the frozen archive; current preview metadata is in the root `CITATION.cff` and `docs/RELEASE_NOTES.md`.

Method sources:

- [Harmony upstream](https://github.com/immunogenomics/harmony).
- [e-means: outperforming k-means (in one-tenth the epochs)](https://arxiv.org/abs/2611.09501), Bessa et al., 2026. The [official e-means implementation documentation](https://github.com/facebookresearch/faiss/tree/main/contrib/e_means) identifies the method and its citation.

Maintainer recorded in the frozen package: **Fengkai Liu / 刘丰恺**, <kkaadd007@outlook.com>.

## 发布安排

当前可以先发布此研究预览版；实验全部完成后，新增原始逐种子结果、质量与耗时/内存图、复现说明，并为论文引用冻结新的 Git 标签。不要把未完成的规模写成已验证结果，也不要用同一个标签替换不同算法实现。软著材料和私人身份信息不应上传到这个公开仓库。
