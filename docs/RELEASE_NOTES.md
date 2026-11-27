# Research preview: package 0.3.0.9002

Suggested Git tag: `v0.3.0.9002-preview.1`.

Package version and archive hash remain those of the frozen server candidate. The `preview.1` suffix labels this repository/documentation preview; it is not a different R package version.

## Included

- Exact frozen source tarball and its complete package source.
- Matrix quick start and optional Seurat template.
- Current GPL-3 attribution, provenance and version guidance.
- Existing validation logs with explicit testing scope.
- A benchmark plan, with large-scale results to follow.

## Current limitations

- Research candidate; performance and quality validation are ongoing.
- The public preview does not include an unfinished benchmark collection or a manuscript DOI.
- Package-internal older citation/notice text is preserved in the immutable experimental source; root documentation describes the current preview.

## Updating results later

Add complete protocols, per-seed tables, figure-generation code and data accessions to `benchmarks/`. If only documentation or benchmark results change, label the repository release clearly and retain the exact package archive identity. If algorithm/defaults change, increment the R package version and rerun matching benchmarks; do not silently replace the frozen archive under an old tag.
