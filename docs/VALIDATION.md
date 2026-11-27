# Validation scope

The files in `validation/` are copied from the existing frozen release. They record an R 4.4.3 Linux check of harmonyEMA 0.3.0.9002 with 0 ERROR, 0 WARNING and 1 NOTE. The NOTE concerned missing optional Seurat and SingleCellExperiment packages. The existing check ran `adaptive.R`, `core.R`, `interface.R` and `outer-stopping.R`; the archived 300-cell matrix example was executed.

During the present repository assembly, the source archive hash and all 50 package files were checked against the frozen artifact. This workspace has no R executable, so no new installation or R CMD check is claimed here. No numerical package files were changed.

The archived example/check does not establish:

- correctness of optional Seurat/SCE execution in a new environment;
- cross-platform installation or Windows/macOS support;
- biological-quality non-inferiority;
- performance at uncompleted scales;
- a complete or independent upstream source-diff audit.

The versioned test and example records are retained as evidence with their original scope, rather than presented as checks executed by a newly published GitHub workflow.
