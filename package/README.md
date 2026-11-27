# harmonyEMA research candidate 0.3.0.9002

This is an experimental adaptation, not the frozen 0.2.0 release. It combines compact approximate coordinate transport, bounded continuous cosine annealing, guarded recovery of unsupported soft clusters, last-pass mean finalization, and inner objective/residual stopping. Outer stopping uses Harmony-compatible signed relative objective improvement for every backend; corrected-embedding displacement remains diagnostic only.

See README_zh.md and the accompanying pilot report. The default inner and outer caps remain 4 and 10; actual stopping and quality must be reported separately. Legacy backends retain frozen-reference tests; the new full-EMA backend uses invariant and branch tests. GPL-3 and upstream attribution are retained.

Finalization includes a separate soft-assignment sweep so its centers influence regression weights. The extra sweep is included in timing and reported as finalization_passes.
