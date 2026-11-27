# 0.3.0.9002 (outer stopping correction)

- Use the same signed relative objective improvement rule as official Harmony for every backend.
- Keep corrected-embedding displacement as a diagnostic; it no longer controls outer stopping.
- Keep inner updates, memory transport, learning rates, finalization, thresholds and iteration caps unchanged.
- Include boundary tests and real-data prefix parity checks.

# 0.3.0.9000 (research candidate)

- Compact approximate state transport after correction.
- Scale-aware peak safeguard and continuous cosine annealing.
- Guarded revival of unsupported soft clusters.
- Inner early stopping with objective and full-mean residual checks.
- Not a validated stable release; see the accompanying pilot report.

# harmonyEMA 0.2.0

- Add integrate_embeddings(): explicit cell alignment checks, local seed,
  serializable results, total integration timing and actual epoch histories.
- Keep the 0.1.0 numerical engine and all three clustering modes unchanged.
- Validate equivalence against the latest experiment fork 2.1.0.9003.
- Correct the descriptions of backend-specific outer stopping rules.
- Record derivative maintainer identity and registration-support provenance.

# harmonyEMA 0.1.0

- Package the frozen Harmony/e-means algorithm as an independent R package.
- Refactor e-means initialization, schedules, and soft EMA internals.
- Preserve the three clustering modes and valid experimental parameter values.
- Add frozen-reference regression tests and GitHub package-check workflow.
