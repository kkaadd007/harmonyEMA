# Provenance and contribution boundaries

## Frozen artifact

- Package: harmonyEMA.
- Version: 0.3.0.9002.
- Original install archive: `releases/harmonyEMA_0.3.0.9002.tar.gz`.
- SHA-256: `23bd97b2be20dfa687e2ebc7a3728cbe91e0d0aef0b155c26a9c370c7f590a67`.
- All 50 regular package files in `package/` were checked byte-for-byte against that archive when assembling this repository.
- No algorithm, parameter, package metadata or package test file was modified in this repository assembly.

## Upstream material

Harmony's integration model, original regression engine, interfaces and retained example dataset come from the Harmony lineage. The frozen package includes inherited and mixed files; the full original author list remains in `package/DESCRIPTION`. Reference source: <https://github.com/immunogenomics/harmony>.

The frozen research fork references e-means initialization, EMA updates, recovery and empirical batch/rate rules from Bessa et al., “e-means: outperforming k-means (in one-tenth the epochs)”, arXiv:2611.09501v1. Reference: <https://arxiv.org/abs/2611.09501>. Official method documentation: <https://github.com/facebookresearch/faiss/tree/main/contrib/e_means>.

This inventory records project provenance; it is not a line-by-line legal originality audit. The input release did not supply the full upstream Git history or an exact upstream commit mapping. A strict authorship audit needs those records. Published e-means rules and Harmony's model are not newly invented here.

## Project adaptation scope

The candidate adapts e-means initialization and soft, spherical, batch-aware EMA updates to the Harmony workflow. Current candidate behavior includes cross-outer-round state, approximate coordinate transport, bounded continuous annealing, guarded unsupported-cluster recovery, final assignment refresh and inner stopping checks. The portable matrix interface adds input validation, local RNG handling and serializable outputs.

These are implementation/adaptation contributions described by the frozen source. Their scientific novelty, quality and general speed claims require separate comparison and ablation evidence.

## Historical text

The frozen package contains earlier 0.2.0 descriptions in `NOTICE.md` and `inst/CITATION`. They are retained to preserve the experimental artifact. Read them as development history, together with this current notice and the version in `package/DESCRIPTION`. Neither those notices nor this repository establish a software copyright registration.

## License

The combined software is distributed under the inherited GPL-3 terms. The root `LICENSE` contains the full license for the repository, and `package/COPYING` retains the same full license for distribution with the R package. No additional non-commercial-only, no-redistribution or mandatory-paper-citation restriction is introduced.

Upstream attribution in an R package does not automatically make upstream developers coauthors of a future harmonyEMA manuscript. Paper authorship must reflect actual contributions to that manuscript and research, while upstream methods must be cited.
