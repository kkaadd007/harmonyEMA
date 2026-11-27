# Attribution and modification notice

Emeans加速harmony算法系统 — harmonyEMA 0.2.0
Derivative contributor/maintainer: Fengkai Liu (刘丰恺), kkaadd007@outlook.com.
The project owner identifies 刘丰恺 as the proposed registration claimant.
This statement does not transfer or replace rights in retained upstream code.

This is an unofficial Harmony derivative, not an upstream release.
Upstream: https://github.com/immunogenomics/harmony
Original authors remain in DESCRIPTION and the original GPL-3 text in COPYING.
The combined derivative is distributed under GPL-3. Modifications and their
source must retain the applicable notices and license on distribution.

The e-means initialization, revival procedure and empirical batch/rate rules
reference Swann Bessa et al., “e-means: outperforming k-means (in one-tenth the
epochs)”, arXiv:2611.09501v1 (2026), as recorded by the frozen research fork.
These published mechanisms and Harmony's model are not claimed as new here.

Retained project adaptations: e-means initialization on Harmony embeddings;
soft, spherical, batch-aware EMA assignments and centroid updates; full-batch
statistics refresh; integration with Harmony's regression correction.
0.1.0 refactoring: named initializer/update helpers, separate rate module,
independent package/native symbol identity, documentation and regression tests.
0.2.0 changes (2026-11-27): validated matrix interface, reproducible local seed,
portable result object, actual epoch/objective histories and registration docs.
The numerical C++ engine is unchanged in 0.2.0. Refactoring and packaging do
not themselves establish a new mathematical algorithm or a speed improvement.

No research datasets, benchmark workers or offline environment are included.
The bundled 300-cell example and its source attribution are retained from
Harmony. See PROVENANCE.md and VALIDATION.md in the source repository.
