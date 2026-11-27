# Benchmark status

The large-scale comparison is ongoing. The complete benchmark collection will be added after the remaining runs and validation are finished. This directory intentionally contains no incomplete result table presented as a completed study.

The frozen candidate is harmonyEMA 0.3.0.9002. An initial OneK1K 500,000-cell comparison has been examined privately; it is development evidence and is not a general performance guarantee. Remaining scales and datasets have not been marked as complete here.

When publishing the completed benchmark, include:

1. Dataset names, original accessions/links and their access terms.
2. Frozen preprocessing/PCA parameters, cell order and panel hashes.
3. Exact official comparator package versions and source hashes.
4. All planned scales, methods and optimization seeds, with failures or incomplete runs retained as such.
5. Per-run timing, quality, actual iterations, stopping reasons and finalization passes.
6. The memory metric, sampling interval/scope, full-process versus isolated-fit distinction and any sampling anomalies.
7. Quality-panel size and evaluation method; explicitly distinguish sampled-panel metrics from full-cell metrics.
8. Reproduction and plotting scripts, dependencies and figure input tables.

Keep raw expression files and large embeddings outside ordinary Git history. Provide their accessions or a suitable data archive if redistribution is permitted. Add a software release DOI and a manuscript/preprint DOI only after those identifiers actually exist.
