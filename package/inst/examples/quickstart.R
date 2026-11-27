# Run with the same R environment used to install harmonyEMA.
library(harmonyEMA)
data(cell_lines_small)
fit <- integrate_embeddings(as.matrix(cell_lines_small$scaled_pcs),
    cell_lines_small$meta_data, "dataset", method="emeans", seed=1,
    max_iter=2, early_stop=FALSE,
    .options=harmony_options(cluster.method="emeans",
        max.iter.cluster=4, epsilon.cluster=-Inf, emeans.epochs=5))
print(fit)
print(fit$history)
stopifnot(all(is.finite(fit$embeddings)), nrow(fit$embeddings)==300L)
# Optional outputs in the current directory:
# saveRDS(fit, "integration.rds")
# write.csv(fit$history, "iterations.csv", row.names=FALSE)
