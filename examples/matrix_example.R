# Runnable example using the small dataset distributed with the package.
library(harmonyEMA)
data('cell_lines_small', package='harmonyEMA')

pca <- as.matrix(cell_lines_small$scaled_pcs)
metadata <- cell_lines_small$meta_data

fit <- harmonyEMA::integrate_embeddings(
    embeddings = pca,
    meta_data = metadata,
    vars_use = 'dataset',
    method = 'emeans',
    seed = 1,
    early_stop = TRUE,
    ncores = 1
)

print(fit)
print(fit$history)
stopifnot(identical(dim(fit$embeddings), dim(pca)),
    all(is.finite(fit$embeddings)),
    fit$software$version == '0.3.0.9002')

# For a real dataset, replace pca and metadata with aligned inputs.
# corrected_pca <- fit$embeddings
# saveRDS(fit, 'harmonyEMA_result.rds')
