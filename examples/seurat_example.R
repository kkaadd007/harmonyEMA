# Template: obj must already contain PCA and a metadata column named batch.
# This optional interface requires Seurat; the release was validated on matrices.
stopifnot(requireNamespace('Seurat', quietly=TRUE))
stopifnot(exists('obj'), 'pca' %in% Seurat::Reductions(obj),
    'batch' %in% colnames(obj[[]]))

set.seed(1)
obj <- harmonyEMA::RunHarmony(
    object = obj,
    group.by.vars = 'batch',
    reduction.use = 'pca',
    dims.use = 1:30,
    reduction.save = 'harmonyEMA',
    project.dim = FALSE,
    early_stop = TRUE,
    ncores = 1,
    .options = harmonyEMA::harmony_options(cluster.method='emeans')
)

# Downstream analyses can use the new reduction.
# obj <- Seurat::RunUMAP(obj, reduction='harmonyEMA', dims=1:30, seed.use=1)
# obj <- Seurat::FindNeighbors(obj, reduction='harmonyEMA', dims=1:30)
# obj <- Seurat::FindClusters(obj, random.seed=1)
