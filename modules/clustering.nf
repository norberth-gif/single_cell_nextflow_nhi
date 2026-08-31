process CLUSTERING {

    tag "Clustering"

    label 'large'

    publishDir "${params.outdir}/06_clustering", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_clustered.rds", emit: rds

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)

    aml <- readRDS("${seurat_rds}")

    aml <- FindNeighbors(
        aml,
        dims = 1:6
    )

    aml <- FindClusters(
        aml,
        resolution = 0.35
    )

    saveRDS(
        aml,
        "aml_clustered.rds"
    )

    EOF
    """
}
