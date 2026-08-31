process PCA {

    tag "PCA"

    label 'large'

    publishDir "${params.outdir}/05_pca", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_pca.rds", emit: rds
    path "PCA_loadings.pdf"
    path "PCA_plot.pdf"
    path "PCA_heatmap.pdf"
    path "PCA_elbow.pdf"

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)

    aml <- readRDS("${seurat_rds}")

    aml <- ScaleData(
        aml,
        features = VariableFeatures(aml)
    )

    aml <- RunPCA(
        aml,
        features = VariableFeatures(aml)
    )

    pdf(
        "PCA_loadings.pdf",
        width = 8,
        height = 6
    )

    print(
        VizDimLoadings(
            aml,
            dims = 1:2,
            reduction = "pca"
        )
    )

    dev.off()

    pdf(
        "PCA_plot.pdf",
        width = 8,
        height = 6
    )

    print(
        DimPlot(
            aml,
            reduction = "pca"
        )
    )

    dev.off()

    pdf(
        "PCA_heatmap.pdf",
        width = 8,
        height = 6
    )

    print(
        DimHeatmap(
            aml,
            dims = 1,
            cells = 500,
            balanced = TRUE
        )
    )

    dev.off()

    pdf(
        "PCA_elbow.pdf",
        width = 8,
        height = 6
    )

    print(
        ElbowPlot(aml)
    )

    dev.off()

    saveRDS(
        aml,
        "aml_pca.rds"
    )

    EOF
    """
}
