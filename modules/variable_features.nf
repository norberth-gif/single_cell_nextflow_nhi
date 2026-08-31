process VARIABLE_FEATURES {

    tag "Variable features"

    label 'medium'

    publishDir "${params.outdir}/04_variable_features", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_variable_features.rds", emit: rds
    path "VariableFeatures.pdf"

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)

    aml <- readRDS("${seurat_rds}")

    aml <- FindVariableFeatures(
        aml,
        selection.method = "vst",
        nfeatures = 2000
    )

    top10 <- head(
        VariableFeatures(aml),
        10
    )

    pdf(
        "VariableFeatures.pdf",
        width = 8,
        height = 6
    )

    plot1 <- VariableFeaturePlot(aml)

    plot2 <- LabelPoints(
        plot = plot1,
        points = top10,
        repel = TRUE
    )

    print(plot1)
    print(plot2)

    dev.off()

    saveRDS(
        aml,
        "aml_variable_features.rds"
    )

    EOF
    """
}
