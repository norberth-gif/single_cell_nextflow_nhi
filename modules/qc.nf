process QC {

    tag "QC"

    label 'small'

    publishDir "${params.outdir}/02_qc", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_qc.rds", emit: rds
    path "QC_violin.pdf"
    path "QC_scatter.pdf"

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)
    library(ggplot2)
    library(patchwork)

    aml <- readRDS("${seurat_rds}")

    p1 <- VlnPlot(
        aml,
        features = c(
            "nFeature_RNA",
            "nCount_RNA",
            "percent.mt"
        ),
        ncol = 3
    )

    ggsave(
        "QC_violin.pdf",
        p1,
        width = 10,
        height = 5
    )

    p2 <- FeatureScatter(
        aml,
        feature1 = "nCount_RNA",
        feature2 = "percent.mt"
    )

    p3 <- FeatureScatter(
        aml,
        feature1 = "nCount_RNA",
        feature2 = "nFeature_RNA"
    )

    pdf(
        "QC_scatter.pdf",
        width = 10,
        height = 5
    )

    print(p2 + p3)

    dev.off()

    aml <- subset(
        aml,
        subset =
            nFeature_RNA > 200 &
            nFeature_RNA < 4000 &
            percent.mt < 10
    )

    saveRDS(
        aml,
        "aml_qc.rds"
    )

    EOF
    """
}
