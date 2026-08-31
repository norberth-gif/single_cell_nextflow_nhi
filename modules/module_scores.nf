process MODULE_SCORES {

    tag "Cell type module scores"

    label 'large'

    publishDir "${params.outdir}/09_module_scores", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_scored.rds", emit: rds
    path "ModuleScores.pdf"

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)

    aml <- readRDS("${seurat_rds}")

    PlateletMarkers <- c(
        "PF4","PPBP","GP1BB","GP9",
        "TUBB1","CLEC1B","TREML1","ITGA2B"
    )

    BlastMarkers <- c(
        "CD34","KIT","MPO","GATA1","GATA2"
    )

    CD4TMarkers <- c(
        "CD3D","CD3E","CD3G","CD4",
        "IL7R","CCR7","LEF1","TCF7"
    )

    CD8TMarkers <- c(
        "CD3D","CD3E","CD3G","CD8A",
        "CD8B","GZMK","GZMB","PRF1"
    )

    NK_Cytotoxic_Markers <- c(
        "NCAM1","KLRD1","NKG7","GNLY",
        "PRF1","GZMB","GZMH","FCGR3A"
    )

    aml_markers <- c(
        "SPINK2","HOPX","FOXC1",
        "CEBPD","GATA2","MPO","CD34"
    )

    NK_Regulatory_Markers <- c(
        "NCAM1","KLRD1","IL7R","XCL1",
        "XCL2","CD160","CD7","GZMK"
    )

    aml <- AddModuleScore(
        aml,
        features = list(PlateletMarkers),
        name = "PlateletScore"
    )

    aml <- AddModuleScore(
        aml,
        features = list(BlastMarkers),
        name = "BlastScore"
    )

    aml <- AddModuleScore(
        aml,
        features = list(CD4TMarkers),
        name = "CD4TScore"
    )

    aml <- AddModuleScore(
        aml,
        features = list(CD8TMarkers),
        name = "CD8TScore"
    )

    aml <- AddModuleScore(
        aml,
        features = list(NK_Cytotoxic_Markers),
        name = "NKCytotoxicScore"
    )

    aml <- AddModuleScore(
        aml,
        features = list(aml_markers),
        name = "AMLScore"
    )

    aml <- AddModuleScore(
        aml,
        features = list(NK_Regulatory_Markers),
        name = "NKRegulatoryScore"
    )

    pdf(
        "ModuleScores.pdf",
        width = 12,
        height = 8
    )

    print(
        FeaturePlot(
            aml,
            features = c(
                "PlateletScore1",
                "BlastScore1",
                "CD4TScore1",
                "CD8TScore1",
                "NKCytotoxicScore1",
                "AMLScore1",
                "NKRegulatoryScore1"
            ),
            reduction = "umap",
            ncol = 2
        )
    )

    dev.off()

    saveRDS(
        aml,
        "aml_scored.rds"
    )

    EOF
    """
}
