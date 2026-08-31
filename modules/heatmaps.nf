process HEATMAPS {

    tag "Marker heatmaps"

    label 'large'

    publishDir "${params.outdir}/10_heatmaps", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "MarkerHeatmaps.pdf"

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

    AMLMarkers <- c(
        "SPINK2","HOPX","FOXC1",
        "CEBPD","GATA2","MPO","CD34"
    )

    NK_Regulatory_Markers <- c(
        "NCAM1","KLRD1","IL7R","XCL1",
        "XCL2","CD160","CD7","GZMK"
    )

    marker_genes <- unique(
        c(
            PlateletMarkers,
            BlastMarkers,
            CD4TMarkers,
            CD8TMarkers,
            NK_Cytotoxic_Markers,
            AMLMarkers,
            NK_Regulatory_Markers
        )
    )

    marker_genes <- marker_genes[
        marker_genes %in% rownames(aml)
    ]

    pdf(
        "MarkerHeatmaps.pdf",
        width = 12,
        height = 10
    )

    print(
        DoHeatmap(
            aml,
            features = marker_genes,
            group.by = "ident"
        ) +
        NoLegend()
    )

    dev.off()

    EOF
    """
}
