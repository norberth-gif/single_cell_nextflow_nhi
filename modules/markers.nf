process MARKERS {

    tag "Cluster markers"

    label 'large'

    publishDir "${params.outdir}/08_markers", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_markers.csv"
    path "aml_top10_markers.csv"

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)
    library(dplyr)

    aml <- readRDS("${seurat_rds}")

    aml.markers <- FindAllMarkers(
        aml,
        only.pos = TRUE
    )

    write.csv(
        aml.markers,
        "aml_markers.csv",
        row.names = FALSE
    )

    top10 <- aml.markers %>%
        group_by(cluster) %>%
        filter(avg_log2FC > 1) %>%
        slice_head(n = 10) %>%
        ungroup()

    write.csv(
        top10,
        "aml_top10_markers.csv",
        row.names = FALSE
    )

    EOF
    """
}
