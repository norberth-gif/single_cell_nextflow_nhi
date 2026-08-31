process UMAP {

    tag "UMAP"

    label 'large'

    publishDir "${params.outdir}/07_umap", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_umap.rds", emit: rds
    path "UMAP_clusters.pdf"
    path "UMAP_annotated.pdf"

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)
    library(ggplot2)

    aml <- readRDS("${seurat_rds}")

    # Run UMAP
    aml <- RunUMAP(
        aml,
        dims = 1:6
    )

    # Original cluster UMAP
    p_clusters <- DimPlot(
        aml,
        reduction = "umap",
        label = TRUE,
        pt.size = 0.5,
        label.size = 2.5
    )

    ggsave(
        "UMAP_clusters.pdf",
        p_clusters,
        width = 7,
        height = 5
    )

    # Manual annotations
    new.cluster.ids <- c(
        "CD8 T cells no1",
        "CD4 cells no1",
        "Monocytes/AML cells no1",
        "AML cells no2",
        "B cells",
        "AML cells no3",
        "AML cells no4",
        "AML cells no5",
        "AML cells no6",
        "AML cells no7",
        "Plasma cells",
        "Basophils"
    )

    names(new.cluster.ids) <- levels(aml)

    aml_labeled <- RenameIdents(
        aml,
        new.cluster.ids
    )

    # Annotated UMAP
    p_annotated <- DimPlot(
        aml_labeled,
        reduction = "umap",
        label = TRUE,
        pt.size = 0.2,
        label.size = 2
    )

    ggsave(
        "UMAP_annotated.pdf",
        p_annotated,
        width = 7,
        height = 5
    )

    saveRDS(
        aml_labeled,
        "aml_umap.rds"
    )

    EOF
    """
}
