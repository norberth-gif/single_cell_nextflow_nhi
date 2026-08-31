process NORMALIZE {

    tag "Normalization"

    label 'medium'

    publishDir "${params.outdir}/03_normalization", mode: 'copy'

    input:
    path seurat_rds

    output:
    path "aml_normalized.rds", emit: rds

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)

    aml <- readRDS("${seurat_rds}")

    aml <- NormalizeData(
        aml
    )

    saveRDS(
        aml,
        "aml_normalized.rds"
    )

    EOF
    """
}
