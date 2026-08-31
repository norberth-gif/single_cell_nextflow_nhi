process LOAD_DATA {

    tag "Loading AML data"

    label 'small'

    publishDir "${params.outdir}/01_load_data", mode: 'copy'

    input:
    path input_dir

    output:
    path "aml_raw.rds", emit: rds

    script:
    """
    Rscript - <<'EOF'

    library(Seurat)

    aml.data <- Read10X(
        data.dir = "${input_dir}"
    )

    aml.data <- aml.data[["Gene Expression"]]

    aml <- CreateSeuratObject(
        counts = aml.data,
        project = "aml",
        min.cells = 3,
        min.features = 200
    )

    aml[["percent.mt"]] <- PercentageFeatureSet(
        aml,
        pattern = "^MT-"
    )

    saveRDS(
        aml,
        "aml_raw.rds"
    )

    EOF
    """
}
