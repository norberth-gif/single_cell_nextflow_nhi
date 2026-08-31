nextflow.enable.dsl=2

include { LOAD_DATA }         from './modules/load_data'
include { QC }                from './modules/qc'
include { NORMALIZE }         from './modules/normalize'
include { VARIABLE_FEATURES } from './modules/variable_features'
include { PCA }               from './modules/pca'
include { CLUSTERING }        from './modules/clustering'
include { MARKERS }           from './modules/markers'
include { MODULE_SCORES }     from './modules/module_scores'
include { UMAP }              from './modules/umap'
include { HEATMAPS }          from './modules/heatmaps'


workflow {

    counts = LOAD_DATA(params.input_dir)

    qc = QC(counts)

    normalized = NORMALIZE(qc.rds)

    variable = VARIABLE_FEATURES(normalized)

    pca = PCA(variable.rds)

    clustering = CLUSTERING(pca.rds)

    umap = UMAP(clustering.rds)

    markers = MARKERS(clustering.rds)

    scores = MODULE_SCORES(umap.rds)

    HEATMAPS(umap.rds)
}
