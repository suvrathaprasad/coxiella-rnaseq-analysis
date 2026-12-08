#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Coxiella RNA-seq downstream: DESeq2 + functional enrichment.
 *
 * Starts from nf-core/rnaseq output (deseq2.dds.RData + merged gene counts),
 * so there is no alignment or counting in this pipeline.
 *
 * nf-core's deseq2.dds.RData -> DESEQ2 -> ENRICHMENT
 *
 * Usage (from the activated `coxiella` conda env):
 *   nextflow run coxiella.nf \
 *     -c nextflow.config \
 *     -params-file params_coxiella.yaml \
 *     -resume
 */

params.dds_rdata        = null   // results/star_salmon/deseq2_qc/deseq2.dds.RData from nf-core/rnaseq
params.gene_counts      = null   // results/star_salmon/salmon.merged.gene_counts.tsv (for gene names)
params.metadata         = null   // sample,model,replicate
params.species          = "sheep"
params.annotation_cache = null   // folder from fetch_annotation_cache.R (sheep_annotation_map.rds, kegg_hsa.rds)
params.outdir           = "results/coxiella"

// -----------------------------------------------------------------------
// 1. DESeq2 : ~ model, contrasts, SECTION_7 layout for the enrichment step
// -----------------------------------------------------------------------
process DESEQ2 {
    tag "${params.species}"
    publishDir "${params.outdir}/deseq2", mode: 'copy'
    cache true

    input:
    path dds_rdata
    path metadata
    path gene_counts

    output:
    path "SECTION_7", emit: section7_dir
    path "deseq2_results", emit: results_dir

    script:
    """
    run_deseq2.R ${dds_rdata} ${metadata} ${gene_counts} ${params.species} .
    """
}

//------------------------------------------------------------------------
// 2. Enrichment : GO/KEGG ORA + GSEA (run_enrichment.R, unchanged from mycoPCLS)
//------------------------------------------------------------------------
process ENRICHMENT {
    tag "${params.species}"
    publishDir "${params.outdir}/deseq2", mode: 'copy'
    cache true

    input:
    path section7_dir
    path annotation_cache

    output:
    path "enrichment", emit: enrichment_dir

    script:
    """
    run_enrichment.R . ${params.species} . ${annotation_cache}
    """
}

//-------------------------------------------------------------------------
// 3. Tables: 5 tables, no temporal trajectory
//-------------------------------------------------------------------------
process TABLES {
    tag "${params.species}"
    publishDir "${params.outdir}/tables", mode: 'copy'
    cache true

    input:
    path section7_dir
    path enrichment_dir
    path annotation_cache

    output:
    path "*.tsv", emit: tables_dir

    script:
    """
    run_tables.R ${section7_dir} ${enrichment_dir} ${params.species} . ${annotation_cache}
    """
}

//--------------------------------------------------------------------------
// 4. Plots
//--------------------------------------------------------------------------
process PLOTS {
    tag "${params.species}"
    publishDir "${params.outdir}", mode: 'copy'
    cache true

    input:
    path section7_dir
    path results_dir
    path tables_dir
    path enrichment_dir

    output:
    path "plots", emit: plots_dir

    script:
    """
    run_plots.R ${section7_dir} ${results_dir} . ${enrichment_dir} ${params.species} .
    """
}

workflow {
    if (!params.dds_rdata)        error "Missing --dds_rdata (nf-core deseq2.dds.RData)"
    if (!params.gene_counts)      error "Missing --gene_counts (salmon.merged.gene_counts.tsv)"
    if (!params.metadata)         error "Missing --metadata"
    if (!params.annotation_cache) error "Missing --annotation_cache"

    dds_ch        = Channel.fromPath(params.dds_rdata,   checkIfExists: true).first()
    gene_ch       = Channel.fromPath(params.gene_counts, checkIfExists: true).first()
    metadata_ch   = Channel.fromPath(params.metadata,    checkIfExists: true).first()
    annotation_ch = Channel.fromPath(params.annotation_cache, type: 'dir', checkIfExists: true).first()

    DESEQ2(dds_ch, metadata_ch, gene_ch)
    ENRICHMENT(DESEQ2.out.section7_dir, annotation_ch)
    TABLES(DESEQ2.out.section7_dir, ENRICHMENT.out.enrichment_dir, annotation_ch)
    PLOTS(DESEQ2.out.section7_dir, DESEQ2.out.results_dir, TABLES.out.tables_dir, ENRICHMENT.out.enrichment_dir)
}

