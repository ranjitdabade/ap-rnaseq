// Downstream pipeline: gene counts -> DESeq2 -> GO enrichment -> figures -> sensitivity comparison
// Input: merged gene counts table from nf-core/rnaseq (Salmon)

process DESEQ2 {
    tag "$id"
    publishDir path: { "${params.outdir}/${id}/deseq2" }, mode: 'copy'

    input:
    path counts
    path meta
    tuple val(id), val(excl)

    output:
    tuple val(id), path("${id}_results.csv"), path("${id}_vst.csv"), emit: res
    path "${id}_summary.txt"
    path "${id}_normalized_counts.csv"

    script:
    """
    deseq2.R ${counts} ${meta} ${id} ${excl} ${params.padj} ${params.lfc}
    """
}

process ENRICH {
    tag "$id"
    publishDir path: { "${params.outdir}/${id}/enrichment" }, mode: 'copy'

    input:
    tuple val(id), path(results), path(vst)

    output:
    path "${id}_GO_BP_*"

    script:
    """
    enrich.R ${results} ${id} ${params.padj} ${params.lfc}
    """
}

process FIGURES {
    tag "$id"
    publishDir path: { "${params.outdir}/${id}/figures" }, mode: 'copy'

    input:
    tuple val(id), path(results), path(vst)
    path meta

    output:
    path "${id}_*.png"

    script:
    """
    figures.R ${vst} ${results} ${meta} ${id} ${params.padj} ${params.lfc}
    """
}

process COMPARE {
    publishDir "${params.outdir}/sensitivity", mode: 'copy'

    input:
    path primary
    path allsamples

    output:
    path "sensitivity_*"

    script:
    """
    compare.R ${primary} ${allsamples} ${params.padj} ${params.lfc}
    """
}

workflow {
    counts_ch = channel.value(file(params.counts))
    meta_ch   = channel.value(file(params.metadata))

    // primary analysis (outlier excluded) and a sensitivity analysis using all samples
    analyses = channel.of(
        ['primary',     params.exclude ?: 'NONE'],
        ['all_samples', 'NONE']
    )

    DESEQ2(counts_ch, meta_ch, analyses)

    ENRICH(DESEQ2.out.res)
    FIGURES(DESEQ2.out.res, meta_ch)

    primary_res = DESEQ2.out.res.filter { id, r, v -> id == 'primary' }.map { id, r, v -> r }
    all_res     = DESEQ2.out.res.filter { id, r, v -> id == 'all_samples' }.map { id, r, v -> r }
    COMPARE(primary_res, all_res)
}
