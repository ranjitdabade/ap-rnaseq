// Compare the DESeq2/GO results made from Salmon counts and from kallisto counts.
// Run main.nf twice first (Salmon -> results/, kallisto -> results_kallisto/), then:  nextflow run compare_tools.nf -profile docker
params.salmon_dir   = "${projectDir}/results"
params.kallisto_dir = "${projectDir}/results_kallisto"
params.padj   = 0.05
params.lfc    = 1.0
params.tools_outdir = "${projectDir}/results_tools"   // not "outdir": nextflow.config would override it

process COMPARE_TOOLS {
    publishDir params.tools_outdir, mode: 'copy'

    input:
    path 'salmon/*'
    path 'kallisto/*'

    output:
    path 'tools_*'

    script:
    """
    compare_tools.R salmon kallisto ${params.padj} ${params.lfc}
    """
}

workflow {
    salmon_files = channel.fromPath([
        "${params.salmon_dir}/primary/deseq2/primary_results.csv",
        "${params.salmon_dir}/primary/enrichment/primary_GO_BP_up_in_SNF2.csv",
        "${params.salmon_dir}/primary/enrichment/primary_GO_BP_down_in_SNF2.csv"]).collect()
    kallisto_files = channel.fromPath([
        "${params.kallisto_dir}/primary/deseq2/primary_results.csv",
        "${params.kallisto_dir}/primary/enrichment/primary_GO_BP_up_in_SNF2.csv",
        "${params.kallisto_dir}/primary/enrichment/primary_GO_BP_down_in_SNF2.csv"]).collect()
    COMPARE_TOOLS(salmon_files, kallisto_files)
}
