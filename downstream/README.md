# Downstream RNA-seq pipeline (yeast WT vs snf2, PRJEB5348)

Takes the merged Salmon gene counts from nf-core/rnaseq and runs:
1. **DESEQ2** - differential expression, SNF2 mutant vs wild type (twice: primary analysis with outlier excluded, and all samples)
2. **ENRICH** - GO Biological Process over-representation (clusterProfiler), up and down genes separately
3. **FIGURES** - PCA, volcano plot, heatmap of top genes
4. **COMPARE** - sensitivity check: primary vs all samples

Every step runs in one Docker container (see `Dockerfile`).

## Run
    cd ~/ap-rnaseq/downstream
    docker build -t ap-rnaseq-downstream:0.2 .
    nextflow run main.nf -profile docker

Exclusion rule (decided before analysis): a replicate is excluded only if it is a clear outlier in
both the PCA and the sample-distance heatmap. Excluded in the primary analysis: SNF2_REP6
(change with `--exclude`). Results go to `results/`.

## Salmon vs kallisto comparison
    # 1. downstream analysis of the kallisto counts (results go to results_kallisto/)
    nextflow run main.nf -profile docker \
        --counts $HOME/ap-rnaseq/results_6v6_kallisto/kallisto/kallisto.merged.gene_counts.tsv \
        --outdir $HOME/ap-rnaseq/downstream/results_kallisto
    # 2. compare the two sets of results (results go to results_tools/)
    nextflow run compare_tools.nf -profile docker
