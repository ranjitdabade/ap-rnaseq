# Container for the downstream steps (DESeq2, clusterProfiler, figures).
# Build natively on Apple Silicon:   docker build -t ap-rnaseq-downstream:0.2 .
# If conda cannot solve for arm64:   docker build --platform linux/amd64 -t ap-rnaseq-downstream:0.2 .
FROM mambaorg/micromamba:1.5.10
USER root
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        r-base=4.4 \
        bioconductor-deseq2 \
        bioconductor-clusterprofiler \
        bioconductor-org.sc.sgd.db \
        r-ggplot2 \
        r-pheatmap \
    && micromamba clean --all --yes
# added in 0.2: non-overlapping labels in the PCA and volcano plots
RUN micromamba install -y -n base -c conda-forge r-ggrepel && micromamba clean --all --yes
ENV PATH=/opt/conda/bin:$PATH
