FROM mambaorg/micromamba:2.10.0

# Install system utilities
USER root

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        procps \
        curl \
        wget \
        unzip \
        git \
    && rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER

# Install bioinformatics and data science tools
RUN micromamba install -y -n base \
    -c conda-forge \
    -c bioconda \
    --strict-channel-priority \
    python=3.12 \
    r-base=4.4 \
    fastqc \
    fastp \
    multiqc \
    bwa \
    samtools \
    bcftools \
    gatk4 \
    picard \
    bedtools \
    htslib \
    pandas \
    numpy \
    scipy \
    matplotlib \
    seaborn \
    plotly \
    pysam \
    jupyterlab \
    ipykernel \
    r-ggplot2 \
    r-dplyr \
    r-tidyr \
    whatshap \
    ensembl-vep=116.3 \
    && micromamba clean --all --yes

# Make installed tools available to non-interactive shells
ENV PATH="/opt/conda/bin:${PATH}"

# The workflow's hg19 reference uses GRCh37 coordinates.
ENV VEP_DIR_CACHE=/vep-cache \
    VEP_ASSEMBLY=GRCh37

RUN vep --help > /dev/null

WORKDIR /workspace

CMD ["/bin/bash"]
