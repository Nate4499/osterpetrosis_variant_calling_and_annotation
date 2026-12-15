# Osteopetrosis Trio Variant Calling and Annotation

A modular Nextflow workflow for finding, annotating, and prioritizing small variants in a parent–child trio. The project uses an osteopetrosis case study to demonstrate how sequencing quality, predicted variant effects, population frequency, and family genotypes can guide variant review.

## Workflow

| Stage | What it does |
| --- | --- |
| Quality control | FastQC checks input reads and MultiQC combines the reports. |
| Preprocessing and alignment | fastp processes paired-end reads. BWA and SAMtools align and sort them. GATK marks duplicates and recalibrates base qualities. |
| Variant calling and phasing | GATK calls per-sample variants, jointly genotypes the trio, and refines genotype probabilities using the pedigree. WhatsHap phases variants using reads and pedigree information. |
| Filtering and annotation | GATK applies separate hard filters to SNPs and indels. Ensembl VEP annotates the resulting VCF using a local GRCh37 cache. |
| Interpretation | The [Jupyter notebook](notebooks/variant_interpretation.ipynb) parses VEP `INFO/CSQ` with pysam and uses pandas to filter effects, frequencies, scores, and trio genotypes. |

The notebook keeps one row per VEP annotation. An alternate allele can affect several transcripts, so its genomic coordinates can appear in more than one row.

## Run locally

Use Nextflow 26.10.7 or a compatible version, Java 17+, and Docker. Use a GRCh37 reference FASTA, a known-sites VCF with matching contig names, and a PED file whose sample IDs match the read-pair prefixes. The notebook expects the trio sample names `father`, `mother`, and `proband`. For VEP, prepare a cache root containing `homo_sapiens/116_GRCh37/`.

```bash
docker build -t variant_calling_annotation_kit:1.0 docker
```

Run quality control and variant calling. Adjust the input paths to match your local files.

```bash
nextflow run main.nf \
  --qc true \
  --variant_calling true \
  --variant_annotation false \
  --input 'data/reads/*.fq' \
  --paired_reads 'data/reads/*_R{1,2}.fq' \
  --reference_genome data/reference/genome/hg19_chr8.fa \
  --known_snps 'data/reference/known-variants/*.vcf' \
  --pedigree data/metadata/Pedigree.txt
```

Run annotation as a separate step. You can also supply an existing phased trio VCF.

```bash
VEP_CACHE_DIR=/path/to/vep-cache nextflow run main.nf \
  --variant_annotation true \
  --reference_genome data/reference/genome/hg19_chr8.fa \
  --vcf_phased results/variant_calling/trio_refined_phased.vcf
```

The phased VCF is written to `results/variant_calling/` and the annotated VCF to `results/variant_annotation/trio_annotated.vcf`. QC reports are available under `intermediate/fastqc/` and `intermediate/multiqc/`. Add `-resume` to reuse completed tasks.

To explore the annotated VCF, install `pandas`, `pysam`, and `jupyterlab` in a Python environment, then launch `jupyter lab` from the repository root and open the notebook. Run it against your own local VCF. Input data, pedigree files, generated variants, and case-specific notebook outputs stay local.

## Project layout

```text
main.nf          workflow entry point
nextflow.config  Docker and VEP cache settings
modules/         Nextflow processes by stage
docker/          environment image definition
notebooks/       VCF parsing and interpretation
```

This project demonstrates research-oriented variant prioritization. Its notebook filters produce candidates for review.
