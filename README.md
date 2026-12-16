# Osteopetrosis Trio Variant Calling and Annotation

I built this project to develop hands-on experience in human variant analysis. Using an osteopetrosis trio case study, I implemented a modular Nextflow pipeline that takes paired-end sequencing reads through quality control, alignment, variant calling, phasing, and Ensembl VEP annotation.

I then built a Python notebook to parse transcript-level annotations and prioritize candidate variants using call quality, predicted consequences, population frequencies, and family genotypes. The project shows both how I built the workflow and how I evaluated evidence after variant calling.

## What I implemented

| Stage | What it does |
| --- | --- |
| Quality control | FastQC checks input reads and MultiQC combines the reports. |
| Preprocessing and alignment | fastp processes paired-end reads. BWA and SAMtools align and sort them. GATK marks duplicates and recalibrates base qualities. |
| Variant calling and phasing | GATK calls per-sample variants, jointly genotypes the trio, and refines genotype probabilities using the pedigree. WhatsHap phases variants using reads and pedigree information. |
| Filtering and annotation | GATK applies separate hard filters to SNPs and indels. Ensembl VEP annotates the resulting VCF using a local GRCh37 cache. |
| Interpretation | The [Jupyter notebook](notebooks/variant_interpretation.ipynb) parses VEP `INFO/CSQ` with pysam and uses pandas to filter effects, frequencies, scores, and trio genotypes. |

The notebook keeps one row per VEP annotation. An alternate allele can affect several transcripts, so its genomic coordinates can appear in more than one row.

## How I prioritized variants

- **Call quality and predicted effect.** I started with variants marked PASS by GATK and retained transcript-specific consequences. For example, an intronic annotation near a splice junction remained in the results even when I excluded annotations that were purely intronic. [VEP consequence definitions](https://static.ensembl.org/info/genome/variation/prediction/predicted_data.html)
- **Population frequency and inheritance.** I used allele frequencies and trio genotypes to narrow the candidate list. I kept missing frequencies visible and treated missing genotype calls as unresolved. [gnomAD](https://doi.org/10.1038/s41586-020-2308-7)
- **Evidence review.** For the educational case study, I reviewed a prioritized candidate against the published gene–disease literature and documented my reasoning using the ACMG/AMP framework. I considered which criteria the evidence supported and where it was insufficient. The repository contains the reproducible prioritization code. The case-specific evidence review stays local. [ACMG/AMP guidelines](https://doi.org/10.1038/gim.2015.30), [ClinGen variant classification guidance](https://clinicalgenome.org/tools/clingen-variant-classification-guidance)

## Reproducing the analysis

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

## Scientific references

### Workflow and annotation

- Di Tommaso et al. (2017). *Nextflow enables reproducible computational workflows*. Nature Biotechnology. [Paper](https://doi.org/10.1038/nbt.3820)
- DePristo et al. (2011). *A framework for variation discovery and genotyping using next-generation DNA sequencing data*. Nature Genetics. [Paper](https://pubmed.ncbi.nlm.nih.gov/21478889/)
- Garg et al. (2016). *Read-based phasing of related individuals*. Bioinformatics. [Paper](https://doi.org/10.1093/bioinformatics/btw276)
- McLaren et al. (2016). *The Ensembl Variant Effect Predictor*. Genome Biology. [Paper](https://doi.org/10.1186/s13059-016-0974-4)
- Karczewski et al. (2020). *The mutational constraint spectrum quantified from variation in 141,456 humans*. Nature. [Paper](https://doi.org/10.1038/s41586-020-2308-7)

### Variant interpretation and disease background

- Richards et al. (2015). ACMG/AMP consensus standards for sequence variant interpretation. Genetics in Medicine. [Guidelines](https://doi.org/10.1038/gim.2015.30)
- Abou Tayoun et al. (2018). ClinGen recommendations for evaluating predicted loss-of-function variants under PVS1. Human Mutation. [Paper](https://doi.org/10.1002/humu.23626)
- ClinGen Sequence Variant Interpretation Working Group (2020). Guidance on the strength of rarity or absence as evidence under PM2. [Recommendation](https://www.clinicalgenome.org/site/assets/files/5182/pm2_-_svi_recommendation_-_approved_sept2020.pdf)
- Tavtigian et al. (2020). Point-based formulation of the ACMG/AMP classification framework. Human Mutation. [Paper](https://doi.org/10.1002/humu.24088)
- Stark and Savarirayan (2009). *Osteopetrosis*. Orphanet Journal of Rare Diseases. [Review](https://doi.org/10.1186/1750-1172-4-5)
