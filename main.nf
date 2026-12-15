
include { FASTQC; MULTIQC } from './modules/qc'

include {
    QUALITY_FILTERING;
    INDEX_REFERENCEGENOME;
    PREPARE_GATK_REFERENCE;
    CREATE_FEATURE_ANNOTATION_INDEX;
    PAIRED_END_ALIGNMENT;
    MARK_DUPLICATES;
    RECALIBRATE_BASEQUALITY
} from './modules/preprocessing_and_mapping'

include {
    HAPLOTYPE_CALLER;
    JOINT_GENOTYPING;
    FAMILY_GENOTYPING;
    PEDIGREE_PHASING
} from './modules/variant_calling'

include {
    HARD_FILTERING; VEP_ANNOTATION
}   from './modules/variant_annotation'

params {
    input: String = 'data/reads/*.fq'
    paired_reads: String = 'data/reads/*_R{1,2}.fq'
    reference_genome: String = 'data/reference/genome/*.fa'
    known_snps: String = 'data/reference/known-variants/*.vcf'
    pedigree: String = 'data/metadata/Pedigree.txt'
    qc: Boolean = false
    variant_calling: Boolean = false
    variant_annotation: Boolean = true

    vcf_phased: String = 'results/variant_calling/trio_refined_phased.vcf'


    qualified_quality_phred: Integer = 20
    unqualified_percent_limit: Integer = 40
    quality_filtering: Boolean = true
    adapter_trimming: Boolean = false
    length_filtering: Boolean = false
    min_length: Integer = 50
    poly_g_trimming: Boolean = false

}


workflow QUALITY_CONTROL {

    take:
    input_pattern

    main:
    fastq = channel.fromPath(
        input_pattern,
        checkIfExists: true
    )

    fastqc_reports = FASTQC(fastq)

    multiqc_report = MULTIQC(
        fastqc_reports.zip.collect()
    )
}


workflow PREPROCESSING_AND_MAPPING {

    take:
    paired_pattern
    reference_pattern
    filtering
    known_snps_pattern

    main:

    reads_ch = channel.fromFilePairs(
        paired_pattern,
        checkIfExists: true
    )

    references = files(
        reference_pattern,
        checkIfExists: true
    )

    known_variants_files = files(
        known_snps_pattern,
        checkIfExists: true
    )

    if (references.size() != 1) {
        error 'Exactly one reference FASTA is required.'
    }

    if (known_variants_files.size() != 1) {
        error 'Exactly one known variants VCF is required.'
    }

    reference = references[0]
    known_variants = known_variants_files[0]


    // Quality filtering

    filtered = QUALITY_FILTERING(
        reads_ch,
        filtering
    )


    // Reference indexing

    bwa_index = INDEX_REFERENCEGENOME(
        reference,
        reference.parent
    )

    gatk_reference = PREPARE_GATK_REFERENCE(
        reference,
        reference.parent
    )

    known_variants_index = CREATE_FEATURE_ANNOTATION_INDEX(
        known_variants,
        known_variants.parent
    )


    // Alignment

    bams = PAIRED_END_ALIGNMENT(
        filtered.preprocessed_reads,
        bwa_index.index
    )


    // Duplicate marking

    marked = MARK_DUPLICATES(
        bams.bam
    )


    // Base quality score recalibration

    recalibrated = RECALIBRATE_BASEQUALITY(
        marked.marked_bams,
        reference,
        gatk_reference.fai,
        gatk_reference.dict,
        known_variants,
        known_variants_index.index
    )


    emit:
    bam = recalibrated.recalibrated_bams

    reference = channel.value(reference)
    fai = gatk_reference.fai
    dict = gatk_reference.dict

    fastp_metadata = filtered.metadata
    duplicate_metrics = marked.metrics
    recalibration_metrics = recalibrated.metrics
}


workflow VARIANT_CALLING {

    take:
    bams
    reference
    fai
    dict
    pedigree

    main:

    // Individual variant calling

    variants = HAPLOTYPE_CALLER(
        bams,
        reference,
        fai,
        dict
    )


    // Joint genotyping

    joint = JOINT_GENOTYPING(
        variants.gvcf.collect(),
        variants.index.collect(),
        reference,
        fai,
        dict
    )


    // Family-based genotype refinement

    family_based_refined = FAMILY_GENOTYPING(
        joint.joint_vcf,
        pedigree,
        reference,
        fai,
        dict
    )

     // Read-based and pedigree-based phasing

    phased = PEDIGREE_PHASING(
        family_based_refined.refined_vcf,
        bams.map { it[1] }.collect(),
        bams.map { it[2] }.collect(),
        reference,
        fai,
        pedigree
    )
    params.vcf_phased = "${phased.phased_vcf}"

    emit:
    joint_vcf = joint.joint_vcf
    refined_vcf = family_based_refined.refined_vcf
    phased_vcf = phased.phased_vcf
}

workflow VARIANT_ANNOTATION{

take:
vcf
reference_genome

main:

vcf_filtered = HARD_FILTERING(file(vcf))
VEP_ANNOTATION(vcf_filtered.filtered_vcf.map { it[0] },file(reference_genome))

}

workflow {

    filtering = [
        qualified_quality_phred: params.qualified_quality_phred,
        unqualified_percent_limit: params.unqualified_percent_limit,
        quality_filtering: params.quality_filtering,
        adapter_trimming: params.adapter_trimming,
        length_filtering: params.length_filtering,
        min_length: params.min_length,
        poly_g_trimming: params.poly_g_trimming
    ]

    if (params.qc) {
        QUALITY_CONTROL(params.input)
    }

    if (params.variant_calling){
    preprocessed = PREPROCESSING_AND_MAPPING(
        params.paired_reads,
        params.reference_genome,
        filtering,
        params.known_snps
    )

    pedigree = file(
        params.pedigree,
        checkIfExists: true
    )

    vcfs= VARIANT_CALLING(
        preprocessed.bam,
        preprocessed.reference,
        preprocessed.fai,
        preprocessed.dict,
        pedigree
    )
    }

    if (params.variant_annotation){
    VARIANT_ANNOTATION(

        params.vcf_phased,
        params.reference_genome
    )


    }

}