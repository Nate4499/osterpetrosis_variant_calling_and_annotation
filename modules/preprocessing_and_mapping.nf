
process QUALITY_FILTERING {

    tag "$sample_id"
    publishDir 'intermediate/preprocessed', mode: 'copy'

    input:
    tuple val(sample_id), path(reads)
    val filtering

    output:
    tuple val(sample_id),
        path("${sample_id}_R{1,2}_filtered.fq.gz", arity: '2'),
        emit: preprocessed_reads

    path "${sample_id}_fastp.{html,json}", emit: metadata

    script:
    def quality_flags = filtering.quality_filtering ?
        "--qualified_quality_phred ${filtering.qualified_quality_phred} --unqualified_percent_limit ${filtering.unqualified_percent_limit}" :
        '--disable_quality_filtering'

    def adapter_flags = filtering.adapter_trimming ?
        '--detect_adapter_for_pe' :
        '--disable_adapter_trimming'

    def length_flags = filtering.length_filtering ?
        "--length_required ${filtering.min_length}" :
        '--disable_length_filtering'

    def poly_g_flags = filtering.poly_g_trimming ?
        '--trim_poly_g' :
        '--disable_trim_poly_g'

    """
    fastp \
        --in1 "${reads[0]}" \
        --in2 "${reads[1]}" \
        --out1 "${sample_id}_R1_filtered.fq.gz" \
        --out2 "${sample_id}_R2_filtered.fq.gz" \
        --thread ${task.cpus} \
        ${quality_flags} \
        ${adapter_flags} \
        ${length_flags} \
        ${poly_g_flags} \
        --html "${sample_id}_fastp.html" \
        --json "${sample_id}_fastp.json"
    """
}


process INDEX_REFERENCEGENOME {

    publishDir {output_dir}, mode: 'copy'

    input:
    path reference_genome
    val output_dir

    output:
    tuple val("${reference_genome.simpleName}"),
        path("${reference_genome.simpleName}.{amb,ann,bwt,pac,sa}", arity: '5'),
        emit: index

    script:
    """
    bwa index \
        -p "${reference_genome.simpleName}" \
        "${reference_genome}"
    """
}


process PREPARE_GATK_REFERENCE {

    publishDir {output_dir}, mode: 'copy'

    input:
    path reference_genome
    val output_dir

    output:
    path "${reference_genome.name}.fai", emit: fai
    path "${reference_genome.simpleName}.dict", emit: dict

    script:
    """
    samtools faidx "${reference_genome}"

    gatk CreateSequenceDictionary \
        -R "${reference_genome}" \
        -O "${reference_genome.simpleName}.dict"
    """
}


process CREATE_FEATURE_ANNOTATION_INDEX {

    publishDir {output_dir}, mode: 'copy'

    input:
    path features_file
    val output_dir

    output:
    path "${features_file.name}.idx", emit: index

    script:
    """
    gatk IndexFeatureFile \
        -I "${features_file}"
    """
}


process PAIRED_END_ALIGNMENT {

    tag "$sample_id"
    publishDir 'intermediate/alignment', mode: 'copy'

    input:
    tuple val(sample_id), path(reads)
    tuple val(reference_prefix), path(index_files)

    output:
    tuple val(sample_id),
        path("${sample_id}_aligned.bam"),
        emit: bam

    script:
    def r1 = reads.find { read ->
        read.name.endsWith('_R1_filtered.fq.gz')
    }

    def r2 = reads.find { read ->
        read.name.endsWith('_R2_filtered.fq.gz')
    }

    """
    bwa mem \
        -t ${task.cpus} \
        -R '@RG\\tID:${sample_id}\\tSM:${sample_id}\\tLB:${sample_id}\\tPL:ILLUMINA' \
        "${reference_prefix}" \
        "${r1}" "${r2}" \
        | samtools sort -o "${sample_id}_aligned.bam" -
    """
}


process MARK_DUPLICATES {

    tag "$sample_id"
    publishDir 'intermediate/alignment', mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id),
        path("${sample_id}_marked.bam"),
        path("${sample_id}_marked.bai"),
        emit: marked_bams

    path "${sample_id}_duplicate_metrics.txt", emit: metrics

    script:
    """
    gatk MarkDuplicates \
        -I "${bam}" \
        -O "${sample_id}_marked.bam" \
        -M "${sample_id}_duplicate_metrics.txt" \
        --CREATE_INDEX true
    """
}


process RECALIBRATE_BASEQUALITY {

    tag "$sample_id"
    publishDir 'intermediate/alignment', mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path reference_genome
    path fai
    path dict
    path known_variants
    path variant_index

    output:
    tuple val(sample_id),
        path("${sample_id}_recalibrated.bam"),
        path("${sample_id}_recalibrated.bai"),
        emit: recalibrated_bams

    path "${sample_id}_recal.table", emit: metrics

    script:
    """
    gatk BaseRecalibrator \
        -I "${bam}" \
        -R "${reference_genome}" \
        --known-sites "${known_variants}" \
        -O "${sample_id}_recal.table"

    gatk ApplyBQSR \
        -I "${bam}" \
        -R "${reference_genome}" \
        --bqsr-recal-file "${sample_id}_recal.table" \
        --create-output-bam-index true \
        -O "${sample_id}_recalibrated.bam"
    """
}
