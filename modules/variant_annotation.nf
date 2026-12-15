process HARD_FILTERING {

    publishDir 'intermediate/variant_annotation', mode: 'copy'

    input:
    path vcf

    output:
    tuple path("trio_hardfiltered.vcf"),
          path("trio_hardfiltered.vcf.idx"),
          emit: filtered_vcf

    script:
    """
    # Separate SNPs and indels

    gatk SelectVariants \
        -V "${vcf}" \
        --select-type-to-include SNP \
        -O snps.vcf

    gatk SelectVariants \
        -V "${vcf}" \
        --select-type-to-include INDEL \
        --select-type-to-include MIXED \
        -O indels.vcf

    # Filter SNPs

    gatk VariantFiltration \
        -V snps.vcf \
        --filter-expression "QUAL < 30.0" --filter-name "LowQUAL" \
        --filter-expression "QD < 2.0" --filter-name "LowQD" \
        --filter-expression "FS > 60.0" --filter-name "HighFS" \
        --filter-expression "SOR > 3.0" --filter-name "HighSOR" \
        --filter-expression "MQ < 40.0" --filter-name "LowMQ" \
        --filter-expression "MQRankSum < -12.5" --filter-name "LowMQRankSum" \
        --filter-expression "ReadPosRankSum < -8.0" --filter-name "LowReadPosRankSum" \
        -O snps_filtered.vcf

    # Filter indels

    gatk VariantFiltration \
        -V indels.vcf \
        --filter-expression "QUAL < 30.0" --filter-name "LowQUAL" \
        --filter-expression "QD < 2.0" --filter-name "LowQD" \
        --filter-expression "FS > 200.0" --filter-name "HighFS" \
        --filter-expression "ReadPosRankSum < -20.0" --filter-name "LowReadPosRankSum" \
        -O indels_filtered.vcf

    # Merge filtered variants

    gatk MergeVcfs \
        -I snps_filtered.vcf \
        -I indels_filtered.vcf \
        -O trio_hardfiltered.vcf
    """
}
process VEP_ANNOTATION {

    cpus 8
    stageInMode 'copy'

    publishDir 'results/variant_annotation', mode: 'copy'

    input:
    path vcf
    path reference_genome

    output:
    path "trio_annotated.vcf", emit: annotated_vcf

    script:
    """
    vep \
        --input_file "${vcf}" \
        --output_file trio_annotated.vcf \
        --vcf \
        --cache \
        --offline \
        --dir_cache /vep-cache \
        --species homo_sapiens \
        --assembly GRCh37 \
        --fasta "${reference_genome}" \
        --everything \
        --fork ${task.cpus} \
        --force_overwrite
    """
}
