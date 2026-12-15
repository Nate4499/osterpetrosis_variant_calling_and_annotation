
process HAPLOTYPE_CALLER {

    tag "$sample_id"
    publishDir 'intermediate/variant_calling', mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path reference_genome
    path fai
    path dict

    output:
    path "${sample_id}.g.vcf", emit: gvcf
    path "${sample_id}.g.vcf.idx", emit: index
    script:
    """
    gatk HaplotypeCaller \
        -I "${bam}" \
        -R "${reference_genome}" \
        -ERC GVCF \
        -O "${sample_id}.g.vcf"
    """
}


process JOINT_GENOTYPING {

    publishDir 'intermediate/variant_calling', mode: 'copy'

    input:
    path gvcfs
    path gvcf_indices
    path reference_genome
    path fai
    path dict

    output:
    tuple path("trio.vcf"),
        path("trio.vcf.idx"),
        emit: joint_vcf

    script:
    def variant_args = gvcfs.collect { vcf ->
        "-V \"${vcf}\""
    }.join(' ')

    """
    gatk CombineGVCFs \
        -R "${reference_genome}" \
        ${variant_args} \
        -O combined.g.vcf

    gatk GenotypeGVCFs \
        -R "${reference_genome}" \
        -V combined.g.vcf \
        -O trio.vcf
    """
}


process FAMILY_GENOTYPING {

    publishDir 'results/variant_calling', mode: 'copy'

    input:
    tuple path(vcf), path(vcf_index)
    path pedigree
    path reference_genome
    path fai
    path dict

    output:
    tuple path("trio_refined.vcf"),
        path("trio_refined.vcf.idx"),
        emit: refined_vcf

    script:
    """
    gatk CalculateGenotypePosteriors \
        -R "${reference_genome}" \
        -V "${vcf}" \
        --pedigree "${pedigree}" \
        --skip-population-priors \
        -O trio_refined.vcf
    """
}
process PEDIGREE_PHASING {

    publishDir 'results/variant_calling', mode: 'copy'

    input:
    tuple path(vcf), path(vcf_index)
    path bams
    path bam_indices
    path reference_genome
    path fai
    path pedigree

    output:
    path "trio_refined_phased.vcf", emit: phased_vcf

    script:
    """
    whatshap phase \
        --reference "${reference_genome}" \
        --ped "${pedigree}" \
        -o trio_refined_phased.vcf \
        "${vcf}" \
        ${bams}
    """
}