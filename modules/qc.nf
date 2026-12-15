process FASTQC{

publishDir 'intermediate/fastqc', mode:'copy'

input:
path fq_file

output:

path "*_fastqc.zip", emit: zip
path "*_fastqc.html", emit: html

script:


"""
fastqc "${fq_file}"

"""
}



process MULTIQC {

    publishDir 'intermediate/multiqc', mode: 'copy'

    input:
    path fq_reports

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_data", emit: data

    script:
    """
    multiqc .
    """
}