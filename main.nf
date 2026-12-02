params.input = 'data/*.txt'

process COUNT_LINES {
    publishDir 'results/counts', mode: 'copy'

    input:
    path input_file

    output:
    path "${input_file.simpleName}.count.txt"

    script:
    """
    wc -l < "${input_file}" > "${input_file.simpleName}.count.txt"
    """
}

workflow {
    input_files = channel.fromPath(params.input, checkIfExists: true)
    COUNT_LINES(input_files)
}
