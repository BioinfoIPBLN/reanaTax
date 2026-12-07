// A combined table restated as reads per million of the whole library.
//
// Every fraction the pipeline reports is a share of the classified or
// surviving reads, which in host RNA-seq hides the scale: one read can be 1% of
// what is left. This divides each count by the sample's trimmed read total
// from the read accounting instead. A unit, not a filter - see
// bin/rpm_total.py. `task.ext.args` picks another denominator (PRISM's reads
// matrix uses the host reads) and `task.ext.suffix` names the file for it.
process ABUNDANCE_RPM {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(table)
    path accounting

    output:
    tuple val(meta), path("*.rpm_*.tsv"), emit: rpm
    tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/Python //"'), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: table.baseName
    def suffix = task.ext.suffix ?: 'rpm_total'
    """
    rpm_total.py \\
        ${args} \\
        --table ${table} \\
        --accounting ${accounting} \\
        --output ${prefix}.${suffix}.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: table.baseName
    def suffix = task.ext.suffix ?: 'rpm_total'
    """
    touch ${prefix}.${suffix}.tsv
    """
}
