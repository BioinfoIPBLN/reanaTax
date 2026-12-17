// One table for the cohort, from the per-sample MetaPhlAn profiles.
//
// merge_metaphlan_tables.py ships with MetaPhlAn and names each column after
// its input file, less the extension. The profiles arrive as
// `<sample>_metaphlan.txt`, which would head the columns `<sample>_metaphlan`,
// and a join by sample id against the Bracken table or the metadata would then
// match nothing. They are linked under `<sample>.txt` first, so the column
// headers come out as sample ids.
process METAPHLAN_MERGE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/metaphlan:4.2.6--pyhdfd78af_0'
        : 'quay.io/biocontainers/metaphlan:4.2.6--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(profiles, stageAs: 'profiles/*')

    output:
    tuple val(meta), path("*.tsv"), emit: merged
    tuple val("${task.process}"), val('metaphlan'), eval("metaphlan --version | sed -n 's/.*version //p'"), emit: versions_metaphlan, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p named
    for profile in profiles/*_metaphlan.txt; do
        ln -s "../\${profile}" "named/\$(basename "\${profile}" _metaphlan.txt).txt"
    done

    merge_metaphlan_tables.py named/*.txt > ${prefix}.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tsv
    """
}
