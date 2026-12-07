// Copies a genome or index this run built into --reference_cache.
//
// The copy is made beside the entry and renamed into place, so another run
// sees an entry whole or not at all. When two runs build the same entry at
// once, the second rename fails and that copy is discarded; the entry the
// first one wrote is the same build.
//
// Runs on the host, without a container: it only copies files, and the cache
// directory is outside every path a container would be given.
//
// Never taken from -resume's cache. Its output is only the entry's path, so a
// cached task cannot tell that the entry was deleted since; the run then
// handed the missing path on and stopped ("Path value cannot be null",
// vectors_v2 PRJNA911751). Run again, it finds the entry or stores it anew,
// and an entry missing any of the files is replaced. Copies keep their
// sources' timestamps, so an entry stored again from the same work files
// leaves the tasks that read it cached.
process REFERENCE_CACHE_STORE {
    tag "${meta.id}:${entry.tokenize('/')[-2]}"
    label 'process_single'
    cache false

    input:
    tuple val(meta), path(items, stageAs: 'store/*'), val(entry), val(subdir), val(key)

    output:
    tuple val(meta), val(entry), emit: entry

    when:
    task.ext.when == null || task.ext.when

    script:
    def key_lines = key.readLines().collect { line -> "'" + line.replace("'", "'\\''") + "'" }.join(' ')
    """
    complete=1
    for item in store/*; do
        [ -e '${entry}/${subdir}/'"\$(basename "\$item")" ] || complete=0
    done
    if [ "\$complete" -eq 0 ]; then
        mkdir -p "\$(dirname '${entry}')"
        tmp='${entry}.tmp.'\$\$
        mkdir -p "\$tmp/${subdir}"
        cp -rL --preserve=timestamps store/* "\$tmp/${subdir}/"
        printf '%s\\n' ${key_lines} > "\$tmp/key.txt"
        if [ -d '${entry}' ]; then
            echo "Replacing the incomplete cache entry ${entry}" >&2
            mv -T '${entry}' "\$tmp.old" 2> /dev/null && rm -rf "\$tmp.old"
        fi
        mv -T "\$tmp" '${entry}' 2> /dev/null || rm -rf "\$tmp"
    fi
    """
}
