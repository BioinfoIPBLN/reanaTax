#!/usr/bin/env bash
# check_host_alignment.sh SUMMARY FASTQ...
#
# SUMMARY is a HISAT2 or Bowtie2 alignment summary; FASTQ are the files the
# aligner was given. When the summary counts no reads at all, those files must
# really be empty.
#
# HISAT2's wrapper decompresses its input itself, and when it cannot open a
# file it only prints a warning. hisat2-align is then handed nothing, reports
# 0 reads and exits 0, and the empty non-host FASTQs look like a library that
# was all host. On 2026-12-07 a resumed run (PRJNA1336877) did this for 29
# libraries whose trimmed reads had been made unreadable, and published the
# empty files over good results; only the four that reached SortMeRNA or
# MetaPhlAn failed at all. This stops the alignment task instead.
set -euo pipefail

summary=$1
shift

# The classic summary opens with "N reads; of these:" ("0 reads" alone when
# there were none). --new-summary says "Total reads: N" or "Total pairs: N".
classic='^[[:space:]]*([0-9]+) reads(;|$)'
new_style='^[[:space:]]*Total (reads|pairs): ([0-9]+)'
reads=
while IFS= read -r line || [ -n "$line" ]; do
    if [[ $line =~ $classic ]]; then
        reads=${BASH_REMATCH[1]}
        break
    elif [[ $line =~ $new_style ]]; then
        reads=${BASH_REMATCH[2]}
        break
    fi
done < "$summary"

if [ -z "$reads" ]; then
    echo "WARNING: ${summary} gives no read count, so the aligner's input was not checked against it." >&2
    exit 0
fi
if (( reads > 0 )); then
    exit 0
fi

if ! has_reads=$("$(dirname "$0")/fastq_has_reads.sh" "$@"); then
    echo "ERROR: the aligner reported 0 reads because it could not read its input (above). It exits 0 when that happens, so its empty output would have passed for a library that was all host." >&2
    exit 1
fi
if [ "$has_reads" = yes ]; then
    echo "ERROR: the aligner reported 0 reads, but its input is not empty: $*. It could not decompress or parse it (see its messages above) and exited 0 anyway, so its empty output would have passed for a library that was all host." >&2
    exit 1
fi
