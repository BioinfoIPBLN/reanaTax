#!/usr/bin/env bash
# fastq_has_reads.sh FASTQ...
#
# Prints "yes" if any of the FASTQs holds data and "no" if none does. A gzip or
# BGZF file is decompressed only as far as its first byte, so the cost does not
# grow with the library. Anything that is not empty counts as data, valid FASTQ
# or not: the tool that reads it next is the one to reject it.
#
# Exits 1 when a file cannot be opened. An unreadable file must never pass for
# an empty library - that is how HISAT2 turned unreadable trimmed reads into
# empty non-host FASTQs, with exit 0 (PRJNA1336877, 2026-12-07).
set -uo pipefail

tmp=$(mktemp -d) || exit 1
trap 'rm -rf "$tmp"' EXIT

for fastq in "$@"; do
    if ! head -c 1 -- "$fastq" > "$tmp/raw"; then
        echo "ERROR: cannot read ${fastq}" >&2
        exit 1
    fi
    if [ ! -s "$tmp/raw" ]; then
        continue
    fi
    gzip -cd -- "$fastq" 2> /dev/null | head -c 1 > "$tmp/first"
    status=${PIPESTATUS[0]}
    # A gzip stream that decompresses cleanly to nothing is an empty file -
    # samtools writes a library with no reads as a 28-byte BGZF end-of-file
    # block. Anything else holds data: a plain FASTQ (gzip refuses it) or a
    # gzip stream with something in it (gzip is cut off by head, status 141).
    if [ -s "$tmp/first" ] || [ "$status" -ne 0 ]; then
        echo yes
        exit 0
    fi
done
echo no
