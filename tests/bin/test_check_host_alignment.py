"""bin/check_host_alignment.sh: an aligner that read nothing from a non-empty input fails."""

import gzip
import os
import subprocess
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / "bin"

EMPTY_BGZF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
FASTQ = b"@r1\nACGT\n+\nIIII\n"
# What HISAT2 and Bowtie2 write when they align nothing.
NO_READS = "0 reads\n0.00% overall alignment rate\n"


def check(tmp_path, summary_text, *fastqs):
    summary = tmp_path / "x.host.hisat2.summary.log"
    summary.write_text(summary_text, encoding="utf-8")
    return subprocess.run(["bash", str(BIN / "check_host_alignment.sh"), str(summary), *map(str, fastqs)],
                          capture_output=True, text=True, timeout=60)


def write_pair(tmp_path, content):
    paths = [tmp_path / "x_R1.fastp.fastq.gz", tmp_path / "x_R2.fastp.fastq.gz"]
    for path in paths:
        path.write_bytes(content)
    return paths


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads files whatever their mode")
def test_unreadable_input_fails(tmp_path):
    """PRJNA1336877 SRX30752108: '[Errno 13] Permission denied', '0 reads', exit 0."""
    pair = write_pair(tmp_path, gzip.compress(FASTQ))
    for path in pair:
        path.chmod(0)
    try:
        result = check(tmp_path, NO_READS, *pair)
    finally:
        for path in pair:
            path.chmod(0o644)
    assert result.returncode == 1
    assert "cannot read" in result.stderr
    assert "could not read its input" in result.stderr


def test_zero_reads_from_input_with_reads_fails(tmp_path):
    pair = write_pair(tmp_path, gzip.compress(FASTQ * 10))
    result = check(tmp_path, NO_READS, *pair)
    assert result.returncode == 1
    assert "its input is not empty" in result.stderr


def test_zero_reads_from_an_empty_library_passes(tmp_path):
    pair = write_pair(tmp_path, EMPTY_BGZF)
    result = check(tmp_path, NO_READS, *pair)
    assert result.returncode == 0, result.stderr


def test_reads_aligned_means_the_input_is_not_opened(tmp_path):
    summary = ("1000 reads; of these:\n  1000 (100.00%) were paired; of these:\n"
               "    10 (1.00%) aligned concordantly 0 times\n99.00% overall alignment rate\n")
    result = check(tmp_path, summary, tmp_path / "never_written_1.fastq.gz")
    assert result.returncode == 0, result.stderr


def test_new_summary_format_is_read(tmp_path):
    pair = write_pair(tmp_path, gzip.compress(FASTQ))
    summary = "HISAT2 summary stats:\n\tTotal pairs: 0\n\t\tAligned concordantly or discordantly 0 time: 0 (0.00%)\n"
    result = check(tmp_path, summary, *pair)
    assert result.returncode == 1
    assert "its input is not empty" in result.stderr


def test_bowtie2_warnings_before_the_count_are_skipped(tmp_path):
    pair = write_pair(tmp_path, gzip.compress(FASTQ))
    summary = "Warning: skipping read 'r9' because it was < 2 characters long\n" + NO_READS
    result = check(tmp_path, summary, *pair)
    assert result.returncode == 1


def test_summary_without_a_count_is_not_a_failure(tmp_path):
    result = check(tmp_path, "something else entirely\n", tmp_path / "x_R1.fastq.gz")
    assert result.returncode == 0
    assert "gives no read count" in result.stderr
