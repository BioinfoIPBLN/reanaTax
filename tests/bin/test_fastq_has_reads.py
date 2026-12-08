"""bin/fastq_has_reads.sh: empty, non-empty and unreadable FASTQs, gzip, BGZF or plain."""

import gzip
import os
import subprocess
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / "bin"

# What samtools writes for a library with no reads: a BGZF end-of-file block alone.
EMPTY_BGZF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
FASTQ = b"@r1\nACGT\n+\nIIII\n"


def has_reads(*paths):
    return subprocess.run(["bash", str(BIN / "fastq_has_reads.sh"), *map(str, paths)],
                          capture_output=True, text=True, timeout=60)


def test_empty_files_of_every_kind_have_no_reads(tmp_path):
    bgzf = tmp_path / "a_1.fastq.gz"
    bgzf.write_bytes(EMPTY_BGZF)
    plain_gzip = tmp_path / "a_2.fastq.gz"
    plain_gzip.write_bytes(gzip.compress(b""))
    zero_bytes = tmp_path / "b.fastq"
    zero_bytes.write_bytes(b"")
    result = has_reads(bgzf, plain_gzip, zero_bytes)
    assert result.returncode == 0, result.stderr
    assert result.stdout == "no\n"


def test_one_file_with_reads_is_enough(tmp_path):
    empty = tmp_path / "a_1.fastq.gz"
    empty.write_bytes(EMPTY_BGZF)
    full = tmp_path / "a_2.fastq.gz"
    full.write_bytes(gzip.compress(FASTQ * 1000))
    result = has_reads(empty, full)
    assert result.returncode == 0, result.stderr
    assert result.stdout == "yes\n"


def test_plain_fastq_and_zero_filled_files_hold_data(tmp_path):
    plain = tmp_path / "a.fastq"
    plain.write_bytes(FASTQ)
    assert has_reads(plain).stdout == "yes\n"
    # A truncated file whose blocks were punched to a hole reads as zeros: not
    # a library, but not an empty one either.
    holes = tmp_path / "b.fastq.gz"
    holes.write_bytes(b"\0" * 4096)
    assert has_reads(holes).stdout == "yes\n"


def test_missing_file_is_an_error(tmp_path):
    result = has_reads(tmp_path / "gone.fastq.gz")
    assert result.returncode == 1
    assert "cannot read" in result.stderr
    assert result.stdout == ""


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads files whatever their mode")
def test_unreadable_file_is_an_error_not_an_empty_library(tmp_path):
    """PRJNA1336877: trimmed reads left at mode 000 must not count as empty."""
    fastq = tmp_path / "a_1.fastq.gz"
    fastq.write_bytes(gzip.compress(FASTQ))
    fastq.chmod(0)
    try:
        result = has_reads(fastq)
    finally:
        fastq.chmod(0o644)
    assert result.returncode == 1
    assert "cannot read" in result.stderr
