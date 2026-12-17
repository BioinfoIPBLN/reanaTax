"""bin/merge_hisat2_summary.py: per-chunk HISAT2 summaries folded into one."""

EMPTY = "0 reads\n0.00% overall alignment rate\n"
SINGLE = """100 reads; of these:
  100 (100.00%) were unpaired; of these:
    40 (40.00%) aligned 0 times
    50 (50.00%) aligned exactly 1 time
    10 (10.00%) aligned >1 times
60.00% overall alignment rate
"""


def test_a_library_with_no_reads_merges_to_the_summary_hisat2_writes_for_it(tmp_path, run_script):
    """Given no reads HISAT2 prints only `0 reads` and the rate. With
    --hisat2_chunk_size that summary was not recognised and the merge stopped
    the run; unchunked, the same library went through."""
    (tmp_path / "a.log").write_text(EMPTY, encoding="utf-8")

    result = run_script("merge_hisat2_summary.py", tmp_path / "a.log", "--output", tmp_path / "out.log")

    assert result.returncode == 0, result.stderr
    assert (tmp_path / "out.log").read_text(encoding="utf-8") == EMPTY


def test_an_empty_chunk_adds_nothing_to_the_others(tmp_path, run_script):
    (tmp_path / "a.log").write_text(SINGLE, encoding="utf-8")
    (tmp_path / "b.log").write_text(EMPTY, encoding="utf-8")
    (tmp_path / "c.log").write_text(SINGLE, encoding="utf-8")

    result = run_script(
        "merge_hisat2_summary.py", tmp_path / "a.log", tmp_path / "b.log", tmp_path / "c.log",
        "--output", tmp_path / "out.log",
    )

    assert result.returncode == 0, result.stderr
    merged = (tmp_path / "out.log").read_text(encoding="utf-8")
    assert merged.startswith("200 reads; of these:\n  200 (100.00%) were unpaired")
    assert "    80 (40.00%) aligned 0 times" in merged
    assert merged.endswith("60.00% overall alignment rate\n")


def test_files_without_a_summary_still_stop_the_merge(tmp_path, run_script):
    (tmp_path / "a.log").write_text("Error: could not open index\n", encoding="utf-8")

    result = run_script("merge_hisat2_summary.py", tmp_path / "a.log", "--output", tmp_path / "out.log")

    assert result.returncode != 0
    assert "none of the given files held a HISAT2 summary" in result.stderr
