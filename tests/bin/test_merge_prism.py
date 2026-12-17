"""bin/merge_prism.py: PRISM's per-sample counts into cohort matrices and a verdict per taxon."""

import csv


def write_counts(path, rows):
    path.write_text(
        "tax_name,staxids,n,pred\n" + "".join(f"{name},{taxid},{n},{pred}\n" for name, taxid, n, pred in rows),
        encoding="utf-8",
    )


def test_default_cutoff_is_a_median_score_of_0_2(tmp_path, run_script):
    """With no --score-threshold a taxon is a contaminant below a median score of
    0.2, the cut-off of PRISM's CLID benchmark: a median of 0.3 is present (it
    was a contaminant under the old 0.5), 0.15 is a contaminant, and a taxon
    with fewer than --min-reads reads everywhere is untested."""
    counts = tmp_path / "counts"
    counts.mkdir()
    write_counts(counts / "S1-counts.csv", [
        ("Alpha bacterium", 1001, 40, 0.35),
        ("Beta bacterium", 1002, 30, 0.10),
        ("Gamma bacterium", 1003, 4, 0.01),
    ])
    write_counts(counts / "S2-counts.csv", [
        ("Alpha bacterium", 1001, 25, 0.25),
        ("Beta bacterium", 1002, 12, 0.20),
    ])

    result = run_script(
        "merge_prism.py", "--counts", counts / "S1-counts.csv", counts / "S2-counts.csv",
        "--prefix", "cohort", cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    with open(tmp_path / "cohort.prism_evidence.tsv", encoding="utf-8") as handle:
        verdicts = {row["taxid"]: row["verdict"] for row in csv.DictReader(handle, delimiter="\t")}
    assert verdicts == {"1001": "present", "1002": "contaminant", "1003": "untested_low_depth"}
    assert (tmp_path / "cohort.prism_drop.txt").read_text(encoding="utf-8").split() == ["1002"]

    with open(tmp_path / "cohort.prism_reads.tsv", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    assert header == ["taxonomy_id", "name", "S1", "S2"]


def test_a_count_above_a_million_is_written_whole(tmp_path, run_script):
    """`{:.6g}` rounded anything above 999,999: 12,124,416 reads became
    1.21244e+07 in the cohort matrix."""
    counts = tmp_path / "counts"
    counts.mkdir()
    write_counts(counts / "S1-counts.csv", [("Alpha bacterium", 1001, 12124416, 0.35)])

    result = run_script("merge_prism.py", "--counts", counts / "S1-counts.csv", "--prefix", "cohort", cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    with open(tmp_path / "cohort.prism_reads.tsv", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["S1"] == "12124416"
    with open(tmp_path / "cohort.prism_score.tsv", encoding="utf-8") as handle:
        scores = list(csv.DictReader(handle, delimiter="\t"))
    assert scores[0]["S1"] == "0.35"
