"""bin/host_clade.py: a host taxid above --rank is skipped, not fatal."""

import csv

# percent, clade reads, direct reads, rank, taxid, name (two spaces per level)
REPORT = [
    ("0.00", "1000", "0", "R", "1", "root"),
    ("0.00", "1000", "0", "O", "7509", "  Siphonaptera"),
    ("0.00", "1000", "100", "F", "7511", "    Pulicidae"),
    ("0.00", "900", "200", "G", "7514", "      Ctenocephalides"),
    ("0.00", "700", "700", "S", "7515", "        Ctenocephalides felis"),
    ("0.00", "50", "0", "F", "9999", "    Otheridae"),
    ("0.00", "50", "50", "S", "9998", "      Otherus felis"),
]


def write_report(path):
    path.write_text("".join("\t".join(fields) + "\n" for fields in REPORT), encoding="utf-8")


def run_clade(run_script, tmp_path, taxids):
    write_report(tmp_path / "sample.kreport")
    return run_script(
        "host_clade.py",
        "--reports", tmp_path / "sample.kreport",
        "--taxid", taxids,
        "--rank", "family",
        "--drop-list", tmp_path / "drop.txt",
        "--evidence", tmp_path / "evidence.tsv",
        cwd=tmp_path,
    )


def read_evidence(path):
    with open(path, encoding="utf-8", newline="") as handle:
        return {row["taxid"]: row for row in csv.DictReader(handle, delimiter="\t")}


def test_a_taxid_above_the_rank_is_skipped_and_recorded(tmp_path, run_script):
    """Siphonaptera (an order) beside the flea: the clade comes from the others,
    and the order is listed in the evidence as skipped."""
    result = run_clade(run_script, tmp_path, "7515,7514,7511,7509")

    assert result.returncode == 0, result.stderr
    assert "Siphonaptera (7509) has no ancestor at rank 'family'" in result.stderr
    assert sorted((tmp_path / "drop.txt").read_text(encoding="utf-8").split()) == ["7511", "7514", "7515"]
    evidence = read_evidence(tmp_path / "evidence.tsv")
    assert evidence["7515"]["status"] == "dropped"
    assert evidence["7509"]["status"] == "skipped: no ancestor at rank family"
    assert "9998" not in evidence


def test_no_taxid_with_an_ancestor_at_the_rank_stops(tmp_path, run_script):
    """With only the order listed there is no clade to drop, and the run says why."""
    result = run_clade(run_script, tmp_path, "7509")

    assert result.returncode != 0
    assert "no host taxid has an ancestor at rank 'family'" in result.stderr
    assert "Siphonaptera (7509)" in result.stderr
