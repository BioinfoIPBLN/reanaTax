"""bin/differential_abundance.R: what the results table says, on a table with known answers.

Needs an Rscript that can load ANCOMBC and ALDEx2. The pipeline runs the script
in their biocontainers; here REANATAX_RSCRIPT names one, or `Rscript` on PATH is
tried. Without either package the tests are skipped.
"""

import csv
import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "differential_abundance.R"
RSCRIPT = os.environ.get("REANATAX_RSCRIPT") or shutil.which("Rscript")


def has_package(name):
    if not RSCRIPT:
        return False
    probe = subprocess.run(
        [RSCRIPT, "-e", f"quit(status = !requireNamespace('{name}', quietly = TRUE))"],
        capture_output=True, text=True, timeout=300,
    )
    return probe.returncode == 0


needs_ancombc = pytest.mark.skipif(not has_package("ANCOMBC"), reason="no Rscript with ANCOMBC")
needs_aldex2 = pytest.mark.skipif(not has_package("ALDEx2"), reason="no Rscript with ALDEx2")

REF = [f"C{i}" for i in range(1, 7)]
TEST = [f"I{i}" for i in range(1, 7)]


def write_inputs(tmp_path):
    """30 steady taxa, one exactly 4x higher in the infected group, and one - the
    pathogen - in every infected sample and in no control."""
    rng = random.Random(7)
    samples = REF + TEST
    rows = []
    for index in range(30):
        base = rng.randint(300, 3000)
        rows.append((f"Steady{index}", {s: max(1, int(rng.gauss(base, base ** 0.5))) for s in samples}))
    rows.append(("Fourfold", {s: 4000 if s in TEST else 1000 for s in samples}))
    rows.append(("Pathogen", {s: 1000 + 10 * i if s in TEST else 0 for i, s in enumerate(samples)}))
    header = ["name", "taxonomy_id", "taxonomy_lvl"]
    for sample in samples:
        header += [f"{sample}_num", f"{sample}_frac"]
    totals = {s: sum(counts[s] for _name, counts in rows) for s in samples}
    lines = ["\t".join(header)]
    for taxid, (name, counts) in enumerate(rows, start=1000):
        fields = [name, str(taxid), "S"]
        for sample in samples:
            fields += [str(counts[sample]), f"{counts[sample] / totals[sample]:.6f}"]
        lines.append("\t".join(fields))
    (tmp_path / "bracken.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    meta = ["SampleID\tcondition\tbatch"]
    meta += [f"{s}\t{'infected' if s in TEST else 'control'}\t{'ab'[i % 2]}" for i, s in enumerate(samples)]
    (tmp_path / "meta.tsv").write_text("\n".join(meta) + "\n", encoding="utf-8")


def run_da(tmp_path, method, *extra):
    result = subprocess.run(
        [RSCRIPT, str(SCRIPT), "--counts", "bracken.tsv", "--metadata", "meta.tsv", "--method", method,
         "--grouping", "condition", "--sample-group", "infected", "--ref-group", "control",
         "--prefix", "toy", *extra],
        cwd=tmp_path, capture_output=True, text=True, timeout=900,
    )
    assert result.returncode == 0, result.stderr
    with open(tmp_path / f"toy.{method}.results.tsv", encoding="utf-8", newline="") as handle:
        return {row["taxon"]: row for row in csv.DictReader(handle, delimiter="\t")}, result


@needs_ancombc
def test_ancombc_lists_the_taxon_absent_from_one_group_and_reports_log2(tmp_path):
    """ANCOM-BC2 does not test a taxon absent from one whole group and leaves it
    out of its results: the pathogen of an infected-against-control design was
    in no output. It is listed, untested, with the group that lacks it. And the
    4-fold taxon is 2 on the log2 scale the threshold is defined on, not the
    1.39 of ANCOM-BC2's natural-log model."""
    write_inputs(tmp_path)

    results, run = run_da(tmp_path, "ancombc")

    assert len(results) == 32
    pathogen = results["Pathogen"]
    assert pathogen["status"] == "absent_in_control"
    assert (pathogen["n_present_sample"], pathogen["n_present_ref"]) == ("6", "0")
    assert (pathogen["lfc"], pathogen["pvalue"], pathogen["significant"]) == ("", "", "FALSE")
    assert "Pathogen" in run.stderr
    fourfold = results["Fourfold"]
    assert fourfold["status"] == "tested"
    assert 1.7 < float(fourfold["lfc"]) < 2.3
    assert fourfold["significant"] == "TRUE"
    mqc = (tmp_path / "toy.ancombc_mqc.tsv").read_text(encoding="utf-8")
    assert "Pathogen\t\t\t\tabsent_in_control" in mqc


@needs_aldex2
def test_aldex2_reports_the_same_columns_and_bh_with_covariates(tmp_path):
    """ALDEx2 tests every taxon, so all are `tested`. With covariates its glm
    adjusts with Holm unless told otherwise; the q-value is Benjamini-Hochberg
    here as on every other path, so it is never above Holm's and, for a taxon
    well down the ranking, below it."""
    write_inputs(tmp_path)

    results, _run = run_da(tmp_path, "aldex2", "--covariates", "batch")

    assert len(results) == 32
    assert {row["status"] for row in results.values()} == {"tested"}
    assert results["Pathogen"]["n_present_ref"] == "0"
    assert float(results["Pathogen"]["lfc"]) > 1
    ranked = sorted(results.values(), key=lambda row: float(row["pvalue"]))
    count = len(ranked)
    # Holm multiplies the k-th smallest p by (count - k + 1); BH by count / k.
    third = ranked[2]
    assert float(third["qvalue"]) < float(third["pvalue"]) * (count - 2) * 0.75
