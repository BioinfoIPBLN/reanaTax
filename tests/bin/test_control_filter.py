"""bin/control_filter.py: per-sample comparison against negative-control libraries."""

import csv

import pytest

SAMPLES = ["S1", "S2", "NC1", "NC2"]

# Real libraries hold 1,000,000 classified reads, the blanks 10,000.
TAXA = [
    # taxid, name, {sample: reads}
    ("100", "Realbacter verus", {"S1": 500000, "S2": 400000, "NC1": 1, "NC2": 0}),
    # Same CPM (5000) in the samples as in the blanks.
    ("200", "Contaminobacter kitensis", {"S1": 5000, "S2": 5000, "NC1": 50, "NC2": 50}),
    # The reagent background that dominates the blanks.
    ("300", "Reagentella ubiquita", {"S1": 445000, "S2": 594950, "NC1": 9948, "NC2": 9950}),
    # Real in S1, carry-over level in S2.
    ("400", "Fusobacterium hoppens", {"S1": 50000, "S2": 50, "NC1": 1, "NC2": 0}),
]


def write_bracken_table(path, samples=SAMPLES):
    totals = {sample: sum(counts[sample] for _taxid, _name, counts in TAXA) for sample in samples}
    header = ["name", "taxonomy_id", "taxonomy_lvl"]
    for sample in samples:
        header += [f"{sample}_num", f"{sample}_frac"]
    lines = ["\t".join(header)]
    for taxid, name, counts in TAXA:
        fields = [name, taxid, "S"]
        for sample in samples:
            fields += [str(counts[sample]), f"{counts[sample] / totals[sample]:.6f}"]
        lines.append("\t".join(fields))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return totals


def read_tsv(path, key):
    with open(path, encoding="utf-8", newline="") as handle:
        return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}


def test_taxa_are_judged_per_sample_against_the_controls(tmp_path, run_script):
    """A taxon far above the blanks (in CPM) is kept; one at the blanks' level is
    zeroed - counts and fractions together - and listed for removal when that
    happens in every real sample; a taxon real in one sample and at control level
    in another is zeroed only where it fails."""
    totals = write_bracken_table(tmp_path / "bracken.tsv")
    assert totals == {"S1": 1000000, "S2": 1000000, "NC1": 10000, "NC2": 10000}

    result = run_script(
        "control_filter.py",
        "--input", tmp_path / "bracken.tsv",
        "--output", tmp_path / "filtered.tsv",
        "--evidence", tmp_path / "evidence.tsv",
        "--drop-list", tmp_path / "drop.txt",
        "--drop-cells", tmp_path / "cells.tsv",
        "--controls", "NC1,NC2",
        "--ratio", 10,
        "--statistic", "mean",
        "--floor-reads", 1,
        "--min-reads", 2,
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr

    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["100"]["verdict"] == "kept"
    assert evidence["200"]["verdict"] == "control_level_everywhere"
    assert evidence["300"]["verdict"] == "control_level_everywhere"
    assert evidence["400"]["verdict"] == "control_level_somewhere"
    assert (evidence["400"]["samples_kept"], evidence["400"]["samples_zeroed"]) == ("1", "1")

    filtered = read_tsv(tmp_path / "filtered.tsv", "taxonomy_id")
    assert filtered["100"]["S1_num"] == "500000"
    assert filtered["100"]["S2_num"] == "400000"
    for sample in ("S1", "S2"):
        assert filtered["200"][f"{sample}_num"] == "0"
        assert filtered["200"][f"{sample}_frac"] == "0"
    # Controls themselves are never zeroed.
    assert filtered["200"]["NC1_num"] == "50"
    assert filtered["400"]["S1_num"] == "50000"
    assert filtered["400"]["S2_num"] == "0"
    assert filtered["400"]["S2_frac"] == "0"
    # The zeroed reads leave the library's denominator: S1 lost 450,000 of its
    # million, S2 600,000.
    assert float(filtered["100"]["S1_frac"]) == pytest.approx(500000 / 550000)
    assert float(filtered["400"]["S1_frac"]) == pytest.approx(50000 / 550000)
    assert float(filtered["100"]["S2_frac"]) == pytest.approx(1.0)
    # A control is never zeroed, so its fractions keep their denominator.
    assert float(filtered["300"]["NC1_frac"]) == pytest.approx(0.9948)

    assert sorted((tmp_path / "drop.txt").read_text(encoding="utf-8").split()) == ["200", "300"]

    with open(tmp_path / "cells.tsv", encoding="utf-8", newline="") as handle:
        cells = {(row["taxid"], row["sample"]) for row in csv.DictReader(handle, delimiter="\t")}
    assert cells == {("200", "S1"), ("200", "S2"), ("300", "S1"), ("300", "S2"), ("400", "S2")}


def run_filter(run_script, tmp_path, *extra):
    return run_script(
        "control_filter.py",
        "--input", tmp_path / "bracken.tsv",
        "--output", tmp_path / "filtered.tsv",
        "--evidence", tmp_path / "evidence.tsv",
        "--drop-list", tmp_path / "drop.txt",
        "--drop-cells", tmp_path / "cells.tsv",
        "--ratio", 10,
        "--statistic", "mean",
        "--floor-reads", 1,
        "--min-reads", 2,
        *extra,
        cwd=tmp_path,
    )


def test_a_control_without_a_column_stops_the_filter(tmp_path, run_script):
    """A control named in --controls but missing from the table is an error."""
    write_bracken_table(tmp_path / "bracken.tsv", samples=["S1", "S2", "NC1"])

    result = run_filter(run_script, tmp_path, "--controls", "NC1,NC2")

    assert result.returncode != 0
    assert "no column for control sample(s) NC2" in result.stderr


def test_controls_left_out_upstream_are_reported_not_scored(tmp_path, run_script):
    """A control in --absent-controls is reported; the table is judged against the controls it holds."""
    write_bracken_table(tmp_path / "bracken.tsv", samples=["S1", "S2", "NC1"])

    result = run_filter(run_script, tmp_path, "--controls", "NC1", "--absent-controls", "NC2")

    assert result.returncode == 0, result.stderr
    assert "left out upstream: NC2" in result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert {row["controls"] for row in evidence.values()} == {"1"}
    assert evidence["100"]["verdict"] == "kept"
    assert evidence["200"]["verdict"] == "control_level_everywhere"


def test_no_control_left_passes_the_table_through(tmp_path, run_script):
    """With every control left out upstream and no --prevalence, no cell is zeroed and nothing is listed."""
    write_bracken_table(tmp_path / "bracken.tsv", samples=["S1", "S2"])

    result = run_filter(run_script, tmp_path, "--absent-controls", "NC1,NC2")

    assert result.returncode == 0, result.stderr
    assert "no control left to judge against" in result.stderr
    assert (tmp_path / "filtered.tsv").read_text(encoding="utf-8") == (tmp_path / "bracken.tsv").read_text(encoding="utf-8")
    assert (tmp_path / "drop.txt").read_text(encoding="utf-8") == ""
    assert (tmp_path / "cells.tsv").read_text(encoding="utf-8") == "taxid\tsample\n"
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert {row["verdict"] for row in evidence.values()} == {"kept"}


def write_counts_table(path, taxa, samples):
    """A Bracken-style table from [(taxid, name, {sample: reads})]."""
    totals = {sample: sum(counts[sample] for _taxid, _name, counts in taxa) for sample in samples}
    header = ["name", "taxonomy_id", "taxonomy_lvl"]
    for sample in samples:
        header += [f"{sample}_num", f"{sample}_frac"]
    lines = ["\t".join(header)]
    for taxid, name, counts in taxa:
        fields = [name, taxid, "S"]
        for sample in samples:
            share = counts[sample] / totals[sample] if totals[sample] else 0.0
            fields += [str(counts[sample]), f"{share:.6f}"]
        lines.append("\t".join(fields))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_a_control_too_shallow_to_measure_is_left_out(tmp_path, run_script):
    """A blank of 5 reads puts a 5-read taxon at a million CPM; with it, the mean
    control level of a taxon S1 holds at 50% is 500,000 CPM and nothing clears
    10x that. It is left out and named, and the table is judged against the
    deep blank alone."""
    taxa = [
        ("100", "Realbacter verus", {"S1": 500000, "S2": 400000, "NC1": 1, "NC2": 5}),
        ("200", "Contaminobacter kitensis", {"S1": 500000, "S2": 600000, "NC1": 9999, "NC2": 0}),
    ]
    write_counts_table(tmp_path / "bracken.tsv", taxa, SAMPLES)

    result = run_filter(run_script, tmp_path, "--controls", "NC1,NC2")

    assert result.returncode == 0, result.stderr
    assert "too shallow to measure a level" in result.stderr
    assert "NC2 (5)" in result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert {row["controls"] for row in evidence.values()} == {"1"}
    assert evidence["100"]["verdict"] == "kept"
    assert evidence["200"]["verdict"] == "control_level_everywhere"


def test_with_every_control_too_shallow_no_cell_is_zeroed(tmp_path, run_script):
    """Blanks of 3 and 5 classified reads set a bar above the whole of any sample
    (10 x one read in a 4-read blank). They say the background is low; the table
    passes through instead of losing every taxon in every library."""
    taxa = [
        ("100", "Realbacter verus", {"S1": 500000, "S2": 400000, "NC1": 3, "NC2": 0}),
        ("200", "Contaminobacter kitensis", {"S1": 500000, "S2": 600000, "NC1": 0, "NC2": 5}),
    ]
    write_counts_table(tmp_path / "bracken.tsv", taxa, SAMPLES)

    result = run_filter(run_script, tmp_path, "--controls", "NC1,NC2")

    assert result.returncode == 0, result.stderr
    assert "no control left to judge against" in result.stderr
    assert (tmp_path / "filtered.tsv").read_text(encoding="utf-8") == (tmp_path / "bracken.tsv").read_text(encoding="utf-8")
    assert (tmp_path / "drop.txt").read_text(encoding="utf-8") == ""
    assert (tmp_path / "cells.tsv").read_text(encoding="utf-8") == "taxid\tsample\n"


def write_kreport(path, samples=SAMPLES):
    """A combine_kreports table: real libraries of 1,000,000 classified reads, blanks of 10,000."""
    rows = [
        (0, "U", "0", "unclassified", {"S1": 100, "S2": 100, "NC1": 100, "NC2": 100}),
        (0, "R", "1", "root", {"S1": 1000000, "S2": 1000000, "NC1": 10000, "NC2": 10000}),
        (1, "D", "2", "Bacteria", {"S1": 1000000, "S2": 1000000, "NC1": 10000, "NC2": 10000}),
        (2, "S", "100", "Realbacter verus", {"S1": 900000, "S2": 900000, "NC1": 10, "NC2": 10}),
        (2, "S", "300", "Reagentella ubiquita", {"S1": 100000, "S2": 100000, "NC1": 9990, "NC2": 9990}),
    ]
    header = ["perc", "tot_all", "tot_lvl"]
    for sample in samples:
        header += [f"{sample}_all", f"{sample}_lvl"]
    header += ["lvl_type", "taxid", "name"]
    lines = [f"#Number of Samples: {len(samples)}", "#Total Number of Reads: 2020400"]
    lines += [f"#{sample}\t{sample}.kraken2.report.txt" for sample in samples]
    lines.append("#" + "\t".join(header))
    for depth, lvl_type, taxid, name, counts in rows:
        own = {sample: 0 if lvl_type in ("R", "D") else counts[sample] for sample in samples}
        fields = ["0.0000", str(sum(counts.values())), str(sum(own.values()))]
        for sample in samples:
            fields += [str(counts[sample]), str(own[sample])]
        fields += [lvl_type, taxid, "  " * depth + name]
        lines.append("\t".join(fields))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_the_root_and_unclassified_rows_are_not_judged(tmp_path, run_script):
    """The root is a million CPM in every library and can never be 10x the
    blanks'. It used to be zeroed in every real sample, and the abundance filter
    then divided that table by 1. It and the unclassified row are neither
    zeroed, nor scored, nor listed, by the control test or by --prevalence."""
    write_kreport(tmp_path / "bracken.tsv")

    result = run_filter(run_script, tmp_path, "--controls", "NC1,NC2")

    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "filtered.tsv").read_text(encoding="utf-8").splitlines()
    root = next(line.split("\t") for line in lines if line.endswith("\tR\t1\troot"))
    # S1_all: the root is not judged, and goes on counting what is left beneath
    # it once Reagentella's 100,000 reads are gone.
    assert root[3] == "900000"
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert "1" not in evidence and "0" not in evidence
    assert evidence["100"]["verdict"] == "kept"
    assert evidence["300"]["verdict"] == "control_level_everywhere"
    drop = (tmp_path / "drop.txt").read_text(encoding="utf-8").split()
    assert "1" not in drop and "0" not in drop
    with open(tmp_path / "cells.tsv", encoding="utf-8", newline="") as handle:
        cells = {row["taxid"] for row in csv.DictReader(handle, delimiter="\t")}
    assert "1" not in cells and "0" not in cells

    # Every library holds the root, so --prevalence called it ubiquitous.
    result = run_filter(run_script, tmp_path, "--prevalence", 1.0)

    assert result.returncode == 0, result.stderr
    drop = (tmp_path / "drop.txt").read_text(encoding="utf-8").split()
    assert "1" not in drop and "0" not in drop
    assert "100" in drop


def kreport_rows(path):
    with open(path, encoding="utf-8") as handle:
        lines = [line.rstrip("\n") for line in handle]
    header = next(line for line in lines if line.startswith("#perc"))[1:].split("\t")
    return {
        fields[header.index("taxid")]: dict(zip(header, fields))
        for fields in (line.split("\t") for line in lines if not line.startswith("#"))
    }


def test_a_clade_row_keeps_what_survives_beneath_it(tmp_path, run_script):
    """`Bacteria` holds all of a bacterial blank, so its clade can never be 10x
    the blanks': it was zeroed while the species beneath it kept their reads. A
    failing row loses the reads assigned to it and no more. Here it has none of
    its own, so it ends as the sum of what survives beneath it, and the evidence
    says that no count could have cleared its bar."""
    write_kreport(tmp_path / "bracken.tsv")

    result = run_filter(run_script, tmp_path, "--controls", "NC1,NC2")

    assert result.returncode == 0, result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["2"]["verdict"] == "control_level_everywhere"
    assert evidence["2"]["samples_unreachable"] == "2"
    assert evidence["100"]["samples_unreachable"] == "0"
    rows = kreport_rows(tmp_path / "filtered.tsv")
    for sample in ("S1", "S2"):
        assert rows["2"][f"{sample}_all"] == "900000"
        assert rows["100"][f"{sample}_all"] == "900000"
        assert (rows["300"][f"{sample}_all"], rows["300"][f"{sample}_lvl"]) == ("0", "0")
    # Controls are never changed.
    assert rows["2"]["NC1_all"] == "10000"
    assert rows["300"]["NC1_all"] == "9990"
    # tot_all follows the per-sample columns: 200,000 reads left Bacteria.
    assert rows["2"]["tot_all"] == "1820000"
    assert rows["300"]["tot_all"] == "19980"
    assert "Bacteria" in result.stderr and "no count could clear the bar" in result.stderr


def test_a_failing_row_loses_its_own_reads_and_keeps_its_species(tmp_path, run_script):
    """A blank full of one species condemns the genus row, whose clade is the
    blank's too. The sample's own species, absent from the blank, stays, and
    the genus row goes on counting it - without the reads assigned to the genus
    itself, which are the ones the verdict is about."""
    samples = ["S1", "NC1"]
    rows = [
        # depth, rank, taxid, name, clade reads, own reads
        (0, "U", "0", "unclassified", {"S1": 0, "NC1": 0}, {"S1": 0, "NC1": 0}),
        (0, "R", "1", "root", {"S1": 100000, "NC1": 100000}, {"S1": 0, "NC1": 0}),
        (1, "G", "286", "Pseudomonas", {"S1": 100000, "NC1": 100000}, {"S1": 5000, "NC1": 5000}),
        (2, "S", "287", "Pseudomonas aeruginosa", {"S1": 95000, "NC1": 0}, {"S1": 95000, "NC1": 0}),
        (2, "S", "294", "Pseudomonas fluorescens", {"S1": 0, "NC1": 95000}, {"S1": 0, "NC1": 95000}),
    ]
    header = ["perc", "tot_all", "tot_lvl"]
    for sample in samples:
        header += [f"{sample}_all", f"{sample}_lvl"]
    header += ["lvl_type", "taxid", "name"]
    lines = ["#" + "\t".join(header)]
    for depth, rank, taxid, name, clade, own in rows:
        fields = ["0.0000", str(sum(clade.values())), str(sum(own.values()))]
        for sample in samples:
            fields += [str(clade[sample]), str(own[sample])]
        lines.append("\t".join(fields + [rank, taxid, "  " * depth + name]))
    (tmp_path / "bracken.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    result = run_filter(run_script, tmp_path, "--controls", "NC1")

    assert result.returncode == 0, result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["286"]["verdict"] == "control_level_everywhere"
    assert evidence["287"]["verdict"] == "kept"
    table = kreport_rows(tmp_path / "filtered.tsv")
    assert (table["286"]["S1_all"], table["286"]["S1_lvl"]) == ("95000", "0")
    assert (table["287"]["S1_all"], table["287"]["S1_lvl"]) == ("95000", "95000")
    assert table["1"]["S1_all"] == "95000"
    assert (table["286"]["tot_all"], table["286"]["tot_lvl"]) == ("195000", "5000")


DEEP = ["S1", "S2", "NC1"]
# One blank of 2,000 reads beside a library of 600,000 and one of 15,000.
DEEP_TAXA = [
    # The cohort's own organism, which is also most of the blank.
    ("100", "Thorsellia anophelis", {"S1": 500000, "S2": 12000, "NC1": 1600}),
    ("200", "Realbacter verus", {"S1": 99000, "S2": 2900, "NC1": 0}),
    # As many reads in the deep library as in the blank.
    ("300", "Reagentella ubiquita", {"S1": 1000, "S2": 100, "NC1": 400}),
]


def test_a_shallow_blank_does_not_set_a_bar_no_library_can_reach(tmp_path, run_script):
    """Thorsellia is 80% of a 2,000-read blank, so its bar as a share is 800% of
    the library. The median library is more than --depth-allowance times as deep
    as the blank, so in a library beyond that depth the bar is held at --ratio
    times the reads the blank would hold there (10 x 0.8 x 20,000 = 160,000
    reads), which 500,000 reads clear and Reagentella's 1,000 do not (10 x 0.2
    x 20,000 = 40,000). A library within the allowance is judged on share."""
    write_counts_table(tmp_path / "bracken.tsv", DEEP_TAXA, DEEP)

    result = run_filter(run_script, tmp_path, "--controls", "NC1")

    assert result.returncode == 0, result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["100"]["verdict"] == "control_level_somewhere"
    assert evidence["100"]["samples_unreachable"] == "1"
    assert evidence["300"]["verdict"] == "control_level_everywhere"
    filtered = read_tsv(tmp_path / "filtered.tsv", "taxonomy_id")
    assert filtered["100"]["S1_num"] == "500000"
    assert filtered["100"]["S2_num"] == "0"
    assert filtered["200"]["S1_num"] == "99000"
    assert filtered["300"]["S1_num"] == "0"
    assert "20000 classified reads" in result.stderr


def test_a_deep_library_among_shallow_ones_is_judged_on_share(tmp_path, run_script):
    """Where the typical library is within --depth-allowance of the blanks, the
    blanks are a fair yardstick and nothing is relaxed: one library forty times
    deeper than its neighbours carries forty times their contamination."""
    samples = ["S1", "S2", "S3", "NC1"]
    taxa = [
        (taxid, name, {**counts, "S3": counts["S2"]}) for taxid, name, counts in DEEP_TAXA
    ]
    write_counts_table(tmp_path / "bracken.tsv", taxa, samples)

    result = run_filter(run_script, tmp_path, "--controls", "NC1")

    assert result.returncode == 0, result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["100"]["verdict"] == "control_level_everywhere"
    assert evidence["100"]["samples_unreachable"] == "3"
    assert "shallower than the median" not in result.stderr


def test_the_depth_allowance_can_be_switched_off(tmp_path, run_script):
    """--depth-allowance 0 is the share-only rule: a taxon holding a tenth of the
    blank passes in no library."""
    write_counts_table(tmp_path / "bracken.tsv", DEEP_TAXA, DEEP)

    result = run_filter(run_script, tmp_path, "--controls", "NC1", "--depth-allowance", 0)

    assert result.returncode == 0, result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["100"]["verdict"] == "control_level_everywhere"
    assert evidence["100"]["samples_unreachable"] == "2"


def test_reads_of_a_failing_species_stay_with_a_genus_that_passes(tmp_path, run_script):
    """Forty species of one genus hold 30 reads each in a sample of 100,000, and
    none clears the bar of 10 reads per 10,000 of a blank that holds none of
    them... one by one. Together they are 1,200 reads against a genus the blank
    holds 2 reads of. The genus passes, so its count stands and the species'
    reads are counted at the genus; before, each species row was zeroed and the
    genus row went on showing 1,200 reads that no row beneath it held."""
    samples = ["S1", "NC1"]
    species = [(f"Speciesbacter sp{i}", str(2000 + i)) for i in range(40)]
    rows = [
        (0, "U", "0", "unclassified", {"S1": 0, "NC1": 0}, {"S1": 0, "NC1": 0}),
        (0, "R", "1", "root", {"S1": 100000, "NC1": 30000}, {"S1": 0, "NC1": 0}),
        (1, "G", "500", "Speciesbacter", {"S1": 1200, "NC1": 2}, {"S1": 0, "NC1": 2}),
    ]
    rows += [(2, "S", taxid, name, {"S1": 30, "NC1": 0}, {"S1": 30, "NC1": 0}) for name, taxid in species]
    rows += [(1, "G", "600", "Otherbacter", {"S1": 98800, "NC1": 29998}, {"S1": 98800, "NC1": 29998})]
    header = ["perc", "tot_all", "tot_lvl"]
    for sample in samples:
        header += [f"{sample}_all", f"{sample}_lvl"]
    header += ["lvl_type", "taxid", "name"]
    lines = ["#" + "\t".join(header)]
    for depth, rank, taxid, name, clade, own in rows:
        fields = ["0.0000", str(sum(clade.values())), str(sum(own.values()))]
        for sample in samples:
            fields += [str(clade[sample]), str(own[sample])]
        lines.append("\t".join(fields + [rank, taxid, "  " * depth + name]))
    (tmp_path / "bracken.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    result = run_filter(run_script, tmp_path, "--controls", "NC1")

    assert result.returncode == 0, result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["500"]["verdict"] == "kept"
    assert evidence["2000"]["verdict"] == "control_level_everywhere"
    table = kreport_rows(tmp_path / "filtered.tsv")
    assert (table["500"]["S1_all"], table["500"]["S1_lvl"]) == ("1200", "1200")
    assert (table["2000"]["S1_all"], table["2000"]["S1_lvl"]) == ("0", "0")
    # Otherbacter is the blank's own and fails with no row above it to pass.
    assert table["600"]["S1_all"] == "0"
    assert table["1"]["S1_all"] == "1200"
    assert "counted at a row above" in result.stderr


GATE_SAMPLES = ["INF", "UNF", "NC1"]
# A plate with index hopping: one infected well, one uninfected well that
# received a few dozen reads of the infecting genus, one blank. Every library
# holds 100,000 classified reads.
GATE_ROWS = [
    # depth, rank, taxid, name, clade reads, reads assigned to the row itself
    (0, "U", "0", "unclassified", {"INF": 0, "UNF": 0, "NC1": 0}, {"INF": 0, "UNF": 0, "NC1": 0}),
    (0, "R", "1", "root", {"INF": 100000, "UNF": 100000, "NC1": 100000}, {"INF": 0, "UNF": 0, "NC1": 0}),
    # The genus is at the blank's level in the uninfected well: 60 reads to 50.
    (1, "G", "848", "Fusobacterium", {"INF": 50000, "UNF": 60, "NC1": 50}, {"INF": 0, "UNF": 0, "NC1": 0}),
    (2, "S", "851", "Fusobacterium nucleatum", {"INF": 49000, "UNF": 25, "NC1": 50}, {"INF": 49000, "UNF": 25, "NC1": 50}),
    # The sibling the blank happened not to hold: 35 reads clear a floor of one.
    (2, "S", "860", "Fusobacterium periodonticum", {"INF": 1000, "UNF": 35, "NC1": 0}, {"INF": 1000, "UNF": 15, "NC1": 0}),
    (3, "S1", "861", "Fusobacterium periodonticum ATCC 33693", {"INF": 0, "UNF": 20, "NC1": 0}, {"INF": 0, "UNF": 20, "NC1": 0}),
    (1, "G", "600", "Otherbacter", {"INF": 50000, "UNF": 49900, "NC1": 99950}, {"INF": 50000, "UNF": 49900, "NC1": 99950}),
    (1, "G", "700", "Realbacter", {"INF": 0, "UNF": 50000, "NC1": 0}, {"INF": 0, "UNF": 50000, "NC1": 0}),
    # A species with no genus row above it, as many viruses have.
    (1, "S", "999", "Orphanvirus solus", {"INF": 0, "UNF": 40, "NC1": 0}, {"INF": 0, "UNF": 40, "NC1": 0}),
]


def write_hierarchy(path, samples, rows):
    header = ["perc", "tot_all", "tot_lvl"]
    for sample in samples:
        header += [f"{sample}_all", f"{sample}_lvl"]
    header += ["lvl_type", "taxid", "name"]
    lines = ["#" + "\t".join(header)]
    for depth, rank, taxid, name, clade, own in rows:
        fields = ["0.0000", str(sum(clade.values())), str(sum(own.values()))]
        for sample in samples:
            fields += [str(clade[sample]), str(own[sample])]
        lines.append("\t".join(fields + [rank, taxid, "  " * depth + name]))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_by_default_a_sibling_species_passes_under_a_failing_genus(tmp_path, run_script):
    """Each row is judged on its own: the species the blank does not hold stays
    in the uninfected well although its genus is at the blank's level there.
    The evidence table has no gate column unless the gate is asked for."""
    write_hierarchy(tmp_path / "bracken.tsv", GATE_SAMPLES, GATE_ROWS)

    result = run_filter(run_script, tmp_path, "--controls", "NC1")

    assert result.returncode == 0, result.stderr
    table = kreport_rows(tmp_path / "filtered.tsv")
    assert table["860"]["UNF_all"] == "35"
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["860"]["verdict"] == "kept"
    assert "samples_gated" not in evidence["860"]


def test_the_genus_gate_zeroes_a_species_where_its_genus_fails(tmp_path, run_script):
    """With --genus-gate a row below a genus is kept only where the genus clears
    the controls too. The sibling leaves the uninfected well and stays in the
    infected one, a strain beneath it follows the same genus, and the verdict
    reaches the cell list the single-cell matrix is filtered with."""
    write_hierarchy(tmp_path / "bracken.tsv", GATE_SAMPLES, GATE_ROWS)

    result = run_filter(run_script, tmp_path, "--controls", "NC1", "--genus-gate")

    assert result.returncode == 0, result.stderr
    table = kreport_rows(tmp_path / "filtered.tsv")
    assert (table["860"]["UNF_all"], table["860"]["UNF_lvl"]) == ("0", "0")
    assert (table["861"]["UNF_all"], table["861"]["UNF_lvl"]) == ("0", "0")
    assert table["848"]["UNF_all"] == "0"
    assert (table["860"]["INF_all"], table["860"]["INF_lvl"]) == ("1000", "1000")
    assert table["848"]["INF_all"] == "50000"
    # Realbacter is what is left of the uninfected well.
    assert table["1"]["UNF_all"] == "50040"
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["860"]["verdict"] == "control_level_somewhere"
    assert evidence["860"]["samples_gated"] == "1"
    assert evidence["861"]["verdict"] == "control_level_everywhere"
    assert evidence["861"]["samples_gated"] == "1"
    # 851 fails its own test in that well; the gate is not what removed it.
    assert evidence["851"]["samples_gated"] == "0"
    cells = (tmp_path / "cells.tsv").read_text(encoding="utf-8").splitlines()
    assert "860\tUNF" in cells and "861\tUNF" in cells
    assert "860\tINF" not in cells
    assert "861" in (tmp_path / "drop.txt").read_text(encoding="utf-8").split()
    assert "2 cell(s) cleared their own bar under a genus that did not" in result.stderr


def test_the_genus_gate_leaves_a_species_without_a_genus_alone(tmp_path, run_script):
    """A species with no genus row above it has nothing to be gated by."""
    write_hierarchy(tmp_path / "bracken.tsv", GATE_SAMPLES, GATE_ROWS)

    result = run_filter(run_script, tmp_path, "--controls", "NC1", "--genus-gate")

    assert result.returncode == 0, result.stderr
    table = kreport_rows(tmp_path / "filtered.tsv")
    assert table["999"]["UNF_all"] == "40"
    assert read_tsv(tmp_path / "evidence.tsv", "taxid")["999"]["samples_gated"] == "0"


def test_the_genus_gate_ignores_a_genus_the_controls_never_judged(tmp_path, run_script):
    """A genus condemned by --prevalence was never compared with the controls,
    so it gates nothing: the species beneath it stand on their own test."""
    write_hierarchy(tmp_path / "bracken.tsv", GATE_SAMPLES, GATE_ROWS)

    result = run_filter(
        run_script, tmp_path, "--controls", "NC1", "--genus-gate", "--prevalence", 1.0,
    )

    assert result.returncode == 0, result.stderr
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["848"]["verdict"] == "ubiquitous"
    assert evidence["860"]["samples_gated"] == "0"
    assert kreport_rows(tmp_path / "filtered.tsv")["860"]["UNF_all"] == "35"


def test_the_genus_verdicts_reach_a_flat_table_through_the_gate_file(tmp_path, run_script):
    """A Bracken table has no genus rows. The Kraken2 report's run writes, for
    every library where a genus failed, the rows beneath it (--gate-out), and
    the Bracken run zeroes those cells (--gate-cells) whatever their own test
    says."""
    write_hierarchy(tmp_path / "bracken.tsv", GATE_SAMPLES, GATE_ROWS)
    first = run_filter(
        run_script, tmp_path, "--controls", "NC1", "--genus-gate", "--gate-out", tmp_path / "gate.tsv",
    )
    assert first.returncode == 0, first.stderr
    gate = (tmp_path / "gate.tsv").read_text(encoding="utf-8").splitlines()
    assert gate[0] == "taxid\tsample"
    assert sorted(gate[1:]) == ["851\tUNF", "860\tUNF", "861\tUNF"]

    taxa = [
        ("851", "Fusobacterium nucleatum", {"INF": 49000, "UNF": 25, "NC1": 50}),
        ("860", "Fusobacterium periodonticum", {"INF": 1000, "UNF": 35, "NC1": 0}),
        ("601", "Otherbacter communis", {"INF": 50000, "UNF": 49900, "NC1": 99950}),
        ("701", "Realbacter verus", {"INF": 0, "UNF": 50000, "NC1": 0}),
    ]
    write_counts_table(tmp_path / "bracken.tsv", taxa, GATE_SAMPLES)

    result = run_filter(run_script, tmp_path, "--controls", "NC1", "--gate-cells", tmp_path / "gate.tsv")

    assert result.returncode == 0, result.stderr
    table = read_tsv(tmp_path / "filtered.tsv", "taxonomy_id")
    assert (table["860"]["UNF_num"], table["860"]["UNF_frac"]) == ("0", "0")
    assert table["860"]["INF_num"] == "1000"
    assert table["701"]["UNF_num"] == "50000"
    evidence = read_tsv(tmp_path / "evidence.tsv", "taxid")
    assert evidence["860"]["verdict"] == "control_level_somewhere"
    assert evidence["860"]["samples_gated"] == "1"
