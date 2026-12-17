"""bin/minimizer_filter.py: judge taxa on the breadth of their minimizer evidence."""

import csv

# Kraken2 --report-minimizer-data layout:
# pct, clade_reads, direct_reads, minimizers, distinct, rank, taxid, name
REPORT_ROWS = [
    ("1.00", 1000, 1000, 0, 0, "U", 0, "unclassified"),
    ("99.00", 101710, 0, 1590090, 7207, "R", 1, "root"),
    # Under the read gate: never judged, although it would fail few_distinct.
    ("0.01", 10, 10, 50, 2, "S", 1001, "Below gate"),
    # Plenty of reads on five distinct minimizers.
    ("0.20", 200, 200, 40, 5, "S", 1002, "Few distinct"),
    # Duplication 333 over the flat limit, and too few distinct for its 15%
    # coverage to count as breadth (150, where 203 are needed).
    ("0.49", 500, 500, 50000, 150, "S", 1003, "Single locus"),
    # Duplication 300 over the flat limit, but 5000 distinct at 50% coverage:
    # breadth is shown and the limit is lifted.
    ("97.34", 100000, 100000, 1500000, 5000, "S", 1004, "Small genome deep"),
    ("0.97", 1000, 1000, 20000, 2000, "S", 1005, "Clean"),
]

# kraken2-inspect: pct, clade minimizers, taxon minimizers, rank, taxid, name
INSPECT_ROWS = [
    ("100.00", 2000000, 0, "R", 1, "root"),
    ("0.05", 1000, 1000, "S", 1001, "Below gate"),
    ("5.00", 100000, 100000, "S", 1002, "Few distinct"),
    ("0.05", 1000, 1000, "S", 1003, "Single locus"),
    ("0.50", 10000, 10000, "S", 1004, "Small genome deep"),
    ("5.00", 100000, 100000, "S", 1005, "Clean"),
]


def write_inputs(tmp_path):
    report = tmp_path / "S1.kraken2.report.txt"
    report.write_text(
        "".join(
            f"{pct}\t{clade}\t{direct}\t{minimizers}\t{distinct}\t{rank}\t{taxid}\t    {name}\n"
            for pct, clade, direct, minimizers, distinct, rank, taxid, name in REPORT_ROWS
        ),
        encoding="utf-8",
    )
    inspect = tmp_path / "inspect.txt"
    inspect.write_text(
        "# Database options: nucleotide db, k = 35, l = 31\n"
        "# Spaced mask = 11111111111111111111111111111111110011001100110011001100110011\n"
        "# Toggle mask = 1110001101111110001010001100010000100111000110110101101000101101\n"
        "# Total taxonomy nodes: 6\n"
        "# Table size: 2000000\n"
        "# Table capacity: 3000000\n"
        "# Min clear hash value = 0\n"
        + "".join(
            f"{pct}\t{clade}\t{direct}\t{rank}\t{taxid}\t  {name}\n"
            for pct, clade, direct, rank, taxid, name in INSPECT_ROWS
        ),
        encoding="utf-8",
    )
    return report, inspect


def run_filter(run_script, tmp_path, *extra):
    report, inspect = write_inputs(tmp_path)
    evidence = tmp_path / "evidence.tsv"
    drop = tmp_path / "drop.txt"
    result = run_script(
        "minimizer_filter.py",
        "--reports", report,
        "--inspect", inspect,
        "--evidence", evidence,
        "--drop-list", drop,
        "--min-reads", 50,
        "--min-distinct", 10,
        "--max-duplication", 100,
        "--duplication-min-distinct", 1000,
        *extra,
    )
    assert result.returncode == 0, result.stderr
    with open(evidence, encoding="utf-8", newline="") as handle:
        rows = {row["taxid"]: row for row in csv.DictReader(handle, delimiter="\t")}
    dropped = drop.read_text(encoding="utf-8").split()
    return rows, dropped


def test_verdicts_and_coverage_scaled_duplication_limit(tmp_path, run_script):
    """Few reads are left unjudged; few distinct minimizers or high duplication
    drop a taxon; but duplication over the flat limit is tolerated once breadth is
    shown, because the limit is then lifted (the RSV/rubella fix)."""
    rows, dropped = run_filter(run_script, tmp_path, "--duplication-coverage", 0.01)

    assert "0" not in rows and "1" not in rows
    assert rows["1001"]["verdict"] == "below_read_gate"
    assert rows["1002"]["verdict"] == "few_distinct"
    assert rows["1003"]["verdict"] == "high_duplication"
    assert float(rows["1003"]["duplication_limit"]) == 100.0
    assert rows["1004"]["verdict"] == "kept"
    assert float(rows["1004"]["duplication"]) == 300.0
    assert float(rows["1004"]["coverage"]) == 0.5
    assert rows["1004"]["duplication_limit"] == "inf"
    assert rows["1005"]["verdict"] == "kept"
    assert sorted(dropped) == ["1002", "1003"]


def test_flat_duplication_limit_condemns_the_genome_scale_taxon(tmp_path, run_script):
    """With the coverage scaling switched off the same deep small-genome taxon is
    dropped for duplication, so it is the scaling that keeps it above."""
    rows, dropped = run_filter(run_script, tmp_path, "--duplication-coverage", 0)

    assert rows["1004"]["verdict"] == "high_duplication"
    assert float(rows["1004"]["duplication_limit"]) == 100.0
    assert sorted(dropped) == ["1002", "1003", "1004"]


def test_depth_scaling_counts_each_classified_read_once(tmp_path, run_script):
    """--distinct-scale takes depth from the root's clade count. A species and the
    strain under it hold the same 6,000 reads; summing every S-rank row counted
    them twice and raised the threshold from 1,000 to 1,600 distinct minimizers,
    which would have dropped a species with 1,200."""
    report = tmp_path / "S1.kraken2.report.txt"
    rows = [
        ("4.76", 500, 500, 0, 0, "U", 0, "unclassified"),
        ("95.24", 10000, 0, 70000, 4200, "R", 1, "root"),
        ("57.14", 6000, 0, 50000, 1200, "S", 1005, "Clean"),
        ("57.14", 6000, 6000, 50000, 1200, "S1", 2001, "Clean strain"),
        ("38.10", 4000, 4000, 20000, 3000, "S", 1006, "Other"),
    ]
    report.write_text(
        "".join(
            f"{pct}\t{clade}\t{direct}\t{minimizers}\t{distinct}\t{rank}\t{taxid}\t    {name}\n"
            for pct, clade, direct, minimizers, distinct, rank, taxid, name in rows
        ),
        encoding="utf-8",
    )
    evidence = tmp_path / "evidence.tsv"
    result = run_script(
        "minimizer_filter.py",
        "--reports", report,
        "--evidence", evidence,
        "--drop-list", tmp_path / "drop.txt",
        "--min-reads", 50,
        "--min-distinct", 10,
        "--distinct-scale", 0.1,
    )

    assert result.returncode == 0, result.stderr
    assert "mean 10000 classified reads x 0.1 -> distinct threshold 1000" in result.stderr
    with open(evidence, encoding="utf-8", newline="") as handle:
        verdicts = {row["taxid"]: row["verdict"] for row in csv.DictReader(handle, delimiter="\t")}
    assert verdicts["1005"] == "kept"
    assert verdicts["1006"] == "kept"


def write_report(path, rows):
    path.write_text(
        "".join(
            f"{pct}\t{clade}\t{direct}\t{minimizers}\t{distinct}\t{rank}\t{taxid}\t    {name}\n"
            for pct, clade, direct, minimizers, distinct, rank, taxid, name in rows
        ),
        encoding="utf-8",
    )
    return path


def run_reports(run_script, tmp_path, reports, inspect_rows=None, *extra):
    args = ["minimizer_filter.py", "--reports", *reports]
    if inspect_rows is not None:
        inspect = tmp_path / "inspect.txt"
        inspect.write_text(
            "# Database options: nucleotide db, k = 35, l = 31\n"
            + "".join(
                f"{pct}\t{clade}\t{direct}\t{rank}\t{taxid}\t  {name}\n"
                for pct, clade, direct, rank, taxid, name in inspect_rows
            ),
            encoding="utf-8",
        )
        args += ["--inspect", inspect]
    evidence = tmp_path / "evidence.tsv"
    drop = tmp_path / "drop.txt"
    result = run_script(
        *args,
        "--evidence", evidence,
        "--drop-list", drop,
        "--min-reads", 50,
        "--min-distinct", 10,
        "--max-duplication", 100,
        *extra,
    )
    assert result.returncode == 0, result.stderr
    with open(evidence, encoding="utf-8", newline="") as handle:
        rows = {row["taxid"]: row for row in csv.DictReader(handle, delimiter="\t")}
    return rows, drop.read_text(encoding="utf-8").split()


def test_a_trace_library_cannot_acquit_a_taxon_the_deep_library_condemns(tmp_path, run_script):
    """Each library is judged on its own numbers. One read in a second library
    always shows a duplication of a few, and taking the lowest duplication over
    all libraries let that single read (index hopping is enough) switch the
    duplication test off for a taxon piled 2,500 deep on 20 minimizers."""
    deep = write_report(tmp_path / "deep.kraken2.report.txt", [
        ("99.00", 10000, 0, 900000, 9000, "R", 1, "root"),
        ("5.00", 500, 500, 50000, 20, "S", 1003, "Single locus"),
    ])
    hop = write_report(tmp_path / "hop.kraken2.report.txt", [
        ("99.00", 10000, 0, 900000, 9000, "R", 1, "root"),
        ("0.01", 1, 1, 3, 1, "S", 1003, "Single locus"),
    ])

    alone, dropped_alone = run_reports(run_script, tmp_path, [deep])
    assert alone["1003"]["verdict"] == "high_duplication"
    assert dropped_alone == ["1003"]

    both, dropped_both = run_reports(run_script, tmp_path, [deep, hop])
    assert both["1003"]["verdict"] == "high_duplication"
    assert dropped_both == ["1003"]
    # The evidence row describes one library, the one the verdict rests on.
    assert float(both["1003"]["distinct"]) == 20
    assert float(both["1003"]["observed"]) == 50000
    assert float(both["1003"]["duplication"]) == 2500
    assert both["1003"]["samples"] == "2"
    assert both["1003"]["libraries_judged"] == "1"
    assert both["1003"]["libraries_passing"] == "0"
    assert both["1003"]["shown_in"] == "deep.kraken2.report.txt"


def test_one_library_showing_breadth_keeps_the_taxon(tmp_path, run_script):
    """The best showing still decides: a taxon that passes on its own numbers in
    one judged library is kept, however it looks in the others."""
    piled = write_report(tmp_path / "piled.kraken2.report.txt", [
        ("99.00", 10000, 0, 900000, 9000, "R", 1, "root"),
        ("5.00", 500, 500, 50000, 20, "S", 1005, "Real somewhere"),
    ])
    broad = write_report(tmp_path / "broad.kraken2.report.txt", [
        ("99.00", 10000, 0, 900000, 9000, "R", 1, "root"),
        ("2.00", 200, 200, 4000, 2000, "S", 1005, "Real somewhere"),
    ])

    rows, dropped = run_reports(run_script, tmp_path, [piled, broad])
    assert rows["1005"]["verdict"] == "kept"
    assert dropped == []
    assert rows["1005"]["reads"] == "500"
    assert rows["1005"]["shown_in"] == "broad.kraken2.report.txt"
    assert float(rows["1005"]["duplication"]) == 2.0
    assert rows["1005"]["libraries_judged"] == "2"
    assert rows["1005"]["libraries_passing"] == "1"


def test_evidence_split_over_two_libraries_does_not_add_up(tmp_path, run_script):
    """Breadth in one library and low duplication in another are two different
    showings, not one: the taxon has to pass both tests in the same library."""
    few = write_report(tmp_path / "few.kraken2.report.txt", [
        ("99.00", 10000, 0, 900000, 9000, "R", 1, "root"),
        ("1.00", 100, 100, 10, 5, "S", 1006, "Split evidence"),
    ])
    piled = write_report(tmp_path / "piled.kraken2.report.txt", [
        ("99.00", 10000, 0, 900000, 9000, "R", 1, "root"),
        ("5.00", 500, 500, 50000, 20, "S", 1006, "Split evidence"),
    ])

    rows, dropped = run_reports(run_script, tmp_path, [few, piled])
    assert rows["1006"]["verdict"] == "high_duplication"
    assert dropped == ["1006"]


SMALL_REFERENCE_INSPECT = [
    ("100.00", 2000000, 0, "R", 1, "root"),
    ("0.04", 881, 881, "S", 2001, "Small virus"),
    ("0.01", 60, 60, "S", 2002, "Barcode only"),
    ("0.05", 1000, 1000, "S", 2003, "Single locus"),
    ("0.50", 10000, 10000, "S", 2004, "Related strain"),
]


def small_reference_report(tmp_path):
    return write_report(tmp_path / "S1.kraken2.report.txt", [
        ("99.00", 100000, 0, 900000, 9000, "R", 1, "root"),
        # A 2.5 kb genome: 877 of its 881 minimizers, each hit 559 times.
        ("13.00", 13751, 13751, 490243, 877, "S", 2001, "Small virus"),
        # A marker fragment covered end to end by 55 minimizers.
        ("3.00", 3000, 3000, 27500, 55, "S", 2002, "Barcode only"),
        # A tenth of a 1000-minimizer reference, re-hit 500 times.
        ("0.50", 500, 500, 50000, 100, "S", 2003, "Single locus"),
        # A tenth of a 10,000-minimizer reference: 1000 distinct, each hit 5,000
        # times. 258 are needed at 10% coverage.
        ("50.00", 50000, 50000, 5000000, 1000, "S", 2004, "Related strain"),
    ])


def test_breadth_is_coverage_and_distinct_minimizers_together(tmp_path, run_script):
    """A reference too short to hold --duplication-min-distinct minimizers could
    never show breadth, so a small virus sequenced deep was dropped however
    completely it was covered. The number needed now falls with coverage, from
    1000 at 1% to 100 at half the reference. A marker fragment (55 distinct) and
    a partly covered locus (100 at 10%) still fail; and once breadth is shown
    depth cannot take it away, so there is no limit to exceed."""
    rows, dropped = run_reports(
        run_script, tmp_path, [small_reference_report(tmp_path)], SMALL_REFERENCE_INSPECT,
        "--duplication-coverage", 0.01, "--duplication-min-distinct", 1000,
    )
    assert rows["2001"]["verdict"] == "kept"
    assert rows["2001"]["duplication_limit"] == "inf"
    assert rows["2002"]["verdict"] == "high_duplication"
    assert float(rows["2002"]["duplication_limit"]) == 100.0
    assert rows["2003"]["verdict"] == "high_duplication"
    assert float(rows["2003"]["duplication_limit"]) == 100.0
    assert rows["2004"]["verdict"] == "kept"
    assert float(rows["2004"]["duplication"]) == 5000.0
    assert sorted(dropped) == ["2002", "2003"]


def test_the_small_reference_route_can_be_switched_off(tmp_path, run_script):
    rows, dropped = run_reports(
        run_script, tmp_path, [small_reference_report(tmp_path)], SMALL_REFERENCE_INSPECT,
        "--duplication-coverage", 0.01, "--duplication-covered-fraction", 0,
    )
    # 877 distinct is under the genome-scale 1000 it now needs at any coverage.
    assert rows["2001"]["verdict"] == "high_duplication"
    assert rows["2004"]["verdict"] == "kept"
    assert sorted(dropped) == ["2001", "2002", "2003"]
