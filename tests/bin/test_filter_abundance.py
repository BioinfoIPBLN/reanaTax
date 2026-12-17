"""bin/filter_abundance.py: drop-list application and renormalisation of a combined Bracken table."""

import csv

import pytest

HEADER = ["name", "taxonomy_id", "taxonomy_lvl", "S1_num", "S1_frac", "S2_num", "S2_frac"]
ROWS = [
    ["Homo sapiens", "9606", "S", "500", "0.5", "100", "0.1"],
    ["Alpha bacterium", "1001", "S", "300", "0.3", "450", "0.45"],
    ["Beta bacterium", "1002", "S", "100", "0.1", "300", "0.3"],
    ["Gamma bacterium", "1003", "S", "100", "0.1", "150", "0.15"],
]


def test_drop_lists_remove_taxa_and_renormalise_fractions(tmp_path, run_script):
    """Taxa named in any drop list (taken as a union) leave the table, and every
    `_frac` column is rescaled to sum to 1 over the surviving rows, so abundances
    are fractions of what is left; `_num` counts are untouched."""
    table = tmp_path / "bracken_combined.tsv"
    table.write_text("\n".join("\t".join(row) for row in [HEADER] + ROWS) + "\n", encoding="utf-8")
    host_list = tmp_path / "host.txt"
    host_list.write_text("# host taxon\n9606\n", encoding="utf-8")
    minimizer_list = tmp_path / "minimizer_drop.txt"
    minimizer_list.write_text("1003\n", encoding="utf-8")

    result = run_script(
        "filter_abundance.py",
        "--input", table,
        "--output", tmp_path / "filtered.tsv",
        "--removed", tmp_path / "removed.tsv",
        "--drop-taxids", host_list, minimizer_list,
        "--min-rel-abundance", 0.001,
    )

    assert result.returncode == 0, result.stderr
    with open(tmp_path / "filtered.tsv", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == HEADER
        kept = {row["taxonomy_id"]: row for row in reader}
    assert set(kept) == {"1001", "1002"}
    assert float(kept["1001"]["S1_frac"]) == pytest.approx(0.75)
    assert float(kept["1002"]["S1_frac"]) == pytest.approx(0.25)
    assert float(kept["1001"]["S2_frac"]) == pytest.approx(0.6)
    assert float(kept["1002"]["S2_frac"]) == pytest.approx(0.4)
    for column in ("S1_frac", "S2_frac"):
        assert sum(float(row[column]) for row in kept.values()) == pytest.approx(1.0)
    assert (kept["1001"]["S1_num"], kept["1001"]["S2_num"]) == ("300", "450")
    assert (kept["1002"]["S1_num"], kept["1002"]["S2_num"]) == ("100", "300")

    with open(tmp_path / "removed.tsv", encoding="utf-8", newline="") as handle:
        removed = {row["taxonomy_id"] for row in csv.DictReader(handle, delimiter="\t")}
    assert removed == {"9606", "1003"}


def test_missing_drop_list_is_an_error(tmp_path, run_script):
    """A drop list that is not there stops the run instead of filtering nothing."""
    table = tmp_path / "bracken_combined.tsv"
    table.write_text("\n".join("\t".join(row) for row in [HEADER] + ROWS) + "\n", encoding="utf-8")

    result = run_script(
        "filter_abundance.py",
        "--input", table,
        "--output", tmp_path / "filtered.tsv",
        "--drop-taxids", tmp_path / "no_such_list.txt",
    )

    assert result.returncode != 0
    assert "no_such_list.txt" in result.stderr
    assert not (tmp_path / "filtered.tsv").exists()


def test_fractions_keep_one_denominator_across_passes(tmp_path, run_script):
    """The thresholds remove rows without rescaling, and a second pass on the
    filtered table (as the PRISM and gene-diversity filters run) rescales against
    the first pass's denominator rather than re-summing what the thresholds left:
    a kept taxon's fraction is its reads over the sample's reads less the
    dropped ones, whichever pass dropped them."""
    header = ["name", "taxonomy_id", "taxonomy_lvl", "S1_num", "S1_frac"]
    rows = [
        ["Alpha bacterium", "1001", "S", "6000", "0.6"],
        ["Beta bacterium", "1002", "S", "3000", "0.3"],
        ["Sparse bacterium", "1003", "S", "5", "0.0005"],
        ["Gamma bacterium", "1004", "S", "995", "0.0995"],
    ]
    table = tmp_path / "bracken_combined.tsv"
    table.write_text("\n".join("\t".join(row) for row in [header] + rows) + "\n", encoding="utf-8")

    first = run_script(
        "filter_abundance.py",
        "--input", table,
        "--output", tmp_path / "pass1.tsv",
        "--min-rel-abundance", 0.001,
    )
    assert first.returncode == 0, first.stderr
    with open(tmp_path / "pass1.tsv", encoding="utf-8", newline="") as handle:
        pass1 = {row["taxonomy_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert set(pass1) == {"1001", "1002", "1004"}
    assert pass1["1001"]["S1_frac"] == "0.6"

    drop = tmp_path / "prism_drop.txt"
    drop.write_text("1004\n", encoding="utf-8")
    second = run_script(
        "filter_abundance.py",
        "--input", tmp_path / "pass1.tsv",
        "--output", tmp_path / "pass2.tsv",
        "--drop-taxids", drop,
        "--min-rel-abundance", 0,
    )
    assert second.returncode == 0, second.stderr
    with open(tmp_path / "pass2.tsv", encoding="utf-8", newline="") as handle:
        pass2 = {row["taxonomy_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    # 10,000 reads, 995 dropped: the sparse taxon's 5 stay in the denominator.
    assert float(pass2["1001"]["S1_frac"]) == pytest.approx(6000 / 9005)
    assert float(pass2["1002"]["S1_frac"]) == pytest.approx(3000 / 9005)


def write_kreport_table(path, samples, rows, total_reads):
    """A combine_kreports table: preamble, '#'-prefixed header, names indented two spaces a level."""
    header = ["perc", "tot_all", "tot_lvl"]
    for sample in samples:
        header += [f"{sample}_all", f"{sample}_lvl"]
    header += ["lvl_type", "taxid", "name"]
    lines = [f"#Number of Samples: {len(samples)}", f"#Total Number of Reads: {total_reads}"]
    lines += [f"#{sample}\t{sample}.kraken2.report.txt" for sample in samples]
    lines.append("#" + "\t".join(header))
    for depth, lvl_type, taxid, name, counts in rows:
        tot_all = sum(counts[sample][0] for sample in samples)
        tot_lvl = sum(counts[sample][1] for sample in samples)
        fields = [f"{100 * tot_all / total_reads:.4f}", str(tot_all), str(tot_lvl)]
        for sample in samples:
            fields += [str(counts[sample][0]), str(counts[sample][1])]
        fields += [lvl_type, taxid, "  " * depth + name]
        lines.append("\t".join(fields))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_kreport_table(path):
    """{taxid: {column: value}} from a combine_kreports table, header found as its last '#' line."""
    lines = [line.rstrip("\n") for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    leading = 0
    while lines[leading].startswith("#"):
        leading += 1
    header = lines[leading - 1].lstrip("#").split("\t")
    rows = [dict(zip(header, line.split("\t"))) for line in lines[leading:]]
    return {row["taxid"]: row for row in rows}


def test_dropped_rows_leave_the_rows_above_them_in_a_kraken2_table(tmp_path, run_script):
    """In a combine_kreports table a removed taxon's reads are taken out of every
    row above it, the root included, so a genus no longer counts a condemned
    species and the threshold divides by what is left. A sparse species that
    is under 1% of a host-swollen root clears 1% of the root without the host.
    The root is never removed, even when a list names it."""
    samples = ["S1", "S2"]
    rows = [
        (0, "U", "0", "unclassified", {"S1": (200, 200), "S2": (200, 200)}),
        (0, "R", "1", "root", {"S1": (1005, 0), "S2": (1000, 0)}),
        (1, "R1", "131567", "cellular organisms", {"S1": (1005, 0), "S2": (1000, 0)}),
        (2, "D", "2", "Bacteria", {"S1": (405, 0), "S2": (400, 0)}),
        (3, "G", "1000", "Alphagenus", {"S1": (405, 100), "S2": (400, 100)}),
        (4, "S", "1001", "Alphagenus verus", {"S1": (200, 200), "S2": (250, 250)}),
        (4, "S", "1002", "Alphagenus condemnatus", {"S1": (100, 100), "S2": (50, 50)}),
        (4, "S", "1003", "Alphagenus rarus", {"S1": (5, 5), "S2": (0, 0)}),
        (2, "D", "2759", "Eukaryota", {"S1": (600, 0), "S2": (600, 0)}),
        (3, "S", "7159", "Aedes aegypti", {"S1": (600, 600), "S2": (600, 600)}),
    ]
    table = tmp_path / "kraken2_combined_report.txt"
    write_kreport_table(table, samples, rows, total_reads=2405)
    drop = tmp_path / "drop.txt"
    drop.write_text("7159\n1002\n1\n", encoding="utf-8")

    result = run_script(
        "filter_abundance.py",
        "--input", table,
        "--output", tmp_path / "filtered.tsv",
        "--removed", tmp_path / "removed.tsv",
        "--drop-taxids", drop,
        "--min-rel-abundance", 0.01,
    )

    assert result.returncode == 0, result.stderr
    assert "the root and the unclassified row are not taxa" in result.stderr
    kept = read_kreport_table(tmp_path / "filtered.tsv")
    assert set(kept) == {"0", "1", "131567", "2", "1000", "1001", "1003"}
    # 1005 - 600 (host) - 100 (condemned) in S1, 1000 - 600 - 50 in S2.
    for taxid in ("1", "131567"):
        assert (kept[taxid]["S1_all"], kept[taxid]["S2_all"]) == ("305", "350")
    assert (kept["1000"]["S1_all"], kept["1000"]["S2_all"]) == ("305", "350")
    assert (kept["1000"]["S1_lvl"], kept["1000"]["S2_lvl"]) == ("100", "100")
    assert kept["1"]["tot_all"] == "655"
    assert float(kept["1"]["perc"]) == pytest.approx(100 * 655 / 2405, abs=1e-3)
    # Rows nothing was removed under are left as they were.
    assert kept["1001"]["S1_all"] == "200"
    assert kept["0"]["S1_all"] == "200"
    # 5 / 305 clears 1%; against the 1005 that still held the host it did not.
    assert kept["1003"]["S1_all"] == "5"
    assert (tmp_path / "filtered.tsv").read_text(encoding="utf-8").startswith("#Number of Samples: 2\n")

    removed = {}
    with open(tmp_path / "removed.tsv", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            removed[row["taxid"]] = row
    # The host and the condemned species, as they were; Eukaryota, emptied, by the threshold.
    assert set(removed) == {"7159", "1002", "2759"}
    assert removed["7159"]["S1_all"] == "600"
    assert removed["2759"]["S1_all"] == "0"


def test_a_flat_bracken_table_is_not_read_as_a_hierarchy(tmp_path, run_script):
    """Bracken's table has no lvl_type column: dropping a row changes no other row's counts."""
    table = tmp_path / "bracken_combined.tsv"
    table.write_text("\n".join("\t".join(row) for row in [HEADER] + ROWS) + "\n", encoding="utf-8")
    drop = tmp_path / "drop.txt"
    drop.write_text("9606\n", encoding="utf-8")

    result = run_script(
        "filter_abundance.py",
        "--input", table,
        "--output", tmp_path / "filtered.tsv",
        "--drop-taxids", drop,
        "--min-rel-abundance", 0,
    )

    assert result.returncode == 0, result.stderr
    with open(tmp_path / "filtered.tsv", encoding="utf-8", newline="") as handle:
        kept = {row["taxonomy_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert [kept[taxid]["S1_num"] for taxid in ("1001", "1002", "1003")] == ["300", "100", "100"]


def test_a_condemned_clade_row_keeps_what_survives_beneath_it(tmp_path, run_script):
    """A drop list condemns the reads assigned to a taxon, not its row. An evidence
    filter can list a domain, family or genus whose species pass on their own (a
    large clade covers little of its reference): the row then stays, holding what
    survives beneath it, and only its own reads leave it and the rows above.
    Removing the row took the Viruses line out of a table that kept every virus.
    A listed clade with nothing kept beneath it goes whole, as before."""
    samples = ["S1", "S2"]
    rows = [
        (0, "U", "0", "unclassified", {"S1": (200, 200), "S2": (200, 200)}),
        (0, "R", "1", "root", {"S1": (1000, 0), "S2": (1000, 0)}),
        (1, "D", "10239", "Viruses", {"S1": (500, 20), "S2": (400, 10)}),
        (2, "F", "11270", "Rhabdoviridae", {"S1": (480, 30), "S2": (390, 40)}),
        (3, "S", "11276", "Vesicular stomatitis virus", {"S1": (450, 450), "S2": (350, 350)}),
        (1, "D", "2", "Bacteria", {"S1": (500, 0), "S2": (600, 0)}),
        (2, "G", "1000", "Alphagenus", {"S1": (300, 50), "S2": (300, 50)}),
        (3, "S", "1001", "Alphagenus condemnatus", {"S1": (250, 250), "S2": (250, 250)}),
        (2, "G", "2000", "Betagenus", {"S1": (200, 0), "S2": (300, 0)}),
        (3, "S", "2001", "Betagenus verus", {"S1": (200, 200), "S2": (300, 300)}),
    ]
    table = tmp_path / "kraken2_combined_report.txt"
    write_kreport_table(table, samples, rows, total_reads=2400)
    drop = tmp_path / "drop.txt"
    # Viruses and Rhabdoviridae condemned as clades, their species kept; a genus
    # condemned together with its only species.
    drop.write_text("10239\n11270\n1000\n1001\n", encoding="utf-8")

    result = run_script(
        "filter_abundance.py",
        "--input", table,
        "--output", tmp_path / "filtered.tsv",
        "--removed", tmp_path / "removed.tsv",
        "--drop-taxids", drop,
        "--min-rel-abundance", 0.001,
    )

    assert result.returncode == 0, result.stderr
    kept = read_kreport_table(tmp_path / "filtered.tsv")
    assert set(kept) == {"0", "1", "10239", "11270", "11276", "2", "2000", "2001"}
    # The species is untouched; the rows above it hold it and nothing else.
    assert (kept["11276"]["S1_all"], kept["11276"]["S2_all"]) == ("450", "350")
    for taxid in ("10239", "11270"):
        assert (kept[taxid]["S1_all"], kept[taxid]["S2_all"]) == ("450", "350")
        assert (kept[taxid]["S1_lvl"], kept[taxid]["S2_lvl"]) == ("0", "0")
        assert (kept[taxid]["tot_all"], kept[taxid]["tot_lvl"]) == ("800", "0")
    # Bacteria lost the condemned genus and its species: 500 - 300, 600 - 300.
    assert (kept["2"]["S1_all"], kept["2"]["S2_all"]) == ("200", "300")
    # Root: 1000 - (20 + 30) - 300 in S1, 1000 - (10 + 40) - 300 in S2.
    assert (kept["1"]["S1_all"], kept["1"]["S2_all"]) == ("650", "650")
    assert "2 condemned clade row(s) kept" in result.stderr

    with open(tmp_path / "removed.tsv", encoding="utf-8", newline="") as handle:
        removed = {row["taxid"] for row in csv.DictReader(handle, delimiter="\t")}
    assert removed == {"1000", "1001"}
