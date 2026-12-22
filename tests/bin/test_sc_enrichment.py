"""bin/sc_enrichment.py and bin/sc_plate_matrix.py: the cells the enrichment test counts."""

import csv


def read_rows(path):
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, header, rows):
    path.write_text("\n".join("\t".join(str(f) for f in row) for row in [header] + rows) + "\n", encoding="utf-8")


def plate(tmp_path):
    """One patient, 10 type-A and 10 type-B cells sequenced, half of each
    infected: no enrichment. The metadata also lists 30 type-A wells that were
    never sequenced."""
    cells = [(f"A{i}", "P1", "A") for i in range(10)] + [(f"B{i}", "P1", "B") for i in range(10)]
    never = [(f"X{i}", "P1", "A") for i in range(30)]
    write_tsv(tmp_path / "cells.tsv", ["barcode", "sample", "cell_type"], cells + never)
    infected = [f"A{i}" for i in range(5)] + [f"B{i}" for i in range(5)]
    write_tsv(
        tmp_path / "counts.tsv",
        ["sample", "barcode", "taxid", "rank", "name", "count"],
        [["P1", cell, "851", "S", "Fusobacterium nucleatum", 20] for cell in infected],
    )
    write_tsv(tmp_path / "processed.tsv", ["sample", "barcode"], [["P1", cell] for cell, _s, _t in cells])


def run_enrichment(run_script, tmp_path, *extra):
    return run_script(
        "sc_enrichment.py",
        "--counts", tmp_path / "counts.tsv",
        "--cells", tmp_path / "cells.tsv",
        "--enrichment", tmp_path / "enrichment.tsv",
        *extra,
        cwd=tmp_path,
    )


def test_without_the_processed_list_every_metadata_row_is_a_cell(tmp_path, run_script):
    """The 30 wells never sequenced count as uninfected type-A cells, and type B
    looks enriched: 5 infected where 10 x 10/50 = 2 were expected."""
    plate(tmp_path)

    result = run_enrichment(run_script, tmp_path)

    assert result.returncode == 0, result.stderr
    by_type = {row["cell_type"]: row for row in read_rows(tmp_path / "enrichment.tsv")}
    assert by_type["B"]["expected_cells"] == "2.000"


def test_cells_never_processed_are_left_out_of_the_test(tmp_path, run_script):
    """With --processed the sample is the 20 cells that were sequenced: 5
    infected of 10 in each type, as expected, and no enrichment."""
    plate(tmp_path)

    result = run_enrichment(run_script, tmp_path, "--processed", tmp_path / "processed.tsv")

    assert result.returncode == 0, result.stderr
    by_type = {row["cell_type"]: row for row in read_rows(tmp_path / "enrichment.tsv")}
    assert by_type["B"]["expected_cells"] == "5.000"
    assert by_type["B"]["log2fc"] == "0.0000"
    assert by_type["A"]["expected_cells"] == "5.000"
    assert "30 of 50 cell(s) in --cells were not processed" in result.stderr


def test_a_processed_list_matching_no_cell_stops_the_run(tmp_path, run_script):
    """A list that shares no cell with --cells is a naming mismatch, and going
    on would test nothing."""
    plate(tmp_path)
    write_tsv(tmp_path / "processed.tsv", ["sample", "barcode"], [["P9", "A0"], ["P9", "B0"]])

    result = run_enrichment(run_script, tmp_path, "--processed", tmp_path / "processed.tsv")

    assert result.returncode != 0
    assert "--processed" in result.stderr and "matches" in result.stderr


def kraken_report(path, rows):
    """A Kraken2 report: percent, clade reads, own reads, rank, taxid, name."""
    path.write_text(
        "".join(f"  1.00\t{reads}\t{reads}\t{rank}\t{taxid}\t{name}\n" for rank, taxid, name, reads in rows),
        encoding="utf-8",
    )


def test_the_plate_matrix_lists_the_cells_it_processed(tmp_path, run_script):
    """Every cell with a Kraken2 report and a metadata row is listed with its
    patient, whether or not a taxon reached --min-reads in it. A metadata row
    without a report was not sequenced, or left the run before Kraken2, and is
    not listed."""
    reports = tmp_path / "reports"
    reports.mkdir()
    kraken_report(reports / "C1.kraken2.report.txt", [("S", "851", "Fusobacterium nucleatum", 50)])
    kraken_report(reports / "C2.kraken2.report.txt", [("S", "851", "Fusobacterium nucleatum", 3)])
    write_tsv(
        tmp_path / "cells.tsv",
        ["cell", "patient", "cell_type"],
        [["C1", "P1", "A"], ["C2", "P1", "B"], ["C3", "P1", "B"]],
    )

    result = run_script(
        "sc_plate_matrix.py",
        "--reports", reports / "C1.kraken2.report.txt", reports / "C2.kraken2.report.txt",
        "--metadata", tmp_path / "cells.tsv",
        "--min-reads", 10,
        "--prefix", "plate",
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    assert read_rows(tmp_path / "plate.cells_processed.tsv") == [
        {"sample": "P1", "barcode": "C1"},
        {"sample": "P1", "barcode": "C2"},
    ]
    assert [row["barcode"] for row in read_rows(tmp_path / "plate.cell_taxa.tsv")] == ["C1"]
