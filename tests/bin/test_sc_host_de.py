"""bin/sc_host_de.py: host genes in cells carrying a taxon against bystander cells of the same type."""

import csv

BARCODES = [f"BC{i}" for i in range(1, 9)]
INFECTED = BARCODES[:4]


def write_inputs(tmp_path, infected=INFECTED):
    """An 8-cell, 3-gene matrix; `infected` cells carry taxon 851 and express G1 higher."""
    matrix = tmp_path / "filtered"
    matrix.mkdir()
    matrix.joinpath("barcodes.tsv").write_text("".join(f"{b}\n" for b in BARCODES), encoding="utf-8")
    matrix.joinpath("features.tsv").write_text(
        "".join(f"ENSG{i}\tG{i}\tGene Expression\n" for i in (1, 2, 3)), encoding="utf-8")
    entries = []
    for column, barcode in enumerate(BARCODES, start=1):
        entries += [f"1 {column} {40 if barcode in INFECTED else 5}", f"2 {column} 20", f"3 {column} {column}"]
    matrix.joinpath("matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n"
        f"3 {len(BARCODES)} {len(entries)}\n" + "\n".join(entries) + "\n", encoding="utf-8")

    cell_taxa = tmp_path / "libA.cell_taxa.tsv"
    cell_taxa.write_text(
        "sample\tbarcode\ttaxid\trank\tname\tcount\n"
        + "".join(f"libA\t{b}\t851\tS\tFusobacterium nucleatum\t5\n" for b in infected), encoding="utf-8")
    return matrix, cell_taxa


def write_cells(tmp_path, header, rows):
    path = tmp_path / "cells.tsv"
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(row) + "\n" for row in rows), encoding="utf-8")
    return path


def run_host_de(run_script, tmp_path, cells, **inputs):
    matrix, cell_taxa = write_inputs(tmp_path, **inputs)
    return run_script("sc_host_de.py", "--matrix", matrix, "--cell-taxa", cell_taxa, "--sample", "libA",
                      "--cells", cells, "--min-cells", "2", "--prefix", "libA", cwd=tmp_path)


def groups_cell_types(tmp_path):
    with open(tmp_path / "libA.sc_host_de_groups.tsv", encoding="utf-8", newline="") as handle:
        return {row["cell_type"] for row in csv.DictReader(handle, delimiter="\t")}


def test_cell_types_come_from_the_library_being_processed(tmp_path, run_script):
    """10x barcodes repeat across libraries. With the library named in a column
    sc_enrichment.py also accepts (`sample_id`), the cells of libA must get
    libA's cell types, not those of the library listed last."""
    rows = [(b, "libA", "Tcell") for b in BARCODES] + [(b, "libB", "Epithelial") for b in BARCODES]
    cells = write_cells(tmp_path, ("barcode", "sample_id", "cell_type"), rows)

    result = run_host_de(run_script, tmp_path, cells)
    assert result.returncode == 0, result.stderr
    assert groups_cell_types(tmp_path) == {"Tcell"}


def test_barcode_with_two_cell_types_in_one_library_is_refused(tmp_path, run_script):
    rows = [(b, "libA", "Tcell") for b in BARCODES] + [("BC1", "libA", "Epithelial")]
    cells = write_cells(tmp_path, ("barcode", "sample", "cell_type"), rows)

    result = run_host_de(run_script, tmp_path, cells)
    assert result.returncode != 0
    assert "BC1" in result.stderr and "more than one cell type" in result.stderr


def test_repeated_barcodes_without_a_library_column_are_refused(tmp_path, run_script):
    """Without a library column the rows of several libraries cannot be told apart."""
    rows = [(b, "Tcell") for b in BARCODES] + [(b, "Epithelial") for b in BARCODES]
    cells = write_cells(tmp_path, ("barcode", "cell_type"), rows)

    result = run_host_de(run_script, tmp_path, cells)
    assert result.returncode != 0
    assert "no library column" in result.stderr


def test_repeated_row_with_the_same_cell_type_is_accepted(tmp_path, run_script):
    rows = [(b, "libA", "Tcell") for b in BARCODES] + [("BC1", "libA", "Tcell")]
    cells = write_cells(tmp_path, ("barcode", "sample", "cell_type"), rows)

    result = run_host_de(run_script, tmp_path, cells)
    assert result.returncode == 0, result.stderr
    assert groups_cell_types(tmp_path) == {"Tcell"}


def assert_header_only_outputs(tmp_path):
    de = (tmp_path / "libA.sc_host_de.tsv").read_text(encoding="utf-8").splitlines()
    assert len(de) == 1 and de[0].split("\t")[:2] == ["taxid", "taxon"]
    groups = (tmp_path / "libA.sc_host_de_groups.tsv").read_text(encoding="utf-8").splitlines()
    assert len(groups) == 1 and groups[0].startswith("taxid\t")
    assert (tmp_path / "libA_sc_host_de_mqc.tsv").exists()


def test_library_without_infected_cells_is_an_empty_result_not_a_failure(tmp_path, run_script):
    """No cell carrying a taxon is a valid result: exit 0 with header-only tables,
    so that one such library does not end a cohort run."""
    cells = write_cells(tmp_path, ("barcode", "sample", "cell_type"), [(b, "libA", "Tcell") for b in BARCODES])

    result = run_host_de(run_script, tmp_path, cells, infected=[])
    assert result.returncode == 0, result.stderr
    assert "not tested: no cell carries any taxon" in result.stderr
    assert_header_only_outputs(tmp_path)


def test_library_the_annotations_do_not_cover_is_an_empty_result(tmp_path, run_script):
    """A library with no row in the annotations (a negative control) has nothing to
    test; it must not be tested pooled, and must not fail."""
    cells = write_cells(tmp_path, ("barcode", "sample", "cell_type"), [(b, "libB", "Tcell") for b in BARCODES])

    result = run_host_de(run_script, tmp_path, cells)
    assert result.returncode == 0, result.stderr
    assert "names no cell of sample libA" in result.stderr
    assert_header_only_outputs(tmp_path)


def test_annotations_without_a_cell_type_column_are_still_an_error(tmp_path, run_script):
    cells = write_cells(tmp_path, ("barcode", "sample"), [(b, "libA") for b in BARCODES])

    result = run_host_de(run_script, tmp_path, cells)
    assert result.returncode != 0
    assert "no cell-type column" in result.stderr
