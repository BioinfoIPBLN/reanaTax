"""bin/sc_ambient.py: cell association of a taxon against the empty-droplet pool."""

import csv


def write_solo(tmp_path, cells, empty):
    """A Solo.out tree: `cells` called barcodes and `empty` further raw barcodes,
    every one with a host UMI so that the empty ones qualify as empty droplets."""
    root = tmp_path / "Solo.out"
    raw, filtered = root / "Gene" / "raw", root / "Gene" / "filtered"
    raw.mkdir(parents=True)
    filtered.mkdir(parents=True)
    barcodes = cells + empty
    filtered.joinpath("barcodes.tsv").write_text("".join(f"{b}\n" for b in cells), encoding="utf-8")
    raw.joinpath("barcodes.tsv").write_text("".join(f"{b}\n" for b in barcodes), encoding="utf-8")
    lines = ["%%MatrixMarket matrix coordinate integer general", f"1 {len(barcodes)} {len(barcodes)}"]
    lines += [f"1 {column} {100 if column <= len(cells) else 3}" for column in range(1, len(barcodes) + 1)]
    raw.joinpath("matrix.mtx").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return root


def write_cell_taxa(tmp_path, carriers):
    """`carriers` is {taxid: [barcodes]}; every listed barcode carries 5 UMIs."""
    path = tmp_path / "lib.cell_taxa.tsv"
    lines = ["sample\tbarcode\ttaxid\trank\tname\tcount"]
    for taxid, barcodes in carriers.items():
        lines += [f"lib\t{barcode}\t{taxid}\tS\tTaxon {taxid}\t5" for barcode in barcodes]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def read_verdicts(tmp_path):
    with open(tmp_path / "lib.sc_ambient.tsv", encoding="utf-8", newline="") as handle:
        return {row["taxid"]: row for row in csv.DictReader(handle, delimiter="\t")}


def test_infinite_ratio_needs_significance_to_be_cell_associated(tmp_path, run_script):
    """A taxon seen in no empty droplet has an infinite prevalence ratio. With 5
    positive cells of 50 and 5 empty droplets that is what chance gives (Fisher
    p = 0.61), so it is `ambient_undecided`; with all 50 cells positive it is
    significant and `cell_associated`."""
    cells = [f"CELL{i}" for i in range(50)]
    empty = [f"EMPTY{i}" for i in range(5)]
    solo = write_solo(tmp_path, cells, empty)
    cell_taxa = write_cell_taxa(tmp_path, {"100": cells[:5], "200": cells})

    result = run_script("sc_ambient.py", "--matrix", solo, "--cell-taxa", cell_taxa, "--sample", "lib",
                        "--drop-ambient", "--prefix", "lib", cwd=tmp_path)
    assert result.returncode == 0, result.stderr

    verdicts = read_verdicts(tmp_path)
    assert verdicts["100"]["prevalence_ratio"] == verdicts["200"]["prevalence_ratio"] == "inf"
    assert float(verdicts["100"]["q"]) > 0.05
    assert verdicts["100"]["verdict"] == "ambient_undecided"
    assert verdicts["200"]["verdict"] == "cell_associated"
    assert (tmp_path / "lib.sc_ambient_drop.txt").read_text(encoding="utf-8").split() == ["100"]


def test_no_taxon_to_annotate_is_an_empty_result_not_a_failure(tmp_path, run_script):
    """No taxon in enough droplets is a valid result: exit 0 with header-only
    tables, so that one such library does not end a cohort run."""
    cells = [f"CELL{i}" for i in range(10)]
    solo = write_solo(tmp_path, cells, [f"EMPTY{i}" for i in range(5)])
    cell_taxa = write_cell_taxa(tmp_path, {"100": cells[:2]})

    result = run_script("sc_ambient.py", "--matrix", solo, "--cell-taxa", cell_taxa, "--sample", "lib",
                        "--prefix", "lib", cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert "Nothing to annotate" in result.stderr
    table = (tmp_path / "lib.sc_ambient.tsv").read_text(encoding="utf-8").splitlines()
    assert len(table) == 1 and table[0].split("\t")[-1] == "verdict"
    assert (tmp_path / "lib_sc_ambient_mqc.tsv").read_text(encoding="utf-8").splitlines()[-1] == "lib\t0\t0\t0"


def test_missing_raw_matrix_is_still_an_error(tmp_path, run_script):
    """Bad input keeps its non-zero exit: without raw/ there are no empty droplets to compare with."""
    solo = tmp_path / "Solo.out"
    filtered = solo / "Gene" / "filtered"
    filtered.mkdir(parents=True)
    filtered.joinpath("barcodes.tsv").write_text("CELL0\n", encoding="utf-8")
    cell_taxa = write_cell_taxa(tmp_path, {"100": ["CELL0"]})

    result = run_script("sc_ambient.py", "--matrix", solo, "--cell-taxa", cell_taxa, "--prefix", "lib", cwd=tmp_path)
    assert result.returncode != 0
    assert "raw" in result.stderr
