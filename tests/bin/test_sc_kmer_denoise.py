"""bin/sc_kmer_denoise.py: barcode-level k-mer correlation (SAHMI's single-cell denoising)."""

import csv
import random

import pytest

KMER_LEN = 8
READ_LEN = 30
KMERS_PER_READ = READ_LEN - KMER_LEN + 1
BARCODES = [f"CELL{i}" for i in range(1, 6)]


def random_sequence(rng):
    return "".join(rng.choice("ACGT") for _ in range(READ_LEN))


def write_inputs(tmp_path):
    """Taxon 100 scales: barcode i holds i DIFFERENT reads, so its distinct k-mers
    rise with its total. Taxon 200 saturates: barcode i holds i copies of ONE
    read, so the total rises and the distinct count never moves."""
    rng = random.Random(7)
    real_reads = [random_sequence(rng) for _ in BARCODES]
    ambient_read = random_sequence(rng)

    kraken, fastq = [], []
    serial = 0
    for index, barcode in enumerate(BARCODES, start=1):
        for taxid, sequences in ((100, real_reads[:index]), (200, [ambient_read] * index)):
            for sequence in sequences:
                serial += 1
                read_id = f"r{serial}|CB:{barcode}|UB:UMI{serial}"
                kraken.append(f"C\t{read_id}\t{taxid}\t{READ_LEN}\t{taxid}:{KMERS_PER_READ}\n")
                fastq.append(f"@{read_id}\n{sequence}\n+\n{'I' * READ_LEN}\n")

    reads = tmp_path / "sc1.kraken2.output.txt"
    reads.write_text("".join(kraken), encoding="utf-8")
    fq = tmp_path / "sc1.fastq"
    fq.write_text("".join(fastq), encoding="utf-8")
    return reads, fq


def run_denoise(run_script, tmp_path, adjust):
    reads, fq = write_inputs(tmp_path)
    result = run_script(
        "sc_kmer_denoise.py",
        "--reads", reads,
        "--fastq", fq,
        "--sample", "sc1",
        "--evidence", tmp_path / "evidence.tsv",
        "--drop-list", tmp_path / "drop.txt",
        "--mqc", tmp_path / "sc_kmer_mqc.tsv",
        "--kmer-len", KMER_LEN,
        "--adjust", adjust,
    )
    assert result.returncode == 0, result.stderr
    return result


@pytest.mark.parametrize(
    "adjust, named, not_named",
    [("holm", "Holm-adjusted", "BH-adjusted"), ("bh", "BH-adjusted", "Holm-adjusted")],
)
def test_mqc_header_names_the_correction_used(tmp_path, run_script, adjust, named, not_named):
    """The MultiQC section must describe the multiple-testing correction that was
    actually applied, not a fixed one."""
    run_denoise(run_script, tmp_path, adjust)

    text = (tmp_path / "sc_kmer_mqc.tsv").read_text(encoding="utf-8")
    header = "\n".join(line for line in text.splitlines() if line.startswith("#"))
    assert named in header
    assert not_named not in header
    data = [line for line in text.splitlines() if not line.startswith("#")]
    assert data == ["Sample\tkept\tno_barcode_correlation", "sc1\t1\t1"]


def test_scaling_taxon_kept_and_saturating_taxon_dropped(tmp_path, run_script):
    """A taxon whose distinct k-mers rise with its total across barcodes is kept;
    one whose total rises while its distinct k-mers stay flat (ambient /
    single-locus signature) is dropped as saturated."""
    run_denoise(run_script, tmp_path, "holm")

    with open(tmp_path / "evidence.tsv", encoding="utf-8", newline="") as handle:
        evidence = {row["taxid"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert evidence["100"]["verdict"] == "kept"
    assert evidence["100"]["barcodes"] == "5"
    assert float(evidence["100"]["rho_kmers_distinct"]) == 1.0
    assert evidence["200"]["verdict"] == "saturated_distinct"
    assert (tmp_path / "drop.txt").read_text(encoding="utf-8").split() == ["200"]


def write_library(tmp_path, taxa):
    """`taxa` is {taxid: [molecules of barcode 1, of barcode 2, ...]}, a molecule
    being (sequence, UMI, PCR copies). Every copy is one read of the library."""
    kraken, fastq = [], []
    serial = 0
    for taxid, per_barcode in taxa.items():
        for index, molecules in enumerate(per_barcode, start=1):
            for sequence, umi, copies in molecules:
                for _copy in range(copies):
                    serial += 1
                    read_id = f"r{serial}|CB:CELL{index}|UB:{umi}"
                    kraken.append(f"C\t{read_id}\t{taxid}\t{READ_LEN}\t{taxid}:{KMERS_PER_READ}\n")
                    fastq.append(f"@{read_id}\n{sequence}\n+\n{'I' * READ_LEN}\n")
    reads = tmp_path / "lib.kraken2.output.txt"
    reads.write_text("".join(kraken), encoding="utf-8")
    fq = tmp_path / "lib.fastq"
    fq.write_text("".join(fastq), encoding="utf-8")
    return reads, fq


def denoise_library(run_script, tmp_path, taxa, *extra):
    reads, fq = write_library(tmp_path, taxa)
    result = run_script(
        "sc_kmer_denoise.py",
        "--reads", reads,
        "--fastq", fq,
        "--sample", "lib",
        "--evidence", tmp_path / "evidence.tsv",
        "--drop-list", tmp_path / "drop.txt",
        "--kmer-len", KMER_LEN,
        *extra,
    )
    assert result.returncode == 0, result.stderr
    with open(tmp_path / "evidence.tsv", encoding="utf-8", newline="") as handle:
        verdicts = {row["taxid"]: row["verdict"] for row in csv.DictReader(handle, delimiter="\t")}
    return verdicts, (tmp_path / "drop.txt").read_text(encoding="utf-8").split(), result.stderr


def scaling(rng, barcodes):
    """Barcode i holds i different molecules: total and distinct k-mers rise together."""
    return [[(random_sequence(rng), f"U{i}_{j}", 1) for j in range(i)] for i in range(1, barcodes + 1)]


@pytest.mark.parametrize("adjust, verdict_on_five", [("holm", "too_few_barcodes"), ("bh", "kept")])
def test_taxon_is_not_dropped_by_a_test_it_could_not_have_passed(tmp_path, run_script, adjust, verdict_on_five):
    """A perfect correlation over n barcodes is scored at p = 2/n!. Where that,
    adjusted over the taxa tested, is above the threshold, the taxon could not
    have passed: it is kept as `too_few_barcodes`, not put on the drop list. A
    taxon on enough barcodes that fails is still dropped."""
    rng = random.Random(11)
    # Nine barcodes, totals 2..10 reads, distinct sequences alternating 2 and 3:
    # enough barcodes to be judged, and the distinct count does not follow.
    flat = []
    for index in range(1, 10):
        distinct = [random_sequence(rng) for _ in range(2 + index % 2)]
        flat.append([(distinct[j % len(distinct)], f"F{index}_{j}", 1) for j in range(index + 1)])
    taxa = {
        100: scaling(rng, 5),   # 2/5! = 0.0167: x4 under Holm fails, x5/2 under BH passes
        200: scaling(rng, 9),   # 2/9! passes either adjustment
        300: flat,
        400: scaling(rng, 4),   # 2/4! = 0.083 cannot pass even alone
        500: scaling(rng, 4),
    }
    verdicts, dropped, stderr = denoise_library(run_script, tmp_path, taxa, "--adjust", adjust)

    assert verdicts["200"] == "kept"
    assert verdicts["300"] == "no_barcode_correlation"
    assert verdicts["400"] == verdicts["500"] == "too_few_barcodes"
    assert verdicts["100"] == verdict_on_five
    assert dropped == ["300"]
    too_few = sum(1 for verdict in verdicts.values() if verdict == "too_few_barcodes")
    assert f"{too_few} on too few barcodes" in stderr


def test_pcr_copies_of_one_molecule_are_not_saturation(tmp_path, run_script):
    """One molecule per cell with several PCR copies (same barcode, same UMI) is
    one observation: its copies must not raise the total k-mers against the
    distinct ones and fail the taxon as `saturated_distinct`. --no-umi-dedup
    counts every read again."""
    rng = random.Random(13)
    taxa = {
        # Barcode i: one molecule, i copies.
        300: [[(random_sequence(rng), "UMI", copies)] for copies in range(1, 6)],
        # Barcode i: i molecules, three copies each. Scales with or without the copies.
        100: [[(sequence, umi, 3) for sequence, umi, _ in molecules] for molecules in scaling(rng, 5)],
    }
    verdicts, dropped, stderr = denoise_library(run_script, tmp_path, taxa)
    assert verdicts.get("100") == "kept"
    assert "300" not in verdicts  # nothing varied once deduplicated: not tested, as before for a constant total
    assert dropped == []
    assert "40 read(s) skipped as copies of a counted UMI" in stderr

    verdicts, dropped, _stderr = denoise_library(run_script, tmp_path, taxa, "--no-umi-dedup")
    assert verdicts["300"] == "saturated_distinct"
    assert dropped == ["300"]
