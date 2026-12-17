#!/usr/bin/env python3
"""
rpm_total.py -- taxon counts as reads per million of the whole library.

Every abundance the pipeline reports is a share of something smaller than the
library. Bracken's `_frac` is a share of the reads Bracken kept, and the
filtered tables renormalise over the taxa that survived. In host RNA-seq, where
the host is 99% of the library or more, those denominators hide the scale
entirely: one read in a library left with a hundred classified reads is 1%.

This writes the same table with every count divided by the sample's trimmed
read total (fastp's after-filtering reads, from read_accounting.tsv) and
multiplied by a million: RPM of the library, the unit clinical metagenomics
reports (e.g. the MetaMIC pipeline; Brincus et al., Neuromuscul Disord 2026).
It is a unit, not a filter: nothing is dropped, and the matrix-specific RPM
cut-offs that clinical studies validate are calibrated for their own assays.

Both layouts the pipeline writes are read: Bracken's combined table (`<s>_num`
counts) and combine_kreports' (`<s>_all` clade counts, so an internal node's
RPM includes its descendants', as its count does). Both count a read pair once,
and fastp's total counts both mates, so the pipeline runs them with
`--fragments` (conf/modules.config): for a paired library the unit is pairs per
million pairs. Without it, every paired-end value was half what it should be.

PRISM's reads matrix is the third layout (`--sample-columns`: one bare column
per sample), and its authors scale it by the host instead of the library:
confirmed reads per million human reads (Sirajee et al., STAR Protoc 2026).
`--column host_removed_reads --fragments` gives that unit. PRISM counts each
read ID once, so a read pair counts once, and `--fragments` divides the host
reads by the accounting's `per_fragment` to count pairs too. Only
`trimmed_reads` falls back to `raw_reads`. A sample with no host count gets
NA, because the size of its library is not a host count.
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from filter_abundance import ANNOTATION_COLUMNS, count_columns, read_table, to_float


def read_library_sizes(path, column, fragments=False):
    """{sample: denominator} from read_accounting.tsv.

    `trimmed_reads` falls back to raw reads when trimming is absent; no other
    column falls back. With `fragments`, the count is divided by the sample's
    `per_fragment` (2 for paired-end), for a table that counts a pair once.
    """
    sizes = {}
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample = (row.get("sample") or "").strip()
            if not sample:
                continue
            total = to_float(row.get(column))
            if not total and column == "trimmed_reads":
                total = to_float(row.get("raw_reads"))
            if fragments:
                total /= to_float(row.get("per_fragment")) or 1.0
            if total > 0:
                sizes[sample] = total
    return sizes


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--table", required=True, help="combined Bracken or Kraken2 table (filtered or not)")
    parser.add_argument("--accounting", required=True, help="read_accounting.tsv")
    parser.add_argument("--column", default="trimmed_reads",
                        help="read_accounting column holding the library size (default: trimmed_reads)")
    parser.add_argument("--sample-columns", action="store_true",
                        help="every column but the name and taxid is one sample's count, headed by the "
                             "sample's name (PRISM's reads matrix)")
    parser.add_argument("--fragments", action="store_true",
                        help="the table counts a read pair once: divide the denominator by the "
                             "accounting's per_fragment")
    parser.add_argument("--suffix", default="rpm", help="output columns are <sample>_<suffix> (default: rpm)")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    _comments, _header_line, header, rows = read_table(args.table)
    sizes = read_library_sizes(args.accounting, args.column, args.fragments)
    if args.sample_columns:
        cols = [i for i, h in enumerate(header) if h.strip().lower() not in ANNOTATION_COLUMNS]
    else:
        cols = count_columns(header)
    if not cols:
        sys.exit(f"[rpm_total] {args.table} has no per-sample count columns"
                 f"{'.' if args.sample_columns else ' (*_num or *_all).'}")

    # The name, taxid and rank columns are carried as they are, and each
    # sample's count column becomes <sample>_<suffix>; fractions and cohort
    # totals are left out. A sample missing from the accounting table gets NA
    # rather than a made-up denominator.
    annotation = [i for i, h in enumerate(header)
                  if h.strip().lower() in ("name", "taxid", "taxonomy_id", "taxonomy_lvl", "lvl_type")]
    samples = {}
    for col in cols:
        name = header[col].strip()
        for suffix in () if args.sample_columns else ("_num", "_all"):
            if name.endswith(suffix):
                name = name[: -len(suffix)]
                break
        samples[col] = name
    missing = sorted(name for name in samples.values() if name not in sizes)
    if missing:
        print(f"[rpm_total] no {args.column} for {len(missing)} sample(s), written as NA: {', '.join(missing[:5])}",
              file=sys.stderr)

    with open(args.output, "w", encoding="utf-8") as handle:
        columns = [header[i].strip() for i in annotation] + [f"{samples[c]}_{args.suffix}" for c in cols]
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            values = []
            for col in cols:
                size = sizes.get(samples[col])
                count = to_float(row[col]) if col < len(row) else 0.0
                rpm = count * 1e6 / size if size else None
                # `{:.6g}` writes a million and above as 1e+06.
                values.append("NA" if rpm is None else f"{rpm:.6g}" if rpm < 999999.5 else f"{rpm:.0f}")
            handle.write("\t".join([row[i] if i < len(row) else "" for i in annotation] + values) + "\n")

    unit = f"{args.column} / per_fragment" if args.fragments else args.column
    print(f"[rpm_total] {len(rows)} taxa x {len(cols)} sample(s) written as reads per million of {unit}.",
          file=sys.stderr)


if __name__ == "__main__":
    main()
