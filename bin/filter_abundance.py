#!/usr/bin/env python3
"""
filter_abundance.py -- drop taxa that never reach a meaningful abundance.

The single filter that every low-biomass microbiome study applies and that costs
nothing to run: keep a taxon only if its relative abundance exceeds a threshold
in at least N samples (Monteleone et al. 2026 use >0.1% in >=1 sample). Without
it, the long tail of one-read hits - reagent contamination, database artefacts,
mis-assigned host reads - dominates any distance metric, and a taxon seen once at
0.001% carries the same weight in a Bray-Curtis matrix as a real signal.

This is deliberately NOT a contamination caller. It has no negative controls and
no concentration data, so it cannot tell a reagent contaminant from a rare real
organism; it only removes taxa that are too sparse for any downstream statistic
to say anything about. Taxa it drops are written out, not silently discarded.

Handles both table layouts this pipeline produces:
  * Bracken combined  - `name  taxonomy_id  taxonomy_lvl  <s>_num  <s>_frac ...`
  * Kraken2 combined  - `#perc  tot_all  tot_lvl  <s>_all  <s>_lvl  lvl_type  taxid  name`
"""
import argparse
import os
import re
import sys


def read_table(path):
    """Return (comment_lines, header_line, header_fields, rows).

    combine_kreports writes a two-line preamble, then one `#<sample>\t<file>`
    legend line per sample, then a header that is itself '#'-prefixed. The
    legend lines carry tabs too, so the header is identified as the LAST leading
    '#' line rather than the first one holding a tab. Bracken's combined table
    has no '#' lines at all and its header is simply the first line.
    """
    with open(path, encoding="utf-8") as handle:
        lines = [line.rstrip("\r\n") for line in handle if line.strip()]
    if not lines:
        raise SystemExit(f"filter_abundance: {path} is empty")

    leading = 0
    while leading < len(lines) and lines[leading].startswith("#"):
        leading += 1

    if leading:
        comments = lines[: leading - 1]
        header_line = lines[leading - 1]
        header = header_line.lstrip("#").split("\t")
    else:
        comments = []
        header_line = lines[0]
        header = header_line.split("\t")

    rows = [line.split("\t") for line in lines[max(leading, 1) :]]
    return comments, header_line, header, rows


# Columns that look like per-sample values by their suffix but are not:
# Bracken's rank column is `taxonomy_lvl`, and combine_kreports' cross-sample
# columns are `perc`/`tot_*`. Counting any of them would let a taxon pass on a
# number that is not a sample.
ANNOTATION_COLUMNS = {
    "name",
    "taxid",
    "taxonomy_id",
    "taxonomy_lvl",
    "lvl_type",
    "perc",
    "tot_all",
    "tot_frac",
    "tot_lvl",
}


def value_columns(header):
    """Column indices holding a per-sample abundance, and whether they are
    already fractions.

    Bracken publishes `<s>_num` and `<s>_frac` side by side, so the fractions
    are taken directly. combine_kreports publishes `<s>_all` (reads anywhere in
    the clade) and `<s>_lvl` (reads at exactly this rank); both are counts, and
    `_all` is the one that means abundance - `_lvl` is zero for every internal
    node, so filtering on it would drop every taxon above species.
    """

    def candidates(suffixes):
        return [
            i
            for i, h in enumerate(header)
            if h.strip().lower() not in ANNOTATION_COLUMNS and any(h.strip().endswith(s) for s in suffixes)
        ]

    frac = candidates(("_frac",))
    if frac:
        return frac, True
    return candidates(("_num", "_all")), False


def count_columns(header):
    """Per-sample COUNT columns, whichever layout the table is in.

    Separate from value_columns() on purpose. Bracken publishes `_num` and
    `_frac` side by side and value_columns() prefers the fractions, so the
    read floor cannot piggyback on it - the floor needs reads, and asking a
    fraction how many reads it represents is meaningless.
    """
    return [
        i
        for i, h in enumerate(header)
        if h.strip().lower() not in ANNOTATION_COLUMNS
        and any(h.strip().endswith(suffix) for suffix in ("_num", "_all"))
    ]


def column_totals(header, rows, cols):
    """Per-sample denominators for count columns.

    A Bracken table is flat - one rank, every read counted once - so the column
    sums to the sample total. A combine_kreports table is a hierarchy, where
    every read is counted again at each of its ancestors, so the column sum is
    several times the sample total. There the root row's clade count is used
    instead, which is the classified-read total, less any reads drop_taxa()
    removed, and so matches the denominator behind Bracken's `_frac`.
    """
    lvl_type = next((i for i, h in enumerate(header) if h.strip().lower() == "lvl_type"), None)
    if lvl_type is None:
        return {col: sum(to_float(row[col]) for row in rows if col < len(row)) or 1.0 for col in cols}

    root = next(
        (row for row in rows if lvl_type < len(row) and row[lvl_type].strip().upper() == "R"),
        None,
    )
    totals = {}
    for col in cols:
        if root is not None and col < len(root):
            totals[col] = to_float(root[col]) or 1.0
        else:
            totals[col] = max((to_float(row[col]) for row in rows if col < len(row)), default=0.0) or 1.0
    return totals


def fraction_state(header, rows):
    """What each `<s>_frac` column was computed against, read back from the table.

    One entry per fraction column: (its index, the index of the `<s>_num` beside
    it or None, the denominator its values imply, the reads and the share the
    column holds now). The denominator is sum(_num) / sum(_frac) over the rows
    holding at least 0.1% - their fractions carry the most significant digits,
    Bracken printing five decimals - or over every row when none does. Taken
    before anything is removed, for rescale_fractions().
    """
    index = {h.strip(): i for i, h in enumerate(header)}
    state = []
    for column, field in enumerate(header):
        name = field.strip()
        if name.lower() in ANNOTATION_COLUMNS or not name.endswith("_frac"):
            continue
        counts = index.get(name[: -len("_frac")] + "_num")
        cells = [(to_float(row[counts]) if counts is not None and counts < len(row) else 0.0,
                  to_float(row[column]) if column < len(row) else 0.0) for row in rows]
        basis = [cell for cell in cells if cell[1] >= 1e-3] or cells
        reads, share = sum(cell[0] for cell in basis), sum(cell[1] for cell in basis)
        denominator = reads / share if counts is not None and reads > 0 and share > 0 else None
        state.append((column, counts, denominator,
                      sum(cell[0] for cell in cells), sum(cell[1] for cell in cells)))
    return state


def rescale_fractions(state, rows):
    """Recompute the `_frac` columns once rows or cells have been removed.

    Each count is divided by the denominator the table was read with, less the
    reads removed since. The denominator is carried, not re-summed from the
    surviving rows, because after the abundance thresholds the rows no longer
    add up to the sample: a later pass that re-summed them - the PRISM and
    gene-diversity filters run on the filtered table - rescaled every fraction
    by whatever the thresholds had removed, and only when its own drop list
    happened to match something, so whether a table summed to 1 depended on
    which filter had last removed a taxon. A `_frac` column without counts
    beside it is divided by the share it kept.
    """
    for column, counts, denominator, reads_before, share_before in state:
        if denominator is not None:
            reads_after = sum(to_float(row[counts]) for row in rows if counts < len(row))
            remaining = denominator - (reads_before - reads_after)
            if remaining <= 0:
                continue
            for row in rows:
                if max(column, counts) < len(row):
                    row[column] = f"{to_float(row[counts]) / remaining:.10g}"
        elif share_before > 0:
            kept = 1.0 - (share_before - sum(to_float(row[column]) for row in rows if column < len(row)))
            if kept <= 0 or kept >= 1:
                continue
            for row in rows:
                if column < len(row):
                    row[column] = f"{to_float(row[column]) / kept:.10g}"


def taxid_column(header):
    """Bracken calls it `taxonomy_id`, combine_kreports calls it `taxid`."""
    for name in ("taxonomy_id", "taxid"):
        for i, h in enumerate(header):
            if h.strip().lower() == name:
                return i
    return None


def header_index(header, name):
    return next((i for i, h in enumerate(header) if h.strip().lower() == name), None)


def clade_parents(header, rows):
    """The row above each row in the taxonomy, or None for a flat table.

    combine_kreports writes the taxonomy depth first and indents each name two
    spaces a level, as Kraken2's report does, so a row's parent is the nearest
    row above it with a shallower indent. A Bracken table has no `lvl_type`
    column and is flat.

    This holds only for a table that still has every row combine_kreports
    wrote. Once rows are gone, a row whose parent was removed sits under
    whatever shallower row happens to precede it, which can be its parent's
    sibling, and nothing in the table tells the two apart. A table that has been
    filtered once must not be filtered again; start from the unfiltered
    combine_kreports table.
    """
    name = header_index(header, "name")
    if header_index(header, "lvl_type") is None or name is None:
        return None
    parents, stack = [], []
    for index, row in enumerate(rows):
        field = row[name] if name < len(row) else ""
        depth = len(field) - len(field.lstrip(" "))
        while stack and stack[-1][0] >= depth:
            stack.pop()
        parents.append(stack[-1][1] if stack else None)
        stack.append((depth, index))
    return parents


def format_like(value, original):
    """`value` written with as many decimals as `original` had."""
    decimals = len(original.strip().split(".")[1]) if "." in original else 0
    return f"{value:.{decimals}f}"


def subtract_from_ancestors(header, rows, parents, removed, emptied=frozenset()):
    """Take the reads of the removed rows out of every kept row above them.

    `emptied` rows are condemned too but stay, because something beneath them
    was kept: they lose their own `<s>_lvl` reads, from themselves and from
    every row above, and go on holding what survives beneath them.

    In a combine_kreports table each row's `<s>_all` counts its whole clade, so
    removing a species row left its genus, family and root still counting its
    reads: a genus whose only species the drop lists condemned kept the
    condemned reads, and the threshold divided by a root that still held the
    host carry-over. Each removed row takes away its own `<s>_lvl` reads (the
    reads assigned to exactly that taxon), from each row above it. A removed
    row's kept descendants are not removed, so their reads stay in the rows
    above, and a clade removed whole takes its whole count away. `tot_all`
    follows the per-sample columns and `perc` is scaled with `tot_all`.
    """
    pairs = []
    for column, field in enumerate(header):
        name = field.strip()
        if name.lower() not in ANNOTATION_COLUMNS and name.endswith("_all"):
            lvl = header_index(header, (name[: -len("_all")] + "_lvl").lower())
            if lvl is not None:
                pairs.append((column, lvl))
    tot_all, tot_lvl, perc = (header_index(header, name) for name in ("tot_all", "tot_lvl", "perc"))
    if tot_all is not None and tot_lvl is not None:
        pairs.append((tot_all, tot_lvl))
    if not pairs:
        return

    # Rows are written parent first, so walking them backwards reaches every
    # child before its parent: below[i] ends as the reads removed under row i,
    # and row i's own reads too when it is removed itself.
    below = [None] * len(rows)
    for index in range(len(rows) - 1, -1, -1):
        row = rows[index]
        if index in removed or index in emptied:
            own = [to_float(row[lvl]) if lvl < len(row) else 0.0 for _all, lvl in pairs]
            below[index] = own if below[index] is None else [a + b for a, b in zip(below[index], own)]
        parent = parents[index]
        if parent is not None and below[index] is not None:
            below[parent] = below[index] if below[parent] is None else [a + b for a, b in zip(below[parent], below[index])]

    for index, row in enumerate(rows):
        if index in removed or below[index] is None or not any(below[index]):
            continue
        old_total = to_float(row[tot_all]) if tot_all is not None and tot_all < len(row) else 0.0
        for (column, _lvl), reads in zip(pairs, below[index]):
            if column < len(row) and reads:
                row[column] = format_like(max(to_float(row[column]) - reads, 0.0), row[column])
        if index in emptied:
            for _all, lvl in pairs:
                if lvl < len(row):
                    row[lvl] = format_like(0.0, row[lvl])
        if perc is not None and tot_all is not None and max(perc, tot_all) < len(row) and old_total > 0:
            row[perc] = format_like(to_float(row[perc]) * to_float(row[tot_all]) / old_total, row[perc])


def drop_taxa(header, rows, taxids):
    """Split out the rows belonging to one taxon.

    Host carry-over is the reason this exists: reads the depletion step missed
    are still classified, and while they sit in the table every microbial
    abundance is a fraction of host + microbes rather than of microbes. Removing
    the row and letting the fractions be recomputed against the remaining total
    is exact for a Bracken table, which is flat and holds each read once.

    A combine_kreports table is a hierarchy: the taxon's own rows go, and their
    reads are taken out of every row above them (subtract_from_ancestors), so a
    genus no longer counts the condemned species under it and the root, which
    column_totals() divides by, no longer counts the removed reads. The
    vectors_v2 gates score this table, so it cannot be left as a report whose
    sums are known to be off. The root and the unclassified row are never
    removed: they are not taxa, and the root is the denominator.

    What a list condemns is the reads assigned to a taxon, not its row. The
    taxonomy lists (host clade, non-microbial, environmental) name every taxon
    of a clade, so the clade goes whole. The evidence lists (minimizer, shuffle,
    host k-mer) judge each row on its own, and a domain, family or genus can
    fail where its species pass: a clade covers little of its own reference, so
    it is held to the flat duplication limit. Such a row stays while anything
    beneath it does, without the reads assigned exactly to it. Removing it
    took the Viruses row (42.8 M reads) and Rhabdoviridae out of a table that
    kept their species, and with them every genus the vectors_v2 gates score
    for a species named at genus.
    """
    column = taxid_column(header)
    if column is None:
        print("[filter_abundance] no taxid column; --drop-taxid/--drop-taxids ignored.", file=sys.stderr)
        return rows, []

    parents = clade_parents(header, rows)
    lvl_type = header_index(header, "lvl_type")
    wanted = {str(taxid).strip() for taxid in taxids}
    dropped, removed, spared = [], set(), []
    for index, row in enumerate(rows):
        listed = column < len(row) and row[column].strip() in wanted
        if listed and parents is not None and lvl_type < len(row) and row[lvl_type].strip().upper() in ("R", "U"):
            spared.append(row[column].strip())
            listed = False
        if listed:
            removed.add(index)
            dropped.append(row)
    if spared:
        print(f"[filter_abundance] the drop lists name {', '.join(sorted(set(spared)))}: the root and the "
              "unclassified row are not taxa and stay.", file=sys.stderr)
    emptied = set()
    if parents is not None and removed:
        # Rows are parent first, so walking backwards settles every child before
        # its parent: a listed row survives when something beneath it does.
        survivor_below = [False] * len(rows)
        for index in range(len(rows) - 1, -1, -1):
            if index in removed and survivor_below[index]:
                removed.discard(index)
                emptied.add(index)
            if index not in removed and parents[index] is not None:
                survivor_below[parents[index]] = True
        if emptied:
            dropped = [row for index, row in enumerate(rows) if index in removed]
            print(f"[filter_abundance] {len(emptied)} condemned clade row(s) kept without their own reads: "
                  "taxa beneath them survive.", file=sys.stderr)
        subtract_from_ancestors(header, rows, parents, removed, emptied)
    kept = [row for index, row in enumerate(rows) if index not in removed]
    return kept, dropped


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def main():
    parser = argparse.ArgumentParser(description="Abundance/prevalence filter for combined taxonomic tables.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--removed", help="write the dropped rows here, for the record")
    parser.add_argument("--min-rel-abundance", type=float, default=0.001,
                        help="relative abundance a taxon must exceed (0.001 = 0.1%%)")
    parser.add_argument("--min-samples", type=int, default=1,
                        help="in at least this many samples")
    parser.add_argument("--min-reads", type=float, default=0,
                        help="AND at least this many reads summed across samples. A relative "
                             "threshold alone is cleared by a handful of reads once host "
                             "depletion has removed 99%% of the library, which is exactly the "
                             "regime where 0.1%% of the microbial fraction is three reads on one "
                             "conserved locus. 0 disables.")
    parser.add_argument("--drop-taxid", type=int,
                        help="remove this taxon (typically the host) and renormalise the "
                             "fraction columns, so abundances are fractions of what is left")
    parser.add_argument("--drop-taxids", nargs="+", default=[],
                        help="one or more files of taxids to remove, one per line - the lists "
                             "bin/minimizer_filter.py and bin/host_kmer_filter.py write. Several "
                             "are taken as a union: each condemns a taxon for its own reason, and "
                             "surviving one test is no argument against the other.")
    parser.add_argument("--virus-taxids", nargs="*", default=[],
                        help="files of virus taxids (the descendants of Viruses, 10239, in the "
                             "reports) that --virus-min-rel-abundance applies to instead of "
                             "--min-rel-abundance")
    parser.add_argument("--virus-min-rel-abundance", type=float, default=None,
                        help="relative abundance a VIRUS must exceed. A virus genome is a few "
                             "kilobases against a bacterium's megabases, so at the same load it "
                             "draws a small fraction of the reads, and a floor set for cellular "
                             "organisms removes it. 0 exempts viruses; unset keeps one floor.")
    args = parser.parse_args()

    comments, header_line, header, rows = read_table(args.input)
    fractions = fraction_state(header, rows)
    dropped_host = []
    # The host taxon and anything the minimizer evidence condemned are removed
    # together: both are "this is not part of the microbial profile", and both
    # want the fraction columns renormalised against what survives.
    drop = set()
    if args.drop_taxid is not None:
        drop.add(str(args.drop_taxid))
    for path in args.drop_taxids:
        # A list that is not there is an error, not an empty list: a mistyped
        # path would otherwise turn the filter into a silent no-op.
        if not os.path.isfile(path):
            sys.exit(f"[filter_abundance] --drop-taxids: '{path}' does not exist.")
        with open(path, encoding="utf-8") as handle:
            drop.update(line.strip() for line in handle if line.strip() and not line.startswith("#"))
    if drop:
        rows, dropped_host = drop_taxa(header, rows, drop)

    viruses = set()
    if args.virus_min_rel_abundance is not None:
        for path in args.virus_taxids:
            with open(path, encoding="utf-8") as handle:
                viruses.update(line.strip() for line in handle if line.strip() and not line.startswith("#"))
    taxid_col = taxid_column(header)
    cols, already_frac = value_columns(header)
    if not cols:
        raise SystemExit(f"filter_abundance: no per-sample columns found in {args.input}")

    # Counts have to be turned into per-sample relative abundances first, or the
    # threshold would mean something different in every column.
    totals = {} if already_frac else column_totals(header, rows, cols)

    # The dropped taxa are not part of the microbial profile, so their reads
    # leave the denominator and the fractions are recomputed; see
    # rescale_fractions(). Count columns need no rescaling: they are turned into
    # fractions above, against a total that already excludes the dropped rows.
    #
    # The abundance thresholds below do NOT rescale. A taxon they remove is too
    # sparse to keep, not shown to be absent, so its reads stay in the
    # denominator: a filtered column sums to less than 1 by the share of the
    # taxa below the thresholds, and a kept taxon's fraction does not grow
    # because its neighbours were sparse.
    if dropped_host and already_frac:
        rescale_fractions(fractions, rows)

    # An absolute floor alongside the relative one, applied as AND. Every
    # careful reanalysis in this area imposes one: Gihawi et al. (mBio 2023)
    # filter to genus counts >= 10 "on the assumption that smaller values
    # likely represent noise or contamination", and PRISM will not even attempt
    # confirmation below 10 reads. The reason is that the relative threshold is
    # computed against the MICROBIAL total, and after host depletion has removed
    # 99% of the library that total is small - Salzberg's TCGA reanalysis left a
    # median of 2.6M non-host reads, 0.48% of the library - so 0.1% of it can be
    # three reads on one conserved locus.
    #
    # Only meaningful on a count table; a MetaPhlAn-style fraction table has no
    # reads to floor, and the threshold is skipped rather than misapplied.
    count_cols = count_columns(header)
    read_floor = args.min_reads if (args.min_reads > 0 and count_cols) else 0
    if args.min_reads > 0 and not count_cols:
        print("[filter_abundance] --min-reads ignored: no count columns in this table "
              "(a MetaPhlAn-style profile carries fractions only).", file=sys.stderr)

    # Bracken prints `_frac` to five decimals, so 20 reads of 10 million are
    # `0.00000`: a taxon that is there, written as one that is not. With
    # --virus-min-rel-abundance 0 the test is "any at all", and such a virus
    # failed it unless a drop list had happened to rewrite the column at full
    # precision. A printed zero beside a positive count is read from the count.
    beside = {column: (counts, denominator) for column, counts, denominator, _r, _s in fractions
              if counts is not None}

    kept, dropped, below_floor = [], [], 0
    for row in rows:
        floor = args.min_rel_abundance
        if viruses and taxid_col is not None and taxid_col < len(row) and row[taxid_col].strip() in viruses:
            floor = args.virus_min_rel_abundance
        hits = 0
        for col in cols:
            if col >= len(row):
                continue
            value = to_float(row[col])
            rel = value if already_frac else value / totals[col]
            if already_frac and value == 0 and col in beside:
                counts, denominator = beside[col]
                reads = to_float(row[counts]) if counts < len(row) else 0.0
                if reads > 0:
                    rel = reads / denominator if denominator else sys.float_info.min
            if rel > floor:
                hits += 1
        total_reads = sum(to_float(row[col]) for col in count_cols if col < len(row))
        passes = hits >= args.min_samples
        if passes and read_floor and total_reads < read_floor:
            passes = False
            below_floor += 1
        (kept if passes else dropped).append(row)

    with open(args.output, "w", encoding="utf-8") as handle:
        for line in comments:
            handle.write(line + "\n")
        # Re-emit the header exactly as it came in, '#' and all: downstream
        # readers of a combine_kreports table expect it.
        handle.write(header_line + "\n")
        for row in kept:
            handle.write("\t".join(row) + "\n")

    if args.removed:
        with open(args.removed, "w", encoding="utf-8") as handle:
            handle.write("\t".join(header) + "\n")
            for row in dropped + dropped_host:
                handle.write("\t".join(row) + "\n")

    if dropped_host:
        print(
            f"[filter_abundance] removed {len(drop)} taxon/taxa "
            f"({len(dropped_host)} row(s)) and renormalised.",
            file=sys.stderr,
        )
    unit = "fraction" if already_frac else "count"
    print(
        f"[filter_abundance] {args.input}: kept {len(kept)}/{len(rows)} taxa "
        f"(> {args.min_rel_abundance:.4g} relative abundance in >= {args.min_samples} sample(s)"
        + (f", and >= {read_floor:g} reads total" if read_floor else "")
        + f"; {len(cols)} {unit} column(s)); dropped {len(dropped)}"
        + (f", of which {below_floor} for the read floor alone" if read_floor else "") + ".",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
