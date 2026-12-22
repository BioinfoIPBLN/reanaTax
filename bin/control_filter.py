#!/usr/bin/env python3
"""
control_filter.py -- what a negative control can and cannot tell you.

Every other filter in this pipeline reaches a verdict about a TAXON: minimizer
breadth, host k-mer share, shuffled-read chance, decontam's prevalence score.
All of them are global - the taxon is real, or it is not - and that is exactly
the shape of answer this dataset cannot use.

The failure that motivated this was CSI-Microbes (Robinson et al. 2024): a
plexWell plate where 124 wells were deliberately infected with Fusobacterium
nucleatum and 34 were not. Fusobacterium appears in 13 of the 34, at 1-78 reads.
Those are false positives, and they are false positives made of PERFECTLY GOOD
Fusobacterium reads - index hopping, well-to-well carryover, ambient template on
a shared plate. There is nothing wrong with the reads. There is only something
wrong with the well they are in.

That rules out two whole families of filter at once:

  * Anything judging read quality or evidence breadth. A hopped read has the
    same minimizers as the read it hopped from. Measured on this plate, the
    distinct-minimizers-per-read ratio that Kraken2's manual and the
    exploreMetaTax app both recommend has AUC 0.415 - it ranks the false
    positives ABOVE the true positives, because the ratio is inversely tied to
    read count and every false positive sits at 1-78 reads.

  * Anything reaching a single verdict per taxon, decontam's prevalence method
    included. Fusobacterium is in 6 of the 12 blanks AND is the organism the
    experiment is about. A per-taxon call has to either delete it (recall 62.9%
    -> 0%) or spare it (specificity unchanged at 61.8%). Both are wrong, and no
    threshold escapes it, because the taxon is genuinely present in both places.

What works is a PER-SAMPLE test with an external reference level. A control
library measures how much of each taxon arrives without a sample: reagent
contamination, ambient template, and - on a plate - the hopping rate. A taxon in
a real library is kept only where it clears that level by a stated margin, and
zeroed where it does not. The same taxon can be signal in one library and
carryover in the next, which is the thing a global drop list cannot express and
the whole reason this exists.

Measured on that plate, against the mean control level with a 50x margin:
specificity 61.8% -> 100%, recall 62.9% -> 48.4%, balanced accuracy 62.3% ->
74.2%, and 87% of background reads gone. That recall cost is real and it is not
an artefact of the threshold: the wells it gives up are wells whose entire
Fusobacterium evidence is a handful of reads, indistinguishable by construction
from the carryover in the well next to it. The filter does not resolve that
ambiguity. It declines to call it.

Levels are compared as counts per million CLASSIFIED reads, never as raw reads.
Depth normalisation is the single largest improvement available on that plate -
reads-per-million reaches 73.5% specificity at full recall where raw reads
reaches 61.8% - and without it the threshold means a different thing in every
library.

A share is only a fair yardstick between libraries of like depth, though, and a
blank is often not one. Two things follow, and both were measured on the
benchmark cohorts that carry blanks:

  * A taxon holding a tenth of a blank has a bar of ten tenths of the library,
    which no count can clear. In the blanks that are as deep as the samples that
    is the honest answer - the blank is made of the same thing as the sample.
    In a blank of two thousand reads beside libraries of six hundred thousand it
    is not: an Anopheles 16S cohort lost Thorsellia, 17 million reads and the
    genus the mosquito is known for, to seven blanks holding 1,300-2,500 reads
    of it each, and another lost the genus its paper reports first to one blank
    of 769 reads. A blank that shallow is what a few hundred hopped reads look
    like, and it carries the composition of the plate around it. So where the
    typical library is more than --depth-allowance times as deep as the
    controls, the bar stops rising at that depth: a deeper library needs
    --ratio times the reads the controls would hold there, not a share no
    library can reach. Where the controls are within that allowance of the
    typical library nothing changes, and a library much deeper than its
    neighbours is judged on share like the rest - its contaminants scale with
    it, as the plate showed.

  * On a Kraken2 report every row counts its whole clade, so `Bacteria` holds
    all of a bacterial blank and could never be ten times it: the row was zeroed
    in 131 of 133 libraries of one cohort while the species beneath it kept
    their reads. A row is still judged on its clade - that is the best-powered
    measurement of it - but the verdict now falls on the reads assigned to that
    row itself. Where a row above clears the controls in that library they are
    counted there, as reads of that clade that cannot be placed lower: a genus
    that is twenty times the blanks stays so when none of its thirty species
    is, one by one. Where no row above passes they leave every row above, and
    each row goes on counting what survives beneath it.

--genus-gate is for the one case the per-row test cannot see. Each row is
compared with the controls' level of that row alone, and a database that splits
one organism over several species labels then lets a sibling through: on the
December run of that plate the genus Fusobacterium failed in the uninfected
wells, as it should, while a Fusobacterium species the blanks happened not to
hold passed in one of them on 35 reads against a floor of one. With the gate a
row below a genus is kept in a library only where the genus clears the controls
there as well. It is off by default because it costs the opposite case: a real
pathogen whose genus is in the blank as another species, at a level the
library's genus does not clear, is removed with it. A flat table has no genus
rows, so the run on the Kraken2 report writes the failing cells (--gate-out) and
the run on the Bracken table takes them (--gate-cells).

--prevalence answers a different and much cruder question, for the cohorts that
have no controls at all: is this taxon in EVERY library? A reagent contaminant
introduced at extraction is; a biological signal usually is not. On the same
plate, dropping taxa present in all 180 libraries removes 87 taxa and 77.5% of
all microbial reads without touching Fusobacterium.

That is a large effect from a crude rule, and the rule is only sound where a
universally present taxon CANNOT be real. It is wrong for a mono-culture, wrong
for a dominant gut commensal, wrong for anything where one organism is expected
everywhere. It is off by default and it says what it removed.

Neither test replaces --decontam. decontam is given an external measurement of
the KIT and answers "is this taxon reagent"; this is given control LIBRARIES and
answers "is there more of this taxon here than arrives on its own". Where both
are available, run both.
"""
import argparse
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from filter_abundance import (
    clade_parents, column_totals, format_like, fraction_state, header_index, read_table,
    rescale_fractions, taxid_column, to_float,
)

# Per-sample column suffixes across the two combined layouts this pipeline
# produces. `_num`/`_all` carry the counts; `_frac`/`_lvl` travel with them and
# have to be zeroed in step or the table would contradict itself.
COUNT_SUFFIXES = ("_num", "_all")
COMPANION_SUFFIXES = ("_frac", "_lvl")
ANNOTATION = {
    "name", "taxid", "taxonomy_id", "taxonomy_lvl", "lvl_type",
    "perc", "tot_all", "tot_frac", "tot_lvl",
}


def sample_columns(header):
    """{sample: {'count': i, 'companion': [j, ...]}} keyed by column suffix.

    A sample owns more than one column - Bracken publishes `_num` beside
    `_frac`, combine_kreports `_all` beside `_lvl` - and a cell is only zeroed
    coherently if all of them go together.
    """
    samples = {}
    for index, field in enumerate(header):
        name = field.strip()
        if name.lower() in ANNOTATION:
            continue
        for suffix in COUNT_SUFFIXES:
            if name.endswith(suffix):
                samples.setdefault(name[: -len(suffix)], {})["count"] = index
                break
        else:
            for suffix in COMPANION_SUFFIXES:
                if name.endswith(suffix):
                    entry = samples.setdefault(name[: -len(suffix)], {})
                    entry.setdefault("companion", []).append(index)
                    break
    return {
        name: {"count": entry["count"], "companion": entry.get("companion", [])}
        for name, entry in samples.items()
        if "count" in entry
    }


def read_controls(value, known):
    """Control sample IDs, from a comma-separated list or a file of one per line.

    Every ID has to match a column, and an ID that matches nothing is fatal
    rather than ignored: a typo'd control name would silently turn the filter
    into a no-op on a cohort that has fewer controls than the user believes, and
    that is worse than not running it.
    """
    if os.path.exists(value):
        with open(value, encoding="utf-8") as handle:
            wanted = [line.strip() for line in handle if line.strip() and not line.startswith("#")]
    else:
        wanted = [entry.strip() for entry in value.split(",") if entry.strip()]

    missing = [entry for entry in wanted if entry not in known]
    if missing:
        raise SystemExit(
            "control_filter: no column for control sample(s) "
            + ", ".join(missing)
            + ". The table holds: "
            + ", ".join(sorted(known))
        )
    if not wanted:
        raise SystemExit("control_filter: --controls named no samples.")
    return wanted


LEVELS = {"mean": statistics.fmean, "median": statistics.median, "max": max}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", required=True, help="combined Bracken or Kraken2 table")
    parser.add_argument("--output", required=True, help="the same table with failing cells zeroed")
    parser.add_argument("--evidence", required=True, help="per-taxon evidence table to write")
    parser.add_argument("--drop-list", required=True,
                        help="taxids condemned in EVERY real sample, for the abundance filter")
    parser.add_argument("--drop-cells",
                        help="taxid<TAB>sample for every cell zeroed, so the same verdict can be "
                             "applied to objects this script never sees - the cell-by-taxon "
                             "matrix above all, which is built from the per-read assignments "
                             "rather than from this table and would otherwise keep every cell "
                             "the cohort tables just lost")
    parser.add_argument("--mqc", help="MultiQC custom-content section to write")
    parser.add_argument("--controls",
                        help="negative-control sample IDs: comma-separated, or a file of one "
                             "per line. Without this only --prevalence can run.")
    parser.add_argument("--absent-controls",
                        help="comma-separated negative controls that have no column here because "
                             "an earlier step left them out of this table (no classified reads, "
                             "or no taxon reaching Bracken's threshold). They are reported and "
                             "not scored. If no control in --controls is left, the table "
                             "passes through with no cell zeroed.")
    parser.add_argument("--ratio", type=float, default=10.0,
                        help="a taxon is kept in a sample only where it reaches this multiple "
                             "of its control level (counts per million classified reads)")
    parser.add_argument("--statistic", choices=sorted(LEVELS), default="mean",
                        help="which control level to compare against: mean (default), median, "
                             "or max. 'max' is the strict reading - clear the worst blank, not "
                             "the average one - and needs a smaller --ratio to do the same work.")
    parser.add_argument("--floor-reads", type=float, default=1,
                        help="the control level never falls below what this many reads in a "
                             "typical control library would be. A taxon absent from every "
                             "control has NOT been shown to be at zero - only below the "
                             "detection limit - and treating the two as the same lets any "
                             "taxon the blanks happened to miss clear any ratio on two reads. "
                             "0 disables, and restores that hole. A control with no more than "
                             "--ratio x this many classified reads (1 read if 0) is left out as too "
                             "shallow to measure a level.")
    parser.add_argument("--depth-allowance", type=float, default=10.0,
                        help="where the median real library is more than this many times as "
                             "deep as the controls, the bar is a share of the library only up to "
                             "that depth: a deeper library needs --ratio times the reads the "
                             "controls would hold there. Without it a taxon holding 1/--ratio of "
                             "a blank far shallower than the samples can pass in no library, "
                             "however many reads it has. 0 disables: share only.")
    parser.add_argument("--min-reads", type=float, default=2,
                        help="a cell also needs this many reads before the ratio is consulted. "
                             "A single read cannot clear any margin meaningfully, and a taxon "
                             "absent from every control has a level of zero, which the ratio "
                             "test alone would wave through on one read.")
    parser.add_argument("--genus-gate", action="store_true",
                        help="keep a row below a genus in a library only where the genus row "
                             "clears the controls there too. Closes the case of a sibling "
                             "species the blanks happened not to hold; removes a real organism "
                             "whose genus is at control level through another species. Needs "
                             "a Kraken2 report table; a genus --prevalence condemned, or one the "
                             "controls never judged, gates nothing.")
    parser.add_argument("--gate-out",
                        help="with --genus-gate: write taxid<TAB>sample for every row below a "
                             "genus that failed in that library, for --gate-cells")
    parser.add_argument("--gate-cells",
                        help="taxid<TAB>sample cells that fail whatever their own test says: the "
                             "--gate-out of the run on the Kraken2 report, for a Bracken table, "
                             "which has no genus rows. Applied only where this table has a "
                             "control to judge against.")
    parser.add_argument("--prevalence", type=float, default=0.0,
                        help="drop any taxon present in at least this FRACTION of all libraries "
                             "(1.0 = present in every one). 0 disables. Read the module "
                             "docstring before using it: it is only sound where a universally "
                             "present taxon cannot be real.")
    parser.add_argument("--prevalence-min-reads", type=float, default=1,
                        help="reads in a library for --prevalence to count it as present")
    args = parser.parse_args()

    absent = [entry.strip() for entry in (args.absent_controls or "").split(",") if entry.strip()]
    if not args.controls and not absent and args.prevalence <= 0:
        raise SystemExit(
            "control_filter: nothing to do - neither --controls nor --prevalence was given."
        )

    comments, header_line, header, rows = read_table(args.input)
    samples = sample_columns(header)
    if not samples:
        raise SystemExit(f"control_filter: no per-sample columns found in {args.input}")

    controls = read_controls(args.controls, samples) if args.controls else []
    real = [name for name in samples if name not in set(controls)]
    if args.controls and not real:
        raise SystemExit("control_filter: every sample was named as a control.")

    # Counts per million CLASSIFIED reads. column_totals() already knows the two
    # denominators apart: a Bracken table is flat and its column sums to the
    # sample total, a combine_kreports table is a hierarchy whose column sums to
    # several times it, so there the root row's clade count is used instead.
    count_cols = [entry["count"] for entry in samples.values()]
    totals = column_totals(header, rows, count_cols)

    # A control too shallow to measure anything is left out, as a control with
    # no classified reads already is upstream. Its detection limit is one read
    # over its own depth, so in a blank of a few classified reads one read is a
    # level of 100,000 CPM or more, and the floor below - one read in a control
    # of typical depth - rises the same way. At --ratio x --floor-reads
    # classified reads (10 by default) or fewer, --ratio times that is the
    # whole of a sample's classified reads, which no cell can exceed: the filter
    # zeroed every taxon in every library, more surely the cleaner the blank.
    # Such a blank says the background is low, not where it lies.
    shallow_limit = args.ratio * max(args.floor_reads, 1.0)
    shallow = [name for name in controls if totals[samples[name]["count"]] <= shallow_limit]
    controls = [name for name in controls if name not in shallow]

    def cpm(row, column):
        if column >= len(row):
            return 0.0
        return 1e6 * to_float(row[column]) / (totals[column] or 1.0)

    def reads(row, column):
        return to_float(row[column]) if column < len(row) else 0.0

    # One read in a control library of typical depth, in the same counts-per-
    # million the levels are measured in.
    control_depth = (
        statistics.fmean([totals[samples[name]["count"]] for name in controls]) if controls else 0.0
    )
    floor_cpm = (
        1e6 * args.floor_reads / control_depth if (controls and control_depth and args.floor_reads > 0) else 0.0
    )

    # Controls far shallower than the cohort are no yardstick for a share.
    # Beyond this depth the bar then stops rising with the library; where the
    # typical library is within the allowance there is no cap at all.
    depth_cap = None
    if args.depth_allowance > 0 and control_depth and real:
        typical = statistics.median([totals[samples[name]["count"]] for name in real])
        if typical > args.depth_allowance * control_depth:
            depth_cap = args.depth_allowance * control_depth

    # A combine_kreports table is a hierarchy: `<s>_all` counts the clade and
    # `<s>_lvl` the reads assigned to the row itself. A Bracken table is flat.
    parents = clade_parents(header, rows)
    own_column = {}
    if parents is not None:
        for name, entry in samples.items():
            own_column[name] = next(
                (c for c in entry["companion"] if header[c].strip().endswith("_lvl")), None
            )

    taxid_col = taxid_column(header)

    def taxid_of(row):
        return row[taxid_col].strip() if taxid_col is not None and taxid_col < len(row) else ""

    name_col = next((i for i, h in enumerate(header) if h.strip().lower() == "name"), None)
    lvl_type_col = next((i for i, h in enumerate(header) if h.strip().lower() == "lvl_type"), None)

    # --genus-gate: the nearest genus row above each row. Rows are depth first,
    # so a row's parent is settled before the row is reached, and a strain or a
    # subgenus inherits the genus of the row above it.
    gate_on = bool(args.genus_gate or args.gate_cells)
    genus_above = [None] * len(rows)
    if args.genus_gate and parents is not None and lvl_type_col is not None:
        for index, parent in enumerate(parents):
            if parent is None:
                continue
            rank = rows[parent][lvl_type_col].strip().upper() if lvl_type_col < len(rows[parent]) else ""
            genus_above[index] = parent if rank == "G" else genus_above[parent]
    gate_pairs = set()
    if args.gate_cells:
        with open(args.gate_cells, encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 2 and fields[0] != "taxid":
                    gate_pairs.add((fields[0].strip(), fields[1].strip()))
    control_judged = set()  # rows the control test reached
    gate_out_pairs = []     # (taxid, sample) below a genus that failed there
    gated_cells = 0         # cells that cleared their own bar and were gated
    n_libraries = len(samples)
    prevalence_floor = args.prevalence * n_libraries if args.prevalence > 0 else None

    fractions = fraction_state(header, rows)
    condemned, evidence, zeroed_cells, zeroed_reads, total_reads = [], [], 0, 0.0, 0.0
    zeroed_pairs = []
    failed = []      # (row index, sample) of every cell that fails; applied after the loop
    passing = set()  # (row index, sample) of every cell that clears the controls
    moved_reads = 0.0
    unreachable = [] # (reads, name) of taxa whose bar no count could clear in some library
    counts = {}
    if parents is not None:
        # Each read once: the classified total, not the sum of every clade row.
        total_reads = sum(totals[entry["count"]] for entry in samples.values())
    for index, row in enumerate(rows):
        seen = [name for name in samples
                if reads(row, samples[name]["count"]) >= args.prevalence_min_reads]
        row_reads = sum(reads(row, entry["count"]) for entry in samples.values())
        if parents is None:
            total_reads += row_reads

        # The root and the unclassified row of a Kraken2 table are not taxa,
        # and neither test can mean anything for them. The root holds every
        # classified read, a million CPM in every library, so it can never be
        # --ratio times the controls' level; it was zeroed in every real
        # sample, and the abundance filter, which divides by the root, then
        # divided by 1 and stopped filtering that table. Under --prevalence it
        # was "ubiquitous" and went on the drop list.
        if lvl_type_col is not None and lvl_type_col < len(row) and row[lvl_type_col].strip().upper() in ("R", "U"):
            continue

        # Bound before the branch, because a row condemned by --prevalence never
        # reaches the control test and the evidence row is written for every
        # row regardless of which test spoke.
        level, kept_in, zeroed_in, judged, no_way, gated = 0.0, [], [], False, 0, 0

        # --prevalence first, and it condemns the whole row: it is a statement
        # about the taxon across the cohort, not about any one library, so
        # zeroing it sample by sample would misrepresent the reason.
        if prevalence_floor is not None and len(seen) >= prevalence_floor:
            verdict = "ubiquitous"
        elif controls:
            level_values = [cpm(row, samples[name]["count"]) for name in controls]
            level = LEVELS[args.statistic](level_values) if level_values else 0.0
            # The detection limit, as a level in its own right. Absence from the
            # blanks is a bound, not a measurement: all it says is "under one
            # read in each of them". Without this floor the ratio test degrades
            # to `cpm > 0` for every taxon the controls happened to miss, which
            # on a species-level table is most of them - measured on the
            # CSI-Microbes plate, it left the specificity flat at 86.4% however
            # high --ratio went, because the species that leaked into the
            # uninfected wells was in one blank out of twelve.
            level = max(level, floor_cpm)
            judged = True
            control_judged.add(index)
            genus = genus_above[index]
            if genus is not None and genus not in control_judged:
                genus = None
            for name in real:
                column = samples[name]["count"]
                if reads(row, column) <= 0:
                    continue
                if depth_cap is not None and totals[column] > depth_cap:
                    # A library far deeper than the controls: the bar is what
                    # the controls would hold at the cap, in reads.
                    bar = args.ratio * level * depth_cap / 1e6
                    clears = reads(row, column) > bar
                    no_way += bar >= totals[column]
                else:
                    clears = cpm(row, column) > args.ratio * level
                    no_way += args.ratio * level >= 1e6
                passes = reads(row, column) >= args.min_reads and clears
                genus_failed = genus is not None and (genus, name) not in passing
                if genus_failed:
                    gate_out_pairs.append((taxid_of(row), name))
                if passes and (genus_failed or (taxid_of(row), name) in gate_pairs):
                    passes = False
                    gated += 1
                (kept_in if passes else zeroed_in).append(name)
                if passes:
                    passing.add((index, name))
            for name in zeroed_in:
                zeroed_pairs.append((taxid_of(row), name))
                zeroed_cells += 1
                failed.append((index, name))
            gated_cells += gated
            if no_way:
                unreachable.append((row_reads, row[name_col].strip() if name_col is not None and name_col < len(row) else taxid_of(row)))
            if zeroed_in and not kept_in:
                verdict = "control_level_everywhere"
            elif zeroed_in:
                verdict = "control_level_somewhere"
            else:
                verdict = "kept"
        else:
            verdict = "kept"

        counts[verdict] = counts.get(verdict, 0) + 1
        taxid = taxid_of(row)
        if verdict in ("ubiquitous", "control_level_everywhere") and taxid:
            condemned.append(taxid)
        evidence.append([
            taxid,
            row[name_col].strip() if name_col is not None and name_col < len(row) else "",
            f"{row_reads:.0f}",
            len(seen),
            f"{len(seen) / n_libraries:.4f}",
            len(controls),
            # NA rather than 0 where the control test never ran: a row
            # condemned by --prevalence short-circuits before the level is
            # computed, and a printed 0.000 would read as a measurement.
            f"{level:.3f}" if judged else "NA",
            f"{args.ratio * level:.3f}" if judged else "NA",
            len(kept_in) if judged else "NA",
            len(zeroed_in) if judged else "NA",
            verdict,
            no_way if judged else "NA",
        ] + ([gated if judged else "NA"] if gate_on else []))

    # The verdicts are applied only now, so that every row above was judged on
    # the counts the table arrived with.
    if parents is None:
        for index, name in failed:
            row, entry = rows[index], samples[name]
            zeroed_reads += reads(row, entry["count"])
            for column in [entry["count"]] + entry["companion"]:
                if column < len(row):
                    row[column] = "0"
    elif failed:
        # A failing row loses the reads assigned to it. Where a row above it
        # clears the controls in that library, they are counted there, as reads
        # of that clade that cannot be placed lower: the clade's own test passed
        # on a count that included them. Where no row above passes, they leave
        # every row above, the root included.
        tot_all, tot_lvl, perc = (header_index(header, name) for name in ("tot_all", "tot_lvl", "perc"))
        lost = [None] * len(rows)    # reads leaving a row's clade count
        own_lost = [None] * len(rows)  # reads leaving the row itself
        gained = [None] * len(rows)  # reads now counted as the row's own
        for index, name in failed:
            own = own_column.get(name)
            taken = reads(rows[index], own) if own is not None else 0.0
            if not taken:
                continue
            own_lost[index] = own_lost[index] or {}
            own_lost[index][name] = taken
            at = index
            while at is not None and (at, name) not in passing:
                entry = lost[at] = lost[at] or {}
                entry[name] = entry.get(name, 0.0) + taken
                at = parents[at]
            if at is None:
                zeroed_reads += taken
            else:
                entry = gained[at] = gained[at] or {}
                entry[name] = entry.get(name, 0.0) + taken
                moved_reads += taken
        for index, row in enumerate(rows):
            if not (lost[index] or gained[index]):
                continue
            old_total = to_float(row[tot_all]) if tot_all is not None and tot_all < len(row) else 0.0
            for name, taken in (lost[index] or {}).items():
                column = samples[name]["count"]
                if column < len(row):
                    row[column] = format_like(max(to_float(row[column]) - taken, 0.0), row[column])
            for name in own_lost[index] or {}:
                own = own_column[name]
                row[own] = format_like(0.0, row[own])
            for name, taken in (gained[index] or {}).items():
                own = own_column[name]
                row[own] = format_like(to_float(row[own]) + taken, row[own])
            if tot_all is not None and tot_all < len(row):
                row[tot_all] = format_like(max(old_total - sum((lost[index] or {}).values()), 0.0), row[tot_all])
            if tot_lvl is not None and tot_lvl < len(row):
                row[tot_lvl] = format_like(
                    max(to_float(row[tot_lvl]) - sum((own_lost[index] or {}).values())
                        + sum((gained[index] or {}).values()), 0.0),
                    row[tot_lvl],
                )
            if perc is not None and tot_all is not None and max(perc, tot_all) < len(row) and old_total > 0:
                row[perc] = format_like(to_float(row[perc]) * to_float(row[tot_all]) / old_total, row[perc])

    # A zeroed cell is carry-over, not this library's organism, so its reads
    # leave that library's denominator and the surviving fractions are
    # recomputed here, once, rather than left for a later step that would do it
    # only if its own drop list matched something.
    if zeroed_cells:
        rescale_fractions(fractions, rows)

    with open(args.output, "w", encoding="utf-8") as handle:
        for line in comments:
            handle.write(line + "\n")
        handle.write(header_line + "\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")

    with open(args.evidence, "w", encoding="utf-8") as handle:
        handle.write("\t".join([
            "taxid", "name", "reads", "libraries_seen", "prevalence", "controls",
            "control_cpm", "threshold_cpm", "samples_kept", "samples_zeroed", "verdict",
            "samples_unreachable",
        ] + (["samples_gated"] if gate_on else [])) + "\n")
        for entry in sorted(evidence, key=lambda e: -to_float(e[2])):
            handle.write("\t".join(str(field) for field in entry) + "\n")

    with open(args.drop_list, "w", encoding="utf-8") as handle:
        for taxid in condemned:
            handle.write(f"{taxid}\n")

    if args.drop_cells:
        with open(args.drop_cells, "w", encoding="utf-8") as handle:
            handle.write("taxid\tsample\n")
            for taxid, sample in zeroed_pairs:
                if taxid:
                    handle.write(f"{taxid}\t{sample}\n")

    if args.gate_out:
        with open(args.gate_out, "w", encoding="utf-8") as handle:
            handle.write("taxid\tsample\n")
            for taxid, sample in gate_out_pairs:
                if taxid:
                    handle.write(f"{taxid}\t{sample}\n")

    if args.mqc:
        with open(args.mqc, "w", encoding="utf-8") as handle:
            handle.write(
                "# id: 'reanatax_control_filter'\n"
                "# section_name: 'Negative-control filter'\n"
                "# description: 'Taxa judged against the level that arrives WITHOUT a sample.\n"
                "#     The verdict is per library, not per taxon: the same organism can be signal\n"
                "#     in one well and carryover in the next, which is what a control library\n"
                "#     measures and what no per-read evidence can see. control_level_somewhere\n"
                "#     means the taxon survived in at least one library and was zeroed in others.'\n"
                "# plot_type: 'bargraph'\n"
                "# pconfig:\n"
                "#     id: 'reanatax_control_filter_plot'\n"
                "#     title: 'reanaTax: negative-control filter'\n"
                "#     ylab: 'Taxa'\n"
            )
            keys = sorted(counts)
            handle.write("Sample\t" + "\t".join(keys) + "\n")
            handle.write("all taxa\t" + "\t".join(str(counts[key]) for key in keys) + "\n")

    summary = ", ".join(f"{count} {call}" for call, count in sorted(counts.items()))
    print(
        f"[control_filter] {len(rows)} taxa: {summary}. "
        + (
            f"{len(absent)} control(s) not in this table, left out upstream: {', '.join(absent)}"
            + ("; no control left to judge against, no cell zeroed. " if not controls and not shallow else ". ")
            if absent
            else ""
        )
        + (
            f"{len(shallow)} control(s) left out as too shallow to measure a level, with at most "
            f"{shallow_limit:g} classified reads (--ratio x --floor-reads): "
            + ", ".join(f"{name} ({totals[samples[name]['count']]:.0f})" for name in shallow)
            + ("; no control left to judge against, no cell zeroed. " if not controls else ". ")
            if shallow
            else ""
        )
        + (
            f"{len(controls)} control(s) vs {len(real)} sample(s); zeroed {zeroed_cells} cell(s) "
            f"holding {zeroed_reads:.0f} of {total_reads:.0f} reads "
            f"({100 * zeroed_reads / total_reads if total_reads else 0:.1f}%)"
            + (f", and {moved_reads:.0f} more now counted at a row above that clears the controls, "
               if moved_reads else " ")
            + ""
            f"below {args.ratio:g}x the control {args.statistic} "
            f"(floored at {floor_cpm:.2f} CPM = {args.floor_reads:g} read(s) in a "
            f"{control_depth:.0f}-read control"
            + (
                f"; the controls are more than {args.depth_allowance:g}x shallower than the median "
                f"library, so in libraries of more than {depth_cap:.0f} classified reads the bar is "
                f"held at what the controls would hold at that depth"
                if depth_cap is not None
                else ""
            )
            + "). "
            if controls
            else ""
        )
        + (
            f"for {len(unreachable)} taxa no count could clear the bar in at least one library, "
            f"because the bar there is the whole library or more (samples_unreachable in the "
            f"evidence table); the largest: "
            + ", ".join(f"{name} ({total:.0f} reads)" for total, name in sorted(unreachable, reverse=True)[:8])
            + ". "
            if unreachable
            else ""
        )
        + (
            f"{gated_cells} cell(s) cleared their own bar under a genus that did not and were "
            f"zeroed with it (--genus-gate). "
            if gate_on and controls
            else ""
        )
        + (
            "--genus-gate needs the genus rows of a Kraken2 report table and this table has "
            "none; nothing was gated. "
            if args.genus_gate and parents is None
            else ""
        )
        + (
            f"--prevalence dropped taxa present in >= {prevalence_floor:.0f}/{n_libraries} libraries. "
            if prevalence_floor is not None
            else ""
        )
        + f"{len(condemned)} taxid(s) listed for removal.",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
