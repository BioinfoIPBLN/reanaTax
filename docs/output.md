# BioinfoIPBLN/reanatax: Output

## Introduction

This document describes the output produced by the pipeline. All paths are relative to `--outdir`.

## Pipeline overview

- [Download](#download) — raw reads and archive metadata fetched from ENA/SRA
- [Reference](#reference) — host genome and HISAT2 index
- [FastQC](#fastqc) — read quality before and after trimming
- [fastp](#fastp) — adapter and quality trimming
- [HISAT2](#hisat2) — host alignment, host BAMs and non-host FASTQs
- [Kraken2](#kraken2) — taxonomic classification
- [Bracken](#bracken) — abundance re-estimation
- [Krona](#krona) — interactive taxonomy charts
- [Assembly](#assembly) — contigs from the non-host fraction, and what they say about each taxon
- [BIOM](#biom) — the same counts in BIOM format, for tools outside this pipeline
- [MultiQC](#multiqc) — aggregate report
- [Pipeline information](#pipeline-information) — run metadata, versions and reports
- [Databases](#databases) — with `--build_databases`, the databases built instead of an analysis

### Download

Only produced when `--input_accessions` is used.

<details markdown="1">
<summary>Output files</summary>

- `download/metadata/`
  - `<accession>-run-info.tsv`: every field ENA/SRA holds for each run under the queried accession.
  - `<accession>.runsheet.csv`: the slim, normalised run table the pipeline actually reads — one row per run with its experiment, sample and study accession, library layout and title.
- `download/fastq/`
  - `<run>-run-info.tsv`: per-run download record, including which archive served the file.

</details>

Disable with `--save_download_metadata false`. The FASTQ files themselves are not published by default — they are intermediates, and the run tables plus the accessions are enough to reproduce them exactly.

### Reference

<details markdown="1">
<summary>Output files</summary>

- `reference/genome/`
  - `*_genomic.fna.gz`: the genome as downloaded from NCBI (only when `--host_accession`/`--host_taxid` was used).
  - `*.fna` / `*.fasta`: the decompressed genome that was indexed.
- `reference/hisat2/<genome>/`
  - `*.ht2`: the HISAT2 index, one directory per host reference.
- `reference/bowtie2/<genome>/` (DNA libraries)
  - `*.bt2`: the Bowtie2 index.
- `reference/star/<genome>/` (with `--single_cell`)
  - STAR's index.
- `reference/prism/star/<genome>/` (with `--run_prism`)
  - STAR's index for PRISM's own host removal.
- `reference/minimap2/` (with `--long_reads` or `--run_prism`)
  - `<genome>.<preset>.mmi`: a minimap2 index, one per preset in use. PRISM's is the `sr` one.
- `reference/metaphlan/` (with `--long_reads --run_metaphlan`)
  - `<index>_xasm20_B3_O3_12.mmi`: MetaPhlAn's minimap2 index of its markers, named after `--metaphlan_minimap2_ps`. Pass it back with `--metaphlan_mm2_index`.
- `reference/mask/` (with `--host_mask`)
  - `<genome>.mask.bed`: the host regions replaced with N, merged.
  - `<genome>.mask_summary.tsv`: genome length, masked regions, masked positions and the masked fraction.
- `reference/genome/` (with `--host_mask`)
  - `<genome>.masked.fa`: the masked genome every index was built from.

</details>

Published by default (`--save_reference`), so later runs can skip the builds by giving the indexes back:

| Index                     | Given back with                                                                                                                           |
| ------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------- |
| HISAT2                    | `--host <outdir>/reference/hisat2/<genome>`, one entry per host reference, in the order of the run that built them                        |
| Bowtie2                   | `--bowtie2_index <outdir>/reference/bowtie2/<genome>`, comma-separated in the same order                                                  |
| STAR (`--single_cell`)    | `--star_index <outdir>/reference/star/<genome>`                                                                                           |
| PRISM's STAR and minimap2 | `--prism_star_genome_dir <outdir>/reference/prism/star/<genome>` and `--prism_minimap2_index <outdir>/reference/minimap2/<genome>.sr.mmi` |
| SortMeRNA                 | `--sortmerna_index <outdir>/reference/sortmerna/idx`                                                                                      |

With `--reference_cache` the genomes and indexes are kept in that directory and can stay out of `reference/` (`--save_reference false`); see `docs/usage.md`. An index given back is used as it is. One built with `--host_mask` stays masked, and `--host_mask` itself is refused alongside a prebuilt index, so leave it out of the run that reuses them. With `--save_reference false`, that run publishes no copies.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/raw/`
  - `<sample>_raw*_fastqc.html`: report for the reads as they arrived.
- `fastqc/trimmed/`
  - `<sample>_trimmed*_fastqc.html`: report for the reads after fastp.

</details>

[FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives per-base quality, adapter content, duplication and GC. The raw/trimmed pair is what tells you whether trimming did what you expected. The `.zip` archives are not published — their contents are in the MultiQC report.

### fastp

<details markdown="1">
<summary>Output files</summary>

- `fastp/`
  - `<sample>.fastp.html`, `<sample>.fastp.json`: trimming report.
  - `<sample>.fastp.log`: tool log.
- `fastp/trimmed/` (with `--save_trimmed`)
  - `<sample>*.fastp.fastq.gz`: the trimmed reads.
- `fastp/failed/` (with `--save_trimmed_fail`)
  - `<sample>*.fail.fastq.gz`: reads fastp discarded.

</details>

[fastp](https://github.com/OpenGene/fastp) does adapter detection and quality trimming in one pass. The JSON feeds MultiQC.

With `--long_reads`, [fastplong](https://github.com/OpenGene/fastplong) trims instead, and its files go to the same folders: `<sample>.fastplong.{html,json,log}`, and `<sample>.fastplong.fastq.gz` with `--save_trimmed`.

### HISAT2

<details markdown="1">
<summary>Output files</summary>

- `hisat2/`
  - `<sample>.host.sorted.bam`, `.bai`: reads that aligned to the host, sorted and indexed.
- `hisat2/log/`
  - `<sample>.host.hisat2.summary.log` (RNA), `<sample>.host.bowtie2.summary.log` (DNA, see `--host_aligner`) or `<sample>.host.minimap2.summary.log` (`--long_reads`): alignment summary, including the overall alignment rate. All three are in the same format; for minimap2, "aligned >1 times" is a primary alignment with MAPQ 0. The directory keeps its name for all of them.
- `hisat2/samtools_stats/`
  - `<sample>.stats`, `<sample>.flagstat`, `<sample>.idxstats`: alignment statistics. In a multi-reference run these are the last reference's, and the earlier references' are named apart as `<sample>.host1.*`, `<sample>.host2.*` and `<sample>.host3.*`, as the alignment files are; with `--univec_save_bam` the UniVec pass writes `<sample>.univec.*`.
- `hisat2/splicesites/` (`--hisat2_two_pass`)
  - `host.splicesites.tsv`, and `host1`, `host2`, `host3` for earlier references of a multi-reference run, as the alignment files are named: the splice sites the first pass found in all libraries, one per line as `sequence`, `left`, `right`, `strand` (0-based, the last base of the exon before the intron and the first base after it). The second pass aligned every library with this list.
- `unaligned/`
  - `<sample>.host.unmapped_1.fastq.gz`, `<sample>.host.unmapped_2.fastq.gz` (paired-end)
  - `<sample>.host.unmapped.fastq.gz` (single-end)

</details>

The **unaligned FASTQs are the pipeline's main intermediate product** — they are the non-host fraction that Kraken2 classifies, and they are also the right input for any downstream assembly or targeted analysis you want to run yourself.

For paired-end data these are HISAT2's `--un-conc-gz` output: pairs that did not align _concordantly_. A pair where only one mate hit the host is therefore kept, which is the conservative choice for depletion.

The overall alignment rate in the summary log is the number to look at first — it is the host fraction of the library.

A library with no reads left after host removal is carried on with empty unaligned FASTQs. A summary of 0 reads for input that is _not_ empty stops the run instead, naming the file: HISAT2 reports 0 reads and success when it cannot open or decompress its input, and the empty FASTQs would otherwise pass for a library that was all host.

Turn either output off with `--save_host_bam false` / `--save_unaligned false`.

### Qualimap

<details markdown="1">
<summary>Output files</summary>

- `qualimap/<sample>/`
  - `qualimapReport.html`: the BamQC report for that sample's host BAM.
  - `genome_results.txt`: the same numbers as plain text.
  - `raw_data_qualimapReport/`: the table behind each plot.

</details>

[Qualimap](http://qualimap.conesalab.org/) BamQC covers what the samtools statistics above cannot: coverage depth and its uniformity across the reference, duplication rate, GC content of the mapped reads, and the mapping-quality and insert-size distributions. Its headline numbers also appear in MultiQC.

Read it with the host-depletion context in mind. A low genome fraction and shallow, patchy coverage are the _expected_ result for a library that is not dominated by host — they are only a warning sign when paired with poor mapping quality, which usually means the host reference is the wrong one.

`--skip_qualimap` turns the step off; `--qualimap_gff` adds feature-level statistics.

### Host gene counts

<details markdown="1">
<summary>Output files</summary>

- `host_counts/`
  - `<sample>.host.featureCounts.tsv`: per-gene counts for the host alignment.
  - `<sample>.host.featureCounts.tsv.summary`: assignment summary, also in MultiQC.

</details>

Only written with `--quantify_host` and `--gtf`. These come from the same library as the microbial profile, which is what makes correlating the two defensible — see [usage.md](usage.md).

### Kraken2

<details markdown="1">
<summary>Output files</summary>

- `kraken2/`
  - `<sample>.kraken2.report.txt`: per-sample classification report.
  - `kraken2_combined_report.txt`: all samples in one table.
  - `kraken2_combined_report.filtered.rpm_total.tsv`: the filtered combined table as reads per million of each library (see below).
- `kraken2/reads/` (with `--kraken2_save_reads`)
  - `<sample>.classified*.fastq.gz`, `<sample>.unclassified*.fastq.gz`
- `kraken2/read_assignments/` (with `--kraken2_save_readclassifications`)
  - `<sample>.kraken2.classifiedreads.txt.gz`: one line per read, gzipped with pigz on the Kraken2 task's cores (level from `--compression_level`). Even compressed these are the largest files of a run. Read them with `zcat`, or with `extract_kraken_reads.py -k <(zcat <file>)`, since KrakenTools does not open gzip itself.

</details>

[Kraken2](https://ccb.jhu.edu/software/kraken2/) assigns each read to a taxon by exact k-mer matching. The report columns are: percentage of reads in the clade, reads in the clade, reads assigned directly to the taxon, rank code, NCBI taxonomy ID, and name.

Read the percentages as _read_ abundance, not organism abundance — that is what Bracken corrects.

A sample in which Kraken2 classified nothing (its report holds only the `unclassified` row) is still published and still reaches MultiQC, but is excluded from Bracken and from the combined tables, with a warning naming the sample. Both `combine_kreports.py` and Bracken fail outright on such reports, and one empty sample should not take down the run. A sample with classified reads but no taxon at `--bracken_level` reaching `--bracken_threshold` - what a blank or any low-biomass library looks like - is likewise left out of Bracken and the Bracken tables with a warning, since Bracken exits with "no reads found" on it; it stays in the Kraken2 tables.

### Evidence filters

<details markdown="1">
<summary>Output files</summary>

- `minimizer_filter/` (with `--minimizer_filter`)
  - `*.minimizer_evidence.tsv`: every taxon with the most reads it reached in any library, then the distinct minimizers, duplication and coverage of the one library its verdict rests on (`shown_in`), the duplication limit it was held to there (`inf` once its breadth is shown), the verdict, and how many libraries were judged (`libraries_judged`, those with at least `--minimizer_min_reads` of it) and passed (`libraries_passing`). With `--minimizer_correlation` it also carries the three Spearman coefficients and the largest of their BH-adjusted p-values.
  - `*.minimizer_drop.txt`: the taxids that failed.
- `rrna_share/` (with `--rrna_annotation`)
  - `reanatax.rrna_share.tsv`: per taxon across the cohort, its reads, how many were rRNA, the share, the largest share in any one sample, and the minimizer verdict, coverage and duplication beside them. Taxa with fewer than 10 reads are left out.
  - `per_sample/<sample>.rrna_share.tsv`, `logs/<sample>.rrna_annotation.log`: the same per library, and SortMeRNA's log. A library with no reads left is not given to SortMeRNA, which crashes on one; its log says so and counts 0 reads.
- `host_kmer_filter/` (with `--host_kmer_filter`)
  - `*.host_kmer_evidence.tsv`: per taxon, its reads, how many of them carried host k-mers, and the resulting fraction.
  - `*.host_kmer_drop.txt`: the taxids that failed.

</details>

Neither filter removes anything itself. Both write a taxid list that the abundance filter consumes, so one step owns every removal from the combined tables and one `.removed.tsv` records them all — and a taxon condemned by either is removed, since surviving one test is no argument against the other.

- `cleanup/` (with `--cleanup_intermediates`)
  - `<sample>.cleanup.log`: one line per intermediate, saying whether it was removed and how large it was, or kept because it lay outside the work directory. The kept lines are the audit trail for a samplesheet's own FASTQs, which are never touched.

- `decontam/` (with `--decontam`)
  - `reanatax.decontam_evidence.tsv`: every taxon with its decontam score, the prevalence/frequency sub-scores, and whether it was called a contaminant.
  - `reanatax.decontam_drop.txt`: the taxids that were.

`--decontam` is the only one of these given an external measurement of the kit, and so the only one that can separate a reagent contaminant from a genuinely rare organism. With `--decontam_batch_column` the evidence table also carries `n_batches_flagged` and `batches_flagged`: under the default `minimum` rule a taxon condemned in one batch of six and one condemned in all six get the same verdict, and they are not the same claim.

- `control_filter/` (with `--negative_controls` or `--prevalence_filter`)
  - `kraken2_combined_report.control_evidence.tsv` and `bracken_combined_<level>.control_evidence.tsv`: per taxon, its total reads, how many libraries carry it and at what prevalence, the control level and the threshold that follows from it (both counts per million classified reads), how many libraries it survived in and how many it was zeroed in, a verdict — `kept`, `control_level_somewhere`, `control_level_everywhere` or `ubiquitous` — and `samples_unreachable`, the libraries in which no count could have cleared the bar because the taxon holds 1/`--control_ratio` or more of the controls. In the Kraken2 report a row is judged on its clade, and a failing row loses the reads assigned to that row itself; they are counted at the nearest row above that passes in that library, if there is one. With `--control_genus_gate` there is one more column, `samples_gated`: the libraries in which the row cleared its own bar and was zeroed because its genus did not.
  - `kraken2_combined_report.control_gate.tsv` (with `--control_genus_gate`): `taxid<TAB>sample` for every row below a genus that failed in that library. The Bracken table's run reads it, since that table has no genus rows.
  - `*.control_drop.txt`: the taxids condemned outright, being those that failed in _every_ library plus those `--prevalence_filter` removed.
  - `*.control_cells.tsv`: `taxid<TAB>sample` for every cell that was zeroed. This is the per-library half of the verdict, written out because objects built from the per-read assignments rather than from the combined tables — the cell-by-taxon matrix above all — cannot see the zeroing otherwise. `--sc_apply_drop_list` feeds it to the single-cell filter, so the cohort profile and the single-cell profile cannot disagree about a cell one of them removed. The kreport's list is the one used there: Bracken's table is species-only, and the matrix carries whatever rank Kraken2 assigned.

This is the only step whose verdict is **per library rather than per taxon**, and the only one that addresses index hopping and well-to-well carryover at all: those put genuine reads of a genuine organism into the wrong library, so no evidence filter can find fault with the reads, and the same taxon is then signal in one library and carryover in the next. It therefore rewrites the table — the failing cells are zeroed — rather than only naming taxids, and it runs _before_ the abundance filter so the surviving fractions are recomputed against what is left. `control_level_somewhere` is the verdict a per-taxon filter cannot produce.

The rewritten tables themselves are not published: they are intermediates that the abundance filter reads, and two tables in one directory differing only in which cells are zero would be a trap. `kraken2/` and `bracken/` hold the published before-and-after as usual, and the evidence table says which cells went.

Exact on the Bracken table, which is flat and holds each read once. On the `combine_kreports` hierarchy a zeroed cell is not taken out of the rows above it: a genus keeps, in that library, the reads of a species zeroed under it. Taxa removed by a drop list (`--drop_host_taxon`, the minimizer filter, the control filter's `control_drop.txt` and the rest) are taken out of every row above them, and out of the root the abundance filter divides by; that used to leave the ancestors' counts stale too. The root and the unclassified row are never judged or removed.

The control libraries are never filtered — a control cannot be judged against itself — and stay in the table as columns. Exclude them downstream, or with `--da_samples_to_drop`.

- `shuffle_control/` (with `--shuffle_control`)
  - `reanatax.shuffle_evidence.tsv`: per taxon, its real reads, the reads it collected from the shuffled copy, that count scaled to the real library size, the ratio, and a verdict — `clean`, `composition_only`, or one of the two `untested_*` states.
  - `reanatax.shuffle_drop.txt`: the taxids reported from shuffled sequence.
  - `kraken2/`: the shuffled classification itself, named after the same samples but kept out of MultiQC so it is not read as a second cohort.
  - `reads/<sample>.shuffle_stats.tsv`: how many fragments were shuffled, by which method, at what GC. The shuffled FASTQs themselves are not published — they are the size of the library and are a means, not a result.

- `gene_diversity/` (with `--gene_diversity_filter`)
  - `reanatax.gene_diversity.tsv` and, with `--humann_regroup`, `reanatax.product_diversity.tsv`: per taxon, how many distinct gene families (or products) its reads reached, what share of its abundance the largest one carries, and the Shannon evenness across them.
  - `reanatax.*_diversity_drop.txt`: the taxids with no breadth.
  - `bracken_combined_<level>_genediv.tsv`: the Bracken table with those taxa removed. It lives here rather than in `bracken/` because the judgement was HUMAnN's, made downstream of everything in that directory.

Each filter asks a different question of the same reports. `--minimizer_filter` asks whether a taxon's reads cover enough of its reference; `--host_kmer_filter` asks whether they are host sequence the aligner missed; `--shuffle_control` asks how much of the signal the database would have produced from composition alone; `--gene_diversity_filter` asks whether the reads spread over the genome or pile onto one locus; `--negative_controls` asks whether there is more of it here than arrives without a sample. Surviving one is no argument against the others. See [usage](usage.md#filtering-on-evidence-not-abundance---minimizer_filter).

The first four are all blind to carryover and index hopping, and measurably so: on the CSI-Microbes plate the distinct-minimizers-per-read ratio ranks the carryover calls _above_ the true positives (AUC 0.415). Hopped reads are the same reads that the neighbouring well produced correctly, so there is nothing in them for an evidence filter to find. Only `--negative_controls` speaks to that.

`--shuffle_control` is blind to host carry-over — carry-over reads are real sequence, and shuffling removes them — so a carried-over taxon passes it perfectly. Read it beside `host_kmer_filter/`, never instead of it.

### Single cell

<details markdown="1">
<summary>Output files</summary>

- `starsolo/` (with `--single_cell`)
  - `<sample>_Solo.out/`: STARsolo's cell-by-gene matrices — raw and filtered, plus its barcode/UMI statistics. This is the host half of the experiment.
  - `<sample>.barcode_stats.tsv`: how many non-host reads carried a corrected barcode, and how many distinct barcodes they came from.
  - `log/<sample>.Log.final.out`: STAR's alignment summary, also in MultiQC.
- `cell_taxa/`
  - `<sample>.cell_taxa.tsv`: the cell-by-taxon matrix, long format — `sample, barcode, taxid, rank, name, count`. It is per **barcode**, not per called cell: every corrected barcode with a counted read has its rows, whether or not STARsolo called it a cell, and no column says which it is. Keep the barcodes listed in `starsolo/<sample>_Solo.out/Gene/filtered/barcodes.tsv` (`Gene` being the first of `--sc_solo_features`) before counting the cells that carry a taxon; the rest are empty droplets and cells that failed the filter. `barcodes_with_taxa` in the summary and `cells` in the sweep count barcodes as well.
  - `<sample>.cell_taxa_summary.tsv`: how many reads were counted and why each dropped read was dropped (no barcode, host k-mer, below min-frac, low complexity, wrong rank).
  - `<sample>.sc_kmer_evidence.tsv`, `<sample>.sc_kmer_drop.txt` (with `--sc_kmer_denoise`): per taxon, the Spearman correlation between its total and distinct k-mers across barcodes, and the verdict. `saturated_distinct` means the distinct count never moved while the read count did. `too_few_barcodes` means the taxon failed on so few barcodes that a perfect correlation would have failed the adjustment as well: it is not judged, it is kept, and it is not on the drop list.

</details>

- `reanatax.cell_type_enrichment.tsv` (with `--sc_cell_metadata`): per taxon and cell type — observed and expected infected cells, log2FC, Stouffer-combined p and BH-adjusted q.
- `reanatax.cooccurrence.tsv`, `reanatax.doublet_check.tsv`: taxon pairs found together in single cells more often than chance (`direction` co-occurrence) or less often (exclusion), and the doublet control that says whether to believe it.
- `<sample>.cell_taxa_sweep.tsv`: the same matrix at `--sc_min_umis` 1 through 5. Check your conclusion survives the sweep before reporting it.

Join `cell_taxa.tsv` to the Solo matrix **on the barcode** — that is the whole point of the branch, and the two are guaranteed to use the same barcode vocabulary because both come from STARsolo's corrected `CB`.

The barcode-level verdicts are **per sample and are not applied** to the combined tables — barcodes only mean anything within their own library. They are published for you to apply.

- `singlecell/ambient/` (with `--sc_ambient`)
  - `<sample>.sc_ambient.tsv`: per taxon, how many cells and how many empty droplets carry it, the UMIs in each pool, the prevalence and rate ratios, and a verdict. `ambient_undecided` is **not** a contamination call — it means the taxon is as common in the medium as in the cells, which a reagent contaminant and a genuine extracellular organism both look like. Cross-reference `decontam/` to separate them. The droplets counted are those with at least `--sc_min_umis` UMIs of the taxon, so ambient signal present as single UMIs in empty droplets is not seen and the ratios lean towards `cell_associated`.
  - `<sample>.sc_ambient_drop.txt` (with `--sc_ambient_drop`): the ambient and cell-depleted taxa. Written for inspection: no step of the pipeline applies it, and the cell-by-taxon matrix and the enrichment test are the same with or without it. Only meaningful if the question is about intracellular microbes.
- `singlecell/host_de/` (with `--sc_host_de`)
  - `<sample>.sc_host_de.tsv`: per taxon, cell type and gene — detection rates and mean expression on both sides, log2 fold change, Wilcoxon p and the q adjusted within that taxon x cell type.
  - `<sample>.sc_host_de_groups.tsv`: which taxon x cell-type groups were testable at all, with the number of infected and bystander cells behind each. Read this first: a group missing from it had too few cells on one side, which is a different statement from finding nothing.
  - `<sample>.sc_host_de_pseudobulk.tsv` (with `--sc_host_de_pseudobulk`): the summed raw counts of each tested group's infected and bystander cells, the input of the donor-level test.
- `singlecell/host_de_pseudobulk/` (with `--sc_host_de_pseudobulk`)
  - `reanatax.pseudobulk_groups.tsv`: every taxon x cell type, how many donors carry both infected and bystander cells, and whether it was tested or why not.
  - `<taxid>.<cell type>.pseudobulk.{deseq2,edger}.results.tsv`: infected against bystander across donors, `~ donor + state`, one table per group and engine. This is the result to read as a statement about the cohort; the per-library tables above are statements about one library each.
- `singlecell/reanatax.cell_taxa.tsv` (with `--sc_plate_based`): the same long-format matrix, built from the per-cell Kraken2 reports instead of from barcodes. `barcode` holds the cell id and `sample` holds the patient.

A `cell_type` of `ALL_POOLED` in `sc_host_de.tsv` means `--sc_host_de_force_pooled` was used and the comparison is **not** within cell type — the difference between the cell types that carry the taxon is inseparable from the response to carrying it.

- `singlecell/reanatax.cells_processed.tsv` (with `--sc_plate_based`): `sample, barcode` for every cell that has a Kraken2 report and a row in `--sc_cell_metadata`, whether or not it carries a taxon. The enrichment test counts these cells and no other row of the metadata.

Read `cell_taxa_summary.tsv` before the matrix. A large `no_barcode` count means the chemistry or whitelist is wrong; a large `host_kmer` count means real carry-over; a large `below_min_frac` count means reads are scattering across the taxonomy rather than landing coherently.

### PRISM

<details markdown="1">
<summary>Output files</summary>

- `prism/<sample>/prism_out/` (with `--run_prism`)
  - `<sample>-counts.csv`: PRISM's per-species summary — reads confirmed and the model's score.
  - `<sample>-results.csv`: the per-read table after all filtering and scoring.
  - `<sample>_1.fa`, `<sample>_2.fa`: the retained microbial reads.
  - `data/<sample>-xgmat.csv`: the full forty-feature matrix the model was given. This is the file to read when a score surprises you.
- `prism/`
  - `reanatax.prism_reads.tsv`, `reanatax.prism_score.tsv`: taxa by sample. A taxon absent from a sample is `0` in the reads matrix and **`NA`** in the score matrix — a zero score would read as "PRISM was confident this is a contaminant", which is the opposite of "PRISM never saw it".
  - `reanatax.prism_evidence.tsv`: per taxon, how many samples saw it, its read totals, and the median/min/max score behind the verdict.
  - `reanatax.prism_reads.rpm_host.tsv` (unless `--skip_read_accounting`): the reads matrix as read pairs per million host read pairs, the unit PRISM's authors scale by. `NA` where the sample has no host count.
  - `reanatax.prism_drop.txt`, `bracken_combined_<level>_prism.tsv` (with `--prism_filter`): the taxa called contaminants, and the Bracken table without them.

</details>

`verdict` has four values, and `untested_low_depth` is not a pass: below `--prism_min_reads` there is nothing to confirm either way, which is PRISM's own position.

### PathSeq

<details markdown="1">
<summary>Output files</summary>

- `pathseq/` (with `--pathseq_microbe_bwa_image`)
  - `<sample>.pathseq.scores.txt`: PathSeq's own per-sample table.
  - `<sample>.filter_metrics.txt`, `<sample>.score_metrics.txt`: how many reads survived each stage.
  - `pathseq_reads.tsv`, `pathseq_unambiguous.tsv`, `pathseq_score.tsv`, `pathseq_score_normalized.tsv`: taxa by sample, one matrix per quantity.
  - `pathseq_lineage.tsv`: the taxonomy string for each taxon.
  - `bam/` (with `--pathseq_save_bam`): every read PathSeq aligned, tagged with its call.

</details>

`unambiguous` is the column to set beside a Kraken2 species count: it holds the reads that aligned to that taxon and nowhere else. `reads` includes reads shared with other taxa, because PathSeq divides an ambiguous read between the taxa it hits rather than pushing it to their common ancestor — so the `reads` column does **not** sum to the library. `score` is length-normalised and is comparable between taxa within a sample in a way `reads` is not.

Nothing here is converted into a Kraken report. Where PathSeq and Kraken2 disagree about a taxon, that disagreement is the interesting part and is left visible.

### Co-occurrence

<details markdown="1">
<summary>Output files</summary>

- `sparcc/` (with `--run_sparcc`)
  - `reanatax.sparcc_otu.tsv`, `reanatax.sparcc_taxa.tsv`: what went into the network, after the prevalence filter, and the id-to-name map.
  - `reanatax.sparcc_correlation.tsv`, `reanatax.sparcc_covariance.tsv`, `reanatax.sparcc_pvalues.tsv`: FastSpar's square matrices.
  - `reanatax.sparcc_edges_all.tsv`: every pair as a row, with rho, the bootstrap p, and the BH q adjusted across all pairs at once.
  - `reanatax.sparcc_edges_significant.tsv`: the subset clearing both `--sparcc_p_threshold` and `--sparcc_min_correlation`.

</details>

Use the adjusted `q`, not `p`. A 200-taxon network is 19,900 pairs, so at an unadjusted 0.05 roughly a thousand edges are expected from nothing at all — which is how co-occurrence networks acquired their reputation.

### Diversity

<details markdown="1">
<summary>Output files</summary>

- `diversity/` (with `--run_diversity`)
  - `reanatax.alpha_diversity.tsv`: per sample — reads, observed taxa, Shannon, Simpson, inverse Simpson, Pielou's evenness.
  - `reanatax.beta_variance.tsv`: per metadata variable — adjusted R², F, permutation p, BH-adjusted p, PERMANOVA R² and p, and the cumulative non-redundant R² from forward selection.
  - `reanatax.aitchison_distance.tsv`, `reanatax.ordination.tsv`: the sample-by-sample distance matrix and PCoA coordinates.
  - `reanatax.alpha_diversity.png`, `reanatax.ordination.png`.

</details>

Read `beta_variance.tsv` **before** any per-taxon test. A variable that explains more of the community variation than the one you care about is either a confounder or the actual story. The gap between a variable's `r2_adj` and its `cumulative_r2_adj` is how much of its apparent effect is shared with variables already in the model. `r2_adj` is adjusted, so it is comparable between variables with different numbers of levels and goes negative when a variable explains less than chance.

See [usage](usage.md#diversity-and-what-explains-it---run_diversity) for the caveats on small cohorts and on the CLR zero replacement.

### Bracken

<details markdown="1">
<summary>Output files</summary>

- `bracken/`
  - `<sample>.bracken_<level>.tsv`: re-estimated abundances for that sample.
  - `<sample>.bracken_<level>.kraken2.report_bracken.txt`: the same estimate in Kraken2 report format.
  - `bracken_combined_<level>.txt`: all samples in one table — this is the file to take into R or Python. One row per taxid, and the names are unique too: a name the cohort's samples give to more than one taxid, as SILVA does with its "uncultured" genera (one per family), is written `<name> (taxid <taxid>)` on each of those rows.
  - `bracken_combined_<level>.filtered.rpm_total.tsv`: the filtered table as reads per million of each library.

</details>

[Bracken](https://github.com/jenniferlu717/Bracken) redistributes reads that Kraken2 could only place at a higher rank down to the requested level (`--bracken_level`, default species). **Use the Bracken table, not the raw Kraken2 report, for abundance comparisons between samples.**

**What `_frac` means in the filtered tables.** A taxon's reads over the sample's Bracken reads, less the reads of every taxon a drop list removed (host, host clade, evidence filters, PRISM, gene diversity) and of every cell the negative-control filter zeroed. Those are judged not to be the sample's microbes, so they leave the denominator. The abundance thresholds (`--min_rel_abundance`, `--min_reads`) do not change it: a taxon too sparse to keep is not shown to be absent, so a filtered column sums to less than 1 by the share of the sparse taxa, and a kept taxon's fraction does not grow because its neighbours were sparse. The same denominator carries through every later pass, so a taxon has the same fraction in `bracken_combined_<level>.filtered.tsv` and in the PRISM- and gene-diversity-filtered tables unless the later pass dropped something.

`*.rpm_total.tsv` (unless `--skip_read_accounting`) is the filtered table again with every count as reads per million of the **whole library**: divided by the sample's trimmed reads from the read accounting, not by what was classified or kept. Kraken2 and Bracken count a read pair once, so for a paired library the trimmed reads are halved and the unit is pairs per million pairs. The fractions above are shares of the microbial reads, which in host RNA-seq hides the scale - one read can be 1% of what is left. It is a unit, not a filter.

### Krona

<details markdown="1">
<summary>Output files</summary>

- `krona/`
  - `<sample>.krona.html`: self-contained interactive chart.

</details>

[Krona](https://github.com/marbl/Krona) renders the composition as a zoomable hierarchy. Built from the Bracken-corrected report when Bracken ran, otherwise from the Kraken2 report. Open the HTML directly in a browser — no server needed.

### Host clade

Only produced with `--drop_host_clade`.

<details markdown="1">
<summary>Output files</summary>

- `host_clade/`
  - `reanatax.host_clade_evidence.tsv`: every taxon removed as the host under another name — taxid, name, rank, reads, and the clade anchor.
  - `reanatax.host_clade_drop.txt`: the taxids, as handed to the abundance filter.

</details>

A host read that misses the host genome is assigned to the nearest relative the database holds, so `--drop_host_taxon` alone leaves most of the leakage behind. Read the evidence table before trusting a wide rank: it is the list of what was deleted, and at `class` or `phylum` it is long.

### Assembly

Only produced with `--assembly`.

<details markdown="1">
<summary>Output files</summary>

- `assembly/`
  - `pool_<key>.contigs.fa.gz`: the contigs, one file per pool (`pool_all`, `pool_<group>` or `pool_<sample>`).
  - `pool_<key>.contigs.kraken2.report.txt`: Kraken2's classification of those contigs.
  - `pool_<key>.megahit.log` / `.spades.log`: the assembler's own log.
  - `reanatax.contig_evidence.tsv`: one row per taxon — reads, pools, contig count, total bp, longest contig, N50, verdict.
  - `reanatax.contig_drop.txt`: the taxids condemned, written whether or not `--contig_filter` is set, and read by the abundance filter only when it is.

</details>

The one line of evidence the other filters are blind to. They all count things about a taxon's reads; a contig is a longer sequence, and reads placed by index hopping or piled on a single conserved locus do not assemble into one.

Contigs roll up the taxonomy, so a contig assigned to a species also supports every rank above it — the lineage comes from the contig report's own indentation. Read `verdict` with the read gate in mind: `not_judged` means the taxon never had enough reads to assemble anything, and is a statement about depth rather than about the taxon.

Nothing is removed unless `--contig_filter` is set; without it the drop list is published as a record and the combined tables are untouched.

### BIOM

Only produced with `--export_biom`.

<details markdown="1">
<summary>Output files</summary>

- `biom/`
  - `bracken_biom.biom` (or `kraken2_biom.biom` with `--skip_bracken`): the classification as a BIOM 1.0 (JSON) table, observation ids are NCBI taxids, observation metadata is the full `k__…;s__…` lineage.
  - `*.unfiltered.biom`: the same table before the filters were applied, written only when they removed something.

</details>

Nothing in this pipeline reads it. The combined tables are already a taxa-by-sample count matrix — which is why the differential-abundance step skips the `kraken-biom` round trip `EzAppDiffShot` does — so this exists to hand a run to QIIME 2, phyloseq, `microbiome` or anything else that speaks BIOM.

Built by [kraken-biom](https://github.com/smdabdoub/kraken-biom) from the same per-sample reports Krona uses, then **restricted to the taxa that survived the filters**, so it agrees with `*_filtered.tsv` rather than contradicting it. The unfiltered table is published beside it when the two differ, because a BIOM handed to another tool is exactly where an unexplained discrepancy is hardest to chase down.

Every rank from domain to species is present as its own observation (`--max D --min S`), not just species. Counts stay additive: a species row carries its clade's reads, and a row above it carries only the reads that stopped at that rank. This matters more here than it looks — on the CSI-Microbes plate every false positive the negative-control filter removed sat at _genus_, and kraken-biom's own default of `--max O` would have started the table below the ranks where that signal lives.

BIOM 1.0 (JSON) is the default because phyloseq's `import_biom` reads it without `rhdf5`. For BIOM 2.1 (HDF5), either pass `ext.args2 = '--format hdf5'` to `KRAKENBIOM` or run `biom convert -i table.biom -o table.hdf5.biom --to-hdf5` afterwards.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: the aggregate report.
  - `multiqc_data/`: parsed numbers behind every plot.
  - `multiqc_plots/`: static images of the plots.

</details>

[MultiQC](http://multiqc.info) collects FastQC (raw and trimmed, shown as separate sections), fastp, HISAT2, samtools, Qualimap and Kraken2 into a single page. The General Statistics table carries the host alignment rate per sample, which is usually the fastest way to spot a sample that behaved differently from the rest.

### Functional profiling

<details markdown="1">
<summary>Output files</summary>

- `humann/`
  - `<sample>_genefamilies.tsv.gz`, `<sample>_pathabundance.tsv.gz`: HUMAnN output.
  - `taxonomic_profile/<sample>.mpa.txt`: Bracken's kreport (or Kraken2's under `--skip_bracken`) translated into MetaPhlAn format, which is what HUMAnN used to choose pangenomes. The leading `#mpa_v30_CHOCOPhlAn_201901` line is the database declaration HUMAnN 3.6 refuses to run without; it also states which ChocoPhlAn the profile can be matched against — see [usage](usage.md#functional-profiling-optional).
- `humann/regrouped/`, `humann/normalised/`: gene families regrouped (default: KEGG orthologs) and renormalised (default: CPM).

</details>

Only written with `--run_humann`. These are the files the bundled [exploreMetaTax](../apps/exploreMetaTax/) app reads in its Gene families and Stratified tabs.

### Read accounting

<details markdown="1">
<summary>Output files</summary>

- `metaphlan/` (with `--run_metaphlan`)
  - `<sample>_metaphlan.txt`: per-sample marker-gene profile. A library with no reads left after host removal has none, as MetaPhlAn refuses empty input: the run warns, names it, and leaves it out of `metaphlan_combined.tsv`; its log says why.
  - `metaphlan_combined.tsv`: all samples in one table, one column per sample, headed by the sample id.
  - `log/<sample>.metaphlan.log`: the run log, including the marker-mapping rate.

- `sylph/` (with `--run_sylph`)
  - `<sample>.sylph.tsv`: sylph's output for one sample, one row per genome called, with its adjusted ANI, taxonomic and sequence abundance, and effective coverage. `Sample_file` holds the sample id rather than the read file name.
  - `sylph_combined.genomes.tsv`: every sample's rows in one table.
  - `taxprof/<sample>.sylphmpa` (with `--sylph_taxonomy`): the sylph-tax taxonomic profile, MetaPhlAn-style, with ANI and coverage on the genome (`t__`) rows.
  - `sylph_combined.relative_abundance.tsv`, `sylph_combined.sequence_abundance.tsv` (with `--sylph_taxonomy`): clades by samples. Relative abundance is coverage-normalised, as MetaPhlAn reports; sequence abundance is the share of reads assigned, as a Kraken2 percentage is. A sample with nothing detected is a column of zeros, not a missing column.

- `emu/` (with `--run_emu`, long-read route)
  - `<sample>_rel-abundance.tsv`: Emu's species profile. Columns are `tax_id`, `abundance` and the lineage from the database's taxonomy, plus `estimated counts` with `--keep-counts` (the default). The last three rows count the reads that were `unmapped`, `mapped_filtered` (alignment filters) and `mapped_unclassified` (assigned to species below the abundance threshold).
  - `<sample>_rel-abundance-threshold-<value>.tsv`: the same profile re-estimated without the species under `--min-abundance`, when Emu writes it.
  - `emu-combined-<rank>.tsv`, and `emu-combined-<rank>-counts.tsv` with `--keep-counts`: taxa by samples at each rank of `--emu_ranks` (`tax_id` and `genus` by default), from `emu combine-outputs`.
  - `log/<sample>.emu.log`: the run log, with the unclassified mapped read count.
  - `unclassified/` (with `--output-unclassified` in `--emu_args`): the unmapped, filtered and unclassified reads.

- `metax/` (with `--run_metax`)
  - `<sample>.profile.txt`: Metax's profile for one sample, as Metax writes it — tab-separated with no header row. The 13 columns are taxon name, taxid, rank, reads, depth, abundance, observed breadth, expected breadth, the breadth probability, fixed and flexible chunk breadth, expected flexible chunk breadth and the chunk probability; pathogen mode (`--host`) appends host names, host taxids and diseases.
  - `metax_combined.long.tsv`: every sample's rows under a named header, with a `sample` column. Observed over expected breadth is the OEBR Metax filters on.
  - `metax_combined.abundance.tsv`, `metax_combined.reads.tsv`: taxa by samples, keyed on NCBI taxid. A sample in which nothing passed the coverage filters is a column of zeros.
  - `log/<sample>.log`: the Metax run log.
  - `classify/<sample>.classify.txt.gz` (with `--metax_save_readclassifications`): one line per read with its most likely taxid and the likelihood of every candidate.

- `taxpasta/` (with `--run_taxpasta`)
  - `<profiler>.taxpasta.tsv` for each of `kraken2`, `bracken`, `krakenuniq` and `metaphlan` that ran: `taxonomy_id` plus one count column per sample, from the raw per-sample outputs. With `--taxpasta_args '--add-name --add-rank'` and a taxdump, name and rank columns too. The extension follows `--taxpasta_format`.

- `differential_abundance/` (with `--da_metadata`)
  - `<comparison>.<method>.results.tsv`: one row per taxon that passed the filters - `lfc`, `pvalue`, `qvalue`, `significant`, `status`, `n_present_sample`, `n_present_ref`. `lfc` is a log2 fold change, always the sample group over the reference group, with either method (ANCOM-BC2's natural-log estimate is converted). `qvalue` is Benjamini-Hochberg.
  - `status` is `tested`, or `absent_in_<group>` for a taxon ANCOM-BC2 does not test because one whole group has no reads of it. Those rows carry no `lfc` or p-value and are never `significant`; `n_present_sample` and `n_present_ref` say how many samples of each group hold the taxon, which is what tells a pathogen in every infected sample from a taxon seen once. ALDEx2 tests such taxa itself.
  - Tested on `bracken/bracken_combined_<level>.verdicts.filtered.tsv`: the combined Bracken table with every drop applied (host taxon and clade, evidence filters, negative controls) but no abundance thresholds, which the methods apply themselves.
  - `<comparison>.<method>.volcano.png`: log2 fold change against -log10(p), significant taxa labelled.

- `read_accounting/`
  - `reanatax.read_accounting.tsv`: one row per sample, raw reads through to classified reads. When a Kraken2 report exists, `nonhost_reads` is what Kraken2 received and `host_removed_reads` is the rest of what entered host depletion. With `--require_both_mates_unmapped` the HISAT2 summary cannot give either: it counts every pair that failed to align as a pair, including pairs whose other mate is host.
  - `reanatax_polya_mqc.tsv`: poly(A) carry-over diagnostic, with `--run_polya_check`.

</details>

The first table to open when a sample looks odd. `host_carryover_pct` and `nonhost_pct_of_raw` also appear in MultiQC's general statistics; a high carry-over means host depletion is leaking rather than that the sample is unusual.

### AI annotations

<details markdown="1">
<summary>Output files</summary>

- `ai/`
  - `taxonomy.ai_insight.md`: the LLM's narrative of the combined taxonomic profile.
- `multiqc_ai/`
  - `multiqc_report.html`: the MultiQC report with a summary under each section, and with the LLM endpoint scrubbed out.
  - `multiqc_data/section_mappings.txt`: which exported data table each section's summary was built from — the first thing to check if a summary looks like it is describing the wrong plot.
  - `multiqc_data/section_prompts.txt`: which sections were sent, and the model used.
- `qualimap_ai/<sample>/`
  - `qualimapReport.html`: the Qualimap report with an AI summary box under its Summary heading.

</details>

These directories only exist when `--llm_endpoint` was given. `qualimap_ai/` is an annotated copy alongside the pristine `qualimap/`; `multiqc_ai/` **replaces** `multiqc/`, because the unannotated report still contains the run's command line and therefore the endpoint. See [usage.md](usage.md) for the full behaviour.

Every box carries the model name, the timestamp, the generation rate and the table it was built from, under a "MUST always verify against the data" label. They are a reading aid for a report you should still read.

A sample whose summary reads `AI summary timed out. Please try again` was attempted and did not get a response within `--llm_timeout`; one with no box at all was either not selected in `--ai_insights` or had no data table to send.

## Exploring the results interactively

The taxonomic tables are meant to be explored, not just read. **exploreMetaTax**
is a Shiny app for exactly that — run with `--exploremetatax_bundle`, upload
`exploremetatax/reanatax.exploreMetaTax.tar.gz` as it is, and get filtering,
alpha and beta diversity (CLR, PERMANOVA), rarefaction, PCA, the ANCOM-BC2 /
ALDEx2 results against the same filters, a LifemapR taxonomy tree and
publication-ready exports. Upload the bundle rather than the `kraken2/` and
`bracken/` folders themselves: the app recognises files by name, and several of
the pipeline's names would be skipped or misread.

Two ways to run it:

- **Hosted (recommended):** <https://shiny-public.fgcz.uzh.ch/app/exploreMetaTax>
- **Self-contained:** [`apps/exploreMetaTax/`](../apps/exploreMetaTax/) ships a
  [shinylive](https://posit-dev.github.io/r-shinylive/) build that runs entirely
  in your browser — no server, and your data never leaves your machine. Serve it
  with any static web server; see that folder's README.

> [!TIP]
> The hosted app is likely to be **more up to date and considerably faster**.
> Prefer it, and use the self-contained build when the hosted instance is
> unreachable or your data must not leave your machine. If the self-contained
> version feels slow or misbehaves, try the hosted one before reporting a
> problem: R compiled to WebAssembly is several times slower than native R, and
> large datasets feel it.

### Databases

<details markdown="1">
<summary>Output files</summary>

Only with `--build_databases`, which writes these instead of an analysis:

- `databases/kraken2/`: `hash.k2d`, `opts.k2d`, `taxo.k2d`, `inspect.txt` and `seqid2taxid.map`, plus `database<N>mers.kmer_distrib` for each Bracken read length. Pass the directory as `--kraken2_db`.
- `databases/krakenuniq/`: `database.kdb`, `database.idx`, `taxDB` and their companions. Pass the directory as `--krakenuniq_db`.
- `databases/sylph/<db_name>.syldb`: the sketched genomes, for `--sylph_db`.
- `databases/<db_name>.sylph_taxonomy.tsv`: each genome's NCBI lineage, for `--sylph_taxonomy`, and a record of where every genome sits on the taxonomy.
- `databases/metaphlan/`: `<db_name>.pkl`, `<db_name>.fna` (the markers) and its six `*.bt2l` Bowtie2 files, for `--metaphlan_db` with `--metaphlan_index <db_name>`; and `<db_name>.mpa_species.tsv`, per species its genomes, coreness threshold, core families, the candidates rejected for coreness, for occurring in another species or in a screen sequence, and the markers kept, or why the species was left out.

</details>

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - `execution_report_*.html`, `execution_timeline_*.html`, `execution_trace_*.txt`, `pipeline_dag_*.html`: Nextflow run reports.
  - `reanatax_software_mqc_versions.yml`: version of every tool that ran.
  - `params_*.json`: the parameters the run used.

</details>

The trace file records CPU, memory and walltime actually used per task — the basis for tuning resource requests on your own data.
