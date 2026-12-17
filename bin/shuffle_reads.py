#!/usr/bin/env python3
"""
shuffle_reads.py -- destroy the sequence, keep the composition.

Every other filter in this pipeline asks whether a taxon's evidence is strong.
This one asks a different question: how much evidence would this database have
produced from reads that contain no biological sequence at all?

A k-mer classifier matches exact substrings, so its false positives are driven
by base composition. An AT-rich read finds AT-rich genomes; a poly-G tail from
two-colour chemistry finds whatever GC-rich organism happens to be in the
database. Shuffling a read leaves its length, its GC content and its
dinucleotide frequencies exactly where they were and destroys every 35-mer it
contained, so the taxa that still collect reads afterwards are being called on
composition alone. Their real counts are not evidence of anything.

This is a NEGATIVE CONTROL, not a filter of the usual kind. It does not judge a
taxon against a threshold that someone chose; it measures how many reads that
taxon attracts from noise with the same composition as the real library, and
that number is directly comparable to its real count.

Three shuffles, in decreasing order of how conservative they are:

  dinuc    Altschul-Erickson: an Euler-path walk that preserves the exact
           dinucleotide frequency as well as the base composition. The default,
           and the honest one. Most compositional bias in a genome is
           dinucleotide-level (CpG depletion above all), so a shuffle that
           discards it understates how many chance matches real data produces.
  mono     a plain permutation of the bases. Preserves GC content and nothing
           else, so it is the weakest null and will flag fewer taxa.
  reverse  the read read backwards - NOT reverse-complemented, which would be a
           real sequence and would map. Deterministic, free, and preserves
           every compositional statistic there is, including the trinucleotide
           spectrum. Its weakness is that a palindromic or low-complexity
           stretch survives it unchanged, so a homopolymer-driven false
           positive stays a false positive - which is a reason to use it, if
           that is the artefact being chased.

Quality strings are carried through unchanged for the two permutation methods
(Kraken2 does not read them) and reversed alongside the sequence for `reverse`,
so the record stays internally consistent for anything downstream that does.

A fixed seed is required, not optional. A control whose result changes between
runs of the same pipeline is not a control.

The library is shuffled in chunks of CHUNK fragments, each with its own random
stream seeded from (seed, chunk number), on --threads worker processes, and the
chunks are written back in order as gzip members (level 6). The output depends
only on the seed and the input, never on the number of threads. A single
interpreter shuffled about 4,400 reads a second, so a 48 M-pair library did not
finish in 4 h.
"""
import argparse
import collections
import gzip
import itertools
import multiprocessing
import random
import sys

CHUNK = 100_000


def open_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_chunks(paths, max_reads):
    """Yield (index, [lines of each mate]) for CHUNK fragments at a time."""
    handles = [open_maybe_gzip(path) for path in paths]
    try:
        taken = 0
        for index in itertools.count():
            want = CHUNK if not max_reads else min(CHUNK, max_reads - taken)
            if want <= 0:
                return
            mates = [list(itertools.islice(handle, 4 * want)) for handle in handles]
            for path, lines in zip(paths, mates):
                if len(lines) % 4:
                    raise SystemExit(
                        f"[shuffle_reads] '{path}' ends mid-record. A truncated FASTQ would make the "
                        "control disagree with the real classification for reasons that have nothing "
                        "to do with composition."
                    )
            if len({len(lines) for lines in mates}) > 1:
                raise SystemExit("[shuffle_reads] the mate files hold different numbers of reads.")
            if not mates[0]:
                return
            taken += len(mates[0]) // 4
            yield index, mates
            if len(mates[0]) < 4 * want:
                return
    finally:
        for handle in handles:
            handle.close()


def mono_shuffle(sequence, rng):
    bases = list(sequence)
    rng.shuffle(bases)
    return "".join(bases)


def dinuc_shuffle(sequence, rng):
    """Altschul-Erickson dinucleotide-preserving shuffle.

    The sequence is an Eulerian path through a multigraph whose vertices are the
    symbols and whose edges are the observed dinucleotides. Any other Eulerian
    path with the same first and last symbol has, by construction, the identical
    dinucleotide count - so the problem is to draw one uniformly. The standard
    construction: pick a random spanning tree of the vertices oriented towards
    the last symbol, shuffle each vertex's outgoing edges freely, then move the
    edge that belongs to the tree to the end of that vertex's list. That last
    step is what guarantees the walk cannot strand itself, and is the whole
    content of the algorithm.
    """
    if len(sequence) < 3:
        return sequence

    first, last = sequence[0], sequence[-1]
    edges = {}
    for source, target in zip(sequence, sequence[1:]):
        edges.setdefault(source, []).append(target)

    vertices = sorted(set(sequence))
    if len(vertices) == 1:
        return sequence

    # A random arborescence towards `last`, drawn with Wilson's algorithm: from
    # each vertex not yet in the tree, follow a random outgoing edge at every
    # step until the tree is reached, and keep the last edge taken from each
    # vertex on the way. Every symbol but `last` has an edge leaving it and the
    # read itself is a path from each of them to `last`, so the walk always
    # arrives. Drawing one edge per vertex and starting over whenever they did
    # not all lead to `last` gave up after 100 attempts on the reads where that
    # is rare - one ending in its only `N`, say - and fell back to a plain
    # permutation, which does not keep the dinucleotides.
    tree_edge = {}
    in_tree = {last}
    for vertex in vertices:
        taken = {}
        current = vertex
        while current not in in_tree:
            taken[current] = rng.choice(edges[current])
            current = taken[current]
        current = vertex
        while current not in in_tree:
            tree_edge[current] = taken[current]
            in_tree.add(current)
            current = taken[current]

    walk_edges = {}
    for vertex, targets in edges.items():
        remaining = list(targets)
        chosen = tree_edge.get(vertex)
        if chosen is not None:
            remaining.remove(chosen)
        rng.shuffle(remaining)
        if chosen is not None:
            remaining.append(chosen)
        walk_edges[vertex] = remaining

    positions = dict.fromkeys(walk_edges, 0)
    out = [first]
    current = first
    for _step in range(len(sequence) - 1):
        index = positions[current]
        following = walk_edges[current][index]
        positions[current] = index + 1
        out.append(following)
        current = following
    return "".join(out)


def shuffle_chunk(job):
    """(gzip member per mate, fragments, bases, GC) for one chunk, from its own seeded stream."""
    index, mates, method, seed = job
    rng = random.Random(f"{seed}:{index}")
    shuffler = {"mono": mono_shuffle, "dinuc": dinuc_shuffle}.get(method)
    bases = gc = 0
    members = []
    for lines in mates:
        out = []
        for start in range(0, len(lines), 4):
            name, sequence, plus, quality = (line.rstrip("\n") for line in lines[start:start + 4])
            upper = sequence.upper()
            bases += len(upper)
            gc += upper.count("G") + upper.count("C")
            if method == "reverse":
                sequence, quality = sequence[::-1], quality[::-1]
            else:
                sequence = shuffler(upper, rng)
            out.append(f"{name}\n{sequence}\n{plus}\n{quality}\n")
        members.append(gzip.compress("".join(out).encode("utf-8"), compresslevel=6))
    return members, len(mates[0]) // 4, bases, gc


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reads", nargs="+", required=True, help="one or two FASTQ files")
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--method", default="dinuc", choices=("dinuc", "mono", "reverse"))
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument(
        "--max-reads",
        type=int,
        default=0,
        help="shuffle only the first N reads (pairs); 0 takes the whole library",
    )
    parser.add_argument("--threads", type=int, default=1, help="worker processes; the output does not depend on it")
    parser.add_argument("--stats", default=None, help="write a one-line accounting TSV here")
    args = parser.parse_args()

    if len(args.reads) > 2:
        sys.exit(f"[shuffle_reads] expected one or two FASTQ files, got {len(args.reads)}.")

    # Mates are read in lockstep so that truncation by --max-reads keeps the
    # pairing: Kraken2 reads a pair as one fragment and a half-truncated file
    # would silently change what the control is counting.
    jobs = ((index, mates, args.method, args.seed) for index, mates in read_chunks(args.reads, args.max_reads))
    suffixes = ["_1", "_2"] if len(args.reads) == 2 else [""]
    outputs = [open(f"{args.prefix}_shuffled{suffix}.fastq.gz", "wb") for suffix in suffixes]
    written = bases = gc = 0

    def keep(result):
        nonlocal written, bases, gc
        members, fragments, chunk_bases, chunk_gc = result
        for handle, member in zip(outputs, members):
            handle.write(member)
        written += fragments
        bases += chunk_bases
        gc += chunk_gc

    try:
        if args.threads <= 1:
            for job in jobs:
                keep(shuffle_chunk(job))
        else:
            # At most two chunks per worker in flight, so memory stays bounded
            # whatever the library size; results are taken back in chunk order.
            with multiprocessing.Pool(args.threads) as pool:
                pending = collections.deque()
                for job in jobs:
                    pending.append(pool.apply_async(shuffle_chunk, (job,)))
                    if len(pending) >= 2 * args.threads:
                        keep(pending.popleft().get())
                while pending:
                    keep(pending.popleft().get())
        if written == 0:
            for handle in outputs:
                handle.write(gzip.compress(b"", compresslevel=6))
    finally:
        for handle in outputs:
            handle.close()

    if args.stats:
        with open(args.stats, "w", encoding="utf-8") as handle:
            handle.write("sample\tmethod\tseed\tfragments_shuffled\tbases\tgc_fraction\n")
            handle.write(
                f"{args.prefix}\t{args.method}\t{args.seed}\t{written}\t{bases}\t"
                f"{gc / bases if bases else 0:.6f}\n"
            )

    print(
        f"[shuffle_reads] {args.prefix}: {written} fragment(s) shuffled by '{args.method}' "
        f"(seed {args.seed}, {args.threads} thread(s)), GC {100 * gc / bases if bases else 0:.2f}%.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
