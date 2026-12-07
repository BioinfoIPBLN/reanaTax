#!/usr/bin/env python3
"""
sra_source_fetch.py -- download a run that SRA holds only as the submitter's files.

Some runs are never converted by SRA. ENA then reports 0 bases and serves no
FASTQ, and NCBI's locator lists only the submitter's original files (type
"source") on public S3, so fastq-dl has nothing it can convert. On vectors_v2
PRJNA1376491 two such runs (116 GB each) failed all four download attempts.

This asks the locator about one run. If every file it lists is a FASTQ of type
"source", it downloads them over HTTPS, checks each against the locator's md5,
and writes them under fastq-dl's names: <prefix>_1/_2.fastq.gz (a file's read is
read from its name: _R1, _R2, _1, _2), or <prefix>.fastq.gz when no file names a
read. Several files for one read (lanes) are joined in name order; index reads
(_I1, _I2) are left out.

Exit 0: the run was fetched.
Exit 3: the locator lists converted SRA data, or could not be asked; fastq-dl
        is the right tool.
Exit 1: the run is source-only and could not be fetched or its files mapped.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import ssl
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

LOCATOR = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve"
NOT_SOURCE_ONLY = 3
CHUNK = 8 << 20
FASTQ = re.compile(r"^(?P<stem>.+?)\.(?:fastq|fq)(?P<gz>\.gz)?$", re.IGNORECASE)
READ = re.compile(r"(?:^|[._-])(?P<kind>[RI]?)(?P<number>[123])(?:[._-]\d{3})?$", re.IGNORECASE)


def log(message):
    print(f"[sra_source_fetch] {message}", file=sys.stderr, flush=True)


def ssl_context():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def locate(accession, context, tries=3):
    body = urllib.parse.urlencode({"acc": accession}).encode()
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(urllib.request.Request(LOCATOR, data=body), timeout=60, context=context) as reply:
                return json.load(reply)
        except (urllib.error.URLError, OSError, ValueError) as error:
            log(f"locator query {attempt}/{tries} for {accession} failed: {error}")
            time.sleep(10 * attempt)
    return None


def read_of(name):
    """(read number or None, gzipped) for a FASTQ file name; None if it is not a FASTQ."""
    match = FASTQ.match(name)
    if not match:
        return None
    read = READ.search(match.group("stem"))
    if not read:
        return (None, bool(match.group("gz")))
    if read.group("kind").upper() == "I":
        return ("index", bool(match.group("gz")))
    return (int(read.group("number")), bool(match.group("gz")))


def plan(accession, prefix, files):
    """{output name: [file entries in order]}, or SystemExit naming what does not fit."""
    names = ", ".join(entry["name"] for entry in files)
    reads = {}
    for entry in files:
        if not all(entry.get(field) for field in ("name", "size", "md5")):
            raise SystemExit(f"ERROR: the locator lists a source file of {accession} without a name, size or md5: {entry}")
        kind = read_of(entry["name"])
        if kind is None:
            raise SystemExit(
                f"ERROR: {accession} is held by SRA only as the submitter's files, and not all of them are FASTQ: "
                f"{names}. Only FASTQ (optionally gzipped) source files can be fetched."
            )
        number, gzipped = kind
        entry["gzipped"] = gzipped
        if number == "index":
            log(f"{entry['name']} is an index read; left out")
            continue
        reads.setdefault(number, []).append(entry)
    for entries in reads.values():
        entries.sort(key=lambda entry: entry["name"])
    if set(reads) == {None} or set(reads) == {1}:
        return {f"{prefix}.fastq.gz": reads.get(None, reads.get(1))}
    if set(reads) == {1, 2} and len(reads[1]) == len(reads[2]):
        return {f"{prefix}_1.fastq.gz": reads[1], f"{prefix}_2.fastq.gz": reads[2]}
    raise SystemExit(
        f"ERROR: {accession} is held by SRA only as the submitter's files, and their names do not say which "
        f"read each holds: {names}. Download them yourself and give the run as local FASTQs."
    )


def fetch(entry, sink, context, tries=10):
    """Stream one object into sink, resuming with HTTP ranges; return its md5."""
    links = [location["link"] for location in entry.get("locations", []) if location.get("link", "").startswith("https://")]
    if not links:
        raise SystemExit(f"ERROR: the locator gives no HTTPS link for {entry['name']}.")
    size = int(entry["size"])
    digest = hashlib.md5()
    done = 0
    started = time.monotonic()
    for attempt in range(1, tries + 1):
        link = links[(attempt - 1) % len(links)]
        request = urllib.request.Request(link, headers={"Range": f"bytes={done}-"} if done else {})
        try:
            with urllib.request.urlopen(request, timeout=300, context=context) as reply:
                if done and reply.status != 206:
                    raise OSError(f"server ignored the range request (HTTP {reply.status})")
                while True:
                    chunk = reply.read(CHUNK)
                    if not chunk:
                        break
                    digest.update(chunk)
                    sink.write(chunk)
                    done += len(chunk)
        except (urllib.error.URLError, OSError) as error:
            log(f"{entry['name']}: transfer {attempt}/{tries} stopped at {done} of {size} bytes: {error}")
            if attempt == tries:
                raise SystemExit(f"ERROR: could not download {entry['name']} ({done} of {size} bytes).")
            time.sleep(min(60, 5 * attempt))
            continue
        if done == size:
            break
        log(f"{entry['name']}: stream ended at {done} of {size} bytes; resuming")
    if done != size:
        raise SystemExit(f"ERROR: {entry['name']}: {done} bytes downloaded, the locator lists {size}.")
    seconds = time.monotonic() - started
    log(f"{entry['name']}: {size} bytes in {seconds:.0f} s ({size / max(seconds, 1) / 1e6:.0f} MB/s)")
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--accession", required=True, help="the run accession (SRR/ERR/DRR)")
    parser.add_argument("--prefix", required=True, help="output names: <prefix>_1.fastq.gz, <prefix>_2.fastq.gz")
    args = parser.parse_args()

    context = ssl_context()
    answer = locate(args.accession, context)
    if answer is None:
        log(f"the locator could not be asked about {args.accession}; leaving it to fastq-dl")
        return NOT_SOURCE_ONLY
    results = answer.get("result", []) if isinstance(answer, dict) else []
    files = [
        entry
        for result in results
        if isinstance(result, dict) and str(result.get("status")) == "200"
        for entry in result.get("files", [])
    ]
    types = sorted({str(entry.get("type")) for entry in files})
    if not files or types != ["source"]:
        log(f"{args.accession}: the locator lists {', '.join(types) or 'no files'}; leaving it to fastq-dl")
        return NOT_SOURCE_ONLY

    outputs = plan(args.accession, args.prefix, files)
    log(
        f"{args.accession} is held by SRA only as the submitter's files; fetching "
        + "; ".join(f"{', '.join(entry['name'] for entry in entries)} -> {name}" for name, entries in outputs.items())
    )
    rows = []
    try:
        for name, entries in outputs.items():
            with open(name, "wb") as handle:
                for entry in entries:
                    sink = handle if entry["gzipped"] else gzip.GzipFile(fileobj=handle, mode="wb", compresslevel=1)
                    md5 = fetch(entry, sink, context)
                    if sink is not handle:
                        sink.close()
                    if md5 != entry["md5"]:
                        raise SystemExit(f"ERROR: {entry['name']}: md5 {md5}, the locator lists {entry['md5']}.")
                    rows.append([args.accession, entry["name"], str(entry["size"]), entry["md5"], name])
    except BaseException:
        for name in outputs:
            if os.path.exists(name):
                os.remove(name)
        raise

    with open(f"{args.prefix}-run-info.tsv", "w", encoding="utf-8") as handle:
        handle.write("run_accession\tsource_file\tbytes\tmd5\tfastq\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")
    with open(f"{args.prefix}.sra_source.txt", "w", encoding="utf-8") as handle:
        handle.write(
            f"{args.accession}: SRA holds only the submitter's files; fetched "
            + ", ".join(row[1] for row in rows)
            + ", md5-checked\n"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
