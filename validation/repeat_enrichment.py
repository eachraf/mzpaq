"""Select repeat-associated plant reads and a matched control from a staged FASTQ."""

import argparse
import collections
import hashlib
import json
import pathlib
import random


BASE_CODES = {base: code for code, base in enumerate(b"ACGT")}


def canonical_kmers(sequence, length):
    mask = (1 << (2 * length)) - 1
    shift = 2 * (length - 1)
    forward = reverse = valid = 0
    for base in sequence:
        code = BASE_CODES.get(base)
        if code is None:
            valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << shift)
        valid += 1
        if valid >= length:
            yield min(forward, reverse)


def fastq_records(path):
    with path.open("rb") as stream:
        for index, header in enumerate(stream):
            sequence, separator, quality = (stream.readline() for _ in range(3))
            length = len(sequence.rstrip(b"\r\n"))
            if (not header.startswith(b"@") or not separator.startswith(b"+") or not quality
                    or length != len(quality.rstrip(b"\r\n"))):
                raise ValueError(f"Invalid four-line FASTQ record {index + 1}")
            yield index, sequence.rstrip(b"\r\n").upper(), header + sequence + separator + quality


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=pathlib.Path)
    parser.add_argument("--fastq", required=True, type=pathlib.Path)
    parser.add_argument("--output", required=True, type=pathlib.Path)
    parser.add_argument("--kmer", default=19, type=int)
    parser.add_argument("--reference-count", default=4, type=int)
    parser.add_argument("--read-hits", default=3, type=int)
    parser.add_argument("--seed", default=51903, type=int)
    args = parser.parse_args()
    if args.kmer < 1 or args.reference_count < 2 or args.read_hits < 1:
        parser.error("Expected a positive k-mer length and hit count, and a reference count of at least two")

    reference = args.reference.read_bytes()
    lines = reference.splitlines()
    if not lines or not lines[0].startswith(b">") or any(line.startswith(b">") for line in lines[1:]):
        raise ValueError("Expected a single reference FASTA interval")
    sequence = b"".join(lines[1:]).upper()
    counts = collections.Counter(canonical_kmers(sequence, args.kmer))
    panel = {word for word, count in counts.items() if count >= args.reference_count}
    del counts
    if not panel:
        raise ValueError("Reference interval has no k-mers meeting the repeat threshold")

    enriched = set()
    lengths = collections.Counter()
    candidates = collections.defaultdict(list)
    source_hash = hashlib.sha256()
    total = 0
    for index, read, record in fastq_records(args.fastq):
        source_hash.update(record)
        total += 1
        hits = panel.intersection(canonical_kmers(read, args.kmer))
        if len(hits) >= args.read_hits:
            enriched.add(index)
            lengths[len(read)] += 1
        elif not hits:
            candidates[len(read)].append(index)
    if not enriched:
        raise ValueError("No reads met the enrichment threshold")
    rng = random.Random(args.seed)
    control = set()
    for length, count in sorted(lengths.items()):
        if len(candidates[length]) < count:
            raise ValueError(f"Insufficient zero-hit control reads of length {length}")
        control.update(rng.sample(candidates[length], count))

    args.output.mkdir()
    enriched_hash = hashlib.sha256()
    control_hash = hashlib.sha256()
    with (args.output / "enriched.fastq").open("xb") as enriched_out, \
            (args.output / "control.fastq").open("xb") as control_out:
        for index, _, record in fastq_records(args.fastq):
            if index in enriched:
                enriched_out.write(record)
                enriched_hash.update(record)
            elif index in control:
                control_out.write(record)
                control_hash.update(record)

    report = {
        "reference": lines[0][1:].decode(),
        "reference_sha256": hashlib.sha256(reference).hexdigest(),
        "reference_bases": len(sequence),
        "source_sha256": source_hash.hexdigest(),
        "source_reads": total,
        "kmer_length": args.kmer,
        "minimum_reference_occurrences": args.reference_count,
        "minimum_distinct_read_hits": args.read_hits,
        "panel_kmers": len(panel),
        "control_seed": args.seed,
        "reads_per_sample": len(enriched),
        "read_lengths": dict(sorted(lengths.items())),
        "enriched_sha256": enriched_hash.hexdigest(),
        "control_sha256": control_hash.hexdigest(),
    }
    text = json.dumps(report, indent=2)
    (args.output / "selection.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
