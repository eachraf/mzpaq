"""Simulate single-end FASTQ from a reference interval and verify codec round trips."""

import argparse
import collections
import datetime
import json
import math
import os
import pathlib
import platform
import random
import tarfile

from benchmark import ROOT, archive_stats, digest, find_tool, measured


DNA = b"ACGT"
COMPLEMENT = bytes.maketrans(DNA, b"TGCA")


def simulate(reference, output, length, coverage, seed):
    lines = reference.read_bytes().splitlines()
    if not lines or not lines[0].startswith(b">") or any(line.startswith(b">") for line in lines[1:]):
        raise ValueError("Expected a single FASTA reference interval")
    sequence = b"".join(lines[1:]).upper()
    starts = []
    valid_run = 0
    for pos, base in enumerate(sequence):
        valid_run = valid_run + 1 if base in DNA else 0
        if valid_run >= length:
            starts.append(pos + 1 - length)
    if not starts:
        raise ValueError("No reference window contains enough unambiguous bases")

    kmers = collections.Counter()
    for pos in range(len(sequence) - 30):
        kmer = sequence[pos:pos + 31]
        if all(base in DNA for base in kmer):
            kmers[min(kmer, kmer.translate(COMPLEMENT)[::-1])] += 1
    kmer_windows = sum(kmers.values())
    repeated_windows = sum(count for count in kmers.values() if count > 1)

    rng = random.Random(seed)
    count = math.ceil(coverage * len(sequence) / length)
    probabilities = [10 ** (-q / 10) for q in range(42)]
    substitutions = 0
    with output.open("xb") as out:
        for read in range(count):
            start = rng.choice(starts)
            fragment = sequence[start:start + length]
            if rng.getrandbits(1):
                fragment = fragment.translate(COMPLEMENT)[::-1]
            bases, qualities = bytearray(fragment), bytearray()
            bias = rng.gauss(0, 2.5)
            for pos in range(length):
                cycle = pos / max(length - 1, 1)
                q = max(5, min(41, round(36 - 12 * cycle * cycle + bias + rng.gauss(0, 2))))
                qualities.append(q + 33)
                if rng.random() < probabilities[q]:
                    bases[pos] = rng.choice(DNA.replace(bytes([bases[pos]]), b""))
                    substitutions += 1
            header = f"@SIM:1:MAIZE:1:1101:{read // 1000}:{read % 1000} 1:N:0:ACGT\n".encode()
            out.write(header + bases + b"\n+\n" + qualities + b"\n")
    return {
        "reference_header": lines[0][1:].decode(),
        "reference_sha256": digest(reference),
        "reference_bases": len(sequence),
        "valid_start_positions": len(starts),
        "canonical_31mer_windows": kmer_windows,
        "repeated_31mer_windows": repeated_windows,
        "read_length": length,
        "coverage": count * length / len(sequence),
        "seed": seed,
        "reads": count,
        "sequence_bases": count * length,
        "substitutions": substitutions,
        "fastq_bytes": output.stat().st_size,
        "fastq_sha256": digest(output),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=pathlib.Path, required=True)
    platform_exe = ROOT / ("build/mzpaq.exe" if os.name == "nt" else "build-linux/mzpaq")
    parser.add_argument("--mzpaq", type=pathlib.Path, default=platform_exe)
    parser.add_argument("--spring", action="append", nargs=2, default=[], metavar=("LABEL", "EXECUTABLE"))
    parser.add_argument("--spring2", action="append", nargs=2, default=[], metavar=("LABEL", "EXECUTABLE"))
    parser.add_argument("--grouped", action="store_true", help="also test the experimental grouped sequence codec")
    parser.add_argument("--match-rc", action="store_true", help="also test reverse-complement matching")
    parser.add_argument("--read-length", type=int, default=150)
    parser.add_argument("--coverage", type=float, default=30)
    parser.add_argument("--seed", type=int, default=51903)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--block-size", type=int, default=32 * 1024 * 1024)
    args = parser.parse_args()
    if args.read_length < 1 or args.threads < 1 or not math.isfinite(args.coverage) or args.coverage <= 0:
        parser.error("Read length, coverage, and worker count must be positive")
    comparators = args.spring + args.spring2
    if any(not label.isascii() or not label.replace("-", "").isalnum() for label, _ in comparators):
        parser.error("Spring labels may contain only ASCII letters, digits, and hyphens")
    modes = ["mzpaq-default", "context", "match", "dictionary"]
    if args.match_rc:
        modes.append("match-rc")
    if args.grouped:
        modes.append("grouped")
    labels = modes + ["gzip-6"] + [label for label, _ in comparators]
    if len(set(labels)) != len(labels):
        parser.error("Codec labels must be unique")
    if not 1024 <= args.block_size <= 64 * 1024 * 1024:
        parser.error("Block size must be between 1024 and 67108864 bytes")

    gzip = find_tool("gzip")
    if gzip is None:
        parser.error("gzip is required for the gzip-6 baseline")
    mzpaq = args.mzpaq.resolve()
    spring = [(label, pathlib.Path(path).resolve()) for label, path in comparators]
    spring2_labels = {label for label, _ in args.spring2}
    for path in (args.reference, mzpaq, *(path for _, path in spring)):
        if not path.is_file():
            parser.error(f"File not found: {path}")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output = ROOT / "validation" / "runs" / "maize-ngs-benchmark" / stamp
    output.mkdir(parents=True)
    source = output / "simulated.fastq"
    simulation = simulate(args.reference, source, args.read_length, args.coverage, args.seed)
    results = {"simulation": simulation, "platform": platform.platform(), "threads": args.threads, "mzpaq_block_size": args.block_size,
               "tools": {label: digest(path) for label, path in [("mzpaq", mzpaq), ("gzip", gzip), *spring]},
               "measurements": []}
    report = output / "results.json"
    report.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"RESULTS={report}", flush=True)
    print(json.dumps(simulation), flush=True)
    workers = ["--threads", args.threads]

    def benchmark(label, archive, restored, compress, decompress, mzpaq_mode=False, piping=False):
        c = measured(compress, output / f"{label}-compress.log",
                     output=archive if piping else None, input_path=source if piping else None)
        d = measured(decompress, output / f"{label}-decompress.log",
                     output=restored if piping else None, input_path=archive if piping else None)
        matches = digest(restored) == simulation["fastq_sha256"]
        row = {"label": label, "archive_bytes": archive.stat().st_size,
               "ratio": simulation["fastq_bytes"] / archive.stat().st_size,
               "compression": c, "decompression": d, "sha256_match": matches}
        if mzpaq_mode:
            row["streams"] = archive_stats(archive)
            row["sequence_bits_per_base"] = row["streams"]["streams"]["dna"]["encoded_bytes"] * 8 / simulation["sequence_bases"]
        elif not piping and tarfile.is_tarfile(archive):
            with tarfile.open(archive) as container:
                row["members"] = {member.name: member.size for member in container if member.isfile()}
            read_members = [size for name, size in row["members"].items()
                            if pathlib.PurePosixPath(name).name.startswith("read_")]
            if read_members:
                row["packed_read_members_bytes"] = sum(read_members)
                row["packed_read_members_bits_per_base"] = sum(read_members) * 8 / simulation["sequence_bases"]
        results["measurements"].append(row)
        report.write_text(json.dumps(results, indent=2), encoding="utf-8")
        if not matches:
            raise RuntimeError(f"{label} did not round-trip byte for byte")
        restored.unlink()
        print(f"{label}: {row['archive_bytes']} bytes, ratio {row['ratio']:.3f}, "
              f"{c['wall_seconds']:.3f}s compress, {d['wall_seconds']:.3f}s decompress; SHA-256 matches", flush=True)

    for mode in modes:
        archive, restored = output / f"{mode}.mzq", output / f"{mode}-restored.fastq"
        options = [] if mode == "mzpaq-default" else ["--headers", "fields", "--quality", "adaptive", "--sequence", mode]
        benchmark(mode, archive, restored,
                  [mzpaq, "compress", source, archive, *options, "--block-size", args.block_size, *workers],
                  [mzpaq, "decompress", archive, restored, *workers], mzpaq_mode=True)

    archive, restored = output / "baseline.gz", output / "gzip-restored.fastq"
    benchmark("gzip-6", archive, restored, [gzip, "-6", "-c"], [gzip, "-d", "-c"], piping=True)

    for label, exe in spring:
        archive, restored = output / f"{label}.spring", output / f"{label}-restored.fastq"
        input_flag = "-R1" if label in spring2_labels else "-i"
        benchmark(label, archive, restored, [exe, "-c", input_flag, source, "-o", archive, "-t", args.threads],
                  [exe, "-d", "-i", archive, "-o", restored, "-t", args.threads])


if __name__ == "__main__":
    main()
