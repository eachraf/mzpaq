"""Reproducible, sequential real-FASTQ validation. Standard library only.

Run from the project directory with Python 3.9 or later. See
validation/README.md for Windows and Linux examples.

No network requests. Original inputs are never modified. Each invocation creates
a new run directory. Windows process counters supply peak working set and CPU
time; other platforms record wall time and leave unavailable metrics null.
"""
import argparse
import collections
import ctypes
import datetime
import gzip
import hashlib
import json
import os
import pathlib
import platform
import shutil
import struct
import subprocess
import sys
import time
import zlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
MIB = 1024 * 1024
CODECS = {0: "raw", 1: "header", 2: "dna", 3: "lzma", 4: "zpaq", 5: "header-fields",
          6: "quality-adaptive", 7: "dna-match", 8: "dna-dictionary", 9: "dna-grouped", 10: "dna-match-rc"}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(MIB), b""):
            h.update(chunk)
    return h.hexdigest()


def find_tool(name):
    executable = shutil.which(name)
    if executable:
        return pathlib.Path(executable)
    if os.name == "nt":
        fallback = pathlib.Path("C:/rtools45/usr/bin") / f"{name}.exe"
        if fallback.is_file():
            return fallback
    return None


def counters(process):
    if os.name != "nt":
        return {"peak_working_set_bytes": None, "cpu_seconds": None}
    from ctypes import wintypes

    class Memory(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
            (name, ctypes.c_size_t) for name in (
                "PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage",
                "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage",
                "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage", "PrivateUsage")]

    psapi = ctypes.WinDLL("psapi", use_last_error=True)
    psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD]
    psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
    memory = Memory()
    memory.cb = ctypes.sizeof(memory)
    if not psapi.GetProcessMemoryInfo(wintypes.HANDLE(int(process._handle)), ctypes.byref(memory), memory.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(wintypes.FILETIME)] * 4
    kernel.GetProcessTimes.restype = wintypes.BOOL
    creation, exit_time, kernel_time, user = (wintypes.FILETIME() for _ in range(4))
    if not kernel.GetProcessTimes(wintypes.HANDLE(int(process._handle)), ctypes.byref(creation),
                                  ctypes.byref(exit_time), ctypes.byref(kernel_time), ctypes.byref(user)):
        raise ctypes.WinError(ctypes.get_last_error())
    ticks = lambda ft: (ft.dwHighDateTime << 32) | ft.dwLowDateTime
    return {"peak_working_set_bytes": memory.PeakWorkingSetSize,
            "cpu_seconds": (ticks(kernel_time) + ticks(user)) / 10_000_000}


def measured(command, log, output=None, input_path=None, timeout=1200):
    """Measure only the child process, including its startup and disk I/O."""
    started = time.perf_counter()
    with log.open("wb") as stderr:
        stdin = input_path.open("rb") if input_path else subprocess.DEVNULL
        stdout = output.open("xb") if output else subprocess.DEVNULL
        try:
            process = subprocess.Popen(list(map(str, command)), stdin=stdin, stdout=stdout, stderr=stderr)
            try:
                code = process.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
                raise
            seconds = time.perf_counter() - started
            result = {"command": list(map(str, command)), "wall_seconds": seconds,
                      "return_code": code, **counters(process)}
        finally:
            if input_path:
                stdin.close()
            if output:
                stdout.close()
    if code:
        raise RuntimeError(f"exit {code}: {command}\n{log.read_text(errors='replace')}")
    return result


def read_sample(source, target, budget):
    """Select a prefix of whole four-line records; validate independently."""
    opener = gzip.open if source.suffix == ".gz" else open
    count = total = bases = 0
    minimum, maximum = None, 0
    lengths = collections.Counter()
    alphabet = collections.Counter()
    headers = qualities = separators = 0
    with opener(source, "rb") as stream, target.open("xb") as out:
        while total < budget:
            lines = [stream.readline()]
            if not lines[0]:
                break
            lines.extend(stream.readline() for _ in range(3))
            if any(not line for line in lines):
                raise ValueError(f"truncated record in {source}")
            stripped = [line.rstrip(b"\n").removesuffix(b"\r") for line in lines]
            if not stripped[0].startswith(b"@") or not stripped[2].startswith(b"+"):
                raise ValueError(f"non-four-line FASTQ in {source}")
            sequence, quality = stripped[1], stripped[3]
            if len(sequence) != len(quality):
                raise ValueError(f"length mismatch in {source}")
            if any(c < 33 or c > 126 for c in sequence + quality):
                raise ValueError(f"non-printable sequence or quality in {source}")
            block = b"".join(lines)
            out.write(block)
            count += 1
            total += len(block)
            bases += len(sequence)
            lengths[len(sequence)] += 1
            minimum = len(sequence) if minimum is None else min(minimum, len(sequence))
            maximum = max(maximum, len(sequence))
            alphabet.update(sequence)
            headers += len(stripped[0])
            qualities += len(quality)
            separators += len(stripped[2])
    if not count:
        raise ValueError(f"empty input: {source}")
    return {"source": str(source), "source_bytes": source.stat().st_size,
            "source_sha256": digest(source), "sample": str(target), "sample_bytes": total,
            "sample_sha256": digest(target), "selection": "first complete records reaching the byte budget",
            "records": count, "bases": bases, "min_read_length": minimum, "max_read_length": maximum,
            "distinct_read_lengths": len(lengths), "mean_read_length": bases / count,
            "sequence_alphabet": "".join(chr(c) for c in sorted(alphabet)),
            "sequence_N_count": alphabet[ord("N")] + alphabet[ord("n")],
            "header_bytes": headers, "quality_bytes": qualities, "separator_bytes": separators}


def archive_stats(path):
    names = ("metadata", "headers", "dna", "qualities")
    summary = {name: {"decoded_bytes": 0, "encoded_bytes": 0, "codecs": {}} for name in names}
    count = 0
    with path.open("rb") as stream:
        header = stream.read(32)
        if header[:8] != b"MZPAQCPP" or zlib.crc32(header[:28]) != struct.unpack_from("<I", header, 28)[0]:
            raise ValueError("invalid archive header")
        while True:
            frame = stream.read(36)
            if len(frame) != 36 or zlib.crc32(frame[:32]) != struct.unpack_from("<I", frame, 32)[0]:
                raise ValueError("invalid frame checksum")
            if frame[:4] == b"END1":
                if stream.read(1):
                    raise ValueError("trailing archive data")
                break
            if frame[:4] != b"BLK1":
                raise ValueError("invalid frame tag")
            count += 1
            size = struct.unpack_from("<Q", frame, 20)[0]
            payload = stream.read(size)
            if zlib.crc32(payload) != struct.unpack_from("<I", frame, 28)[0]:
                raise ValueError("invalid payload checksum")
            offset = 0
            for name in names:
                codec, raw, encoded = struct.unpack_from("<BQQ", payload, offset)
                row = summary[name]
                row["decoded_bytes"] += raw
                row["encoded_bytes"] += encoded
                codec_name = CODECS[codec]
                row["codecs"][codec_name] = row["codecs"].get(codec_name, 0) + 1
                offset += 17 + encoded
            if offset != len(payload):
                raise ValueError("invalid payload length")
    return {"blocks": count, "streams": summary,
            "container_overhead_bytes": path.stat().st_size - sum(v["encoded_bytes"] for v in summary.values())}


def save_report(run, result):
    (run / "results.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    lines = ["# Real FASTQ validation", "", f"Run: {result['started_utc']}", "",
             f"Status: **{result['status']}**", "",
             "## Method", "",
             "Local source files were read without modification. Samples are deterministic prefixes of complete FASTQ records.",
             f"Runs are sequential. MZPAQ used a {result['block_size']:,}-byte block budget and {result['threads']} workers.",
             "Wall time includes process startup and disk I/O; no cache flush or warmup was performed.",
             ("Peak RAM is the Windows peak working set for the child process."
              if os.name == "nt" else "Peak RAM and CPU time are unavailable on this platform."),
             "MiB means 1,048,576 bytes. Compression ratio = original bytes / archive bytes.",
             ("The sequence comparison uses field-grouped headers, adaptive quality scores, and DNA level 2."
              if result["compare_sequences"] else
              "The gzip and XZ baselines read from standard input, so they omit source filenames and timestamps."),
             "Timing figures are exploratory single-run observations, not publication-grade estimates.", "",
             "## Environment", "", f"- OS: {result['environment']['platform']}",
             f"- CPU: {result['environment']['processor']}",
             f"- Logical CPUs: {result['environment']['logical_cpus']}",
             f"- Executable SHA-256: `{result['executable_sha256']}`", "",
             "## Samples", "",
             "| Sample | MiB | Reads | Length range | Distinct lengths | SHA-256 |",
             "| --- | ---: | ---: | --- | ---: | --- |"]
    for name, sample in result["samples"].items():
        lines.append(f"| {name} | {sample['sample_bytes']/MIB:.3f} | {sample['records']:,} | "
                     f"{sample['min_read_length']}–{sample['max_read_length']} | {sample['distinct_read_lengths']} | `{sample['sample_sha256']}` |")
    lines += ["", "Source mapping:", ""]
    for name, sample in result["samples"].items():
        lines.append(f"- **{name}**: `{pathlib.Path(sample['source']).name}`")
    lines += ["", "## Measurements", "",
              "| Sample | Configuration | Archive MiB | Ratio | Sequence bits/base | Compress s | Decompress s | Compress MiB/s | Decompress MiB/s | Peak RAM C/D MiB | SHA-256 match |",
              "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |"]
    for row in result["measurements"]:
        c, d = row["compression"], row["decompression"]
        bpb = row["sequence_bits_per_base"]
        sequence = f"{bpb:.4f}" if bpb is not None else "N/A"
        memory = lambda r: f"{r['peak_working_set_bytes']/MIB:.1f}" if r["peak_working_set_bytes"] else "N/A"
        lines.append(f"| {row['sample']} | {row['configuration']} | {row['archive_bytes']/MIB:.3f} | "
                     f"{row['ratio']:.3f}× | {sequence} | {c['wall_seconds']:.3f} | {d['wall_seconds']:.3f} | "
                     f"{row['input_bytes']/MIB/c['wall_seconds']:.3f} | {row['input_bytes']/MIB/d['wall_seconds']:.3f} | "
                     f"{memory(c)} / {memory(d)} | {'PASS' if row['sha256_match'] else 'FAIL'} |")
    if "error" in result:
        lines += ["", "## Failure", "", result["error"]]
    lines += ["", "## Interpretation limits", "",
              "Read length, redundancy, and quality-score distributions affect these results. Prefix samples can be biased.",
              "Measurements apply to the sampled prefixes and the recorded settings.",
              "Complete source/sample hashes, commands, exit codes, CPU times, archive stream sizes, and validation timings are in results.json.", ""]
    (run / "REPORT.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample-mib", type=int, default=16)
    parser.add_argument("--compare-sequences", action="store_true", help="compare all sequence modes")
    parser.add_argument("--block-size", type=int, help="MZPAQ block budget in bytes (8 MiB or 32 MiB in sequence comparison)")
    parser.add_argument("--threads", type=int, default=1, help="MZPAQ worker count")
    default_exe = ROOT / ("build/mzpaq.exe" if os.name == "nt" else "build-linux/mzpaq")
    parser.add_argument("--exe", type=pathlib.Path, default=default_exe,
                        help="path to the MZPAQ executable (defaults to the platform build output)")
    parser.add_argument("--gzip", type=pathlib.Path, help="path to gzip (defaults to automatic lookup)")
    parser.add_argument("--xz", type=pathlib.Path, help="path to xz (defaults to automatic lookup)")
    parser.add_argument("--input", type=pathlib.Path, action="append", required=True,
                        help="FASTQ or gzip-compressed FASTQ path, repeat for each source")
    args = parser.parse_args()
    if not 1 <= args.sample_mib <= 1024:
        parser.error("--sample-mib must be between 1 and 1024")
    if args.block_size is None:
        args.block_size = (32 if args.compare_sequences else 8) * MIB
    if not 1024 <= args.block_size <= 64 * MIB:
        parser.error("--block-size must be between 1024 and 67108864")
    if args.threads < 1:
        parser.error("--threads must be positive")
    executable_options = [("exe", args.exe)]
    if not args.compare_sequences:
        executable_options.extend((("gzip", args.gzip), ("xz", args.xz)))
    for option, path in executable_options:
        if path is None:
            path = find_tool(option)
        if path is None:
            parser.error(f"{option} not found. Install it or pass --{option} PATH.")
        if not path.is_file():
            parser.error(f"file not found: {path}. Pass --{option} PATH to select the executable.")
        setattr(args, option, path.resolve())
    sources = args.input
    for path in sources:
        if not path.is_file():
            parser.error(f"file not found: {path}")
    started = datetime.datetime.now(datetime.timezone.utc)
    run = ROOT / "validation" / "runs" / started.strftime("%Y%m%dT%H%M%S%fZ")
    run.mkdir(parents=True)
    print(f"RUN_DIRECTORY={run}", flush=True)
    result = {"started_utc": started.isoformat(), "status": "RUNNING",
              "environment": {"platform": platform.platform(), "processor": os.environ.get("PROCESSOR_IDENTIFIER", platform.processor()),
                              "logical_cpus": os.cpu_count(), "python": sys.version},
              "executable": str(args.exe.resolve()), "executable_sha256": digest(args.exe),
              "sample_budget_bytes": args.sample_mib * MIB, "repetitions": 1, "samples": {}, "measurements": [],
              "compare_sequences": args.compare_sequences, "block_size": args.block_size, "threads": args.threads}
    result["tool_versions"] = {}
    for option, _ in executable_options:
        process = subprocess.run([str(getattr(args, option)), "--version"], capture_output=True, timeout=30, check=True)
        result["tool_versions"]["mzpaq" if option == "exe" else option] = process.stdout.decode(errors="replace").splitlines()[0]
    if args.compare_sequences:
        configs = [(f"mzpaq-{mode}", "adaptive", 2, mode) for mode in ("context", "match", "match-rc", "dictionary", "grouped")]
    else:
        configs = (("mzpaq-zpaq-l2", "zpaq", 2, None), ("mzpaq-lzma-l2", "lzma", 2, None),
                   ("mzpaq-lzma-l3", "lzma", 3, None), ("gzip-6", None, None, None), ("xz-6", None, None, None))
    workers = ["--threads", args.threads] if args.threads != 1 else []
    try:
        for i, source in enumerate(sources):
            name = f"sample-{i+1}"
            sample_path = run / (name + ".fastq")
            print(f"Sampling {source.name}", flush=True)
            sample = read_sample(source, sample_path, args.sample_mib * MIB)
            result["samples"][name] = sample
            save_report(run, result)
            print(f"  {sample['records']} reads; {sample['sample_bytes']} bytes; lengths {sample['min_read_length']}..{sample['max_read_length']}", flush=True)
            for config, quality, level, sequence in configs:
                prefix = run / (name + "-" + config)
                archive, restored = prefix.with_suffix(".archive"), prefix.with_suffix(".restored.fastq")
                print(f"Starting {name} {config}", flush=True)
                if quality:
                    options = ["--quality", quality, "--level", level, "--block-size", args.block_size]
                    if sequence:
                        options += ["--headers", "fields", "--sequence", sequence]
                    compression = measured([args.exe, "compress", sample_path, archive, *options, *workers],
                                           prefix.with_suffix(".compress.log"))
                    verification = measured([args.exe, "test", archive, *workers], prefix.with_suffix(".test.log"))
                    decompression = measured([args.exe, "decompress", archive, restored, *workers],
                                             prefix.with_suffix(".decompress.log"))
                    details = archive_stats(archive)
                    dna = details["streams"]["dna"]
                    bpb = 8 * dna["encoded_bytes"] / dna["decoded_bytes"] if dna["decoded_bytes"] else None
                else:
                    exe = args.gzip if config == "gzip-6" else args.xz
                    compress_args = [exe, "-6", "-c"] if config == "gzip-6" else [exe, "-6", "-T1", "-c"]
                    compression = measured(compress_args, prefix.with_suffix(".compress.log"), output=archive, input_path=sample_path)
                    decompression = measured([exe, "-d", "-c"], prefix.with_suffix(".decompress.log"), output=restored, input_path=archive)
                    verification, details, bpb = None, None, None
                matches = digest(restored) == sample["sample_sha256"]
                row = {"sample": name, "configuration": config, "input_bytes": sample["sample_bytes"],
                       "archive_bytes": archive.stat().st_size, "ratio": sample["sample_bytes"] / archive.stat().st_size,
                       "sha256_match": matches, "restored_sha256": digest(restored),
                       "compression": compression, "decompression": decompression,
                       "verification": verification, "archive_details": details, "sequence_bits_per_base": bpb}
                result["measurements"].append(row)
                save_report(run, result)
                if not matches:
                    raise RuntimeError(f"lossless verification failed: {name} {config}")
                # Keep input samples and archives for review, reclaim only this
                # script's successful per-configuration reconstruction.
                restored.unlink()
                peak_memory = compression["peak_working_set_bytes"]
                print(f"PASS {name} {config}: ratio={row['ratio']:.3f} "
                      f"C={compression['wall_seconds']:.2f}s D={decompression['wall_seconds']:.2f}s "
                      f"RAM={peak_memory if peak_memory is not None else 'N/A'}", flush=True)
        for sample in result["samples"].values():
            if digest(pathlib.Path(sample["source"])) != sample["source_sha256"]:
                raise RuntimeError("original source changed during benchmark")
        if digest(args.exe) != result["executable_sha256"]:
            raise RuntimeError("executable changed during benchmark")
        result["original_inputs_unchanged"] = True
        result["status"] = "PASS"
    except Exception as error:
        result["status"] = "FAIL"
        result["error"] = f"{type(error).__name__}: {error}"
        raise
    finally:
        result["finished_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        save_report(run, result)
        print(f"REPORT={run / 'REPORT.md'}", flush=True)


if __name__ == "__main__":
    main()
