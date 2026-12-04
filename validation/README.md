# Validation

Build MZPAQ and run the following commands from the project directory using
Python 3.9 or later. The integration suite checks byte-for-byte FASTQ
restoration, the quality and sequence codecs, invalid
input, damaged archives, and output protection.

## Windows (PowerShell)

```powershell
py -3 .\tests\integration.py .\build\mzpaq.exe
py -3 .\validation\benchmark.py --input .\reads.fastq --sample-mib 16
```

The validation runner looks for `gzip` and `xz` on `PATH`, then in the default
Rtools45 installation. Use `python` in place of `py -3` if that is how you
launch Python 3.

## Linux

The validation runner uses `gzip` and `xz` from `PATH`. On Debian or Ubuntu,
install them with `sudo apt install gzip xz-utils`.
The [no-sudo Conda guide](../README-conda.md) installs both tools in a user environment.

```sh
python3 tests/integration.py ./build-linux/mzpaq
python3 validation/benchmark.py --input ./reads.fastq --sample-mib 16
```

## Validating your own files

Replace `reads.fastq` with your input file. Use `--exe`, `--gzip`, or `--xz`
to select a different executable path.

Pass `--input` more than once to check multiple files. The runner accepts FASTQ
and gzip-compressed FASTQ sources and reads them without modifying them. It
takes a sample of complete records from each source, runs compression and
decompression, and checks the restored data against the sample's SHA-256 hash.

The runner saves reports, logs, samples, and archives under
`validation/runs/`. Both platforms record wall time and verify SHA-256 hashes.
On Windows, `results.json` also includes peak working set and CPU time.

## Compare sequence codecs

`--compare-sequences` compares context, match,
reverse-complement match, dictionary, and grouped modes on the same reads. It
uses a 32 MiB block budget by default.
The report includes sequence bits per base, whole-archive size, time, and
SHA-256 verification. The sequence size includes dictionary and edit data.

Windows PowerShell

```powershell
py -3 .\validation\benchmark.py --compare-sequences --input .\reads.fastq --sample-mib 128 --threads 3
```

Linux

```sh
python3 validation/benchmark.py --compare-sequences --input ./reads.fastq --sample-mib 128 --threads 3
```

## Simulate and benchmark plant reads

`plant_ngs_benchmark.py` takes a single FASTA interval and simulates
single-end FASTQ at fixed read length and coverage. It records the random seed,
reference and FASTQ hashes, and the number of repeated canonical 31-mer windows.
Each codec must restore the same FASTQ bytes. The report records archive sizes,
compressed sequence size where available, and elapsed times.

```sh
python3 validation/plant_ngs_benchmark.py --reference region.fasta --coverage 30 --threads 1 \
  --spring SPRING-1-1-1 /path/to/spring
```

Use `--grouped` or `--match-rc` to include either experimental sequence mode. Use
`--spring2 SPRING2-1-4-0 /path/to/spring2` to compare with SPRING2 as a separate
codec. Use `--mzpaq` to select a different MZPAQ build.

## Compare repeat-enriched real reads

`repeat_enrichment.py` keeps real reads with at least three distinct canonical
19-mers that occur at least four times in the supplied reference interval. It
samples a zero-hit control with the same read-length counts from the same FASTQ,
preserves the input order in both subsets, and records their SHA-256 hashes.
The criteria measure sequence similarity to the reference repeat panel.

```sh
python3 validation/repeat_enrichment.py --reference staged-region.fasta \
  --fastq staged-reads.fastq --output repeat-samples
```
