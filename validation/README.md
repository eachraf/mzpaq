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

On the plant-compression branch, `--compare-sequences` compares context, match,
and dictionary mode on the same reads. It uses a 32 MiB block budget by default.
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
