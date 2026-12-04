# MZPAQ 2.0

MZPAQ is a command-line tool for lossless FASTQ compression. It creates
`.mzq` archives that can be verified and decompressed with the same executable.

## Features in 2.0

- Supports variable-length reads in standard four-line FASTQ files.
- Preserves identifiers, separator comments, ambiguous bases, letter case,
  and line endings for byte-for-byte restoration.
- Offers ZPAQ, LZMA, and adaptive quality-score compression, plus optional read matching.
- Verifies archive integrity with the `test` command.

## Build

### Windows

On Windows, install Rtools45 and open PowerShell in the project directory.

```powershell
.\build.ps1
.\build\mzpaq.exe --version
```

The build produces a standalone 64-bit Windows executable at
`build\mzpaq.exe`. Use `-Compiler` with `build.ps1` if Rtools45 is installed in
a different location.

### Linux

Build on a Linux machine or in a Linux distribution running under WSL. The
build requires CMake 3.16 or later, a C++17 compiler, and the liblzma development
package. The integration tests also require Python 3.

If you lack administrator access, follow the [no-sudo Conda guide](README-conda.md).

Install the dependencies on Debian or Ubuntu with apt.

```sh
sudo apt update
sudo apt install build-essential cmake liblzma-dev python3
```

From the project directory in your Linux shell, build and test MZPAQ.

```sh
sh build.sh
./build-linux/mzpaq --version
(cd build-linux && ctest -C Release --output-on-failure)
```

The Linux executable is `build-linux/mzpaq`. Use the CMake install target to
copy it to `~/.local/bin`.

```sh
cmake --install build-linux --config Release --prefix "$HOME/.local"
```

If you share the Linux executable, build it for the target CPU architecture.
The receiving system needs compatible liblzma and system runtime libraries.
Windows and Linux builds use the same `.mzq` archive format.

See the [validation guide](validation/README.md) for integration tests and local
FASTQ checks on Windows and Linux.

## Usage

```sh
mzpaq compress reads.fastq reads.mzq
mzpaq test reads.mzq
mzpaq decompress reads.mzq restored.fastq
```

Run `mzpaq --help` to see the available commands. To run directly from the
project directory, use `./build-linux/mzpaq` on Linux or `.\build\mzpaq.exe`
in Windows PowerShell.

The `test` command verifies the archive without creating a FASTQ file.
Compression and decompression preserve input files and refuse to overwrite
existing outputs.

### Compression options

| Option | Default | Description |
| --- | --- | --- |
| `--quality zpaq\|lzma\|adaptive` | `zpaq` | Lossless quality-score compression. |
| `--headers context\|fields` | `context` | FASTQ identifier compression. |
| `--sequence context\|match\|match-rc\|dictionary\|grouped` | `context` | DNA sequence compression. |
| `--level 1\|2\|3` | `2` | DNA compression level. |
| `--block-size BYTES` | `8388608` | Target input block size, including record overhead. Accepts 1,024 to 67,108,864 bytes. |
| `--threads N` | `1` | Maximum number of archive blocks to process concurrently. Takes a positive integer. |

### Choosing options for your reads

| Option | When to try it |
| --- | --- |
| `--sequence context` | General-purpose compression and inputs with little read overlap. Start here for a new dataset. |
| `--sequence match` | High-coverage or repeat-rich data with overlapping reads. Start here for plant datasets with substantial overlap. |
| `--sequence match-rc` | Overlapping reads from both strands when archive size matters and you can spend more time compressing. |
| `--sequence dictionary` | Experimental comparison on inputs with many near-identical reads or shared templates. Try it on a sample first. |
| `--sequence grouped` | Experimental comparison on strongly overlapping reads. Try it on a sample to see whether the extra compression work pays off. |
| `--headers fields` | Structured identifiers with recurring fields, such as Illumina instrument, run, and lane identifiers. Use `context` for general-purpose identifier compression. |
| `--quality adaptive` | Quality patterns that vary across blocks or reads. Try it when archive size is the priority. |
| `--quality zpaq` or `--quality lzma` | Use ZPAQ as the general-purpose default. Try LZMA when comparing quality-score size and time on your own reads. |

All modes restore the original FASTQ bytes and read order. The default
settings write version 1 archives. Field-based headers, adaptive qualities, and
sequence matching modes write version 2. Use the current build to verify and
extract version 2 archives.

For overlapping reads, start with `match`, field-based headers, adaptive
qualities, and a 32 MiB block budget. Larger blocks give the matcher more reads
to compare and use more memory per worker.

Windows PowerShell

```powershell
.\build\mzpaq.exe compress reads.fastq reads.mzq --headers fields --quality adaptive --sequence match --block-size 33554432
```

Linux

```sh
./build-linux/mzpaq compress reads.fastq reads.mzq --headers fields --quality adaptive --sequence match --block-size 33554432
```

### Parallel processing

For large files, pass `--threads` to compression, verification, and
decompression. Start with the number of CPU cores available to you, or use
fewer workers if memory is limited.

```sh
mzpaq compress reads.fastq reads.mzq --threads 4
mzpaq test reads.mzq --threads 4
mzpaq decompress reads.mzq restored.fastq --threads 4
```

Each worker processes an independent archive block and uses its own codec
memory and buffers. **Using more than 32 workers can require substantial RAM.**
A single-block file uses one worker. With identical
compression settings, changing the thread count preserves the archive bytes.

Decompression reads the settings from the archive automatically. See the
[FASTQ and archive guide](docs/algorithm.md) for input and compatibility details
and [third-party notices](THIRD_PARTY.md) for dependency credits.

## Citation

El Allali, A., and Arshad, M. (2019). MZPAQ: a FASTQ data compression tool.
*Source Code for Biology and Medicine*, 14, article 3.
[doi:10.1186/s13029-019-0073-5](https://doi.org/10.1186/s13029-019-0073-5)
