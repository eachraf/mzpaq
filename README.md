# MZPAQ 2.0

MZPAQ is a command-line tool for lossless FASTQ compression. It creates
`.mzq` archives that can be verified and decompressed with the same executable.

## Features in 2.0

- Supports variable-length reads in standard four-line FASTQ files.
- Preserves identifiers, separator comments, ambiguous bases, letter case,
  and line endings for byte-for-byte restoration.
- Offers ZPAQ, LZMA, and adaptive quality-score compression and three DNA compression levels.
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
| `--quality zpaq\|lzma\|adaptive` | `zpaq` | Lossless quality-score codec. |
| `--headers context\|fields` | `context` | Identifier compression. Choose `fields` to group repeated identifier fields. |
| `--sequence context\|match\|dictionary` | `context` | Sequence codec selection. `dictionary` also tries shared templates within each block. |
| `--level 1\|2\|3` | `2` | DNA compression level. |
| `--block-size BYTES` | `8388608` | Target input block size, including record overhead. Accepts 1,024 to 67,108,864 bytes. |
| `--threads N` | `1` | Maximum number of archive blocks to process concurrently. Takes a positive integer. |

Use `--quality lzma` to select LZMA quality-score compression.

```sh
mzpaq compress reads.fastq reads.mzq --quality lzma
```

Use `--headers fields` to try field-grouped identifier compression on FASTQ
with structured identifiers. Use `--quality adaptive` to select a quality-score
model from a sample in each archive block. These options write archive v2
files. Use a build that supports the selected option to verify or extract them.

```sh
mzpaq compress reads.fastq reads.mzq --headers fields --quality adaptive
```

Use `--sequence match` for a smaller archive when reads have substantial
overlap. MZPAQ uses shared k-mers to prioritize which reads to compare.
It tries both sequence encodings per block and keeps the smaller
one. This can take longer to compress. Read order and original bytes are
preserved. This mode writes archive v2.

Larger blocks give the matcher more reads to compare and use more memory
per worker. This example uses a 32 MiB block budget.

```sh
mzpaq compress reads.fastq reads.mzq --headers fields --quality adaptive --sequence match --block-size 33554432
```

The plant-compression branch also offers experimental `--sequence dictionary`.
It tries templates from anywhere in the block, including reverse-complement
matches. It preserves the FASTQ bytes and read order and keeps the smallest
sequence stream from the context, match, and dictionary trials. The extra trial
can increase compression time and memory use. Archives that use the dictionary
codec require a build that supports it.

```sh
mzpaq compress reads.fastq reads.mzq --headers fields --quality adaptive --sequence dictionary --block-size 33554432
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
