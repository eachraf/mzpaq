# FASTQ and archive guide

## Supported input

MZPAQ 2.0 accepts uncompressed FASTQ with four lines per record. Each sequence
and its quality string must have the same length. Different records may have
different lengths. Sequence and quality characters must be printable ASCII
without spaces. Decompress gzip-wrapped FASTQ before passing it to MZPAQ.

MZPAQ preserves read order, identifiers, separator comments, letter case, and
noncanonical sequence characters. It also preserves LF and CRLF line endings
within the same file and an optional missing newline at the end of the file.
Each line can be up to 32 MiB, and each record can be up to 64 MiB.

## Archive compatibility

MZPAQ reads version 1 and version 2 `.mzq` archives. Compression writes
version 1 by default. Selecting `--headers fields`, `--quality adaptive`, or
`--sequence match`, `match-rc`, `dictionary`, or `grouped` writes version 2.
Use the current MZPAQ build to read version 2 archives. Use
`mzpaq test reads.mzq` to check that an archive can be decoded and passes its
integrity checks. Use `mzpaq decompress reads.mzq restored.fastq` to restore it.

MZPAQ publishes a restored FASTQ only after verification succeeds. The output
filesystem must support hard links, as NTFS and ext4 do. Choose a new output
path if a file already exists.
