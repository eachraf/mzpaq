"""Black-box losslessness, codec coverage, and failure-handling tests.

Pass the path to the built MZPAQ executable. See validation/README.md
for Windows and Linux commands.
No Python packages are needed. All generated data live in a temporary directory.
"""
import hashlib
import pathlib
import random
import struct
import subprocess
import sys
import tempfile
import unittest

EXE = pathlib.Path(sys.argv.pop(1)).resolve()


def run(*args, ok=True):
    process = subprocess.run([str(EXE), *map(str, args)], capture_output=True, timeout=180)
    if ok and process.returncode:
        raise AssertionError(process.stderr.decode(errors="replace"))
    if not ok and not process.returncode:
        raise AssertionError("command unexpectedly succeeded")
    return process


def frames(data):
    offset = 32
    blocks = []
    while data[offset:offset + 4] == b"BLK1":
        raw, count, crc, size, payload_crc = struct.unpack_from("<QIIQI", data, offset + 4)
        start = offset
        offset += 36
        pos = offset
        streams = []
        for _ in range(4):
            codec, raw_length, encoded_length = struct.unpack_from("<BQQ", data, pos)
            streams.append((codec, raw_length, encoded_length, pos + 17))
            pos += 17 + encoded_length
        assert pos == offset + size
        blocks.append((start, size, streams))
        offset += size
    assert data[offset:offset + 4] == b"END1"
    return blocks, offset


def fixture(n=150, mixed=True):
    result = bytearray()
    sequence = b"ACGTNNRYacgtACGT" if mixed else b"ACGTACGTACGTACGT"
    for i in range(n):
        header = f"@instrument:1:flowcell:1:1101:{i}:42 paired info".encode()
        seq = sequence * (1 + i % 7)
        plus = [b"+", b"+" + header[1:], b"+custom comment"][i % 3]
        endings = [b"\n", b"\r\n", b"\n", b"\r\n"] if mixed else [b"\n"] * 4
        for line, ending in zip([header, seq, plus, b"I" * len(seq)], endings):
            result.extend(line + ending)
    return bytes(result)


class Integration(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mzpaq-test-")
        self.root = pathlib.Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def roundtrip(self, content, quality="lzma", level=2, block_size=8388608, stem="sample"):
        source = self.root / (stem + " input.fastq")
        archive = self.root / (stem + " archive.mzq")
        restored = self.root / (stem + " restored.fastq")
        source.write_bytes(content)
        run("compress", source, archive, "--quality", quality, "--level", level, "--block-size", block_size)
        run("test", archive)
        run("decompress", archive, restored)
        self.assertEqual(restored.read_bytes(), content)
        self.assertEqual(hashlib.sha256(source.read_bytes()).digest(), hashlib.sha256(restored.read_bytes()).digest())
        return archive

    def test_competing_models_all_levels_and_both_header_orders(self):
        for level in (1, 2, 3):
            archive = self.roundtrip(fixture(), level=level, stem=f"level-{level}")
            blocks, _ = frames(archive.read_bytes())
            # Verify these tests actually exercised our arithmetic encoders,
            # rather than passing solely through the raw-stream fallback.
            self.assertEqual([s[0] for s in blocks[0][2]], [3, 1, 2, 3])
        rng = random.Random(492)
        records = []
        for i in range(60):
            header = bytes(rng.choices(range(33, 127), k=140))
            sequence = bytes(rng.choices(b"ACGTNacgtRY.-", k=500))
            quality = bytes(rng.choices(range(33, 127), k=500))
            records.append(b"@" + header + b"\n" + sequence + b"\n+\n" + quality + b"\n")
        archive = self.roundtrip(b"".join(records), stem="wide")
        blocks, _ = frames(archive.read_bytes())
        self.assertEqual(blocks[0][2][1][0], 1)

    def test_zpaq_is_embedded_and_used(self):
        archive = self.roundtrip(fixture(), quality="zpaq", stem="zpaq")
        self.assertEqual(struct.unpack_from("<I", archive.read_bytes(), 8)[0], 1)
        blocks, _ = frames(archive.read_bytes())
        self.assertEqual(blocks[0][2][3][0], 4)

    def test_empty_tiny_and_missing_final_newline(self):
        for i, content in enumerate((b"", b"@r\nA\n+\n!", b"@\n\n+\n\n", b"@\n\n+\n", fixture(8)[:-2])):
            self.roundtrip(content, stem=f"tiny-{i}")

    def test_field_grouped_headers(self):
        content = bytearray(fixture(160))
        for i in range(40):
            identifier = (b"alt\t" + b"x0" * 32 + f"{i:05}".encode()) if i % 2 else b""
            content.extend(b"@" + identifier + b"\nA\r\n+" + identifier + b"\nI\r\n")
        content = bytes(content[:-2])
        source = self.root / "fields.fastq"
        archive = self.root / "fields.mzq"
        restored = self.root / "fields-restored.fastq"
        source.write_bytes(content)
        run("compress", source, archive, "--headers", "fields", "--block-size", 8192, "--threads", 3)
        data = archive.read_bytes()
        self.assertEqual(struct.unpack_from("<I", data, 8)[0], 2)
        blocks, _ = frames(data)
        self.assertGreater(len(blocks), 1)
        self.assertTrue(any(block[2][1][0] == 5 for block in blocks))
        run("test", archive, "--threads", 3)
        run("decompress", archive, restored, "--threads", 3)
        self.assertEqual(restored.read_bytes(), content)

        source.write_bytes(b"@x\nA\n+\nI")
        tiny = self.root / "fields-tiny.mzq"
        run("compress", source, tiny, "--headers", "fields")
        blocks, _ = frames(tiny.read_bytes())
        self.assertEqual(blocks[0][2][1][0], 0)
        run("test", tiny)

    def test_adaptive_quality_selects_both_models(self):
        rng = random.Random(514)
        for model in (0, 1):
            content = bytearray()
            for i in range(90):
                length = 100 + i % 23
                sequence = bytes(rng.choices(b"ACGT", k=length))
                if model == 0:
                    quality = sequence.translate(bytes.maketrans(b"ACGT", b"!5I~"))
                else:
                    quality = (b"!" * 11 + b"I" * 13) * 6
                    quality = quality[:length]
                content.extend(f"@quality:{i:05}\n".encode() + sequence + b"\r\n+\n" + quality + b"\n")
            # Include all 94 printable quality scores, then leave off the final newline.
            content.extend(b"@all\n" + b"N" * 94 + b"\n+\n" + bytes(range(33, 127)))
            source = self.root / f"adaptive-{model}.fastq"
            archive = self.root / f"adaptive-{model}.mzq"
            restored = self.root / f"adaptive-{model}-restored.fastq"
            source.write_bytes(content)
            run("compress", source, archive, "--quality", "adaptive", "--headers", "fields",
                "--block-size", 16384, "--threads", 3)
            data = archive.read_bytes()
            self.assertEqual(struct.unpack_from("<I", data, 8)[0], 2)
            blocks, _ = frames(data)
            self.assertGreater(len(blocks), 1)
            selected = [data[streams[3][3]] for _, _, streams in blocks if streams[3][0] == 6]
            self.assertIn(model, selected)
            run("test", archive, "--threads", 3)
            run("decompress", archive, restored, "--threads", 3)
            self.assertEqual(restored.read_bytes(), content)

    def test_read_matching_preserves_offsets_and_edits(self):
        rng = random.Random(815)
        content = bytearray()
        for group in range(8):
            reference = bytes(rng.choices(b"ACGT", k=510))
            for i in range(16):
                shift = i % 9
                sequence = bytearray(reference[shift:shift + 490])
                sequence[130 + i] = ord("N")
                sequence[260 - i] = ord("a")
                content.extend(f"@group:{group}:{i}\n".encode() + sequence +
                               b"\r\n+\n" + b"I" * len(sequence) + b"\r\n")
        source = self.root / "matches.fastq"
        context = self.root / "context.mzq"
        matched = self.root / "matched.mzq"
        restored = self.root / "matched-restored.fastq"
        source.write_bytes(content[:-2])
        options = ("--headers", "fields", "--quality", "adaptive", "--block-size", 32768, "--threads", 3)
        run("compress", source, context, *options)
        run("compress", source, matched, *options, "--sequence", "match")
        context_blocks, _ = frames(context.read_bytes())
        match_blocks, _ = frames(matched.read_bytes())
        self.assertGreater(len(match_blocks), 1)
        self.assertTrue(any(streams[2][0] == 7 for _, _, streams in match_blocks))
        self.assertLess(sum(streams[2][2] for _, _, streams in match_blocks),
                        sum(streams[2][2] for _, _, streams in context_blocks))
        run("test", matched, "--threads", 3)
        run("decompress", matched, restored, "--threads", 3)
        self.assertEqual(restored.read_bytes(), content[:-2])

        source.write_bytes(b"@single\n" + b"ACGT" * 32 + b"\n+\n" + b"I" * 128)
        fallback = self.root / "match-fallback.mzq"
        run("compress", source, fallback, "--sequence", "match")
        blocks, _ = frames(fallback.read_bytes())
        self.assertIn(blocks[0][2][2][0], (0, 2))
        run("test", fallback)

    def test_sequence_dictionary_uses_later_templates_and_both_orientations(self):
        rng = random.Random(157)
        complement = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
        content = bytearray()
        for group in range(3):
            template = bytes(rng.choices(b"ACGTacgtN", k=5000))
            for i in range(50):
                start = rng.randrange(0, len(template) - 220)
                sequence = template[start:start + 220]
                if i % 2:
                    sequence = sequence.translate(complement)[::-1]
                sequence = sequence[:59] + b"R" + sequence[60:]
                content.extend(f"@copy:{group}:{i}\n".encode() + sequence + b"\r\n+\n" +
                               b"I" * len(sequence) + b"\r\n")
            content.extend(f"@template:{group}\n".encode() + template + b"\n+\n" +
                           b"!" * len(template) + b"\n")
        source = self.root / "dictionary.fastq"
        matched = self.root / "template-baseline.mzq"
        dictionary = self.root / "dictionary.mzq"
        restored = self.root / "dictionary-restored.fastq"
        source.write_bytes(content[:-1])
        options = ("--quality", "adaptive", "--headers", "fields", "--threads", 3)
        run("compress", source, matched, *options, "--sequence", "match")
        run("compress", source, dictionary, *options, "--sequence", "dictionary")
        blocks, _ = frames(dictionary.read_bytes())
        self.assertTrue(any(streams[2][0] == 8 for _, _, streams in blocks))
        self.assertLess(dictionary.stat().st_size, matched.stat().st_size)
        run("test", dictionary, "--threads", 3)
        run("decompress", dictionary, restored, "--threads", 3)
        self.assertEqual(restored.read_bytes(), content[:-1])

        source.write_bytes(b"@single\n" + b"ACGT" * 32 + b"\n+\n" + b"I" * 128)
        fallback = self.root / "dictionary-fallback.mzq"
        run("compress", source, fallback, "--sequence", "dictionary")
        blocks, _ = frames(fallback.read_bytes())
        self.assertIn(blocks[0][2][2][0], (0, 2))
        run("test", fallback)

    def test_grouped_sequences_restore_read_order_and_strands(self):
        rng = random.Random(887)
        complement = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
        content = bytearray()
        for group in range(4):
            reads = []
            for i in range(16):
                sequence = bytes(rng.choices(b"ACGTacgt", k=130 + i)) + b"NRY"
                reads.extend((sequence, sequence.translate(complement)[::-1]))
            rng.shuffle(reads)
            for i, sequence in enumerate(reads):
                content.extend(f"@group:{group}:{i}\r\n".encode() + sequence + b"\n+\r\n" +
                               bytes([33 + i]) * len(sequence) + b"\r\n")
        source = self.root / "grouped.fastq"
        matched = self.root / "group-control.mzq"
        grouped = self.root / "grouped.mzq"
        restored = self.root / "grouped-restored.fastq"
        source.write_bytes(content[:-2])
        options = ("--quality", "adaptive", "--headers", "fields", "--threads", 3, "--block-size", 10500)
        run("compress", source, matched, *options, "--sequence", "match")
        run("compress", source, grouped, *options, "--sequence", "grouped")
        blocks, _ = frames(grouped.read_bytes())
        self.assertGreater(len(blocks), 1)
        self.assertTrue(any(streams[2][0] == 9 for _, _, streams in blocks))
        self.assertLess(grouped.stat().st_size, matched.stat().st_size)
        run("test", grouped, "--threads", 3)
        run("decompress", grouped, restored, "--threads", 2)
        self.assertEqual(restored.read_bytes(), content[:-2])

    def test_reverse_complement_matches_restore_original_reads(self):
        rng = random.Random(731)
        complement = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
        content = bytearray()
        for index in range(72):
            parent = bytes(rng.choices(b"ACGTacgt", k=179))
            child = b"NcG" + parent[13:-4].translate(complement)[::-1] + b"aR"
            child = child[:71] + b"Y" + child[72:]
            reads = (parent, child, child[9:-4]) if index % 2 == 0 else (child, parent, parent[9:-4])
            for offset, sequence in enumerate(reads):
                content.extend(f"@strand:{index}:{offset}\r\n".encode() + sequence + b"\n+\r\n" +
                               bytes([40 + offset]) * len(sequence) + b"\r\n")
        source = self.root / "strand.fastq"
        matched = self.root / "strand-match.mzq"
        both_strands = self.root / "strand-match-rc.mzq"
        restored = self.root / "strand-restored.fastq"
        source.write_bytes(content[:-2])
        options = ("--quality", "adaptive", "--headers", "fields", "--threads", 3, "--block-size", 25000)
        run("compress", source, matched, *options, "--sequence", "match")
        run("compress", source, both_strands, *options, "--sequence", "match-rc")
        blocks, _ = frames(both_strands.read_bytes())
        self.assertGreater(len(blocks), 1)
        self.assertTrue(any(streams[2][0] == 10 for _, _, streams in blocks))
        self.assertLess(both_strands.stat().st_size, matched.stat().st_size)
        run("test", both_strands, "--threads", 3)
        run("decompress", both_strands, restored, "--threads", 2)
        self.assertEqual(restored.read_bytes(), content[:-2])

    def test_many_blocks_and_large_single_record(self):
        archive = self.roundtrip(fixture(40), block_size=1024, stem="blocks")
        blocks, _ = frames(archive.read_bytes())
        self.assertGreater(len(blocks), 3)
        self.roundtrip(b"@long\r\n" + b"acgt" * 10000 + b"\r\n+long\n" + b"I" * 40000,
                       block_size=1024, stem="long")

    def test_parallel_blocks_preserve_archive_bytes_and_order(self):
        content = fixture(100)[:-2]
        source = self.root / "parallel.fastq"
        source.write_bytes(content)
        for quality in ("zpaq", "lzma"):
            args = ("--quality", quality, "--block-size", 4096)
            workers = 3 if quality == "zpaq" else 64
            serial = self.root / f"{quality}-serial.mzq"
            parallel = self.root / f"{quality}-parallel.mzq"
            restored = self.root / f"{quality}-restored.fastq"
            run("compress", source, serial, *args, "--threads", 1)
            result = run("compress", source, parallel, *args, "--threads", workers)
            self.assertEqual(b"more than 32 block workers can require substantial RAM" in result.stderr,
                             workers > 32)
            data = parallel.read_bytes()
            self.assertEqual(data, serial.read_bytes())
            blocks, _ = frames(data)
            self.assertGreater(len(blocks), 3)
            self.assertTrue(any(block[2][3][0] == (4 if quality == "zpaq" else 3) for block in blocks))
            run("test", serial, "--threads", workers)
            run("decompress", serial, restored, "--threads", workers)
            self.assertEqual(restored.read_bytes(), content)

            broken = self.root / f"{quality}-broken.mzq"
            failed_output = self.root / f"{quality}-failed.fastq"
            damaged = bytearray(data)
            damaged[blocks[1][0] + 36] ^= 1
            broken.write_bytes(damaged)
            self.assertIn(b"compressed block checksum mismatch", run("test", broken, "--threads", 3, ok=False).stderr)
            run("decompress", broken, failed_output, "--threads", 3, ok=False)
            self.assertFalse(failed_output.exists())

        source.write_bytes(fixture(100) + b"incomplete\n")
        failed_archive = self.root / "incomplete.mzq"
        run("compress", source, failed_archive, "--threads", 3, "--block-size", 4096, ok=False)
        self.assertFalse(failed_archive.exists())
        self.assertFalse(list(self.root.glob("*.tmp-*")))

    def test_all_noncanonical_printable_symbols(self):
        seq = bytes(range(33, 127)) * 30
        self.roundtrip(b"@all\n" + seq + b"\n+\n" + b"!" * len(seq) + b"\n", stem="all-symbols")
        for i, sequence in enumerate((b"acgt" * 1000, b"ACGT" * 1000, b"NRY.-nry" * 1000)):
            self.roundtrip(b"@case\n" + sequence + b"\n+\n" + b"I" * len(sequence) + b"\n", stem=f"case-{i}")

    def test_invalid_fastq_leaves_no_output(self):
        invalid = [b"bad\nAC\n+\nII\n", b"@r\nAC\n+\nI\n", b"@r\nAC\n-\nII\n",
                   b"@r\nAC\n+\n", b"@r\nA C\n+\nIII\n", b"@r\nA\n+\n \n",
                   b"@r\nAC\nGT\n+\nIIII\n", fixture(10) + b"broken\n"]
        for i, content in enumerate(invalid):
            source, target = self.root / f"bad-{i}.fq", self.root / f"bad-{i}.mzq"
            source.write_bytes(content)
            run("compress", source, target, "--quality", "lzma", "--block-size", 1024, ok=False)
            self.assertFalse(target.exists())
            self.assertEqual(source.read_bytes(), content)
        self.assertFalse(list(self.root.glob("*.tmp-*")))

    def test_corruption_truncation_and_trailing_bytes(self):
        archive = self.roundtrip(fixture(20), stem="valid", block_size=1024)
        data = archive.read_bytes()
        blocks, footer = frames(data)
        positions = [0, 8, 28, 32, 44, 64, 72, len(data) // 2, footer, len(data) - 1]
        damaged = []
        for pos in positions:
            b = bytearray(data); b[pos] ^= 0x80; damaged.append(bytes(b))
        # In particular, truncation exactly between blocks must not be mistaken
        # for an archive ending successfully.
        cuts = [0, 8, 31, 32, 33, 68, len(data) // 2, footer, len(data) - 1]
        cuts.extend(start for start, _, _ in blocks[1:])
        damaged.extend(data[:n] for n in cuts)
        damaged.append(data + b"trailing")
        for i, content in enumerate(damaged):
            bad, output = self.root / f"corrupt-{i}.mzq", self.root / f"corrupt-{i}.fq"
            bad.write_bytes(content)
            run("test", bad, ok=False)
            run("decompress", bad, output, ok=False)
            self.assertFalse(output.exists())
        self.assertFalse(list(self.root.glob("*.tmp-*")))

    def test_never_overwrites(self):
        archive = self.roundtrip(fixture(4), stem="keep")
        existing = self.root / "existing"
        existing.write_bytes(b"keep me")
        source = self.root / "source.fq"
        source.write_bytes(fixture(2))
        run("compress", source, existing, ok=False)
        run("decompress", archive, existing, ok=False)
        run("compress", source, source, ok=False)
        self.assertEqual(existing.read_bytes(), b"keep me")
        self.assertEqual(source.read_bytes(), fixture(2))

    def test_options(self):
        self.assertIn(b"MZPAQ 2.0.0", run("--help").stdout)
        self.assertIn(b"mzpaq 2.0.0 (archives v1/v2)", run("--version").stdout)
        source = self.root / "source.fq"; source.write_bytes(fixture(1))
        for args in (("--level", "0"), ("--level", "4"), ("--block-size", "-1"),
                     ("--block-size", "67108865"), ("--quality", "bad"), ("--headers", "bad"),
                     ("--sequence", "bad"), ("--unknown", "x"), ("--level",)):
            run("compress", source, self.root / "bad.mzq", *args, ok=False)
            self.assertFalse((self.root / "bad.mzq").exists())
        for command in (("compress", source, self.root / "bad.mzq"),
                        ("decompress", "missing.mzq", self.root / "bad.fq"),
                        ("test", "missing.mzq")):
            self.assertIn(b"threads must be positive", run(*command, "--threads", 0, ok=False).stderr)
            self.assertIn(b"thread count exceeds supported range",
                          run(*command, "--threads", 1 << 63, ok=False).stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
