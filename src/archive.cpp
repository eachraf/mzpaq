#include "mzpaq/archive.hpp"
#include "mzpaq/fastq.hpp"
#include <deque>
#include <future>
#include <iostream>
#include <random>

namespace mzpaq {
namespace {
constexpr uint32_t block_tag = 0x314b4c42; // BLK1
constexpr uint32_t end_tag = 0x31444e45;   // END1
constexpr uint64_t max_payload = 2 * max_block + MiB;

// Workers own their inputs. The reader consumes results in submission order
// and bounds the number of queued and running blocks.
template<class Result>
class OrderedBlocks {
    unsigned threads_;
    std::deque<std::future<Result>> pending_;

    template<class Consume>
    void consume_next(Consume& consume) {
        auto result = pending_.front().get();
        pending_.pop_front();
        consume(result);
    }
public:
    explicit OrderedBlocks(unsigned threads): threads_(threads) {
        require(threads > 0, "threads must be positive");
        if (threads > 32) {
            std::cerr << "mzpaq: warning: more than 32 block workers can require substantial RAM.\n";
        }
    }

    template<class Job, class Consume>
    void submit(Job job, Consume& consume) {
        if (threads_ == 1) {
            auto result = job();
            consume(result);
        } else {
            if (pending_.size() == threads_) consume_next(consume);
            pending_.push_back(std::async(std::launch::async, std::move(job)));
        }
    }

    template<class Consume>
    void finish(Consume& consume) {
        while (!pending_.empty()) consume_next(consume);
    }
};

struct Totals {
    uint64_t bytes = 0, records = 0, blocks = 0;
    uint32_t checksum = 0;

    void add(const Bytes& raw, uint32_t count) {
        bytes += raw.size();
        records += count;
        ++blocks;
        checksum = crc32(raw.data(), raw.size(), checksum);
    }
};
void put32(Bytes& b, uint32_t x) { for (int i = 0; i < 4; ++i) { b.push_back(uint8_t(x)); x >>= 8; } }
void put64(Bytes& b, uint64_t x) { for (int i = 0; i < 8; ++i) { b.push_back(uint8_t(x)); x >>= 8; } }
uint32_t get32(Cursor& c) { uint32_t x = 0; for (int i = 0; i < 4; ++i) x |= uint32_t(c.byte()) << (8 * i); return x; }
uint64_t get64(Cursor& c) { uint64_t x = 0; for (int i = 0; i < 8; ++i) x |= uint64_t(c.byte()) << (8 * i); return x; }
void write(std::ostream& out, const Bytes& b) {
    out.write(reinterpret_cast<const char*>(b.data()), std::streamsize(b.size()));
    require(bool(out), "output write failed (check disk space)");
}
Bytes read(std::istream& in, size_t n) {
    Bytes b(n);
    in.read(reinterpret_cast<char*>(b.data()), std::streamsize(n));
    require(size_t(in.gcount()) == n && !in.bad(), "truncated archive or read failure"); return b;
}
void write_checked(std::ostream& out, Bytes b) { put32(b, crc32(b)); write(out, b); }
Bytes read_checked(std::istream& in, size_t n) {
    auto b = read(in, n); auto check = read(in, 4); Cursor cursor(check);
    require(crc32(b) == get32(cursor), "archive header checksum mismatch"); return b;
}
class Output {
    std::filesystem::path target_, directory_, temporary_;
public:
    std::ofstream stream;
    explicit Output(const std::filesystem::path& target): target_(target) {
        require(!std::filesystem::exists(target), "output already exists: " + target.string());
        std::random_device random;
        for (int attempt = 0; attempt < 20; ++attempt) {
            directory_ = target; directory_ += ".tmp-" + std::to_string(random());
            std::error_code ec;
            if (std::filesystem::create_directory(directory_, ec)) break;
            require(attempt < 19 && (!ec || ec == std::errc::file_exists), "cannot create temporary output directory");
        }
        temporary_ = directory_ / "data";
        stream.open(temporary_, std::ios::binary);
        if (!stream) {
            std::error_code ec; std::filesystem::remove(directory_, ec);
            throw std::runtime_error("cannot create output: " + target.string());
        }
    }
    void commit() {
        stream.flush(); require(bool(stream), "output flush failed");
        stream.close(); require(!stream.fail(), "output close failed");
        // A hard link publishes the completed file atomically and cannot replace
        // an existing destination, even if another process creates it meanwhile.
        std::error_code ec;
        std::filesystem::create_hard_link(temporary_, target_, ec);
        require(!ec, "cannot publish output (destination exists or filesystem does not support hard links): " + ec.message());
    }
    ~Output() {
        stream.close(); std::error_code ec;
        if (!temporary_.empty()) std::filesystem::remove(temporary_, ec);
        if (!directory_.empty()) std::filesystem::remove(directory_, ec);
    }
};
std::vector<size_t> header_lengths(const Bytes& meta, uint32_t count, uint64_t raw_size,
                                   std::vector<size_t>* read_lengths) {
    require(count <= (raw_size + 1) / 6, "invalid record count");
    Cursor cursor(meta); std::vector<size_t> lengths;
    uint64_t total = 0;
    for (uint32_t i = 0; i < count; ++i) {
        auto n = cursor.integer(), sequence = cursor.integer();
        require(n <= raw_size && sequence <= raw_size, "invalid metadata length");
        total += n; require(total <= raw_size, "header length sum exceeds block size");
        lengths.push_back(size_t(n));
        if (read_lengths) read_lengths->push_back(size_t(sequence));
        for (int j = 0; j < 4; ++j) require(cursor.byte() <= 2, "invalid line ending");
        auto mode = cursor.byte(); require(mode <= 2, "invalid separator mode");
        if (mode == 2) {
            auto k = cursor.integer(); require(k <= raw_size, "invalid separator length");
            cursor.string(size_t(k));
        }
    }
    cursor.end(); return lengths;
}
struct Encoded { Codec codec; uint64_t raw_size; Bytes bytes; };
Encoded store_stream(const Bytes& data, Codec codec, Bytes bytes) {
    if (bytes.size() >= data.size()) return {Codec::raw, data.size(), data};
    return {codec, data.size(), std::move(bytes)};
}
Encoded pack(const Bytes& data, Codec codec, unsigned level, const std::vector<size_t>& lengths) {
    Bytes bytes;
    if (codec == Codec::headers) bytes = encode_headers(data, lengths);
    else if (codec == Codec::header_fields) bytes = encode_header_fields(data, lengths);
    else if (codec == Codec::dna) bytes = encode_dna(data, level);
    else bytes = encode_general(data, codec, level);
    return store_stream(data, codec, std::move(bytes));
}
struct PackedBlock {
    Bytes header, payload, raw;
    uint32_t count;
};
PackedBlock pack_block(const std::vector<Record>& records, const Options& options) {
    auto raw = original(records); auto streams = split(records);
    std::vector<size_t> lengths, read_lengths;
    for (const auto& r: records) {
        lengths.push_back(r.line[0].size() - 1);
        if (options.sequence != Codec::dna || options.quality == Codec::quality_adaptive) {
            read_lengths.push_back(r.line[1].size());
        }
    }
    Bytes payload;
    auto append_stream = [&](const Bytes& data, Codec codec) {
        require(data.size() <= max_block, "stream exceeds block limit");
        const bool find_matches = codec == Codec::dna_match || codec == Codec::dna_match_rc ||
                                  codec == Codec::dna_dictionary || codec == Codec::dna_grouped;
        auto e = codec == Codec::quality_adaptive
            ? store_stream(data, codec, encode_quality(data, streams.sequence, read_lengths))
            : pack(data, find_matches ? Codec::dna : codec, options.level, lengths);
        auto consider = [&](Codec candidate, Bytes bytes) {
            if (!bytes.empty() && bytes.size() < e.bytes.size()) {
                e.codec = candidate;
                e.bytes = std::move(bytes);
            }
        };
        if (codec == Codec::dna_match_rc) {
            auto trials = encode_dna_match_trials(data, read_lengths);
            consider(Codec::dna_match, std::move(trials.forward));
            consider(codec, std::move(trials.both_strands));
        } else if (find_matches) {
            consider(Codec::dna_match, encode_dna_matches(data, read_lengths));
        }
        if (codec == Codec::dna_dictionary) consider(codec, encode_dna_dictionary(data, read_lengths));
        if (codec == Codec::dna_grouped) consider(codec, encode_dna_grouped(data, read_lengths));
        payload.push_back(uint8_t(e.codec)); put64(payload, e.raw_size); put64(payload, e.bytes.size());
        payload.insert(payload.end(), e.bytes.begin(), e.bytes.end());
    };
    append_stream(streams.metadata, Codec::lzma);
    append_stream(streams.headers, options.headers);
    append_stream(streams.sequence, options.sequence);
    append_stream(streams.qualities, options.quality);
    require(payload.size() <= max_payload, "compressed block exceeds size limit");
    Bytes header; put32(header, block_tag); put64(header, raw.size());
    put32(header, uint32_t(records.size())); put32(header, crc32(raw));
    put64(header, payload.size()); put32(header, crc32(payload));
    return {std::move(header), std::move(payload), std::move(raw), uint32_t(records.size())};
}
struct BlockInfo {
    uint64_t raw_size;
    uint32_t count, raw_crc;
    uint64_t payload_size;
    uint32_t payload_crc;
};
struct DecodedBlock {
    Bytes raw;
    uint32_t count;
    bool terminated;
};
DecodedBlock unpack_block(const Bytes& payload, const BlockInfo& info, unsigned level, Codec quality,
                          bool extended_codecs) {
    require(crc32(payload) == info.payload_crc, "compressed block checksum mismatch");
    Cursor p(payload); Streams s; std::vector<size_t> lengths, read_lengths;
    for (unsigned stream = 0; stream < 4; ++stream) {
        auto codec = Codec(p.byte()); auto n = get64(p), encoded_size = get64(p);
        require(n <= max_block && encoded_size <= max_payload, "invalid stream dimensions");
        require(codec == Codec::raw ||
            (stream == 0 && codec == Codec::lzma) ||
            (stream == 1 && (codec == Codec::headers || (extended_codecs && codec == Codec::header_fields))) ||
            (stream == 2 && (codec == Codec::dna ||
                            (extended_codecs && (codec == Codec::dna_match || codec == Codec::dna_match_rc ||
                                                codec == Codec::dna_dictionary || codec == Codec::dna_grouped)))) ||
            (stream == 3 && codec == quality), "unexpected stream codec");
        auto text = p.string(size_t(encoded_size)); Bytes encoded(text.begin(), text.end()), decoded;
        if (codec == Codec::headers) decoded = decode_headers(encoded, lengths);
        else if (codec == Codec::header_fields) decoded = decode_header_fields(encoded, size_t(n), lengths);
        else if (codec == Codec::dna) decoded = decode_dna(encoded, size_t(n), level);
        else if (codec == Codec::dna_match) decoded = decode_dna_matches(encoded, size_t(n), read_lengths);
        else if (codec == Codec::dna_match_rc) decoded = decode_dna_matches_rc(encoded, size_t(n), read_lengths);
        else if (codec == Codec::dna_dictionary) decoded = decode_dna_dictionary(encoded, size_t(n), read_lengths);
        else if (codec == Codec::dna_grouped) decoded = decode_dna_grouped(encoded, size_t(n), read_lengths);
        else if (codec == Codec::quality_adaptive) {
            require(n == s.sequence.size(), "quality size does not match sequence data");
            decoded = decode_quality(encoded, s.sequence, read_lengths);
        }
        else decoded = decode_general(encoded, codec, size_t(n));
        require(decoded.size() == n, "decoded stream size mismatch");
        if (stream == 0) {
            s.metadata = std::move(decoded);
            lengths = header_lengths(s.metadata, info.count, info.raw_size,
                                     extended_codecs ? &read_lengths : nullptr);
        }
        else if (stream == 1) s.headers = std::move(decoded);
        else if (stream == 2) s.sequence = std::move(decoded);
        else s.qualities = std::move(decoded);
    }
    p.end(); auto restored = join(s, info.raw_size, info.count); auto raw = original(restored);
    require(crc32(raw) == info.raw_crc, "reconstructed block checksum mismatch");
    return {std::move(raw), info.count, restored.back().ending[3] != 0};
}
void decode_file(const std::filesystem::path& input, std::ostream* out, unsigned threads) {
    OrderedBlocks<DecodedBlock> work(threads);
    std::ifstream in(input, std::ios::binary); require(bool(in), "cannot open archive: " + input.string());
    auto bytes = read_checked(in, 28); Cursor header(bytes);
    require(header.string(8) == "MZPAQCPP", "not an MZPAQ C++ archive");
    auto version = get32(header);
    require(version == 1 || version == 2, "unsupported archive version");
    const bool extended_codecs = version == 2;
    unsigned level = get32(header), quality_id = get32(header);
    uint64_t block_size = get64(header);
    require(level >= 1 && level <= 3 &&
            (quality_id == uint8_t(Codec::lzma) || quality_id == uint8_t(Codec::zpaq) ||
             (version == 2 && quality_id == uint8_t(Codec::quality_adaptive))) &&
            block_size >= 1024 && block_size <= max_block, "invalid archive options");
    const auto quality = Codec(quality_id);
    Totals totals;
    bool previous_terminated = true;
    auto consume = [&](const DecodedBlock& block) {
        require(previous_terminated, "missing record terminator before next block");
        previous_terminated = block.terminated;
        if (out) write(*out, block.raw);
        totals.add(block.raw, block.count);
    };
    for (;;) {
        // All frame headers have 32 bytes plus CRC; tag distinguishes the footer.
        auto frame = read_checked(in, 32); Cursor f(frame); auto tag = get32(f);
        if (tag == end_tag) {
            work.finish(consume);
            auto expected_total = get64(f), expected_records = get64(f), expected_blocks = get64(f);
            auto expected_checksum = get32(f);
            require(totals.bytes == expected_total && totals.records == expected_records &&
                totals.blocks == expected_blocks && totals.checksum == expected_checksum,
                "archive footer totals/checksum mismatch");
            require(in.peek() == std::char_traits<char>::eof() && !in.bad(), "trailing archive data");
            std::cerr << (out ? "Decompressed " : "Verified ") << totals.records << " records, "
                      << totals.bytes << " bytes, " << totals.blocks << " blocks\n";
            return;
        }
        require(tag == block_tag, "invalid block tag");
        BlockInfo info{get64(f), get32(f), get32(f), get64(f), get32(f)};
        require(info.raw_size > 0 && info.raw_size <= max_block && info.count > 0 &&
                info.count <= (info.raw_size + 1) / 6 && info.payload_size <= max_payload, "invalid block dimensions");
        auto payload = read(in, size_t(info.payload_size));
        work.submit([payload = std::move(payload), info, level, quality, extended_codecs] {
            return unpack_block(payload, info, level, quality, extended_codecs);
        }, consume);
    }
}
}
void compress_file(const std::filesystem::path& input, const std::filesystem::path& output, const Options& options) {
    OrderedBlocks<PackedBlock> work(options.threads);
    require(options.level >= 1 && options.level <= 3, "level must be 1, 2, or 3");
    require(options.block_size >= 1024 && options.block_size <= max_block, "block size must be 1024..67108864 bytes");
    require(options.quality == Codec::zpaq || options.quality == Codec::lzma ||
            options.quality == Codec::quality_adaptive, "invalid quality codec");
    require(options.headers == Codec::headers || options.headers == Codec::header_fields, "invalid header codec");
    require(options.sequence == Codec::dna || options.sequence == Codec::dna_match || options.sequence == Codec::dna_match_rc ||
            options.sequence == Codec::dna_dictionary || options.sequence == Codec::dna_grouped,
            "invalid sequence codec");
    std::ifstream in(input, std::ios::binary); require(bool(in), "cannot open FASTQ: " + input.string());
    Output destination(output);
    const bool new_codec = options.sequence != Codec::dna || options.headers == Codec::header_fields ||
                           options.quality == Codec::quality_adaptive;
    Bytes header; append(header, "MZPAQCPP"); put32(header, new_codec ? 2 : 1);
    put32(header, options.level);
    put32(header, uint8_t(options.quality)); put64(header, options.block_size); write_checked(destination.stream, header);
    Totals totals;
    auto consume = [&](PackedBlock& block) {
        write_checked(destination.stream, std::move(block.header));
        write(destination.stream, block.payload);
        totals.add(block.raw, block.count);
    };
    std::vector<Record> batch; uint64_t budget = 0, index = 0;
    auto submit = [&] {
        work.submit([records = std::move(batch), options] { return pack_block(records, options); }, consume);
        batch.clear();
        budget = 0;
    };
    Record record;
    while (read_record(in, record, index + 1)) {
        ++index;
        auto cost = record.size() + 16;
        if (!batch.empty() && (cost > options.block_size - std::min(budget, options.block_size) || batch.size() >= 500000)) {
            submit();
        }
        budget += cost; batch.push_back(std::move(record));
    }
    if (!batch.empty()) submit();
    work.finish(consume);
    Bytes footer; put32(footer, end_tag); put64(footer, totals.bytes); put64(footer, totals.records);
    put64(footer, totals.blocks); put32(footer, totals.checksum); write_checked(destination.stream, footer);
    destination.commit();
    std::cerr << "Compressed " << totals.records << " records, " << totals.bytes << " bytes, " << totals.blocks << " blocks\n";
}
void decompress_file(const std::filesystem::path& input, const std::filesystem::path& output, unsigned threads) {
    Output destination(output); decode_file(input, &destination.stream, threads); destination.commit();
}
void test_file(const std::filesystem::path& input, unsigned threads) { decode_file(input, nullptr, threads); }
}
