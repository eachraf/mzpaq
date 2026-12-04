#include "mzpaq/codec.hpp"
#include "mzpaq/model.hpp"
#include "libzpaq.h"
#include <lzma.h>
#include <cmath>
#include <cstring>
#include <numeric>

void libzpaq::error(const char* message) { throw std::runtime_error(std::string("ZPAQ: ") + message); }

namespace mzpaq {
namespace {
std::vector<unsigned> orders(unsigned level) {
    if (level == 1) return {4, 12};
    if (level == 2) return {4, 10, 16};
    require(level == 3, "invalid DNA level");
    return {4, 8, 12, 14, 16};
}
template<size_t N> Distribution<N> restrict_alphabet(Distribution<N> p, const std::array<bool, N>& alphabet) {
    for (size_t i = 0; i < N; ++i) if (!alphabet[i]) p.f[i] = 0;
    return p;
}
uint64_t header_context(const std::string& current, const std::string& previous, size_t pos, bool wide) {
    const auto prev = [&](size_t p) -> uint64_t {
        return p < previous.size() ? uint8_t(previous[p]) : 256;
    };
    uint64_t key = pos ? uint8_t(current[pos - 1]) : 256;
    if (!wide) key = (key << 9) | (pos > 1 ? uint8_t(current[pos - 2]) : 256);
    key = (key << 9) | prev(pos);
    return (key << 9) | (pos ? prev(pos - 1) : 256);
}
struct DnaModel {
    unsigned order;
    uint64_t mask;
    unsigned reverse_shift;
    ContextModel<4> table;
    explicit DnaModel(unsigned k): order(k), mask((uint64_t(1) << (2 * k)) - 1),
        reverse_shift(64 - 2 * (k + 1)), table(18, k >= 12 ? 20 : 1) {}
    Distribution<4> probabilities(uint64_t history) { return table.probabilities(history & mask); }
    void update(uint64_t history, uint64_t reverse_word, unsigned seen, unsigned symbol) {
        table.update(history & mask, symbol);
        if (seen >= order) {
            uint64_t rc = reverse_word >> reverse_shift;
            table.update(rc >> 2, unsigned(rc & 3));
        }
    }
};
struct DnaHistory {
    uint64_t forward = 0;
    uint64_t reverse = 0;
    unsigned seen = 0;

    void update(std::vector<DnaModel>& models, unsigned symbol) {
        // The newest complemented base is at the high end. Each model takes
        // its order + 1 most recent bases by shifting away the older ones.
        reverse = (reverse >> 2) | (uint64_t(3 - symbol) << 62);
        for (auto& model: models) model.update(forward, reverse, seen, symbol);
        forward = (forward << 2) | symbol;
        if (seen < 16) ++seen;
    }
};
std::vector<DnaModel> dna_models(unsigned level) {
    std::vector<DnaModel> models;
    for (unsigned k: orders(level)) models.emplace_back(k);
    return models;
}
Distribution<8> selector_distribution(ContextModel<8>& model, uint64_t key, size_t n) {
    auto p = model.probabilities(key);
    for (size_t i = n; i < 8; ++i) p.f[i] = 0;
    return p;
}
Bytes encode_main(const Bytes& bases, unsigned level) {
    auto models = dna_models(level);
    ContextModel<8> selectors(12);
    ArithmeticEncoder coder;
    DnaHistory history;
    uint64_t selector = 0;
    constexpr size_t span = 100;
    std::vector<std::array<Distribution<4>, span>> probability(models.size());
    std::vector<double> cost(models.size());
    for (size_t start = 0; start < bases.size(); start += span) {
        size_t count = std::min(span, bases.size() - start);
        std::fill(cost.begin(), cost.end(), 0);
        for (size_t j = 0; j < count; ++j) {
            unsigned symbol = bases[start + j];
            for (size_t m = 0; m < models.size(); ++m) {
                auto p = models[m].probabilities(history.forward);
                cost[m] += std::log2(double(p.total()) / p.f[symbol]);
                probability[m][j] = p;
            }
            history.update(models, symbol);
        }
        unsigned chosen = unsigned(std::min_element(cost.begin(), cost.end()) - cost.begin());
        selector_distribution(selectors, selector, models.size()).encode(coder, chosen);
        selectors.update(selector, chosen); selector = ((selector << 3) | chosen) & 4095;
        for (size_t j = 0; j < count; ++j) probability[chosen][j].encode(coder, bases[start + j]);
    }
    return coder.finish();
}
Bytes decode_main(const Bytes& data, size_t size, unsigned level) {
    auto models = dna_models(level);
    ContextModel<8> selectors(12);
    ArithmeticDecoder coder(data);
    DnaHistory history;
    uint64_t selector = 0;
    Bytes bases; bases.reserve(size);
    for (size_t start = 0; start < size; start += 100) {
        unsigned chosen = selector_distribution(selectors, selector, models.size()).decode(coder);
        selectors.update(selector, chosen); selector = ((selector << 3) | chosen) & 4095;
        size_t count = std::min(size_t(100), size - start);
        for (size_t j = 0; j < count; ++j) {
            unsigned symbol = models[chosen].probabilities(history.forward).decode(coder);
            history.update(models, symbol);
            bases.push_back(uint8_t(symbol));
        }
    }
    return bases;
}
Bytes encode_extra(const Bytes& values, const std::array<bool, 256>& alphabet) {
    ContextModel<256> model(14); ArithmeticEncoder coder;
    uint64_t context = 0;
    for (unsigned symbol: values) {
        restrict_alphabet(model.probabilities(context), alphabet).encode(coder, symbol);
        model.update(context, symbol); context = ((context << 8) | symbol) & 0x00ffffffffffffffULL;
    }
    return coder.finish();
}
Bytes decode_extra(const Bytes& data, size_t n, const std::array<bool, 256>& alphabet) {
    ContextModel<256> model(14); ArithmeticDecoder coder(data);
    uint64_t context = 0; Bytes result; result.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        unsigned symbol = restrict_alphabet(model.probabilities(context), alphabet).decode(coder);
        result.push_back(uint8_t(symbol)); model.update(context, symbol);
        context = ((context << 8) | symbol) & 0x00ffffffffffffffULL;
    }
    return result;
}
Bytes encode_case(const Bytes& values) {
    ContextModel<2> model(12); ArithmeticEncoder coder; uint64_t context = 0;
    for (unsigned symbol: values) {
        model.probabilities(context).encode(coder, symbol); model.update(context, symbol);
        context = ((context << 1) | symbol) & 4095;
    }
    return coder.finish();
}
Bytes decode_case(const Bytes& data, size_t n) {
    ContextModel<2> model(12); ArithmeticDecoder coder(data); uint64_t context = 0;
    Bytes result; result.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        unsigned symbol = model.probabilities(context).decode(coder); result.push_back(uint8_t(symbol));
        model.update(context, symbol); context = ((context << 1) | symbol) & 4095;
    }
    return result;
}
void packed(Bytes& out, const Bytes& part) { varint(out, part.size()); out.insert(out.end(), part.begin(), part.end()); }
Bytes unpacked(Cursor& cursor) {
    uint64_t n = cursor.integer(); require(n <= max_block + MiB, "invalid DNA substream size");
    auto s = cursor.string(size_t(n)); return Bytes(s.begin(), s.end());
}
int base_code(uint8_t c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
class MemoryReader: public libzpaq::Reader {
    const Bytes& data_; size_t pos_ = 0;
public:
    explicit MemoryReader(const Bytes& data): data_(data) {}
    int get() override { return pos_ < data_.size() ? data_[pos_++] : -1; }
    int read(char* p, int n) override {
        size_t count = std::min(size_t(n), data_.size() - pos_);
        if (count) std::memcpy(p, data_.data() + pos_, count);
        pos_ += count; return int(count);
    }
};
class MemoryWriter: public libzpaq::Writer {
    size_t limit_;
public:
    Bytes data;
    explicit MemoryWriter(size_t limit): limit_(limit) {}
    void put(int c) override { require(data.size() < limit_, "ZPAQ output exceeds limit"); data.push_back(uint8_t(c)); }
    void write(const char* p, int n) override {
        require(n >= 0 && size_t(n) <= limit_ - data.size(), "ZPAQ output exceeds limit");
        data.insert(data.end(), p, p + n);
    }
};
}
Bytes encode_headers(const Bytes& data, const std::vector<size_t>& lengths) {
    std::array<bool, 256> alphabet{};
    for (auto c: data) alphabet[c] = true;
    size_t n = std::count(alphabet.begin(), alphabet.end(), true);
    Bytes out; varint(out, n);
    for (size_t i = 0; i < 256; ++i) if (alphabet[i]) out.push_back(uint8_t(i));
    ContextModel<256> model(15); ArithmeticEncoder coder;
    std::string previous; size_t offset = 0;
    for (size_t length: lengths) {
        require(length <= data.size() - offset, "invalid header length");
        std::string current;
        for (size_t pos = 0; pos < length; ++pos) {
            auto key = header_context(current, previous, pos, n > 50);
            unsigned symbol = data[offset++];
            restrict_alphabet(model.probabilities(key), alphabet).encode(coder, symbol);
            model.update(key, symbol); current.push_back(char(symbol));
        }
        previous = std::move(current);
    }
    require(offset == data.size(), "header size mismatch");
    auto bits = coder.finish(); out.insert(out.end(), bits.begin(), bits.end()); return out;
}
Bytes decode_headers(const Bytes& data, const std::vector<size_t>& lengths) {
    Cursor cursor(data); uint64_t n = cursor.integer(); require(n <= 256, "invalid header alphabet");
    std::array<bool, 256> alphabet{};
    for (size_t i = 0; i < n; ++i) { unsigned c = cursor.byte(); require(!alphabet[c], "duplicate alphabet symbol"); alphabet[c] = true; }
    Bytes bits(data.begin() + cursor.position(), data.end());
    ArithmeticDecoder coder(bits); ContextModel<256> model(15);
    Bytes out; std::string previous;
    for (size_t length: lengths) {
        require(length <= max_block - out.size(), "invalid header size");
        std::string current;
        for (size_t pos = 0; pos < length; ++pos) {
            auto key = header_context(current, previous, pos, n > 50);
            unsigned symbol = restrict_alphabet(model.probabilities(key), alphabet).decode(coder);
            model.update(key, symbol); current.push_back(char(symbol)); out.push_back(uint8_t(symbol));
        }
        previous = std::move(current);
    }
    return out;
}

namespace {
constexpr size_t header_columns = 16;

bool decimal_digit(uint8_t byte) { return byte >= '0' && byte <= '9'; }
}

Bytes encode_header_fields(const Bytes& data, const std::vector<size_t>& lengths) {
    std::array<Bytes, header_columns> columns;
    Bytes field_lengths;
    size_t offset = 0;
    for (size_t length: lengths) {
        require(length <= data.size() - offset, "invalid header length");
        const size_t end = offset + length;
        for (size_t i = 0; offset < end && i < columns.size(); ++i) {
            const size_t start = offset++;
            // Keep the final column bounded by placing the remaining bytes in it.
            if (i + 1 == columns.size()) {
                offset = end;
            } else {
                const bool digits = decimal_digit(data[start]);
                while (offset < end && decimal_digit(data[offset]) == digits) ++offset;
            }
            varint(field_lengths, offset - start);
            columns[i].insert(columns[i].end(), data.begin() + start, data.begin() + offset);
        }
    }
    require(offset == data.size(), "header size mismatch");
    Bytes transposed;
    varint(transposed, field_lengths.size());
    for (const auto& column: columns) varint(transposed, column.size());
    if (transposed.size() + field_lengths.size() + data.size() > max_block) return data;
    transposed.reserve(transposed.size() + field_lengths.size() + data.size());
    transposed.insert(transposed.end(), field_lengths.begin(), field_lengths.end());
    for (const auto& column: columns) transposed.insert(transposed.end(), column.begin(), column.end());

    Bytes result;
    varint(result, transposed.size());
    auto compressed = encode_general(transposed, Codec::lzma, 0);
    result.insert(result.end(), compressed.begin(), compressed.end());
    return result;
}

Bytes decode_header_fields(const Bytes& data, size_t size, const std::vector<size_t>& lengths) {
    Cursor prefix(data);
    auto expanded_size = prefix.integer();
    require(expanded_size <= max_block, "header field data exceeds block limit");
    Bytes compressed(data.begin() + prefix.position(), data.end());
    auto transposed = decode_general(compressed, Codec::lzma, size_t(expanded_size));
    Cursor layout(transposed);
    auto field_lengths_size = layout.integer();
    require(field_lengths_size <= size, "invalid header field lengths size");
    std::array<size_t, header_columns> positions{}, ends{};
    for (auto& length: ends) {
        auto n = layout.integer();
        require(n <= size, "invalid header column size");
        length = size_t(n);
    }
    auto field_lengths_text = layout.string(size_t(field_lengths_size));
    Bytes field_lengths(field_lengths_text.begin(), field_lengths_text.end());
    size_t offset = layout.position();
    require(transposed.size() - offset == size, "header field data size mismatch");
    for (size_t i = 0; i < header_columns; ++i) {
        require(ends[i] <= transposed.size() - offset, "invalid header column bounds");
        positions[i] = offset;
        offset += ends[i];
        ends[i] = offset;
    }
    require(offset == transposed.size(), "unassigned header field data");

    Cursor fields(field_lengths);
    Bytes result;
    result.reserve(size);
    for (auto remaining: lengths) {
        require(remaining <= size - result.size(), "invalid header length");
        for (size_t i = 0; remaining && i < header_columns; ++i) {
            auto n = fields.integer();
            require(n > 0 && n <= remaining && n <= ends[i] - positions[i], "invalid header field length");
            auto start = positions[i];
            positions[i] += size_t(n);
            result.insert(result.end(), transposed.begin() + start, transposed.begin() + positions[i]);
            remaining -= size_t(n);
        }
        require(remaining == 0, "missing header fields");
    }
    fields.end();
    require(result.size() == size, "header size mismatch");
    return result;
}

Bytes encode_dna(const Bytes& data, unsigned level) {
    Bytes main, extra, cases; main.reserve(data.size()); cases.reserve(data.size());
    bool upper = false, lower = false, non_acgt = false;
    std::array<bool, 256> alphabet{}; alphabet[0] = true;
    for (auto c: data) {
        int b = base_code(c); main.push_back(uint8_t(b < 0 ? 0 : b));
        bool lc = b >= 0 && c >= 'a'; cases.push_back(uint8_t(lc));
        if (b >= 0) { lower |= lc; upper |= !lc; }
        else { non_acgt = true; alphabet[c] = true; }
        if (b <= 0) extra.push_back(b == 0 ? 0 : c);
    }
    Bytes out; out.push_back(uint8_t((non_acgt ? 1 : 0) | (upper && lower ? 2 : 0) | (lower && !upper ? 4 : 0)));
    if (non_acgt) {
        varint(out, std::count(alphabet.begin(), alphabet.end(), true));
        for (size_t i = 0; i < 256; ++i) if (alphabet[i]) out.push_back(uint8_t(i));
    }
    packed(out, encode_main(main, level));
    if (non_acgt) packed(out, encode_extra(extra, alphabet));
    if (upper && lower) packed(out, encode_case(cases));
    return out;
}
Bytes decode_dna(const Bytes& data, size_t size, unsigned level) {
    Cursor cursor(data); uint8_t flags = cursor.byte();
    require(flags <= 7 && !((flags & 2) && (flags & 4)), "invalid DNA flags");
    std::array<bool, 256> alphabet{};
    if (flags & 1) {
        auto n = cursor.integer(); require(n >= 2 && n <= 256, "invalid extra alphabet");
        for (uint64_t i = 0; i < n; ++i) { auto c = cursor.byte(); require(!alphabet[c], "duplicate extra symbol"); alphabet[c] = true; }
        require(alphabet[0], "missing A sentinel");
    }
    auto main = decode_main(unpacked(cursor), size, level);
    Bytes extra, cases;
    if (flags & 1) extra = decode_extra(unpacked(cursor), size_t(std::count(main.begin(), main.end(), 0)), alphabet);
    if (flags & 2) cases = decode_case(unpacked(cursor), size);
    cursor.end();
    size_t extra_pos = 0;
    for (size_t i = 0; i < size; ++i) {
        uint8_t c = uint8_t("ACGT"[main[i]]);
        bool standard = true;
        if (main[i] == 0 && (flags & 1)) {
            uint8_t e = extra[extra_pos++];
            if (e) { require(base_code(e) < 0, "canonical base in extra stream"); c = e; standard = false; }
        }
        if (standard && ((flags & 4) || ((flags & 2) && cases[i]))) c += 'a' - 'A';
        main[i] = c;
    }
    return main;
}
namespace {
constexpr size_t seed_length = 12;
constexpr uint64_t seed_base = 257;
constexpr uint64_t seed_power() {
    uint64_t power = 1;
    for (size_t i = 1; i < seed_length; ++i) power *= seed_base;
    return power;
}

template<class Visit>
void walk_seeds(const uint8_t* data, size_t size, Visit visit) {
    if (size < seed_length) return;
    constexpr auto multiplier = seed_power();
    uint64_t key = 0;
    for (size_t i = 0; i < seed_length; ++i) key = key * seed_base + data[i];
    for (size_t pos = 0; ; ++pos) {
        if (!visit(key, pos) || pos + seed_length == size) break;
        key = (key - data[pos] * multiplier) * seed_base + data[pos + seed_length];
    }
}

struct Seed {
    uint64_t key = 0;
    uint32_t read = 0, position = 0;
};

struct SeedBucket {
    std::array<Seed, 4> hits{};
    size_t next = 0;

    void insert(Seed seed) {
        for (auto& hit: hits) {
            if (hit.key == seed.key && hit.read == seed.read) {
                hit.position = seed.position;
                return;
            }
        }
        hits[next] = seed;
        next = (next + 1) % hits.size();
    }
};

struct AlignmentCandidate {
    uint32_t parent = 0, read = 0, votes = 0;
    int32_t shift = 0;
};

// Reuse the voting table across reads. A different read number marks a free slot.
class AlignmentVotes {
    static constexpr size_t slots = 256;
    std::array<AlignmentCandidate, slots> table_{};
    std::array<uint16_t, slots> active_{};
    size_t count_ = 0;
public:
    void clear() { count_ = 0; }

    void add(uint32_t read, uint32_t parent, int32_t shift) {
        uint64_t key = (uint64_t(parent) << 32) | uint32_t(shift);
        size_t index = hash_context(key) & (slots - 1);
        for (size_t probe = 0; probe < 8; ++probe, index = (index + 1) & (slots - 1)) {
            auto& entry = table_[index];
            if (entry.read != read) {
                entry = {parent, read, 1, shift};
                active_[count_++] = uint16_t(index);
                return;
            }
            if (entry.parent == parent && entry.shift == shift) {
                ++entry.votes;
                return;
            }
        }
    }

    size_t rank(size_t limit) {
        auto count = std::min(count_, limit);
        std::partial_sort(active_.begin(), active_.begin() + count, active_.begin() + count_,
            [&](uint16_t a, uint16_t b) {
                const auto& left = table_[a];
                const auto& right = table_[b];
                if (left.votes != right.votes) return left.votes > right.votes;
                if (left.parent != right.parent) return left.parent > right.parent;
                if (std::abs(left.shift) != std::abs(right.shift)) {
                    return std::abs(left.shift) < std::abs(right.shift);
                }
                return left.shift < right.shift;
            });
        return count;
    }

    const AlignmentCandidate& operator[](size_t index) const { return table_[active_[index]]; }
};

struct ReadMatch {
    size_t parent = 0, child_start = 0, parent_start = 0, overlap = 0, mismatches = 0;
};

std::vector<size_t> sequence_offsets(const std::vector<size_t>& lengths, size_t size) {
    std::vector<size_t> offsets;
    offsets.reserve(lengths.size() + 1);
    offsets.push_back(0);
    for (auto length: lengths) {
        require(length <= size - offsets.back(), "invalid sequence length");
        offsets.push_back(offsets.back() + length);
    }
    require(offsets.back() == size, "sequence lengths do not match sequence data");
    return offsets;
}

ReadMatch find_read_match(const uint8_t* child, size_t length, uint32_t read,
                         const Bytes& references, const std::vector<size_t>& offsets,
                         const std::vector<SeedBucket>& seeds, AlignmentVotes& votes) {
    votes.clear();
    walk_seeds(child, length, [&](uint64_t key, size_t pos) {
        const auto& bucket = seeds[hash_context(key) & (seeds.size() - 1)];
        for (const auto& seed: bucket.hits) {
            if (seed.read && seed.key == key) {
                votes.add(read, seed.read - 1, int32_t(pos) - int32_t(seed.position));
            }
        }
        return true;
    });
    constexpr size_t candidate_limit = 12, match_overhead = 5;
    auto candidates = votes.rank(candidate_limit);
    size_t best_saving = 0;
    ReadMatch best;
    for (size_t candidate = 0; candidate < candidates && best_saving + match_overhead < length; ++candidate) {
        const auto& alignment = votes[candidate];
        size_t parent = alignment.parent;
        size_t child_start = size_t(std::max(alignment.shift, 0));
        size_t parent_start = size_t(std::max(-alignment.shift, 0));
        size_t overlap = std::min(length - child_start, offsets[parent + 1] - offsets[parent] - parent_start);
        if (overlap <= best_saving + match_overhead) continue;
        size_t mismatches = 0;
        const size_t max_mismatches = (overlap - best_saving - match_overhead - 1) / 2;
        const auto parent_pos = offsets[parent] + parent_start;
        for (size_t i = 0; i < overlap && mismatches <= max_mismatches; ++i) {
            mismatches += child[child_start + i] != references[parent_pos + i];
        }
        if (mismatches <= max_mismatches) {
            best = {parent, child_start, parent_start, overlap, mismatches};
            best_saving = overlap - match_overhead - 2 * mismatches;
        }
    }
    return best;
}

void index_read(std::vector<SeedBucket>& seeds, const uint8_t* data, size_t length, uint32_t reference) {
    walk_seeds(data, length, [&](uint64_t key, size_t pos) {
        if (pos % 8 == 0) {
            seeds[hash_context(key) & (seeds.size() - 1)].insert({key, reference + 1, uint32_t(pos)});
        }
        return true;
    });
}

void store_read_delta(Bytes& control, Bytes& literals, const uint8_t* child, size_t length,
                      const uint8_t* parent, const ReadMatch& match) {
    varint(control, (match.child_start + match.parent_start) * 2 + (match.parent_start != 0));
    varint(control, match.mismatches);
    literals.insert(literals.end(), child, child + match.child_start);
    child += match.child_start;
    parent += match.parent_start;
    size_t next = 0;
    for (size_t i = 0; i < match.overlap; ++i) {
        if (child[i] != parent[i]) {
            varint(control, i - next);
            literals.push_back(child[i]);
            next = i + 1;
        }
    }
    literals.insert(literals.end(), child + match.overlap, child + (length - match.child_start));
}

Bytes pack_sequence_transform(Bytes transform, const Bytes& control, const Bytes& literals) {
    varint(transform, control.size());
    if (transform.size() + control.size() + literals.size() > max_block) return {};
    transform.reserve(transform.size() + control.size() + literals.size());
    transform.insert(transform.end(), control.begin(), control.end());
    transform.insert(transform.end(), literals.begin(), literals.end());
    Bytes result;
    varint(result, transform.size());
    auto encoded = encode_general(transform, Codec::lzma, 0);
    result.insert(result.end(), encoded.begin(), encoded.end());
    return result;
}

Bytes unpack_sequence_transform(const Bytes& data) {
    Cursor prefix(data);
    auto expanded = prefix.integer();
    require(expanded <= max_block, "read match data exceeds block limit");
    Bytes compressed(data.begin() + prefix.position(), data.end());
    return decode_general(compressed, Codec::lzma, size_t(expanded));
}

Bytes read_match_commands(Cursor& layout) {
    auto size = layout.integer();
    require(size <= max_block, "invalid read match control size");
    auto text = layout.string(size_t(size));
    return Bytes(text.begin(), text.end());
}

uint8_t complement(uint8_t c) {
    switch (c) {
        case 'A': return 'T'; case 'T': return 'A';
        case 'C': return 'G'; case 'G': return 'C';
        case 'a': return 't'; case 't': return 'a';
        case 'c': return 'g'; case 'g': return 'c';
        default: return c;
    }
}

void copy_template(const uint8_t* parent, size_t length, size_t start, size_t count,
                   uint8_t* destination, bool reverse) {
    if (reverse) {
        for (size_t i = 0; i < count; ++i) destination[i] = complement(parent[length - 1 - start - i]);
    } else {
        std::copy_n(parent + start, count, destination);
    }
}

template<class CopyLiterals>
void restore_read_delta(Cursor& control, Bytes& result, size_t first, size_t length,
                        const uint8_t* parent, size_t parent_length, bool reverse, CopyLiterals copy_literals) {
    const auto shift = control.integer();
    auto child_shift = (shift & 1) ? 0 : shift / 2;
    auto parent_shift = (shift & 1) ? shift / 2 : 0;
    require(child_shift < length && parent_shift < parent_length, "invalid read match alignment");
    size_t child_start = size_t(child_shift), parent_start = size_t(parent_shift);
    size_t overlap = std::min(length - child_start, parent_length - parent_start);
    auto mismatches = control.integer();
    require(mismatches <= overlap, "invalid read match mismatch count");
    size_t child = first + child_start;
    copy_literals(first, child_start);
    copy_template(parent, parent_length, parent_start, overlap, result.data() + child, reverse);
    size_t next = 0;
    for (uint64_t i = 0; i < mismatches; ++i) {
        auto gap = control.integer();
        require(gap < overlap - next, "invalid read match mismatch position");
        next += size_t(gap);
        copy_literals(child + next, 1);
        ++next;
    }
    copy_literals(child + overlap, length - child_start - overlap);
}
struct MatchStreams {
    Bytes control, literals;

    void append(const Bytes& data, const std::vector<size_t>& offsets, size_t read,
                const ReadMatch& match, bool both_strands = false, const uint8_t* reversed = nullptr) {
        const auto first = offsets[read], last = offsets[read + 1];
        if (match.overlap == 0) {
            varint(control, 0);
            literals.insert(literals.end(), data.begin() + first, data.begin() + last);
            return;
        }
        const auto distance = read - match.parent;
        varint(control, both_strands ? distance * 2 + (reversed != nullptr) : distance);
        store_read_delta(control, literals, reversed ? reversed : data.data() + first, last - first,
                         data.data() + offsets[match.parent], match);
    }
};

Bytes encode_matches(const Bytes& data, const std::vector<size_t>& lengths, Bytes layout,
                     Bytes* forward_trial = nullptr) {
    auto offsets = sequence_offsets(lengths, data.size());
    if (lengths.size() < 2 || data.empty()) return {};
    const bool both_strands = forward_trial != nullptr;
    MatchStreams streams;
    std::vector<ReadMatch> forward_matches;
    if (both_strands) forward_matches.reserve(lengths.size());
    {
        std::vector<SeedBucket> seeds(size_t(1) << 17);
        AlignmentVotes votes;
        Bytes reverse_sequence;
        for (size_t read = 0; read < lengths.size(); ++read) {
            const auto length = lengths[read];
            const auto* sequence = data.data() + offsets[read];
            // The vote table needs a distinct stamp for each orientation.
            const auto read_number = uint32_t(read + 1) * (both_strands ? 2 : 1);
            auto match = find_read_match(sequence, length, read_number, data, offsets, seeds, votes);
            if (both_strands) forward_matches.push_back(match);
            const uint8_t* reversed = nullptr;
            const auto saving = match.overlap - 2 * match.mismatches;
            if (both_strands && read > 0 && length >= seed_length && saving < length) {
                reverse_sequence.resize(length);
                copy_template(sequence, length, 0, length, reverse_sequence.data(), true);
                const auto opposite = find_read_match(reverse_sequence.data(), length, read_number + 1,
                                                      data, offsets, seeds, votes);
                if (opposite.overlap - 2 * opposite.mismatches > saving) {
                    match = opposite;
                    reversed = reverse_sequence.data();
                }
            }
            streams.append(data, offsets, read, match, both_strands, reversed);
            index_read(seeds, sequence, length, uint32_t(read));
        }
    }
    auto encoded = pack_sequence_transform(std::move(layout), streams.control, streams.literals);
    if (both_strands) {
        // Reuse the buffers so only one trial's literals are held at a time.
        streams.control.clear();
        streams.literals.clear();
        for (size_t read = 0; read < lengths.size(); ++read) {
            streams.append(data, offsets, read, forward_matches[read]);
        }
        *forward_trial = pack_sequence_transform({}, streams.control, streams.literals);
    }
    return encoded;
}

Bytes decode_matches(const Bytes& transform, Cursor& layout, size_t size, const std::vector<size_t>& lengths,
                     bool both_strands = false) {
    auto offsets = sequence_offsets(lengths, size);
    auto commands = read_match_commands(layout);
    Cursor control(commands);
    size_t literal = layout.position();
    Bytes result(size);
    auto copy_literals = [&](size_t destination, size_t count) {
        require(count <= transform.size() - literal, "truncated read match literals");
        std::copy_n(transform.begin() + literal, count, result.begin() + destination);
        literal += count;
    };
    for (size_t read = 0; read < lengths.size(); ++read) {
        const auto code = control.integer();
        const auto distance = both_strands ? code / 2 : code;
        const bool reverse = both_strands && (code & 1);
        require(distance <= read && (distance != 0 || !reverse), "invalid read match distance");
        const size_t first = offsets[read], length = lengths[read];
        if (distance == 0) {
            copy_literals(first, length);
            continue;
        }
        const size_t parent = read - size_t(distance);
        restore_read_delta(control, result, first, length, result.data() + offsets[parent],
                           lengths[parent], false, copy_literals);
        if (reverse) {
            auto start = result.begin() + first;
            auto end = start + length;
            std::reverse(start, end);
            std::transform(start, end, start, complement);
        }
    }
    control.end();
    require(literal == transform.size(), "unexpected read match literals");
    return result;
}

struct GroupedRead {
    size_t index;
    uint64_t key = std::numeric_limits<uint64_t>::max();
    bool reverse = false;
};

GroupedRead grouping_key(const uint8_t* sequence, size_t length, size_t index) {
    constexpr unsigned kmer = 19;
    constexpr uint64_t mask = (uint64_t(1) << (2 * kmer)) - 1;
    GroupedRead read{index};
    uint64_t forward = 0, reverse = 0;
    unsigned valid = 0;
    for (size_t pos = 0; pos < length; ++pos) {
        int base = base_code(sequence[pos]);
        if (base < 0) {
            valid = 0;
            continue;
        }
        forward = ((forward << 2) | unsigned(base)) & mask;
        reverse = (reverse >> 2) | (uint64_t(3 - base) << (2 * (kmer - 1)));
        if (valid < kmer) ++valid;
        if (valid == kmer) {
            const auto key = hash_context(std::min(forward, reverse));
            if (key < read.key) {
                read.key = key;
                read.reverse = reverse < forward;
            }
        }
    }
    return read;
}
}

Bytes encode_dna_matches(const Bytes& data, const std::vector<size_t>& lengths) {
    return encode_matches(data, lengths, {});
}

Bytes decode_dna_matches(const Bytes& data, size_t size, const std::vector<size_t>& lengths) {
    auto transform = unpack_sequence_transform(data);
    Cursor layout(transform);
    return decode_matches(transform, layout, size, lengths);
}

DnaMatchTrials encode_dna_match_trials(const Bytes& data, const std::vector<size_t>& lengths) {
    DnaMatchTrials trials;
    trials.both_strands = encode_matches(data, lengths, {}, &trials.forward);
    return trials;
}

Bytes decode_dna_matches_rc(const Bytes& data, size_t size, const std::vector<size_t>& lengths) {
    auto transform = unpack_sequence_transform(data);
    Cursor layout(transform);
    return decode_matches(transform, layout, size, lengths, true);
}

Bytes encode_dna_grouped(const Bytes& data, const std::vector<size_t>& lengths) {
    if (lengths.size() < 2 || data.empty()) return {};
    const auto offsets = sequence_offsets(lengths, data.size());
    std::vector<GroupedRead> order;
    order.reserve(lengths.size());
    for (size_t read = 0; read < lengths.size(); ++read) {
        order.push_back(grouping_key(data.data() + offsets[read], lengths[read], read));
    }
    std::stable_sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.key < b.key; });

    Bytes layout, reordered(data.size());
    std::vector<size_t> ordered_lengths;
    ordered_lengths.reserve(lengths.size());
    size_t offset = 0;
    for (const auto& read: order) {
        const size_t length = lengths[read.index];
        varint(layout, uint64_t(read.index) * 2 + read.reverse);
        ordered_lengths.push_back(length);
        copy_template(data.data() + offsets[read.index], length, 0, length,
                      reordered.data() + offset, read.reverse);
        offset += length;
    }
    return encode_matches(reordered, ordered_lengths, std::move(layout));
}

Bytes decode_dna_grouped(const Bytes& data, size_t size, const std::vector<size_t>& lengths) {
    require(size > 0 && lengths.size() >= 2, "invalid grouped sequence size");
    const auto offsets = sequence_offsets(lengths, size);
    auto transform = unpack_sequence_transform(data);
    Cursor layout(transform);
    std::vector<bool> seen(lengths.size());
    std::vector<size_t> order, ordered_lengths;
    order.reserve(lengths.size());
    ordered_lengths.reserve(lengths.size());
    for (size_t read = 0; read < lengths.size(); ++read) {
        const auto code = layout.integer();
        const auto index = code / 2;
        require(index < lengths.size() && !seen[size_t(index)], "invalid grouped sequence permutation");
        seen[size_t(index)] = true;
        ordered_lengths.push_back(lengths[size_t(index)]);
        order.push_back(size_t(code));
    }
    auto reordered = decode_matches(transform, layout, size, ordered_lengths);
    Bytes result(size);
    size_t offset = 0;
    for (const auto code: order) {
        const auto index = code / 2;
        const auto length = lengths[index];
        copy_template(reordered.data() + offset, length, 0, length,
                      result.data() + offsets[index], (code & 1) != 0);
        offset += length;
    }
    return result;
}

Bytes encode_dna_dictionary(const Bytes& data, const std::vector<size_t>& lengths) {
    auto offsets = sequence_offsets(lengths, data.size());
    if (lengths.size() < 2 || data.empty()) return {};
    std::vector<size_t> order(lengths.size());
    std::iota(order.begin(), order.end(), 0);
    // Longer reads make better templates and may occur anywhere in the input.
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return lengths[a] > lengths[b]; });
    std::vector<SeedBucket> seeds(size_t(1) << 17);
    AlignmentVotes votes;
    Bytes templates;
    std::vector<size_t> template_offsets{0}, uses;
    std::vector<ReadMatch> matches(lengths.size());
    for (size_t i = 0; i < order.size(); ++i) {
        size_t read = order[i], length = lengths[read];
        if (length < seed_length) break;
        const auto* sequence = data.data() + offsets[read];
        auto match = find_read_match(sequence, length, uint32_t(i + 1), templates, template_offsets, seeds, votes);
        if (match.overlap > length / 2) {
            ++uses[match.parent / 2];
            matches[read] = match;
        } else if (length * 2 <= max_block - templates.size()) {
            auto reference = uint32_t(template_offsets.size() - 1);
            size_t start = templates.size();
            templates.insert(templates.end(), sequence, sequence + length);
            template_offsets.push_back(templates.size());
            for (size_t j = length; j > 0; --j) templates.push_back(complement(sequence[j - 1]));
            template_offsets.push_back(templates.size());
            index_read(seeds, templates.data() + start, length, reference);
            index_read(seeds, templates.data() + start + length, length, reference + 1);
            uses.push_back(1);
            matches[read] = {reference, 0, 0, length, 0};
        }
    }
    size_t count = std::count_if(uses.begin(), uses.end(), [](size_t n) { return n > 1; });
    if (!count) return {};
    Bytes transform, control, literals;
    varint(transform, count);
    std::vector<size_t> ids(uses.size());
    size_t id = 0;
    for (size_t i = 0; i < uses.size(); ++i) {
        if (uses[i] > 1) {
            ids[i] = ++id;
            varint(transform, template_offsets[2 * i + 1] - template_offsets[2 * i]);
        }
    }
    for (size_t i = 0; i < uses.size(); ++i) {
        if (ids[i]) transform.insert(transform.end(), templates.begin() + template_offsets[2 * i],
                                      templates.begin() + template_offsets[2 * i + 1]);
    }
    for (size_t read = 0; read < lengths.size(); ++read) {
        auto length = lengths[read];
        const auto match = matches[read];
        const auto* sequence = data.data() + offsets[read];
        if (match.overlap == 0 || ids[match.parent / 2] == 0) {
            varint(control, 0);
            literals.insert(literals.end(), sequence, sequence + length);
            continue;
        }
        size_t start = template_offsets[match.parent];
        auto parent_length = template_offsets[match.parent + 1] - start;
        bool exact = match.overlap == length && length == parent_length && match.mismatches == 0;
        // One code carries the template ID, orientation and exact-copy flag.
        varint(control, 1 + (ids[match.parent / 2] - 1) * 4 + (match.parent & 1) * 2 + exact);
        if (!exact) store_read_delta(control, literals, sequence, length, templates.data() + start, match);
    }
    return pack_sequence_transform(std::move(transform), control, literals);
}

Bytes decode_dna_dictionary(const Bytes& data, size_t size, const std::vector<size_t>& lengths) {
    auto offsets = sequence_offsets(lengths, size);
    auto transform = unpack_sequence_transform(data);
    Cursor layout(transform);
    auto count = layout.integer();
    require(count > 0 && count <= lengths.size(), "invalid sequence dictionary size");
    std::vector<size_t> template_offsets{0};
    for (uint64_t i = 0; i < count; ++i) {
        auto length = layout.integer();
        require(length > 0 && length <= size - template_offsets.back(), "invalid sequence template length");
        template_offsets.push_back(template_offsets.back() + size_t(length));
    }
    auto references = layout.string(template_offsets.back());
    auto commands = read_match_commands(layout);
    Cursor control(commands);
    Bytes result(size);
    auto literal = layout.position();
    auto copy_literals = [&](size_t destination, size_t n) {
        require(n <= transform.size() - literal, "truncated sequence dictionary literals");
        std::copy_n(transform.begin() + literal, n, result.begin() + destination);
        literal += n;
    };
    for (size_t read = 0; read < lengths.size(); ++read) {
        auto code = control.integer();
        auto first = offsets[read], length = lengths[read];
        if (code == 0) {
            copy_literals(first, length);
            continue;
        }
        --code;
        auto id = code / 4;
        require(id < count, "invalid sequence template reference");
        bool reverse = (code & 2) != 0;
        size_t start = template_offsets[size_t(id)], parent_length = template_offsets[size_t(id) + 1] - start;
        const auto* parent = reinterpret_cast<const uint8_t*>(references.data() + start);
        if (code & 1) {
            require(length == parent_length, "invalid exact sequence template length");
            copy_template(parent, parent_length, 0, length, result.data() + first, reverse);
        } else {
            restore_read_delta(control, result, first, length, parent, parent_length, reverse, copy_literals);
        }
    }
    control.end();
    require(literal == transform.size(), "unexpected sequence dictionary literals");
    return result;
}

namespace {
constexpr unsigned quality_symbols = 94;
constexpr unsigned quality_group = 8;

// Track sums for groups of symbols so coding never scans the whole alphabet.
class QualityFrequencies {
    std::array<uint16_t, quality_symbols> counts_{};
    std::array<uint16_t, (quality_symbols + quality_group - 1) / quality_group> groups_{};
    unsigned alphabet_size_, total_ = 0;

    void add(unsigned symbol) {
        ++counts_[symbol];
        ++groups_[symbol / quality_group];
        ++total_;
        if (total_ < 4096) return;
        total_ = 0;
        groups_.fill(0);
        for (unsigned i = 0; i < alphabet_size_; ++i) {
            counts_[i] = (counts_[i] + 1) / 2;
            groups_[i / quality_group] += counts_[i];
            total_ += counts_[i];
        }
    }
public:
    explicit QualityFrequencies(unsigned alphabet_size): alphabet_size_(alphabet_size) {
        for (unsigned i = 0; i < alphabet_size; ++i) add(i);
    }

    void encode(ArithmeticEncoder& coder, unsigned symbol) {
        unsigned group = symbol / quality_group, low = 0;
        for (unsigned i = 0; i < group; ++i) low += groups_[i];
        for (unsigned i = group * quality_group; i < symbol; ++i) low += counts_[i];
        coder.symbol(low, low + counts_[symbol], total_);
        add(symbol);
    }

    unsigned decode(ArithmeticDecoder& coder) {
        unsigned value = coder.target(total_), group = 0, low = 0;
        while (value >= low + groups_[group]) low += groups_[group++];
        unsigned symbol = group * quality_group;
        while (value >= low + counts_[symbol]) low += counts_[symbol++];
        coder.symbol(low, low + counts_[symbol], total_);
        add(symbol);
        return symbol;
    }
};

enum class QualityContext: uint8_t { base, trend };

template<class Step>
void walk_qualities(const Bytes& sequence, const std::vector<size_t>& lengths, size_t limit,
                    unsigned alphabet_size, QualityContext model, Step step) {
    size_t pos = 0;
    for (size_t length: lengths) {
        unsigned previous = alphabet_size, earlier = alphabet_size;
        const size_t end = pos + std::min(length, limit - pos);
        for (; pos < end; ++pos) {
            unsigned context;
            if (model == QualityContext::base) {
                context = previous * 5 + unsigned(base_code(sequence[pos]) + 1);
            } else {
                unsigned trend = earlier == alphabet_size ? 3 : previous < earlier ? 0 : previous == earlier ? 1 : 2;
                context = previous * 4 + trend;
            }
            earlier = previous;
            previous = step(pos, context);
        }
        if (pos == limit) break;
    }
    require(pos == limit, "quality lengths do not match sequence data");
}

size_t quality_contexts(unsigned alphabet_size, QualityContext model) {
    return (alphabet_size + 1) * (model == QualityContext::base ? 5 : 4);
}

Bytes encode_quality_model(const Bytes& data, const Bytes& sequence, const std::vector<size_t>& lengths,
                           const std::array<uint8_t, 256>& ranks, unsigned alphabet_size, size_t limit,
                           QualityContext model) {
    std::vector<QualityFrequencies> rows(quality_contexts(alphabet_size, model), QualityFrequencies(alphabet_size));
    ArithmeticEncoder coder;
    walk_qualities(sequence, lengths, limit, alphabet_size, model, [&](size_t pos, unsigned context) {
        unsigned rank = ranks[data[pos]];
        rows[context].encode(coder, rank);
        return rank;
    });
    return coder.finish();
}
}

Bytes encode_quality(const Bytes& data, const Bytes& sequence, const std::vector<size_t>& lengths) {
    require(data.size() == sequence.size(), "quality size does not match sequence data");
    if (data.empty()) return {};
    std::array<uint8_t, 256> ranks{};
    for (auto score: data) ranks[score] = 1;
    Bytes alphabet;
    for (unsigned score = 33; score <= 126; ++score) {
        if (ranks[score]) {
            ranks[score] = uint8_t(alphabet.size());
            alphabet.push_back(uint8_t(score));
        }
    }
    unsigned alphabet_size = unsigned(alphabet.size());
    constexpr size_t sample_limit = 8192;
    size_t sample_size = std::min(data.size(), sample_limit);
    auto base = encode_quality_model(data, sequence, lengths, ranks, alphabet_size, sample_size, QualityContext::base);
    auto trend = encode_quality_model(data, sequence, lengths, ranks, alphabet_size, sample_size, QualityContext::trend);
    const auto model = base.size() < trend.size() ? QualityContext::base : QualityContext::trend;
    auto encoded = sample_size == data.size()
        ? (model == QualityContext::base ? std::move(base) : std::move(trend))
        : encode_quality_model(data, sequence, lengths, ranks, alphabet_size, data.size(), model);
    Bytes result{uint8_t(model), uint8_t(alphabet_size)};
    result.insert(result.end(), alphabet.begin(), alphabet.end());
    result.insert(result.end(), encoded.begin(), encoded.end());
    return result;
}

Bytes decode_quality(const Bytes& data, const Bytes& sequence, const std::vector<size_t>& lengths) {
    Cursor input(data);
    auto mode = input.byte(), alphabet_size = input.byte();
    require(mode <= uint8_t(QualityContext::trend) && alphabet_size > 0 && alphabet_size <= quality_symbols,
            "invalid adaptive quality header");
    auto model = QualityContext(mode);
    Bytes alphabet;
    for (unsigned i = 0; i < alphabet_size; ++i) {
        auto score = input.byte();
        require(score >= 33 && score <= 126 && (alphabet.empty() || score > alphabet.back()),
                "invalid adaptive quality alphabet");
        alphabet.push_back(score);
    }
    Bytes encoded(data.begin() + input.position(), data.end());
    ArithmeticDecoder coder(encoded);
    std::vector<QualityFrequencies> rows(quality_contexts(alphabet_size, model), QualityFrequencies(alphabet_size));
    Bytes result;
    result.reserve(sequence.size());
    walk_qualities(sequence, lengths, sequence.size(), alphabet_size, model, [&](size_t, unsigned context) {
        unsigned rank = rows[context].decode(coder);
        result.push_back(alphabet[rank]);
        return rank;
    });
    return result;
}

Bytes encode_general(const Bytes& data, Codec codec, unsigned /*level*/) {
    if (codec == Codec::raw) return data;
    if (codec == Codec::lzma) {
        Bytes out(lzma_stream_buffer_bound(data.size())); size_t pos = 0;
        lzma_ret status = lzma_easy_buffer_encode(6, LZMA_CHECK_CRC64, nullptr,
            data.data(), data.size(), out.data(), &pos, out.size());
        require(status == LZMA_OK, "LZMA compression failed"); out.resize(pos); return out;
    }
    require(codec == Codec::zpaq, "unsupported general codec");
    MemoryReader in(data); MemoryWriter out(max_block + MiB);
    // Context-mixing level 5, at most 4 MiB per internal ZPAQ block.
    libzpaq::compress(&in, &out, "52"); return std::move(out.data);
}
Bytes decode_general(const Bytes& data, Codec codec, size_t size) {
    require(size <= max_block, "stream exceeds size limit");
    if (codec == Codec::raw) { require(data.size() == size, "raw size mismatch"); return data; }
    if (codec == Codec::lzma) {
        Bytes out(size ? size : 1); size_t in_pos = 0, out_pos = 0;
        uint64_t memory_limit = 128 * MiB;
        auto status = lzma_stream_buffer_decode(&memory_limit, 0, nullptr, data.data(), &in_pos,
            data.size(), out.data(), &out_pos, size);
        require(status == LZMA_OK && in_pos == data.size() && out_pos == size, "invalid LZMA stream");
        out.resize(size); return out;
    }
    require(codec == Codec::zpaq, "unsupported general codec");
    MemoryReader in(data); MemoryWriter out(size);
    libzpaq::decompress(&in, &out);
    require(out.data.size() == size, "ZPAQ size mismatch"); return std::move(out.data);
}
}
