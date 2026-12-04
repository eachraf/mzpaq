#pragma once
#include "common.hpp"

namespace mzpaq {
enum class Codec: uint8_t {
    raw = 0, headers = 1, dna = 2, lzma = 3, zpaq = 4, header_fields = 5, quality_adaptive = 6,
    dna_match = 7, dna_dictionary = 8, dna_grouped = 9, dna_match_rc = 10
};
Bytes encode_headers(const Bytes& data, const std::vector<size_t>& lengths);
Bytes decode_headers(const Bytes& data, const std::vector<size_t>& lengths);
Bytes encode_header_fields(const Bytes& data, const std::vector<size_t>& lengths);
Bytes decode_header_fields(const Bytes& data, size_t size, const std::vector<size_t>& lengths);
Bytes encode_dna(const Bytes& data, unsigned level);
Bytes decode_dna(const Bytes& data, size_t size, unsigned level);
Bytes encode_dna_matches(const Bytes& data, const std::vector<size_t>& lengths);
Bytes decode_dna_matches(const Bytes& data, size_t size, const std::vector<size_t>& lengths);
struct DnaMatchTrials {
    Bytes forward, both_strands;
};
DnaMatchTrials encode_dna_match_trials(const Bytes& data, const std::vector<size_t>& lengths);
Bytes decode_dna_matches_rc(const Bytes& data, size_t size, const std::vector<size_t>& lengths);
Bytes encode_dna_grouped(const Bytes& data, const std::vector<size_t>& lengths);
Bytes decode_dna_grouped(const Bytes& data, size_t size, const std::vector<size_t>& lengths);
Bytes encode_dna_dictionary(const Bytes& data, const std::vector<size_t>& lengths);
Bytes decode_dna_dictionary(const Bytes& data, size_t size, const std::vector<size_t>& lengths);
Bytes encode_quality(const Bytes& data, const Bytes& sequence, const std::vector<size_t>& lengths);
Bytes decode_quality(const Bytes& data, const Bytes& sequence, const std::vector<size_t>& lengths);
Bytes encode_general(const Bytes& data, Codec codec, unsigned level);
Bytes decode_general(const Bytes& data, Codec codec, size_t size);
}
