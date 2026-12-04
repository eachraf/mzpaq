#include "mzpaq/archive.hpp"
#include <iostream>

namespace {
constexpr char version[] = "2.0.0";

void help() {
    std::cout << "MZPAQ " << version << "\n"
        "Usage:\n"
        "  mzpaq compress INPUT.fastq OUTPUT.mzq [--quality zpaq|lzma|adaptive] [--headers context|fields]\n"
        "                 [--sequence context|match|match-rc|dictionary|grouped] [--level 1|2|3] [--block-size BYTES] [--threads N]\n"
        "  mzpaq decompress INPUT.mzq OUTPUT.fastq [--threads N]\n"
        "  mzpaq test INPUT.mzq [--threads N]\n"
        "  mzpaq --version\n\n"
        "Defaults: ZPAQ quality scores, DNA level 2, 8388608-byte block budget.\n"
        "Field-grouped headers, adaptive quality scores, and read matching write archive v2.\n"
        "Block workers: 1 by default. Choose a positive count with --threads.\n"
        "Unwrapped four-line FASTQ only. Input and existing output files are preserved.\n";
}
uint64_t number(const std::string& text) {
    mzpaq::require(!text.empty() && text.find_first_not_of("0123456789") == std::string::npos, "expected an unsigned integer");
    size_t used = 0; auto n = std::stoull(text, &used);
    mzpaq::require(used == text.size(), "invalid numeric argument"); return n;
}
unsigned thread_count(const std::string& text) {
    auto n = number(text);
    mzpaq::require(n > 0, "threads must be positive");
    mzpaq::require(n <= std::numeric_limits<unsigned>::max(), "thread count exceeds supported range");
    return unsigned(n);
}
unsigned read_threads(int argc, char** argv, int first, const char* usage) {
    if (argc == first) return 1;
    mzpaq::require(argc == first + 2 && std::string(argv[first]) == "--threads", usage);
    return thread_count(argv[first + 1]);
}
}
int main(int argc, char** argv) {
    try {
        if (argc == 1 || (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h"))) { help(); return 0; }
        std::string command = argv[1];
        if (command == "--version" && argc == 2) {
            std::cout << "mzpaq " << version << " (archives v1/v2)\n";
            return 0;
        }
        if (command == "test") {
            auto threads = read_threads(argc, argv, 3, "usage: mzpaq test INPUT.mzq [--threads N]");
            mzpaq::test_file(argv[2], threads);
        } else if (command == "decompress") {
            auto threads = read_threads(argc, argv, 4, "usage: mzpaq decompress INPUT.mzq OUTPUT.fastq [--threads N]");
            mzpaq::decompress_file(argv[2], argv[3], threads);
        } else if (command == "compress") {
            mzpaq::require(argc >= 4, "usage: mzpaq compress INPUT.fastq OUTPUT.mzq [options]");
            mzpaq::Options options;
            for (int i = 4; i < argc; i += 2) {
                std::string flag = argv[i]; mzpaq::require(i + 1 < argc, "missing value for " + flag);
                std::string value = argv[i + 1];
                if (flag == "--quality") {
                    if (value == "zpaq") options.quality = mzpaq::Codec::zpaq;
                    else if (value == "lzma") options.quality = mzpaq::Codec::lzma;
                    else if (value == "adaptive") options.quality = mzpaq::Codec::quality_adaptive;
                    else throw std::runtime_error("quality codec must be zpaq, lzma, or adaptive");
                } else if (flag == "--headers") {
                    mzpaq::require(value == "context" || value == "fields", "header codec must be context or fields");
                    options.headers = value == "context" ? mzpaq::Codec::headers : mzpaq::Codec::header_fields;
                } else if (flag == "--sequence") {
                    if (value == "context") options.sequence = mzpaq::Codec::dna;
                    else if (value == "match") options.sequence = mzpaq::Codec::dna_match;
                    else if (value == "match-rc") options.sequence = mzpaq::Codec::dna_match_rc;
                    else if (value == "dictionary") options.sequence = mzpaq::Codec::dna_dictionary;
                    else if (value == "grouped") options.sequence = mzpaq::Codec::dna_grouped;
                    else throw std::runtime_error("sequence mode must be context, match, match-rc, dictionary, or grouped");
                } else if (flag == "--level") {
                    auto n = number(value); mzpaq::require(n >= 1 && n <= 3, "level must be 1, 2, or 3"); options.level = unsigned(n);
                } else if (flag == "--block-size") options.block_size = number(value);
                else if (flag == "--threads") options.threads = thread_count(value);
                else throw std::runtime_error("unknown option: " + flag);
            }
            mzpaq::compress_file(argv[2], argv[3], options);
        } else throw std::runtime_error("unknown command: " + command + " (use --help)");
        return 0;
    } catch (const std::exception& e) { std::cerr << "mzpaq: " << e.what() << '\n'; return 1; }
}
