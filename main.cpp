#include <iostream>
#include <fstream>
#include <string>
#include <cctype>
#include <vector>
#include <cstdint>

// convert string to upper-case
std::string to_upper(const std::string &s) {
    std::string r;
    r.reserve(s.size());
    for (unsigned char ch : s)
        r.push_back(static_cast<char>(std::toupper(ch)));
    return r;
}

// find all occurrences of 'pattern' in 'text', return starting indices
std::vector<size_t> find_all(const std::string &text, const std::string &pattern) {
    std::vector<size_t> positions;
    if (pattern.empty() || text.size() < pattern.size()) return positions;

    size_t pos = text.find(pattern);
    while (pos != std::string::npos) {
        positions.push_back(pos);
        pos = text.find(pattern, pos + 1); // allow overlaps
    }
    return positions;
}

int main(int argc, char* argv[]) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <file.fastq> <pattern>\n";
        return 1;
    }

    const std::string fastq_path = argv[1];
    const std::string pattern_raw = argv[2];

    if (pattern_raw.empty()) {
        std::cerr << "Pattern must not be empty.\n";
        return 1;
    }

    const std::string pattern = to_upper(pattern_raw);
    const size_t pat_len = pattern.size();

    std::ifstream in(fastq_path);
    if (!in) {
        std::cerr << "Could not open file: " << fastq_path << "\n";
        return 1;
    }

    std::string header, seq, plus, qual;
    std::string buffer;                // carries last pat_len-1 bases from previous seq lines
    std::uint64_t bases_seen = 0;      // total seq bases processed so far
    std::uint64_t total_matches = 0;
    std::vector<std::uint64_t> match_positions; // global positions (0-based) if you want them

    std::uint64_t record_idx = 0;

    while (true) {
        if (!std::getline(in, header)) break;
        if (!std::getline(in, seq))    break;
        if (!std::getline(in, plus))   break;
        if (!std::getline(in, qual))   break;
        ++record_idx;

        std::string seq_upper = to_upper(seq);

        // combined carries overlap from previous line + current sequence line
        std::string combined = buffer + seq_upper;

        // find matches in combined
        auto local_positions = find_all(combined, pattern);
        for (size_t pos_in_combined : local_positions) {
            std::uint64_t global_pos = bases_seen + pos_in_combined;
            match_positions.push_back(global_pos);
            ++total_matches;
        }

        // prepare buffer for next loop: last (pat_len-1) chars of combined
        if (pat_len > 1) {
            if (combined.size() >= pat_len - 1)
                buffer = combined.substr(combined.size() - (pat_len - 1));
            else
                buffer = combined; // very beginning of file
        }

        bases_seen += seq_upper.size();
    }

    std::cout << "File: " << fastq_path << "\n";
    std::cout << "Pattern: " << pattern << " (length " << pat_len << ")\n";
    std::cout << "Total sequence bases scanned: " << bases_seen << "\n";
    std::cout << "Total matches found: " << total_matches << "\n";

    // print first few positions (optional)
    const std::size_t max_print = 20;
    if (!match_positions.empty()) {
        std::cout << "First " << std::min(match_positions.size(), max_print)
                  << " match positions (0-based in concatenated sequences):\n";
        for (std::size_t i = 0; i < match_positions.size() && i < max_print; ++i) {
            std::cout << "  " << match_positions[i] << "\n";
        }
        if (match_positions.size() > max_print) {
            std::cout << "... (" << (match_positions.size() - max_print)
                      << " more positions not shown)\n";
        }
    }

    return 0;
}
