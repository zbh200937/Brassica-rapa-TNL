
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <cstdint>

static inline int base2bit(char c) {
    switch(c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline uint64_t encode31(const std::string& s) {
    uint64_t fwd = 0, rev = 0;
    for (int i = 0; i < 31; ++i) {
        int b = base2bit(s[i]);
        if (b < 0) return UINT64_MAX;
        fwd = (fwd << 2) | (uint64_t)b;
        rev |= ((uint64_t)(3 - b)) << (2 * i);
    }
    return fwd < rev ? fwd : rev;
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if (argc < 3) {
        std::cerr << "Usage: read_counts <kmers.txt> <out_counts.tsv> < stdin.fastq\n";
        return 1;
    }
    std::ifstream kf(argv[1]);
    if (!kf) { std::cerr << "Cannot open marker list\n"; return 2; }
    std::unordered_map<uint64_t, uint32_t> k2idx;
    k2idx.reserve(65536);
    std::string line;
    uint32_t nk = 0;
    while (std::getline(kf, line)) {
        if (line.size() < 31) continue;
        uint64_t code = encode31(line.substr(0, 31));
        if (code != UINT64_MAX && k2idx.find(code) == k2idx.end()) {
            k2idx[code] = nk++;
        }
    }
    std::vector<uint32_t> counts(nk, 0);
    const uint64_t MASK = (1ULL << 62) - 1;
    uint64_t line_no = 0;
    uint64_t total_reads = 0;
    uint64_t total_bases = 0;
    while (std::getline(std::cin, line)) {
        if ((line_no++ & 3ULL) == 1ULL) {
            total_reads++;
            total_bases += line.size();
            uint64_t fwd = 0, rev = 0;
            int valid = 0;
            for (char c : line) {
                int b = base2bit(c);
                if (b < 0) { valid = 0; fwd = 0; rev = 0; continue; }
                fwd = ((fwd << 2) | (uint64_t)b) & MASK;
                rev = (rev >> 2) | (((uint64_t)(3 - b)) << 60);
                if (++valid >= 31) {
                    uint64_t code = fwd < rev ? fwd : rev;
                    auto it = k2idx.find(code);
                    if (it != k2idx.end()) counts[it->second]++;
                }
            }
        }
    }
    std::ofstream out(argv[2]);
    if (!out) return 3;
    out << "#reads\t" << total_reads << "\t#bases\t" << total_bases << "\n";
    for (uint32_t i = 0; i < nk; ++i) {
        if (counts[i] > 0) out << i << "\t" << counts[i] << "\n";
    }
    return 0;
}
