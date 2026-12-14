
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <zlib.h>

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
    if (argc < 4) {
        std::cerr << "Usage: genome_counts <cand_kmers.txt> <genome.fa[.gz]> <out_counts.tsv>\n";
        return 1;
    }
    std::ifstream kf(argv[1]);
    if (!kf) { std::cerr << "Cannot open marker list\n"; return 2; }
    std::unordered_map<uint64_t, uint32_t> k2idx;
    std::vector<std::string> kstrs;
    std::string line;
    while (std::getline(kf, line)) {
        if (line.size() < 31) continue;
        std::string ks = line.substr(0, 31);
        uint64_t code = encode31(ks);
        if (code == UINT64_MAX) continue;
        if (k2idx.find(code) == k2idx.end()) {
            uint32_t idx = (uint32_t)kstrs.size();
            k2idx[code] = idx;
            kstrs.push_back(ks);
        }
    }
    std::vector<uint32_t> counts(kstrs.size(), 0);

    gzFile gz = gzopen(argv[2], "rb");
    if (!gz) { std::cerr << "Failed to open " << argv[2] << "\n"; return 2; }
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(1 << 20);
    const uint64_t MASK = (1ULL << 62) - 1;
    uint64_t fwd = 0, rev = 0;
    int valid = 0;
    bool in_hdr = false;
    while (true) {
        int n = gzread(gz, buf.data(), (unsigned)buf.size());
        if (n <= 0) break;
        for (int i = 0; i < n; ++i) {
            char c = buf[i];
            if (c == '>') { in_hdr = true; valid = 0; fwd = 0; rev = 0; continue; }
            if (in_hdr) { if (c == '\n') in_hdr = false; continue; }
            if (c == '\n' || c == '\r' || c == ' ') continue;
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
    gzclose(gz);

    std::ofstream out(argv[3]);
    if (!out) return 3;
    for (size_t i = 0; i < counts.size(); ++i) {
        if (counts[i] > 0) out << i << "\t" << counts[i] << "\n";
    }
    return 0;
}
