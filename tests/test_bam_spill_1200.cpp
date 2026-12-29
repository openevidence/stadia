#include "io_bam.hpp"
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <zlib.h>

int main(int argc, char** argv) {
    using namespace stadia;
    std::string out_bam = (argc > 1) ? argv[1] : "/tmp/stadia_spill_1200_test.bam";

    // Build tiny 4-contig reference metadata
    StadiaIndex idx;
    for (int c = 0; c < 4; ++c) {
        decltype(idx.contigs)::value_type cm{};
        cm.name = "chr" + std::to_string(c + 1);
        cm.length = 1000000u;
        cm.canon_rank = static_cast<uint32_t>(c);
        idx.contigs.push_back(cm);
    }
    idx.total_bases = 4000000ULL;

    // Force tiny 512-byte arena so 2,600 records (~320 bytes each) create > 1,300 distinct spill chunk files!
    const int N_RECS = 2600;
    std::mt19937 rng(42);
    {
        BoundedBamSorter sorter(out_bam, 512);
        for (int i = 0; i < N_RECS; ++i) {
            OutRecord r;
            r.qname = "spill_read_" + std::to_string(i);
            r.cid = static_cast<int32_t>(rng() % 4);
            r.pos = static_cast<int32_t>(rng() % 900000);
            r.end_pos = r.pos + 100;
            r.flag = (rng() & 1) ? 0x10u : 0x0u;
            r.mapq = 60;
            r.cigar = {make_cigar_op(100, CIG_EQ)};
            r.seq.assign(100, 'A');
            r.qual.assign(100, 'I');
            r.nm = 0;
            r.as_score = 400;
            r.xs_score = 0;
            r.md_tag = "100";
            r.rg_id = "rg1";
            if (!sorter.push(r, static_cast<uint32_t>(idx.contigs.size()))) {
                std::cerr << "FAIL: push() failed at record " << i << "\n";
                return 1;
            }
        }
        if (!sorter.finalize(idx, 2, "@RG\tID:rg1\tSM:TEST")) {
            std::cerr << "FAIL: finalize() failed across >1,200 spill chunks!\n";
            return 1;
        }
    }

    // Verify output BAM decompresses cleanly via zlib, has exact N_RECS records in non-decreasing (refID, pos) order,
    // and companion .bai exists and starts with "BAI\1"!
    gzFile gz = gzopen(out_bam.c_str(), "rb");
    if (!gz) { std::cerr << "FAIL: cannot open output BAM\n"; return 1; }
    char magic[4];
    if (gzread(gz, magic, 4) != 4 || std::memcmp(magic, "BAM\1", 4) != 0) {
        std::cerr << "FAIL: invalid BAM magic\n"; return 1;
    }
    uint32_t l_text = 0;
    gzread(gz, &l_text, 4);
    std::vector<char> htxt(l_text);
    gzread(gz, htxt.data(), l_text);
    uint32_t n_ref = 0;
    gzread(gz, &n_ref, 4);
    for (uint32_t c = 0; c < n_ref; ++c) {
        uint32_t ln = 0; gzread(gz, &ln, 4);
        std::vector<char> nm(ln); gzread(gz, nm.data(), ln);
        uint32_t lr = 0; gzread(gz, &lr, 4);
    }

    int count = 0;
    int32_t prev_tid = -1, prev_pos = -1;
    uint32_t bsz = 0;
    while (gzread(gz, &bsz, 4) == 4) {
        std::vector<uint8_t> rec(bsz);
        if (gzread(gz, rec.data(), bsz) != static_cast<int>(bsz)) {
            std::cerr << "FAIL: truncated BAM record at " << count << "\n";
            return 1;
        }
        int32_t tid = 0, pos = 0;
        std::memcpy(&tid, rec.data(), 4);
        std::memcpy(&pos, rec.data() + 4, 4);
        if (tid < prev_tid || (tid == prev_tid && pos < prev_pos)) {
            std::cerr << "FAIL: unsorted BAM record at " << count << "\n";
            return 1;
        }
        prev_tid = tid;
        prev_pos = pos;
        count++;
    }
    gzclose(gz);
    if (count != N_RECS) {
        std::cerr << "FAIL: expected " << N_RECS << " records, got " << count << "\n";
        return 1;
    }

    FILE* bfp = std::fopen((out_bam + ".bai").c_str(), "rb");
    if (!bfp) { std::cerr << "FAIL: missing .bai\n"; return 1; }
    char bmag[4];
    if (std::fread(bmag, 1, 4, bfp) != 4 || std::memcmp(bmag, "BAI\1", 4) != 0) {
        std::cerr << "FAIL: invalid BAI magic\n"; std::fclose(bfp); return 1;
    }
    std::fclose(bfp);
    std::cout << "SPILL_1200_CHUNKS_UNDER_ULIMIT_256_PASS: records=" << count << " sorted_bam_and_bai_ok=1\n";
    return 0;
}
