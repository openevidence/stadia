#include "io_bam.hpp"
#include <cassert>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace stadia;

static int64_t score_cigar_04(const uint8_t* u, uint32_t nu, const uint8_t* v, uint32_t nv,
                              uint32_t u_start, const std::vector<uint32_t>& cig) {
    int64_t sc = 0;
    uint32_t ui = u_start, vi = 0;
    for (uint32_t c : cig) {
        uint32_t len = cigar_len(c), op = cigar_op(c);
        if (op == CIG_M || op == CIG_EQ || op == CIG_X) {
            for (uint32_t k = 0; k < len; ++k) {
                assert(ui < nu && vi < nv);
                uint8_t bu = u[ui++], bv = v[vi++];
                sc += (bu < 4 && bv < 4) ? ((bu == bv) ? SCORE_MATCH : SCORE_MISMATCH) : SCORE_AMBIG;
            }
        } else if (op == CIG_I) {
            vi += len;
            sc -= std::min<int64_t>(GAP_OPEN1 + int64_t(len) * GAP_EXT1, GAP_OPEN2 + int64_t(len) * GAP_EXT2);
        } else if (op == CIG_D) {
            ui += len;
            sc -= std::min<int64_t>(GAP_OPEN1 + int64_t(len) * GAP_EXT1, GAP_OPEN2 + int64_t(len) * GAP_EXT2);
        } else if (op == CIG_S) {
            vi += len;
        }
    }
    return sc;
}

static void test_wfa_twin_2400_and_mm3() {
    std::mt19937 rng(20261229);
    int tested = 0, solved = 0, subopt = 0;

    // 1. 2,400 randomized indel cases across gaps 1..20 bp (incl. 15..18 bp Gap2 crossover!) + 0..2 SNPs
    for (int gap = 1; gap <= 20; ++gap) {
        for (int trial = 0; trial < 120; ++trial) {
            uint32_t len = 80 + (rng() % 80);
            std::vector<uint8_t> u(len);
            for (auto& b : u) b = static_cast<uint8_t>(rng() & 3u);
            std::vector<uint8_t> v;
            uint32_t pos = 20 + (rng() % (len - 45));
            bool is_del = (trial & 1) != 0;
            if (is_del) {
                v.insert(v.end(), u.begin(), u.begin() + pos);
                if (pos + gap < len) v.insert(v.end(), u.begin() + pos + gap, u.end());
            } else {
                v.insert(v.end(), u.begin(), u.begin() + pos);
                for (int g = 0; g < gap; ++g) v.push_back(static_cast<uint8_t>(rng() & 3u));
                v.insert(v.end(), u.begin() + pos, u.end());
            }
            // Optional 1-2 SNPs
            int n_snp = trial % 3;
            for (int s = 0; s < n_snp; ++s) {
                uint32_t sp = 5 + (rng() % (v.size() - 10));
                v[sp] = static_cast<uint8_t>((v[sp] + 1u + (rng() % 3u)) & 3u);
            }

            // Compute exact dual penalty P_true upper bound: gap <= 18 & 0-2 snps
            std::vector<uint32_t> wfa_cig, dp_cig;
            uint32_t dp_us = 0, dp_ue = 0;
            dp_2piece_banded_scalar(u.data(), static_cast<uint32_t>(u.size()),
                                    v.data(), static_cast<uint32_t>(v.size()),
                                    false, false, 64, dp_us, dp_ue, dp_cig);
            int64_t dp_sc = score_cigar_04(u.data(), static_cast<uint32_t>(u.size()),
                                           v.data(), static_cast<uint32_t>(v.size()), dp_us, dp_cig);
            int64_t dp_p = 2LL * (static_cast<int64_t>(u.size()) + static_cast<int64_t>(v.size())) - dp_sc;
            if (dp_p <= 108) {
                tested++;
                if (wfa_2piece_global(u.data(), static_cast<uint32_t>(u.size()),
                                      v.data(), static_cast<uint32_t>(v.size()), wfa_cig)) {
                    solved++;
                    int64_t wfa_sc = score_cigar_04(u.data(), static_cast<uint32_t>(u.size()),
                                                    v.data(), static_cast<uint32_t>(v.size()), 0, wfa_cig);
                    if (wfa_sc < dp_sc) {
                        std::cerr << "FAIL WFA SUBOPT: gap=" << gap << " wfa=" << wfa_sc << " < dp=" << dp_sc << "\n";
                        subopt++;
                    }
                }
            }
        }
    }
    double solve_rate = static_cast<double>(solved) / std::max(1, tested);
    std::cout << "WFA_TWIN: eligible=" << tested << " solved=" << solved
              << " rate=" << solve_rate << " subopt=" << subopt << "\n";
    assert(tested >= 1500);
    assert(solve_rate >= 0.98);
    assert(subopt == 0);

    // 2. R1-B3: Terminal 1-bp deletion that looks like 3 mismatches with matching terminal base
    // Construct 101-bp ref, 100-bp query with 1-bp deletion at pos 94 so shifted 6-bp tail has 3 mismatches + matching last base!
    std::vector<uint8_t> u101(101);
    for (uint32_t i = 0; i < 101; ++i) u101[i] = static_cast<uint8_t>((i * 3 + 1) & 3u);
    // Force tail u[94..100] = A, C, G, T, A, C, C -> deleting u[94]='A' gives q[94..99] = C, G, T, A, C, C vs u[94..99]=A,C,G,T,A,C (matching last base C, 3..5 mm)
    u101[94] = 0; u101[95] = 1; u101[96] = 1; u101[97] = 2; u101[98] = 2; u101[99] = 3; u101[100] = 3;
    std::vector<uint8_t> q100;
    q100.insert(q100.end(), u101.begin(), u101.begin() + 94);
    q100.insert(q100.end(), u101.begin() + 95, u101.end());
    // Verify u101[0..99] vs q100 has exactly 3 mismatches and matching endpoints!
    int mm = fast_hamming_mismatches(u101.data(), q100.data(), 100);
    assert(mm == 3 && u101[0] == q100[0] && u101[99] == q100[99]);
    std::vector<std::pair<uint32_t, uint32_t>> anc = {{20, 20}, {50, 50}};
    AlignResult ar;
    align_window_canonical(u101.data(), 101, q100.data(), 100, anc, false, ar);
    std::cout << "MM3_TERMINAL_DEL: score=" << ar.score << " cigar=" << cigar_to_string(ar.cigar) << "\n";
    assert(ar.score >= 388); // 94*4 + 6*4 - (8+4) = 388 > 364 (gapless 3-SNP)
}

static void test_bai_o1_chr1_speed() {
    BaiIndexBuilder bai(1);
    const int N = 500000;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < N; ++i) {
        int32_t pos = static_cast<int32_t>((static_cast<int64_t>(i) * 248000000LL) / N);
        uint64_t vb = (static_cast<uint64_t>(i) << 16);
        bai.add_record(0, pos, pos + 150, 0, vb, vb + 200);
    }
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::cout << "BAI_O1_CHR1_500K: " << ms << " ms\n";
    assert(ms < 250.0); // Was 2,468 ms before O(1) bin_slot_ fix!
}

static void test_9mb_contig_no_overflow() {
    // R1-B1: Synthetic 9-Mb contig + 0.2%-diverged paralog -> zero int32_t overflow under Clang UBSan!
    const uint32_t L = 9000000u;
    std::mt19937 rng(777);
    std::string c1(L, 'A');
    for (uint32_t i = 0; i < L; ++i) c1[i] = "ACGT"[rng() & 3u];
    std::string c2 = c1;
    for (uint32_t i = 500; i < L; i += 500) c2[i] = "ACGT"[(BASE_LUT[static_cast<uint8_t>(c2[i])] + 1u) & 3u];

    const char* td = std::getenv("TMPDIR");
    std::string ref_p = std::string(td && td[0] ? td : ".") + "/stadia_r1b1_9mb_ref.fa";
    FILE* fp = std::fopen(ref_p.c_str(), "wb");
    assert(fp != nullptr);
    std::fprintf(fp, ">chr1\n%s\n>chr2\n%s\n", c1.c_str(), c2.c_str());
    std::fclose(fp);

    StadiaIndex idx;
    assert(idx.build_from_fasta(ref_p, 2));
    ::unlink(ref_p.c_str());

    std::vector<CandAlign> pri, supp;
    find_read_candidates(idx, c1, pri, supp, 1);
    std::cout << "9MB_CONTIG_UBSAN: n_pri=" << pri.size() << " top_score=" << (pri.empty() ? 0 : pri[0].score) << "\n";
    assert(pri.size() >= 2); // Both chr1 and paralog chr2 must survive without int32_t overflow wrap!
    assert(pri[0].score > 30000000LL);
}

int main() {
    test_wfa_twin_2400_and_mm3();
    test_bai_o1_chr1_speed();
    test_9mb_contig_no_overflow();
    std::cout << "ALL_CPP_R1_BLOCKER_TESTS_PASS\n";
    return 0;
}
