#include "io_bam.hpp"
#include <iostream>

using namespace stadia;

static void print_usage() {
    std::cout << "STADIA v0.1.1 — Universal Zero-Tuning Genomic DNA Read Aligner\n"
              << "Usage:\n"
              << "  stadia align <ref.fa|ref.sti> <reads1.fq> [reads2.fq] -o <out.bam|out.sam|out.paf> [-t <threads>]\n"
              << "  stadia index <ref.fa> [-o <ref.fa.sti>] [-t <threads>]\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        print_usage();
        return 2;
    }
    std::string sub = argv[1];
    if (sub == "-h" || sub == "--help" || sub == "help") {
        print_usage();
        return 0;
    }
    if (sub == "--version" || sub == "-V") {
        std::cout << "stadia 0.1.1\n";
        return 0;
    }

    if (sub == "index") {
        std::string ref_path, out_sti;
        int threads = 4;
        for (int i = 2; i < argc; ++i) {
            std::string a = argv[i];
            if (a == "-h" || a == "--help") { print_usage(); return 0; }
            if (a == "-o" && i + 1 < argc) { out_sti = argv[++i]; }
            else if (a == "-t" && i + 1 < argc) { threads = std::max(1, std::atoi(argv[++i])); }
            else if (!a.empty() && a[0] != '-' && ref_path.empty()) { ref_path = a; }
            else { std::cerr << "Unknown or invalid argument: " << a << "\n"; return 2; }
        }
        if (ref_path.empty()) { print_usage(); return 2; }
        if (out_sti.empty()) out_sti = ref_path + ".sti";

        StadiaIndex idx;
        if (!idx.build_from_fasta(ref_path, threads)) {
            std::cerr << "Error: failed to build index from " << ref_path << "\n";
            return 2;
        }
        if (!idx.save_sti(out_sti)) {
            std::cerr << "Error: failed to write index to " << out_sti << "\n";
            return 2;
        }
        return 0;
    }

    if (sub == "align") {
        std::vector<std::string> pos_args;
        std::string out_path = "-", rg_raw;
        int threads = 4;
        bool verbose_stats = false;

        for (int i = 2; i < argc; ++i) {
            std::string a = argv[i];
            if (a == "-h" || a == "--help") { print_usage(); return 0; }
            if (a == "-o" && i + 1 < argc) { out_path = argv[++i]; }
            else if (a == "-t" && i + 1 < argc) { threads = std::max(1, std::atoi(argv[++i])); }
            else if (a == "-R" && i + 1 < argc) { rg_raw = argv[++i]; }
            else if (a == "--stats") { verbose_stats = true; }
            else if (a == "--eqx") { /* =/X extended CIGAR enabled natively */ }
            else if (!a.empty() && a[0] == '-' && a != "-") {
                std::cerr << "Error: unsupported option '" << a << "' (STADIA is zero-knob and forbids chemistry/mode flags).\n";
                return 2;
            } else {
                pos_args.push_back(a);
            }
        }
        if (pos_args.size() < 2 || pos_args.size() > 3) {
            print_usage();
            return 2;
        }
        const std::string& ref_path = pos_args[0];
        const std::string& q1_path  = pos_args[1];
        const std::string q2_path   = (pos_args.size() == 3) ? pos_args[2] : "";

        StadiaIndex idx;
        bool loaded = false;
        if (ref_path.size() >= 4 && ref_path.substr(ref_path.size() - 4) == ".sti") {
            loaded = idx.load_sti_mmap(ref_path);
        } else {
            // Check if pre-built <ref_path>.sti exists alongside ref
            std::string cand_sti = ref_path + ".sti";
            struct stat st_fa{}, st_sti{};
            if (::stat(ref_path.c_str(), &st_fa) == 0 && ::stat(cand_sti.c_str(), &st_sti) == 0 &&
                st_sti.st_mtime >= st_fa.st_mtime) {
                loaded = idx.load_sti_mmap(cand_sti);
            }
            if (!loaded) {
                loaded = idx.build_from_fasta(ref_path, threads);
            }
        }
        if (!loaded) {
            std::cerr << "Error: failed to load or index reference " << ref_path << "\n";
            return 2;
        }

        if (!run_alignment_pipeline(idx, q1_path, q2_path, out_path, threads, rg_raw)) {
            std::cerr << "Error: alignment pipeline failed\n";
            return 2;
        }
        if (verbose_stats) {
            std::cerr << "[stadia] bases=" << idx.total_bases << " seeds=" << idx.num_seeds
                      << " VmHWM_KiB=" << read_vmhwm_kib() << "\n";
        }
        return 0;
    }

    std::cerr << "Error: unknown subcommand '" << sub << "'\n";
    print_usage();
    return 2;
}
