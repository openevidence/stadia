#include "stadia/aligner.hpp"
#include <cstdio>
#include <cstring>
#include <exception>
#include <iostream>
#include <string>
#include <vector>

static void print_main_help() {
    std::cout
        << "STADIA 0.1.0 — Universal zero-tuning genomic DNA read aligner\n\n"
        << "Usage:\n"
        << "  stadia align <ref.fa> <reads1.fq> [reads2.fq] -o <out.bam|out.sam|out.paf> [-t <threads>]\n"
        << "  stadia --version\n"
        << "  stadia --help\n\n"
        << "One unified self-calibrating mathematical core aligns long reads, short reads,\n"
        << "paired-end reads, and assemblies with zero chemistry flags.\n";
}

static void print_align_help() {
    std::cout
        << "Usage:\n"
        << "  stadia align <ref.fa> <reads1.fq> [reads2.fq] -o <out.bam|out.sam|out.paf> [-t <threads>]\n\n"
        << "Positional arguments:\n"
        << "  ref.fa       Reference genome FASTA (plain or .gz)\n"
        << "  reads1.fq    Query FASTQ or FASTA (plain or .gz)\n"
        << "  reads2.fq    Optional mate-2 FASTQ/FASTA for paired-end alignment\n\n"
        << "Options:\n"
        << "  -o, --output PATH     Output file (.bam, .sam, or .paf) [required]\n"
        << "  -t, --threads INT     Number of CPU threads (default: 4)\n"
        << "  -h, --help            Show this help message\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        print_main_help();
        return 0;
    }
    std::string cmd = argv[1];
    if (cmd == "-h" || cmd == "--help") {
        print_main_help();
        return 0;
    }
    if (cmd == "-V" || cmd == "--version") {
        std::cout << "stadia 0.1.0\n";
        return 0;
    }
    if (cmd != "align") {
        std::cerr << "Unknown command: " << cmd << "\n";
        print_main_help();
        return 2;
    }

    std::vector<std::string> pos;
    std::string out_path;
    int threads = 4;

    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-h" || a == "--help") {
            print_align_help();
            return 0;
        } else if (a == "-o" || a == "--output") {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; return 2; }
            out_path = argv[++i];
        } else if (a == "-t" || a == "--threads") {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; return 2; }
            threads = std::stoi(argv[++i]);
        } else if (!a.empty() && a[0] == '-') {
            std::cerr << "Unknown option: " << a << "\n";
            return 2;
        } else {
            pos.push_back(a);
        }
    }

    if (pos.size() < 2 || pos.size() > 3 || out_path.empty()) {
        std::cerr << "Error: expected <ref.fa> <reads1> [reads2] -o <output>\n";
        print_align_help();
        return 2;
    }

    std::string ref_path = pos[0];
    std::string q1_path = pos[1];
    std::string q2_path = (pos.size() == 3) ? pos[2] : "";

    try {
        stadia::run_alignment_pipeline(ref_path, q1_path, q2_path, out_path, threads);
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "stadia error: " << ex.what() << "\n";
        return 1;
    }
}
