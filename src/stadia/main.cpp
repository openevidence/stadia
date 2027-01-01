// The command line.
#include "pipeline.hpp"
#ifdef __linux__
#include <malloc.h>
#include <sched.h>
#endif
#include <sys/resource.h>
using namespace stadia;

// Two threads on one core get in each other's way, and the system puts them there now and then while other cores are idle.
// So a run that wants more than half of the cores, but no more than there are, keeps to one processor of each.
static void spread(int threads) {
#ifdef __linux__
    cpu_set_t may, one;
    if (::sched_getaffinity(0, sizeof may, &may)) return;
    CPU_ZERO(&one);
    int cores = 0;
    for (int c = 0; c < CPU_SETSIZE; ++c) {
        if (!CPU_ISSET(c, &may)) continue;
        FILE* const f = std::fopen(("/sys/devices/system/cpu/cpu" + std::to_string(c) + "/topology/thread_siblings_list").c_str(), "r");
        if (!f) return;
        // the processors of this core, as in 3,99 or 6-7: is one of them taken already?
        bool taken = false;
        for (int a, b; std::fscanf(f, "%d", &a) == 1;) {
            char sign = 0;
            b = a;
            if (std::fscanf(f, "%c", &sign) == 1 && sign == '-' && std::fscanf(f, "%d%c", &b, &sign) < 1) break;
            for (int x = a; x <= b && x < CPU_SETSIZE; ++x) taken |= x >= 0 && CPU_ISSET(x, &one);
        }
        std::fclose(f);
        if (taken) continue;
        CPU_SET(c, &one);
        ++cores;
    }
    if (threads <= cores && 2 * threads > cores) ::sched_setaffinity(0, sizeof one, &one);
#else
    (void)threads;
#endif
}

static const char* const USAGE =
    "STADIA " STADIA_VERSION ": one aligner for genomic DNA reads of any length and accuracy, and for assemblies.\n\n"
    "  stadia align <reference> <reads> [mates] -o <out.bam|out.sam|out.paf> [-t threads]\n"
    "  stadia index <reference.fa> [-o reference.fa.sti] [-t threads]\n\n"
    "  <reference>    FASTA, plain or gzip, or the index made from it\n"
    "  <reads>        FASTQ, FASTA or unaligned BAM, plain or compressed; - reads standard input\n"
    "  [mates]        second mates of read pairs, in the same order\n"
    "  -o <file>      the ending says what is written: BAM (sorted, with an index), SAM or PAF; - is SAM to standard output\n"
    "  -t <threads>   default: all processors; the result does not depend on it\n"
    "  -m <GB>        memory for output that is being sorted or waits for a slow reader, on top of the 6 GB that a\n                 human genome takes; the result does not depend on it\n"
    "  -R <line>      read group header line, such as '@RG\\tID:a\\tSM:b'\n";

#ifdef __APPLE__
static constexpr double PER_GB = 1073741824;  // ru_maxrss is in bytes there
#else
static constexpr double PER_GB = 1048576;
#endif

static int processors() {
#ifdef __linux__
    cpu_set_t s;
    if (!sched_getaffinity(0, sizeof s, &s)) return std::max(1, CPU_COUNT(&s));
#endif
    return std::max(1, int(std::thread::hardware_concurrency()));
}

int main(int argc, char** argv) {
#if defined(__AVX2__) && (defined(__x86_64__) || defined(__i386__))
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("bmi2")) {
        std::fputs("stadia: this build needs a processor with AVX2; build it from source with STADIA_PORTABLE=1\n", stderr);
        return 2;
    }
#endif
    const std::vector<std::string> a(argv + 1, argv + argc);
    std::vector<std::string> file;
    Job job;
    job.command = "stadia";
    for (size_t i = 0; i < a.size(); ++i) {
        const std::string& x = a[i];
        if (i && (x == "-o" || x == "-t" || x == "-m")) {  // these leave no trace in the result, so the header does not tell
            ++i;
            continue;
        }
        job.command += ' ';
        for (const char c : x) {
            if (c == '\t') job.command += "\\t";
            else if (c == '\n') job.command += "\\n";
            else job.command += c;
        }
    }
    int threads = processors();
    bool out = false;
    if (a.empty()) {
        std::fputs(USAGE, stderr);
        return 2;
    }
    for (const auto& x : a) {
        if (x == "-h" || x == "--help" || (x == "help" && &x == &a[0])) return std::fputs(USAGE, stdout), 0;
        if ((x == "--version" || x == "-V") && &x == &a[0]) return std::puts("stadia " STADIA_VERSION), 0;
    }
    if (a[0] != "align" && a[0] != "index") {
        std::fprintf(stderr, "stadia: unknown command %s\n\n%s", a[0].c_str(), USAGE);
        return 2;
    }
    const bool align = a[0] == "align";
    for (size_t i = 1; i < a.size(); ++i) {
        const auto value = [&]() -> const std::string& {
            if (i + 1 == a.size()) die(a[i] + " needs a value");
            return a[++i];
        };
        const auto number = [&](double least) {
            const std::string o = a[i], &v = value();
            char* e = nullptr;
            const double x = std::strtod(v.c_str(), &e);
            if (v.empty() || *e || !(x >= least) || x > 1e6) die(o + ": not a possible number: " + v);
            return x;
        };
        if (a[i] == "-o") {
            job.out = value();
            out = true;
        } else if (a[i] == "-t") threads = int(number(1));
        else if (a[i] == "-m" && align) job.memory = number(0.1);
        else if (a[i] == "-R" && align) job.group = value();
        else if (a[i] == "--eqx") continue;  // CIGARs always tell matches from mismatches
        else if (a[i].size() > 1 && a[i][0] == '-') die("unknown option " + a[i] + ": there are no presets, and nothing to be tuned");
        else file.push_back(a[i]);
    }
    if (align ? file.size() < 2 || file.size() > 3 : file.size() != 1) {
        std::fputs(USAGE, stderr);
        return 2;
    }
#ifdef M_MMAP_THRESHOLD
    ::mallopt(M_MMAP_THRESHOLD, 256 << 20);  // buffers go from thread to thread: giving each back to the system costs more than keeping it
    ::mallopt(M_TRIM_THRESHOLD, 512 << 20);
#endif
    const double t0 = seconds();
    if (threads > 1) spread(threads);
    Team team(threads);
    Reference ref;
    if (!align) {
        ref.build(file[0], team);
        ref.save(out ? job.out : file[0] + ".sti", team);
        std::fprintf(stderr, "stadia: index of %llu bases in %.2f s\n", (unsigned long long)ref.g.G, seconds() - t0);
        return 0;
    }
    const std::string beside = file[0] + ".sti";
    struct stat f {}, s {};
    if (Reference::is_index(file[0])) ref.load(file[0], team);
    else if (!::stat(file[0].c_str(), &f) && !::stat(beside.c_str(), &s) && s.st_mtime >= f.st_mtime && Reference::is_index(beside)) ref.load(beside, team);
    else if (file[0].size() > 4 && !file[0].compare(file[0].size() - 4, 4, ".sti")) die(file[0] + " is not an index of this version: build it again with 'stadia index'");
    else ref.build(file[0], team);
    std::fprintf(stderr, "stadia: reference of %zu contigs, %llu bases in %.2f s\n", ref.g.ctg.size(), (unsigned long long)ref.g.G, seconds() - t0);
    job.reads = file[1];
    if (file.size() == 3) job.mates = file[2];
    Pipeline(ref, team, job).run();
#ifdef STADIA_PROFILE
    Clock::report();
#endif
    struct rusage u {};
    ::getrusage(RUSAGE_SELF, &u);
    std::fprintf(stderr, "stadia: %.2f s, %.2f s of processor time, %.2f GB of memory at most\n", seconds() - t0,
                 double(u.ru_utime.tv_sec + u.ru_stime.tv_sec) + 1e-6 * double(u.ru_utime.tv_usec + u.ru_stime.tv_usec), double(u.ru_maxrss) / PER_GB);
    std::fflush(stderr);
    ::_exit(0);  // the tables need not be given back one by one
}
