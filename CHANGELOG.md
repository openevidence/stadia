# Changelog

## [0.6.0] (2027-01-02)
Indexes made since 0.3.0 still work.

- **MAPQ from all reads of a place:** before a sorted BAM is written, all reads that lie at a place are looked at together. A read that differs a lot from the reference may belong there, on a haplotype that is far from the reference, or come from a copy of this sequence that the reference lacks. One read cannot tell the two apart, but all of them can: reads of a missing copy lie on top of those that belong there, so there are too many. Such reads get MAPQ 1. Where there is room for them, reads keep the MAPQ that their next-best place leaves them.
  - **Genes of the immune system (MHC)** were the weak spot of 0.3.0 to 0.5.0. DeepVariant's errors there fall from 1,378 to 97 with HG004's HiFi reads, from 2,238 to 294 with her Nanopore reads, and by a third to nine tenths on all other long-read genomes we tried but one, HG002 with Nanopore reads, where they stay at 984.
  - **DeepVariant** makes fewer errors on all 13 whole genomes we tried, five people with HiFi, Nanopore or Illumina reads: 3 to 10% fewer with the HiFi reads of three people, 0.1 to 2% fewer on the other ten. HG003, one of the five, was left out until the law was fixed.
  - **CHIASM** is mixed: 0.4 to 5% fewer errors on eight of the genomes, as many on two, and 1% more on the Illumina reads of HG002. On the HiFi reads of HG002 and HG005 it makes 4 and 7% more (means of five runs). It fits its own model of sequencing errors to each file, and the fit changes although the alignments do not. On ultra-long Nanopore reads of 2020 its indel F1 falls from 0.490 to 0.468.
  - These numbers compare it with 0.5.0 on HG002 and HG005, and with 0.4.0 on the other three people.
  - **SAM and PAF** are written while other reads are still being aligned, so there each read is still judged alone. So are the contigs of an assembly in every format.
- **Speed:** read pairs, HiFi and Nanopore reads take 5 to 15% less processor time, with the same alignments. 72 billion bases of HiFi reads take 19.7 s with 128 threads instead of 21.6, and 15.5 s with 192 instead of 16.7.
- **Memory with very long reads:** one read of more than about a million bases in a compressed FASTQ file made the program read the rest of the file into memory before it went on. HG003's Nanopore reads, one of which has 1.74 million bases, took 118 GB and now take 18 GB, in 381 instead of 456 s. All versions since 0.3.0 do this; the alignments were right.
- **Paths that begin with a long gap** could be given up although they were the best within the limit. In 4,000 made-up cases with a tight limit 20 to 46 were missed, and now none. No read that we compared changes.
- **Contigs of more than a billion bases:** several more sums that could overflow are now made with 64 bits.

## [0.5.0] (2027-01-02)
Indexes made by 0.3.0 and 0.4.0 still work.

- **Tandem repeats in noisy reads:** the law for repeats that came with 0.4.0 took every gap for a gained or lost copy. In reads with many errors most gaps are errors, and a large deletion was then often written beside a large insertion, over true variants. Now the prices move step by step to those of all other paths as the bases get worse. With ultra-long Nanopore reads of 2020 (R9, HG002, chromosome 20) CHIASM misses 2,068 SNPs instead of 3,706; with 0.3.0 it was 2,022. Newer reads change little.
- **Memory of whole assemblies:** what is known of each base, and the links between the parts of a contig, are stored in much less space, and each thread writes sorted output as soon as it has enough. A human assembly takes 17 GB instead of 34 as PAF, and 21 GB instead of 43 as BAM; CHM13 takes 20 instead of 44 GB, and 22 instead of 67. Both are 21 to 46% faster. The alignments are the same, but for the next two points.
- **Centromeres:** a stretch of a read of which less than half could be shown was filled with scraps of satellites. It is now left open. 0.15% less of a human assembly is aligned for this reason.
- **Contigs of more than 1.07 billion bases** lost parts of their alignment. Of a contig of 1.41 billion bases, 1.39 billion are now aligned instead of 1.05. A sequence of more than 2.147 billion bases is refused with a clear message.
- **Read pairs** take up to 11% less processor time, with the same alignments.

## [0.4.0] (2027-01-01)
Indexes made by 0.3.0 still work.

- **Tandem repeats:** a whole repeat is now aligned at once. Gaining or losing a copy costs what it costs between two people, not what a sequencing error costs, so a long insertion or deletion is shown as one gap instead of several small ones. With Sniffles2, F1 for structural variants of HG002 rises from 0.867 to 0.890 with HiFi reads and from 0.880 to 0.902 with Nanopore reads. The prices are those by which assembled genomes are usually compared, and the benchmark was made that way, so part of the gain may lie in the notation. In a few repeats where two arrangements of copies cost almost the same, reads of one haplotype can now disagree: one of them, at chr21:45.99 Mb, causes the lower indel score of HiFi reads in the medically relevant genes (0.985 instead of 0.990).
- **Split reads:** the shorter part of a read got a high MAPQ even where the longer part fitted several copies equally well. Of 60,000 simulated reads over a junction, 34 now have a part in the wrong place with MAPQ 20 or more, instead of 201.
- **Noisy stretches:** some were aligned on a buffer that another attempt had overwritten in the meantime. About 1 in 50,000 Nanopore reads had a worse path because of it.
- **Large contigs:** two parts of a contig with more than about 50 million unexplained bases between them can now be joined as parts of one alignment.
- **Centromeres:** a piece that fills an open stretch of a read has to carry as much evidence as any other place. HiFi reads from the centromere of chromosome 4 come apart into fewer short pieces, by a third.
- **Symmetry:** a reference and its reverse complement give the same alignments in repeats, at the ends of contigs and next to unknown bases. Of 400,000 reads in pairs none differs; of 10,000 Nanopore reads 16 have another `NM` or `AS`, and the same place.
- **Speed:** kernels for AVX-512, used where the processor has it. Large tables are shared between threads instead of going back to the system each time, which had stopped all threads. 72 billion bases of HiFi reads take 21.6 s with 128 threads instead of 22.8, and 16.8 s with 192 instead of 18.9. With few threads, HiFi reads take up to 12% more processor time than before, because of the work on repeats.

## [0.3.0] (2027-01-01)
Indexes made by earlier versions have to be built again.

- **Speed:** Illumina pairs take less than half of the time, long reads about two thirds. BAM files are compressed by an encoder of our own; those of long reads get up to 4% smaller, Illumina files about 10% larger. With many cores, no thread waits for another, and every thread writes its own part of the file. When there are enough cores, the program keeps to one thread per core.
- **Memory:** no thread keeps the tables that a hard read needed, and what waits for a slow disk stays within the memory given. A HiFi genome of 99 billion bases with 60 threads takes 17 GB instead of 52.
- **Assemblies:** sequence across centromeres is now aligned, copy by copy, and long satellites no longer take minutes. A whole human genome assembly takes 69 s with 16 threads.
- **MAPQ in repeats:** two copies that differ in a few bases can be told apart with fewer differences than before. More reads in duplications get MAPQ 60, and more of those are wrong: 4 to 5 of 1,000 long reads over the whole genome instead of 2. Variant callers make fewer errors with it.
- **Sequence that the reference lacks:** the chance that a read comes from it was far too low for short reads. Reads with many differences now lose MAPQ. Some real, very different haplotypes lose it too, most of all at HLA-DQA1 and HLA-DQB1.
- **Noise is learned:** how far reads are from the reference, and how much more often they are wrong than their qualities say, is learned from the first 64 MB or so of the input. In larger files of long reads, the order of the reads therefore has a small effect.
- **Single short reads:** a place that no list of seeds has shown is now looked for, and MAPQ takes into account the chance that it was missed. Of 1.5 million simulated reads, 29 lie in the wrong place with MAPQ 20 or more, instead of 429.
- **Short reads over a junction:** the two parts of a read that spans a deletion or lies in two places no longer count as rivals of each other. Such reads, single or in pairs, keep the MAPQ of their place.
- **Noisy long reads:** a burst of sequencing errors is no longer taken for foreign sequence, which cost one Nanopore read in 20 a false insertion and deletion.
- **Mirrored reference:** a reference and its reverse complement now give the same places and MAPQ. About 1 in 1,000 Nanopore reads still has another `NM` and `AS`, since a gap is written at the left end of its repeat, and 1 in 200,000 paired reads another end. Before, about 1 in 400 single and 1 in 160 paired reads differed, mostly by a unit of MAPQ. The table of tandem repeats no longer joins the end of one contig with the start of the next.
- **Tags:** read pairs have the score of the second-best place in `XS`; it was always 0. Every part of a split read has `tp:A:P` in PAF. Before, all but one had `tp:A:S`, as if they were alternatives.

## [0.2.1] (2026-12-30)
- **Crash fixed:** 0.2.0 could stop with a segmentation fault when the last sequence of the reference ends in N, as chrY does, or chromosome 20 alone. Whether it did depended on the number of threads. Runs that finished have right results, and they are the same with this version.
- **Memory for input has a limit:** reads are taken from a file or pipe only as fast as they are aligned. Before, a compressed file could end up in memory as a whole.
- **BAM and very long pieces:** a clip, match or span of 2^28 bases or more, which BAM cannot hold, is refused with a message. Before, its length came out wrong.
- **Damaged BAM input:** up to three stray bytes at the end that look like white space are an error, too.
- **References without a single seed** (all N, or one short repeat) give unaligned reads in every build.
- **Python:** `align(memory=...)` sets the memory for output.

## [0.2.0] (2026-12-30)
A new alignment core, index and input/output code. Indexes made by earlier versions have to be built again.

- **Repeats:** a seed that occurs too often is lengthened until it is rare, instead of being skipped. How many places it lists follows the read: more where a noisy read fits worse than its base qualities promise. Contigs of any length are aligned to their ends, repeats included.
- **Large genomes:** coordinates have as many bits as the genome needs, so genomes beyond 17 billion bases and contigs beyond 2 billion work. BAM cannot hold contigs of 2^31 bases or more; those need SAM or PAF output.
- **Mapping quality:** MAPQ says how far away the next-best place is. Of two equal places one is right half of the time, which is MAPQ 3, not 0 as in some other aligners. The chance that a read is misplaced for any reason, such as sequence that the reference lacks, is in the tag `zp`. Reads that match only by chance do not get high values.
- **Gaps** are written at the left end of the repeat they lie in, on both strands. A long tandem duplication may be shown as one insertion.
- **Speed:** all threads share reading, alignment, sorting and writing. Wheels contain libdeflate.
- **Reproducible output:** the BAM file and its index are the same for any number of threads, any memory limit and any processor.
- **Damaged input:** files cut between two records, and gzip files whose later parts are damaged, are now errors as well. BGZF and BAM files without their end mark are refused.
- **Memory for output has a limit:** SAM and PAF text that waits for a slow reader behind a pipe, and finished parts of a sorted BAM file, stay within what `-m` gives.
- **PAF** records carry `tp:A:P` or `tp:A:S`. `-m` sets the memory for sorting. `stadia --version` works.
- **Needs more than before:** the index of a human genome takes 3.7 GB instead of 2.3 GB on disk, and alignment about 4 to 10 GB of memory instead of 4 to 5 GB on 16 threads.
- **Known limits:** Illumina reads from centromeres and other long repeats are slow. A contig of several million bases with a nearly identical copy elsewhere gets a low MAPQ although it is placed correctly.

## [0.1.1] (2026-12-30)
- **Strict input integrity validation (`StrictStreamReader`):** replaced permissive `gzFile` reads in `StadiaIndex::build_from_fasta` and `FastxReader` (Pass-0 min-hash calibration and main alignment loop) with strict raw `zlib` `inflateInit2(16 + MAX_WBITS)` member validation. Every gzip/BGZF member must now reach `Z_STREAM_END` (verifying CRC32 and ISIZE), and BGZF streams must end with the 28-byte BGZF EOF marker.
- **Fail loudly on all truncated or corrupted inputs:** truncated `.fastq.gz`/`.fa.gz`/`.bam` (mid-block, mid-trailer, or BGZF block boundary), mid-file zeroed/corrupted bytes (including multi-member header boundary corruption and trailing non-gzip garbage), and truncated plain FASTQ records (missing `+` separator or `QUAL` length != `SEQ` length) now emit a diagnostic to `stderr`, leave no partial `.bam`/`.bai`/`.sam`/`.paf`/`.sti` files behind (without clobbering pre-existing output files), and exit non-zero.
- **Zero alignment-math changes:** bit-exact alignment records and BAI parity with `v0.1.0`.

## 0.1.0 (2026-12-29)
- Initial unified zero-knob C++20, POSIX-threads (`WorkerPool`), and AVX2/AVX-512 SIMD genomic DNA read aligner.
- Nested `(k=19, k_core=15, s=7)` centered canonical open-syncmer SoA index with 30-bit Feistel `mix30` (`2.10 GiB` mmap-able `.sti` persistent index on GRCh38, 6 bytes/posting).
- Sequence-canonical global min-hash Pass-0 self-calibration for base error rate, MAPQ temperature, and paired-end insert geometry (100% invariant to read order, mate swap, RC, contig order, and thread count).
- Canonicalized penalty-dual 2-piece convex affine wavefront (`wfa_2piece_global`) + anti-diagonal AVX-512/AVX2 2-piece banded DP with exact `RC(ref)` symmetry across short reads, long reads, ultra-long reads (`>64 kb`), and whole-chromosome assemblies.
- Per-segment Bayesian MAPQ calibration (both primary and `0x800` supplementary splits) against Karlin-Altschul null and competing paralogs.
- Full practitioner workflow support: native BGZF `uBAM` input with `MM`/`ML`/`rq`/`ec`/`RG` passthrough, `=`/`X` CIGAR, `MD:Z:`, `NM:i:`, `AS:i:`, `XS:i:`, `MC:Z:`, `MQ:i:`, `SA:Z:`, `-R`/`@RG`, SAMv1 `CG:B:I` (>65,535 CIGAR ops), `stdin`/FIFO/`stdout` piping, bounded-memory multi-pass parallel BGZF BAM + `O(1)` BAI writer.
