# STADIA

STADIA aligns DNA reads to a genome. One program with one set of rules handles PacBio HiFi, Oxford Nanopore and Illumina reads as well as assembled chromosomes. There are no presets and no tuning knobs.

![How STADIA works](figures/stadia_architecture.svg)

## Install

```bash
pip install stadia
```

There are wheels for Linux (x86-64 processors with AVX2) and for macOS on Apple silicon. Building from source needs a C++20 compiler and zlib, and uses libdeflate if it is there.

## Use

```bash
# build the index once (about 20 seconds for a human genome)
stadia index GRCh38.fa -o GRCh38.sti

# long reads or assemblies: FASTQ, FASTA or unaligned BAM
stadia align GRCh38.sti reads.bam -o aligned.bam

# read pairs, with a read group
stadia align GRCh38.sti R1.fq.gz R2.fq.gz -R '@RG\tID:s1\tSM:HG002\tPL:ILLUMINA' -o aligned.bam
```

```python
import stadia

stadia.index("GRCh38.fa", output="GRCh38.sti", threads=16)
stadia.align("GRCh38.sti", "R1.fq.gz", "R2.fq.gz", output="aligned.bam", threads=16)
```

The ending of the output file says what is written: BAM (sorted, with its index), SAM or PAF. Methylation tags of unaligned BAM are kept. The output is the same whatever the number of threads or the processor.

## How it does

![Time, memory and errors of STADIA and other aligners](figures/stadia_v050_benchmarks.png)

**Long reads.** On matched machines with 16 virtual CPUs, STADIA is 16 to 29 times faster than minimap2 and needs a quarter to half of its memory. On a whole HiFi genome it is 12 times faster with 60 threads. A whole human genome of PacBio HiFi reads (HG002, 72 billion bases) goes from unaligned BAM to a sorted, indexed BAM in 22 seconds with 128 threads and plenty of memory for sorting, or 26 seconds with the default memory. minimap2 needs 12 minutes on such a machine for the mapping alone.

**Assemblies.** A whole assembled human genome takes a minute and 17 GB of memory with 16 threads. minimap2 takes half an hour and 29 GB. STADIA aligns 96.4% of the sequence and minimap2 96.9%.

**Illumina.** With 16 virtual CPUs STADIA uses about half of minimap2's memory. On chromosome 20 it is 1.3 to 1.5 times as fast as minimap2 on COLO829 and 1.2 times on HG004, where times differ by up to 20% between machines of one type. On this chromosome strobealign is as fast as STADIA or faster, with about three times its memory. A whole genome at 30-fold depth takes 35 minutes and 21 GB with 60 threads, against 59 minutes, index included, and 29 GB with minimap2.

**Small variants.** We called them on six whole genomes: two people, each with HiFi, Nanopore and Illumina reads. CHIASM makes 2 to 15% fewer errors with STADIA's alignments than with the best of the other aligners we ran (minimap2, pbmm2, bwa-mem2) on five of them, and about as many on the sixth, HG002 with Nanopore reads (without chromosomes 4 and 10, where CHIASM did not finish on minimap2's alignments). On HG002 with HiFi reads CHIASM's result can shift by up to 6% when a few reads are left out, so we compare the means of five such runs there: 7.7% fewer errors than with minimap2. The one run on all reads gives 4.6% fewer. DeepVariant makes 0.7 to 4.4% fewer on four of them, and 3% more on the other two, HG005 with Nanopore and with Illumina reads. Its SNP errors, counted alone, are 6 and 12% fewer on HG002's long reads and 2 to 8% more on the other four genomes.

**Structural variants.** On the long reads of HG002, Sniffles2 reaches an F1 of 0.890 with HiFi and 0.902 with Nanopore reads, against 0.861 and 0.867 with minimap2. With CHIASM it is 0.953 and 0.972, against 0.946 and 0.966. STADIA aligns a tandem repeat as a whole, at the prices by which assembled genomes are usually compared. The benchmark's own list of variants was made from such a comparison, so some of the gain may come from writing them in the same way, although the scores compare sequences. There is no second person in this test.

**Reads that belong nowhere.** None of about 444,000 made-up random and shuffled reads got a mapping quality of 20 or more.

## Reading the output

- **MAPQ** says how far away the next-best place is. Of two equally good places one is right half of the time, which is MAPQ 3. Some aligners write 0 in this case, so a filter that keeps everything above 0 keeps more reads here.
- **The tag `zp`** is the estimated chance that the read lies in the wrong place for any reason, including sequence that the reference lacks.
- **Gaps** are written at the left end of the repeat they lie in.
- **The first reads teach the rest.** From about the first 64 MB of a file STADIA learns how noisy the reads are and how long the fragments. In larger files, the same reads in another order can therefore get slightly different alignments.
- **Damaged input** is an error. A BAM or BGZF file without its end mark is refused, because it may have been cut.

## Limits

- **MAPQ 60 is not proof.** On real reads whose true place is known, about 5 of 1,000 HiFi and Nanopore reads with MAPQ 60 lie in the wrong place, mostly in the wrong copy of a repeat. With minimap2 it is as many HiFi reads and somewhat fewer Nanopore reads. The tag `zp` tells more of them apart.
- **Genes of the immune system (MHC):** at genes such as HLA-DQA1 and HLA-DQB1 some people differ from the reference as much as reads that do not belong there at all. Such reads get a lower MAPQ, and DeepVariant then misses variants. Its errors in the whole region, measured with the alignments of 0.4.0 and against those with minimap2: with HiFi reads 563 against 388 (HG002), 1,390 against 236 (HG004) and 583 against 145 (HG005); with Nanopore reads 1,642 against 740 (HG001), 2,281 against 403 (HG004) and 1,028 against 339 (HG005). Only on HG002's Nanopore reads is nothing lost, 982 against 1,018. Where we ran 0.5.0 again, on HG002 and HG005, the errors in this region differ by 3 at most. If these genes matter to you, use another aligner there.
- **One person's genome gains less.** On HG005, DeepVariant makes 3% more errors than with the best other aligner from Nanopore and Illumina reads. The new alignment of repeats, which helps on HG002, makes no clear difference there: with HiFi reads, CHIASM makes 1.8% more errors than with STADIA 0.3.0, and still 15% fewer than with minimap2.
- **Insertions and deletions in medically relevant genes** come out slightly worse than with the best other aligner from HiFi and Nanopore reads. With HiFi the cause is one repeat, at chr21:45.99 Mb: two arrangements of its copies cost the same there, and reads of one haplotype do not agree on one.
- **Very noisy long reads** (7% errors) are placed slightly less often than by minimap2. With ultra-long Nanopore reads of 2020 (chromosome 20 of HG002), CHIASM misses 2,068 SNPs, against 1,847 with minimap2, and its indels come out slightly better. STADIA 0.4.0 missed 3,706 and should not be used for such reads.
- **Structural variants on a single chromosome** (HG002, chromosome 21) come out slightly worse than with the best other aligner, although they are better over the whole genome.
- **The prices for tandem repeats matter.** With other prices (tested with 0.4.0), up to half or twice as high, Sniffles2's F1 on HG002 falls from 0.890 to between 0.85 and 0.89, and to 0.77 if long gaps cost almost nothing.
- **Memory:** aligning reads to a human genome takes 5 to 8 GB with 16 threads, and 13 to 22 GB with 60. A whole human assembly takes 17 to 20 GB as PAF and 21 to 22 GB as BAM. `-m` gives the sorting more.
- **Very long sequences:** BAM cannot hold reference contigs of 2^31 bases or more; use SAM or PAF for those. A single sequence to be aligned can have up to 2.147 billion bases.
- **The constants behind MAPQ were set on reads of two people, HG002 and HG005.** Most of the genomes here are theirs, or HG004's, who is HG002's mother. Only HG001, in the test of the MHC, and the cell line COLO829, in the timings of chromosome 20, come from other people. So these benchmarks are not an independent test of those values.

## Check it yourself

`python3 benchmarks/reproduce.py --quick` tests a fresh install in a few seconds on made-up reads: all kinds of reads, reads that belong nowhere, and the same reads turned around, reordered and split over threads. All numbers behind the figure are in `benchmarks/metrics_v0.5.0.json`.

## Citation

```bibtex
@software{stadia2026,
  title  = {STADIA: Universal Zero-Tuning Genomic DNA Read Aligner},
  author = {Tarashansky, Alexander and {OpenEvidence}},
  year   = {2026},
  url    = {https://github.com/openevidence/stadia},
  note   = {Corresponding author: OpenEvidence}
}
```

## License

MIT License. Copyright (c) 2026 Alexander Tarashansky, OpenEvidence.
