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

![Time, memory and errors of STADIA and other aligners](figures/stadia_v060_benchmarks.png)

**Long reads.** On matched machines with 16 virtual CPUs, STADIA is 17 to 36 times faster than minimap2 and needs a quarter to half of its memory. On a whole HiFi genome it is 13 times faster with 60 threads. A whole human genome of PacBio HiFi reads (HG002, 72 billion bases) goes from unaligned BAM to a sorted, indexed BAM in 20 seconds with 128 threads and plenty of memory for sorting, or 26 seconds with the default memory. minimap2 needs 12 minutes on such a machine for the mapping alone.

**Assemblies.** A whole assembled human genome takes a minute and 17 GB of memory with 16 threads. minimap2 takes half an hour and 29 GB. STADIA aligns 96.4% of the sequence and minimap2 96.9%.

**Illumina.** With 16 virtual CPUs STADIA uses about half of minimap2's memory. On chromosome 20 it is 1.4 to 1.6 times as fast as minimap2. Strobealign takes between 14% less and 12% more time there, and about three times the memory. Times differ by up to 20% between machines of one type. A whole genome at 30-fold depth takes 29 to 32 minutes and 22 GB with 60 threads, against 59 minutes, index included, and 29 GB with minimap2.

**Small variants.** We called them on 13 whole genomes: five people with HiFi, Nanopore or Illumina reads. The comparison is with the best of the other aligners we ran: minimap2, pbmm2 and bwa-mem2 on HG002, minimap2 for the long reads and bwa-mem2 for the Illumina reads of the others.

- **DeepVariant** makes 3 to 7% fewer errors with STADIA's alignments on all four HiFi genomes. With Nanopore and Illumina reads it is mixed: 3 to 4% fewer on both of HG002's, within 0.5% on three, and 0.7 to 2.7% more on four (HG003 and HG005 with Nanopore reads, HG004 and HG005 with Illumina reads). Its SNP errors alone are 1 to 4% more on all four Illumina genomes.
- **CHIASM** makes 1.5 to 8% fewer errors on twelve of them, and about as many on the last, HG002 with Nanopore reads. It did not finish everywhere, so two comparisons leave chromosomes out for all aligners: 4 and 10 on HG002 with Nanopore reads, because of minimap2's alignments, and 6 on HG004 with Illumina reads, because of STADIA's. On HG002 with HiFi reads its result shifts by up to 4% when a few reads are left out. The means of five such runs are 4% apart.

**Structural variants.** On the long reads of HG002, Sniffles2 reaches an F1 of 0.890 with HiFi and 0.903 with Nanopore reads, against 0.861 and 0.867 with minimap2. With CHIASM it is 0.953 and 0.972, against 0.946 and 0.966. STADIA aligns a tandem repeat as a whole, at the prices by which assembled genomes are usually compared. The benchmark's own list of variants was made from such a comparison, so some of the gain may come from writing them in the same way, although the scores compare sequences. There is no second person in this test.

**Reads that belong nowhere.** None of about 444,000 made-up random and shuffled reads got a mapping quality of 20 or more.

## Reading the output

- **MAPQ** says how far away the next-best place is. Of two equally good places one is right half of the time, which is MAPQ 3. Some aligners write 0 in this case, so a filter that keeps everything above 0 keeps more reads here.
- **MAPQ in a sorted BAM** takes all reads of a place into account. A read that differs a lot from the reference may belong there, on a haplotype that is far from the reference, or come from a copy of this sequence that the reference lacks. Reads of a missing copy lie on top of those that belong there, so there are too many of them: they get MAPQ 1. SAM and PAF are written while other reads are still being aligned, so there each read is judged alone, and reads that differ a lot get a low MAPQ either way. Contigs of an assembly are always judged alone: they were put together from many reads, and how many lie at a place says nothing.
- **On a mirrored reference** a few reads get another MAPQ in a sorted BAM: 225 of 115,888 Nanopore reads from chromosome 20, nearly all in the satellites at its centromere. In SAM there are none.
- **The tag `zp`** is the estimated chance that the read lies in the wrong place for any reason, including sequence that the reference lacks.
- **Gaps** are written at the left end of the repeat they lie in.
- **The first reads teach the rest.** From about the first 64 MB of a file STADIA learns how noisy the reads are and how long the fragments. In larger files, the same reads in another order can therefore get slightly different alignments.
- **Damaged input** is an error. A BAM or BGZF file without its end mark is refused, because it may have been cut.

## Limits

- **MAPQ 60 is not proof.** On real reads whose true place is known, about 5 of 1,000 HiFi and Nanopore reads with MAPQ 60 lie in the wrong place, mostly in the wrong copy of a repeat. With minimap2 it is as many HiFi reads and somewhat fewer Nanopore reads. The tag `zp` tells more of them apart.
- **Genes of the immune system (MHC):** at genes such as HLA-DQA1 and HLA-DQB1 some people differ from the reference as much as reads that do not belong there at all. In a sorted BAM these reads mostly keep their MAPQ, and DeepVariant makes fewer errors in the region than with minimap2 on eight of nine long-read genomes: 121 against 133 with HG003's HiFi reads, for example, and 147 against 198 with his Nanopore reads. The exception is HG005 with Nanopore reads, 497 against 333. With HG004's Illumina reads it makes more than with bwa-mem2, 550 against 449. CHIASM makes more errors in the region than with minimap2 on three of eight long-read genomes: HG003 with HiFi reads (240 against 145) and HG001 and HG005 with Nanopore reads (162 against 153, 327 against 250). In SAM and PAF such reads get a low MAPQ, and a caller that leaves them out misses variants.
- **The MAPQ of a sorted BAM does not help every caller everywhere.** DeepVariant makes fewer errors with it than with STADIA's earlier versions on all 13 genomes. CHIASM makes 4 and 7% more on the HiFi reads of HG002 and HG005 than with 0.5.0 (means of five runs), and 1% more on the Illumina reads of HG002. On these three it still makes fewer than with any other aligner. On HG004's Illumina reads CHIASM 2.5.0 does not get past the genes HLA-DR and HLA-DQ (chr6:32-33 Mb) with STADIA's sorted BAM.
- **Insertions and deletions in medically relevant genes** come out slightly worse than with the best other aligner, from all three kinds of reads. With HiFi the cause is one repeat, at chr21:45.99 Mb: two arrangements of its copies cost the same there, and reads of one haplotype do not agree on one.
- **Very noisy long reads** (7% errors) are placed slightly less often than by minimap2. With ultra-long Nanopore reads of 2020 (chromosome 20 of HG002), CHIASM misses 2,042 SNPs, against 1,855 with minimap2, and its indels come out slightly worse (F1 0.468 against 0.476, means of five runs). STADIA 0.4.0 missed 3,706 and should not be used for such reads.
- **Structural variants on a single chromosome** (HG002, chromosome 21) come out slightly worse than with the best other aligner from HiFi reads, although they are better over the whole genome.
- **The prices for tandem repeats matter.** With other prices (tested with 0.4.0), up to half or twice as high, Sniffles2's F1 on HG002 falls from 0.890 to between 0.85 and 0.89, and to 0.77 if long gaps cost almost nothing.
- **Memory:** aligning reads to a human genome takes 4 to 7 GB with 16 threads, and 13 to 22 GB with 60. A whole human assembly takes 17 to 21 GB as PAF and 21 to 23 GB as BAM. `-m` gives the sorting more.
- **Very long sequences:** BAM cannot hold reference contigs of 2^31 bases or more; use SAM or PAF for those. A single sequence to be aligned can have up to 2.147 billion bases.
- **The constants behind MAPQ were set on reads of four people:** HG002 and HG005, and for the MAPQ of a sorted BAM also HG001 and HG004. HG003 was kept for one test at the end, and variant callers make fewer errors there, too. But he is HG002's father and shares half of his genome, so none of these benchmarks is a fully independent test of those values.

## Check it yourself

`python3 benchmarks/reproduce.py --quick` tests a fresh install in a few seconds on made-up reads: all kinds of reads, reads that belong nowhere, and the same reads turned around, reordered and split over threads. All numbers behind the figure are in `benchmarks/metrics_v0.6.0.json`.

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
