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

![Time, memory and errors of STADIA and other aligners](figures/stadia_v030_benchmarks.png)

**Long reads.** On matched machines with 16 virtual CPUs, STADIA is 16 to 28 times faster than minimap2 and needs a quarter to half of its memory. On a whole HiFi genome it is 14 times faster with 60 threads. A whole human genome of PacBio HiFi reads (HG002, 72 billion bases) goes from unaligned BAM to a sorted, indexed BAM in 23 seconds with 128 threads and plenty of memory for sorting, or 28 seconds with the default memory. minimap2 needs 12 minutes, 32 times as long, on the same machine for the mapping alone.

**Assemblies.** A whole assembled human genome takes just over a minute with 16 threads, and minimap2 takes half an hour. Both align 97% of the sequence. This is the one case where STADIA needs more memory: 32 GB against 29.

**Illumina.** With 16 virtual CPUs STADIA uses about half of minimap2's memory. On chromosome 20 of HG002 the two are about equally fast, and strobealign is faster than both, with almost three times STADIA's memory. A whole genome at 30-fold depth takes 36 minutes and 21 GB with 60 threads, against 59 minutes, index included, and 29 GB with minimap2.

**Variants.** We called small variants on six whole genomes: two people, each with HiFi, Nanopore and Illumina reads. CHIASM makes 1 to 17% fewer errors with STADIA's alignments than with the best of the other aligners we ran (minimap2, pbmm2, bwa-mem2) on five of them, and as many on the sixth, HG002 with Nanopore reads (excluding chromosomes 4 and 10, where CHIASM did not finish on minimap2's alignments). DeepVariant makes 1 to 2.5% fewer on four of the genomes and up to 3.3% more on the other two. Its SNP errors, counted alone, are 0.4 to 4.4% higher on five of the six, so three of the four wins come from insertions and deletions. Its results come from slightly earlier code: three of the six (both Nanopore genomes and HG005 Illumina) from before a change to MAPQ for reads that the reference may lack, and all from before a fix for short reads over a junction, which alters 1 in 2,500 Illumina reads. Structural variants from Sniffles2 and CHIASM are better on both long-read genomes that were tested.

**Reads that belong nowhere.** None of about 444,000 made-up random and shuffled reads got a mapping quality of 20 or more.

## Reading the output

- **MAPQ** says how far away the next-best place is. Of two equally good places one is right half of the time, which is MAPQ 3. Some aligners write 0 in this case, so a filter that keeps everything above 0 keeps more reads here.
- **The tag `zp`** is the estimated chance that the read lies in the wrong place for any reason, including sequence that the reference lacks.
- **Gaps** are written at the left end of the repeat they lie in.
- **The first reads teach the rest.** From about the first 64 MB of a file STADIA learns how noisy the reads are and how long the fragments. In larger files, the same reads in another order can therefore get slightly different alignments.
- **Damaged input** is an error. A BAM or BGZF file without its end mark is refused, because it may have been cut.

## Limits

- **MAPQ 60 is not proof.** On real reads whose true place is known, 4 to 5 of 1,000 HiFi and Nanopore reads with MAPQ 60 lie in the wrong place, mostly in the wrong copy of a repeat. With minimap2 it is as many HiFi reads and somewhat fewer Nanopore reads. The tag `zp` tells more of them apart.
- **Genes of the immune system:** at HLA-DQA1 and HLA-DQB1 some people differ from the reference as much as reads that do not belong there at all. Such reads get a lower MAPQ, and DeepVariant on HiFi reads then misses 190 to 270 more SNPs there than it would without this caution.
- **DeepVariant** makes more errors than with the best other aligner on one person's Nanopore genome (1.5%) and Illumina genome (3.3%).
- **Insertions and deletions in medically relevant genes** come out slightly worse than with the best other aligner from Nanopore and Illumina reads.
- **Very noisy long reads** (7% errors) are placed slightly less often than by minimap2.
- **Structural variants on a single chromosome** (HG002, chromosome 21, HiFi) come out slightly worse than with the best other aligner, although they are better over the whole genome.
- **Memory:** aligning reads to a human genome takes 5 to 9 GB with 16 threads, and 15 to 24 GB with 60. A whole human assembly takes 32 GB. `-m` gives the sorting more.
- **BAM** cannot hold contigs of 2^31 bases or more; use SAM or PAF for those.
- **The constants behind MAPQ were set on reads of two people, HG002 and HG005.** The genomes here are theirs, or HG004's, who is HG002's mother, so these benchmarks are not an independent test of those values.

## Check it yourself

`python3 benchmarks/reproduce.py --quick` tests a fresh install in a few seconds on made-up reads: all kinds of reads, reads that belong nowhere, and the same reads turned around, reordered and split over threads. All numbers behind the figure are in `benchmarks/metrics_v0.3.0.json`.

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
