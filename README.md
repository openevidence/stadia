# STADIA

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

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

![Time, memory and errors of STADIA and other aligners](figures/stadia_v020_benchmarks.png)

**Long reads.** On matched machines STADIA is 7 to 20 times faster than minimap2 and needs a third to 60% of its memory. A whole human genome of PacBio HiFi reads (HG002, 72 billion bases) goes from unaligned BAM to a sorted, indexed BAM in about 43 seconds with 128 threads and plenty of memory for sorting, or about a minute with the default memory. minimap2 with samtools takes about 20 minutes on the same machine.

**Variants from that genome.** Against the GIAB truth set, CHIASM and Clair3 make 8 to 9% fewer SNP errors than with minimap2 or pbmm2 alignments, and about as many insertion and deletion errors. Structural variants from CHIASM and Sniffles2 are as good or slightly better. On the smaller set of chromosome 21 alone, structural variants are slightly worse.

**Illumina.** This is where STADIA is behind. On a whole genome at 30-fold depth it takes a third longer than minimap2. CHIASM then makes 4% more SNP errors and 2% fewer insertion and deletion errors.

**Reads that belong nowhere.** None of 444,000 made-up random and shuffled reads got a mapping quality of 20 or more.

## Reading the output

- **MAPQ** says how far away the next-best place is. Of two equally good places one is right half of the time, which is MAPQ 3. Some aligners write 0 in this case, so a filter that keeps everything above 0 keeps more reads here.
- **The tag `zp`** is the estimated chance that the read lies in the wrong place for any reason, including sequence that the reference lacks.
- **Gaps** are written at the left end of the repeat they lie in.
- **Damaged input** is an error. A BAM or BGZF file without its end mark is refused, because it may have been cut.

## Limits

- **Illumina reads from centromeres and other long repeats are slow.** On whole chromosomes STADIA takes longer than minimap2 and strobealign, and it makes slightly more false SNP calls than minimap2.
- **DeepVariant:** development builds made 4 to 8% more SNP errors with it than the best other aligner, on HiFi, Nanopore and Illumina genomes alike. This version has not been measured with it.
- **Assemblies:** it leaves more of the sequence in and around centromeres unaligned than minimap2 does.
- **Very noisy long reads** (7% errors) are placed slightly less often than by minimap2.
- **Memory:** alignment to a human genome takes 6 to 10 GB with 16 threads, and more with more threads. `-m` gives the sorting more.
- **BAM** cannot hold contigs of 2^31 bases or more; use SAM or PAF for those.
- **The constants behind MAPQ and `zp` were measured on reads of one person, HG002.** Many of the benchmarks here use HG002, or HG004, who is HG002's mother, so they are not an independent test of these values. An independent test on other samples is the next step.

## Check it yourself

`python3 benchmarks/reproduce.py --quick` tests a fresh install in a few seconds on made-up reads: all kinds of reads, reads that belong nowhere, and the same reads turned around, reordered and split over threads. All numbers behind the figure are in `benchmarks/metrics_v0.2.0.json`.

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
