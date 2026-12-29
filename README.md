# STADIA

Universal, zero-tuning genomic DNA read aligner for PacBio HiFi, Oxford Nanopore, Illumina paired-end and single-end reads, and whole-genome assembly liftover — built as a pure C++20 and OpenMP core with zero chemistry presets.

![STADIA architecture overview](figures/stadia_architecture.svg)

## Why STADIA

Existing genomic aligners force users to maintain separate tools and platform flags for short reads, long reads, and assemblies while consuming tens of gigabytes of memory on a human genome. STADIA replaces that stack with one self-calibrating mathematical core that infers read length, error spectrum, paired-end insert distribution, and repeat-density weights directly from the reference and input reads.

## Install

```bash
pip install stadia
```

## Quick start

```bash
# Single-end long reads (PacBio HiFi, ONT) or assembly FASTA -> sorted indexed BAM
stadia align GRCh38.fa reads.fastq.gz -o aligned.bam -t 16

# Paired-end short reads -> sorted indexed BAM, SAM, or PAF
stadia align GRCh38.fa reads_R1.fastq.gz reads_R2.fastq.gz -o aligned.bam -t 16
```

```python
import stadia

stadia.align("GRCh38.fa", "reads_R1.fq.gz", "reads_R2.fq.gz", output="aligned.bam", threads=16)
```

## Core design

1. **Collision-free strand-symmetric indexing.** Odd-length canonical 17-mer minimizers use an invertible 34-bit mixer and symmetric sliding-window tie emission so forward and reverse-complement strands map identically inside a compact 5 GiB human genome index.
2. **Order-invariant self-calibration.** A deterministic canonical-hash sample infers read length, edit rate, query seeding density, and paired-end insert geometry without depending on read order, mate order, contig order, or thread count.
3. **Canonical two-piece affine alignment.** Repeat-weighted sparse chaining and canonicalized two-piece convex affine dynamic programming resolve micro-indels, large insertions and deletions, inversions, and segmental duplications with exact reverse-complement symmetry.
4. **Calibrated mapping quality.** Continuous Karlin-Altschul Bayesian posterior scoring accounts for genome size, competing paralogs, and sequence complexity, eliminating false high-confidence calls on negative controls.

## License

MIT License. Copyright (c) 2026 Alexander Tarashansky, OpenEvidence.
