# STADIA

Universal, zero-tuning genomic DNA read aligner for PacBio HiFi, Oxford Nanopore, Illumina paired-end and single-end reads, and whole-genome assembly liftover — built as a pure C++20, POSIX-threads, and AVX2/AVX-512 SIMD engine with zero chemistry presets.

![STADIA architecture overview](figures/stadia_architecture.svg)

## Why STADIA

Genomic pipelines typically juggle separate aligners and platform flags for short reads, long reads, and assemblies while spending tens of gigabytes of memory on a human genome. STADIA unifies all four DNA regimes inside one self-calibrating mathematical core that fits a full human genome index into a 2.10 GiB memory-mapped `.sti` file, aligns sequencing reads in 4–5 GiB peak memory (4.1–4.2 GiB on whole-chromosome assemblies), and writes coordinate-sorted BGZF BAM + BAI files natively.

## Install

```bash
pip install stadia
```

## Quick start

```bash
# Optional persistent index (2.10 GiB on GRCh38, zero-rebuild mmap across cohorts)
stadia index GRCh38.fa -o GRCh38.sti -t 16

# Long reads (FASTQ/FASTA or PacBio/Dorado uBAM preserving MM/ML tags) or assemblies
stadia align GRCh38.sti reads.ubam -o aligned.bam -t 16

# Paired-end short reads with @RG header -> sorted indexed BAM, SAM, or PAF
stadia align GRCh38.sti R1.fq.gz R2.fq.gz -R '@RG\tID:s1\tSM:HG002\tPL:ILLUMINA' -o aligned.bam -t 16
```

```python
import stadia

stadia.index("GRCh38.fa", output="GRCh38.sti", threads=16)
stadia.align("GRCh38.sti", "R1.fq.gz", "R2.fq.gz", output="aligned.bam", threads=16)
```

## Core design

1. **Compact open-syncmer index.** Nested `(k=19, k_core=15, s=7)` centered canonical open-syncmers hashed via a bijective 30-bit Feistel mixer (`mix30`) suppress tandem repeats (`period <= 6`) and pack a full human genome into a 2.10 GiB `.sti` memory-mapped file (6 bytes/posting + 2-bit packed genome).
2. **Global sequence-canonical self-calibration.** A commutative sequence-canonical min-hash sketch infers base error rate, MAPQ temperature, and paired-end insert distribution invariantly with respect to read order, mate swap, reverse complement, contig order, and thread count.
3. **Canonical wavefront & SIMD two-piece affine alignment.** Penalty-dual two-piece convex affine wavefront (`O(N + P^2)`) paired with anti-diagonal AVX-512/AVX2 banded DP resolves micro-indels, structural variants, and inversions with exact reverse-complement symmetry at every read length.
4. **Full downstream BAM compatibility.** Emits `=`/`X` CIGAR, `MD:Z:`, `NM:i:`, `AS:i:`, `XS:i:`, `MC:Z:`, `MQ:i:`, reciprocal `SA:Z:`, `@RG`/`RG:Z:`, SAMv1 `CG:B:I` (>65,535-op CIGARs), and verbatim `uBAM` `MM`/`ML` methylation tags via a bounded-memory multi-pass parallel BGZF BAM + O(1) BAI writer.

## Benchmarks

![STADIA v0.1.0 benchmarks](figures/stadia_v010_benchmarks.png)

## Reproduce

Run `python3 benchmarks/reproduce.py --quick` for a self-contained <60 s check across all four read regimes and all five null classes, or `python3 benchmarks/reproduce.py --all --data-dir ./data` to download public GRCh38 and NIST GIAB datasets and run side-by-side incumbent benchmarks.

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
