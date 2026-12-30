# Changelog

## 0.1.0 (2026-12-29)
- Initial unified zero-knob C++20, POSIX-threads (`WorkerPool`), and AVX2/AVX-512 SIMD genomic DNA read aligner.
- Nested `(k=19, k_core=15, s=7)` centered canonical open-syncmer SoA index with 30-bit Feistel `mix30` (`2.10 GiB` mmap-able `.sti` persistent index on GRCh38, 6 bytes/posting).
- Sequence-canonical global min-hash Pass-0 self-calibration for base error rate, MAPQ temperature, and paired-end insert geometry (100% invariant to read order, mate swap, RC, contig order, and thread count).
- Canonicalized penalty-dual 2-piece convex affine wavefront (`wfa_2piece_global`) + anti-diagonal AVX-512/AVX2 2-piece banded DP with exact `RC(ref)` symmetry across short reads, long reads, ultra-long reads (`>64 kb`), and whole-chromosome assemblies.
- Per-segment Bayesian MAPQ calibration (both primary and `0x800` supplementary splits) against Karlin-Altschul null and competing paralogs.
- Full practitioner workflow support: native BGZF `uBAM` input with `MM`/`ML`/`rq`/`ec`/`RG` passthrough, `=`/`X` CIGAR, `MD:Z:`, `NM:i:`, `AS:i:`, `XS:i:`, `MC:Z:`, `MQ:i:`, `SA:Z:`, `-R`/`@RG`, SAMv1 `CG:B:I` (>65,535 CIGAR ops), `stdin`/FIFO/`stdout` piping, bounded-memory multi-pass parallel BGZF BAM + `O(1)` BAI writer.
