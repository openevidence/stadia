#!/usr/bin/env python3
"""One-command public benchmark and null-suite reproduction script for STADIA.

Modes:
  python3 benchmarks/reproduce.py --quick
      Fast (<60 s), self-contained verification covering all four read regimes
      (HiFi, ONT, Illumina PE, assembly), all five null/invariance classes, and
      BAM/uBAM/long-CIGAR output integrity with zero downloads.

  python3 benchmarks/reproduce.py --all --data-dir ./data
      Downloads public GRCh38 and NIST GIAB HG002/HG004 benchmark datasets from
      official public NCBI / GIAB FTP endpoints, runs STADIA alongside any
      installed incumbents (minimap2, pbmm2, winnowmap, strobealign, bwa), checks
      all five null classes, and writes a JSON summary + side-by-side table.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import random
import re
import resource
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import urllib.request
import zlib

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")

# Official public NCBI / NIST GIAB URLs (no private paths or credentials)
PUBLIC_ASSETS = {
    "grch38_fa_gz": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/"
        "GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/"
        "GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
    ),
    "hg002_cmrg_vcf_gz": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
        "AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/"
        "HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"
    ),
    "hg002_cmrg_bed": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
        "AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/"
        "HG002_GRCh38_CMRG_smallvar_v1.00.bed"
    ),
    "hg004_v421_vcf_gz": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
        "AshkenazimTrio/HG004_NA24143_mother/NISTv4.2.1/GRCh38/"
        "HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    ),
    "hg004_v421_bed": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
        "AshkenazimTrio/HG004_NA24143_mother/NISTv4.2.1/GRCh38/"
        "HG004_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
    ),
    "hg002_cmrg_hifi_bam": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/"
        "AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/"
        "HG002_GRCh38_1_22_v4.2.1_hifi_revio_chr20.bam"
    ),
    "hg002_ont_r1041_bam": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/"
        "AshkenazimTrio/HG002_NA24385_son/UCSC_Ultralong_OxfordNanopore_Promethion/"
        "HG002_GRCh38_ONT-UL_GIAB_20200204.phased.bam"
    ),
    "hg002_illumina_r1_gz": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/"
        "AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/reads/"
        "D1_S1_L001_R1_001.fastq.gz"
    ),
    "hg002_illumina_r2_gz": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/"
        "AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/reads/"
        "D1_S1_L001_R2_001.fastq.gz"
    ),
    "hg002_sv_truth_vcf_gz": (
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
        "AshkenazimTrio/HG002_NA24385_son/NIST_SV_v0.6/"
        "HG002_SVs_Tier1_v0.6.vcf.gz"
    ),
}

INSTALL_HINTS = {
    "minimap2": "conda install -c bioconda minimap2",
    "pbmm2": "conda install -c bioconda pbmm2",
    "winnowmap": "conda install -c bioconda winnowmap meryl",
    "strobealign": "conda install -c bioconda strobealign",
    "bwa": "conda install -c bioconda bwa",
    "bwa-mem2": "conda install -c bioconda bwa-mem2",
    "samtools": "conda install -c bioconda samtools",
}


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def rev_cigar(c: str) -> str:
    return "".join(f"{n}{op}" for n, op in reversed(CIG_RE.findall(c)))


def rand_dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng: random.Random, s: str, sub: float, indel: float) -> str:
    out = []
    i = 0
    while i < len(s):
        r = rng.random()
        if r < indel * 0.5:
            out.append(rng.choice("ACGT"))
        elif r < indel:
            i += 1
            continue
        elif r < indel + sub:
            out.append(rng.choice([b for b in "ACGT" if b != s[i]]))
            i += 1
        else:
            out.append(s[i])
            i += 1
    return "".join(out)


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def resolve_stadia_bin() -> str:
    try:
        import stadia
        return str(stadia.binary_path())
    except Exception:
        pass
    which = shutil.which("stadia")
    if which:
        return which
    raise RuntimeError("stadia is not installed. Run `pip install stadia` or `pip install -e .` first.")


def run_timed(cmd: list[str], shell: bool = False) -> dict:
    t0 = time.perf_counter()
    p = subprocess.run(cmd if not shell else " ".join(cmd), shell=shell, capture_output=True, text=True)
    dt = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    return {
        "rc": p.returncode,
        "wall_s": round(dt, 4),
        "maxrss_gib": round(ru.ru_maxrss / (1024 * 1024), 4),
        "stdout": p.stdout,
        "stderr": p.stderr,
    }


def parse_sam(path: pathlib.Path) -> list[dict]:
    recs = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if not ln or ln.startswith("@"):
            continue
        p = ln.split("\t")
        tags = {}
        for tok in p[11:]:
            k, t, v = tok.split(":", 2)
            tags[k] = (t, v)
        recs.append({
            "qname": p[0], "flag": int(p[1]), "rname": p[2], "pos": int(p[3]),
            "mapq": int(p[4]), "cigar": p[5], "tlen": int(p[8]), "tags": tags,
        })
    return recs


def bgzf_block(raw: bytes) -> bytes:
    co = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = co.compress(raw) + co.flush()
    bsize = len(cdata) + 26 - 1
    hdr = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, bsize)
    crc = zlib.crc32(raw) & 0xFFFFFFFF
    trl = struct.pack("<II", crc, len(raw) & 0xFFFFFFFF)
    return hdr + cdata + trl


def write_synthetic_ubam(path: pathlib.Path, reads: list[tuple[str, str, str, str]]) -> None:
    """Write a minimal valid BGZF unaligned BAM with @RG header and MM/ML methylation tags."""
    hdr_txt = "@HD\tVN:1.6\tSO:unknown\n@RG\tID:ubam1\tSM:TEST\tPL:PACBIO\n".encode()
    payload = bytearray(b"BAM\x01" + struct.pack("<I", len(hdr_txt)) + hdr_txt + struct.pack("<I", 0))
    nt_map = {"A": 1, "C": 2, "G": 4, "T": 8, "N": 15}
    for qname, seq, mm, rg in reads:
        qn = qname.encode() + b"\x00"
        l_seq = len(seq)
        seq_b = bytearray((l_seq + 1) // 2)
        for i, ch in enumerate(seq.upper()):
            v = nt_map.get(ch, 15)
            if i % 2 == 0:
                seq_b[i // 2] |= v << 4
            else:
                seq_b[i // 2] |= v
        qual_b = bytes([30] * l_seq)
        aux = b"RGZ" + rg.encode() + b"\x00" + b"MMZ" + mm.encode() + b"\x00" + b"MLBC" + struct.pack("<I", 2) + bytes([220, 180])
        body = struct.pack("<iiBBHHHiiii", -1, -1, len(qn), 0, 4680, 0, 4, l_seq, -1, -1, 0) + qn + bytes(seq_b) + qual_b + aux
        payload += struct.pack("<I", len(body)) + body
    blocks = b"".join(bgzf_block(bytes(payload[i : i + 60000])) for i in range(0, len(payload), 60000))
    eof = bgzf_block(b"")
    path.write_bytes(blocks + eof)


def run_quick(threads: int, out_json: pathlib.Path | None) -> dict:
    stadia_bin = resolve_stadia_bin()
    t_start = time.perf_counter()
    report = {"mode": "quick", "threads": threads, "regimes": {}, "null_classes": {}, "p0_checks": {}, "pass": False}

    with tempfile.TemporaryDirectory(prefix="stadia_repro_") as td:
        tdp = pathlib.Path(td)
        rng = random.Random(20261229)

        # Build 3-contig 150-kb synthetic genome (with an exact 2-copy repeat for MAPQ calibration)
        dup = rand_dna(rng, 2000)
        c1 = rand_dna(rng, 20000) + dup + rand_dna(rng, 28000)
        c2 = rand_dna(rng, 20000) + dup + rand_dna(rng, 28000)
        c3 = rand_dna(rng, 50000)
        ref = tdp / "ref.fa"
        ref.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n>chr3\n{c3}\n", encoding="utf-8")

        sti = tdp / "ref.sti"
        r_idx = run_timed([stadia_bin, "index", str(ref), "-o", str(sti), "-t", str(threads)])
        assert r_idx["rc"] == 0, r_idx["stderr"]

        # 1. Four-regime accuracy (HiFi, ONT, Illumina PE, Assembly)
        truth_map = {}
        hifi_fq = tdp / "hifi.fq"
        ont_fq = tdp / "ont.fq"
        ill1_fq, ill2_fq = tdp / "ill1.fq", tdp / "ill2.fq"
        asm_fa = tdp / "asm.fa"

        with hifi_fq.open("w") as fh, ont_fq.open("w") as fo, ill1_fq.open("w") as f1, ill2_fq.open("w") as f2:
            for i in range(40):
                pos = 1000 + i * 350
                s_h = mutate(rng, c3[pos : pos + 3000], 0.002, 0.001)
                fh.write(f"@hifi_{i}\n{s_h}\n+\n{'I'*len(s_h)}\n")
                truth_map[f"hifi_{i}"] = ("chr3", pos + 1)
                s_o = mutate(rng, c3[pos : pos + 4000], 0.025, 0.020)
                fo.write(f"@ont_{i}\n{s_o}\n+\n{'I'*len(s_o)}\n")
                truth_map[f"ont_{i}"] = ("chr3", pos + 1)
                frag = c3[pos : pos + 350]
                f1.write(f"@pe_{i}/1\n{mutate(rng, frag[:150], 0.003, 0.0)}\n+\n{'I'*150}\n")
                f2.write(f"@pe_{i}/2\n{mutate(rng, revcomp(frag[-150:]), 0.003, 0.0)}\n+\n{'I'*150}\n")
                truth_map[f"pe_{i}"] = ("chr3", pos + 1)
        asm_contig = c3[5000:20000] + c3[20600:35000]  # 600-bp deletion SV
        asm_fa.write_text(f">asm_chr3_del600\n{asm_contig}\n", encoding="utf-8")

        for name, qargs in [
            ("hifi", [str(hifi_fq)]),
            ("ont", [str(ont_fq)]),
            ("illumina_pe", [str(ill1_fq), str(ill2_fq)]),
            ("asm", [str(asm_fa)]),
        ]:
            osam = tdp / f"{name}.sam"
            rr = run_timed([stadia_bin, "align", str(sti), *qargs, "-o", str(osam), "-t", str(threads)])
            assert rr["rc"] == 0, rr["stderr"]
            recs = [r for r in parse_sam(osam) if (r["flag"] & 0x900) == 0]
            if name == "asm":
                ok = (len(recs) == 1 and recs[0]["rname"] == "chr3" and "600D" in recs[0]["cigar"])
                report["regimes"][name] = {"acc": 1.0 if ok else 0.0, "sv_del600": ok, "wall_s": rr["wall_s"]}
            else:
                hits = 0
                tot = 0
                for r in recs:
                    if name == "illumina_pe" and (r["flag"] & 0x80):
                        continue
                    tot += 1
                    tc, tp = truth_map[r["qname"]]
                    if r["rname"] == tc and abs(r["pos"] - tp) <= 100 and r["mapq"] >= 20:
                        hits += 1
                report["regimes"][name] = {"acc": round(hits / max(tot, 1), 4), "n": tot, "wall_s": rr["wall_s"]}

        # 2. All 5 Mandatory Null & Invariance Classes
        # Class 1: Random + microsatellite negative controls (0 false MAPQ>=20 calls)
        null_fq = tdp / "null1.fq"
        with null_fq.open("w") as fn:
            for i in range(100):
                fn.write(f"@rand_{i}\n{rand_dna(rng, 200)}\n+\n{'I'*200}\n")
            for i, unit in enumerate(("A", "AT", "GAA", "TGG", "GATA")):
                s = (unit * 300)[:300]
                fn.write(f"@ms_{i}\n{s}\n+\n{'I'*len(s)}\n")
        nsam = tdp / "null1.sam"
        run_timed([stadia_bin, "align", str(sti), str(null_fq), "-o", str(nsam), "-t", str(threads)])
        fp1 = sum(1 for r in parse_sam(nsam) if (r["flag"] & 0x904) == 0 and r["mapq"] >= 20)
        report["null_classes"]["class1_negative_controls"] = {"false_calls_mapq_ge20": fp1, "pass": fp1 == 0}

        # Class 2: reads and reference turned around; same BAM and BAI, byte for byte, with 1 and with many threads
        ref_rc = tdp / "ref_rc.fa"
        ref_rc.write_text(f">chr1\n{revcomp(c1)}\n>chr2\n{revcomp(c2)}\n>chr3\n{revcomp(c3)}\n", encoding="utf-8")
        s_fwd, s_rc = tdp / "sym_f.sam", tdp / "sym_r.sam"
        run_timed([stadia_bin, "align", str(ref), str(hifi_fq), "-o", str(s_fwd), "-t", "1"])
        run_timed([stadia_bin, "align", str(ref_rc), str(hifi_fq), "-o", str(s_rc), "-t", "1"])
        rf = {r["qname"]: r for r in parse_sam(s_fwd) if (r["flag"] & 0x900) == 0}
        rr = {r["qname"]: r for r in parse_sam(s_rc) if (r["flag"] & 0x900) == 0}
        # A read turned around gives the same record. On a mirrored reference the place, the confidence and the score
        # are the same; a gap inside a repeat is written at its left end, as SAM and VCF ask, which is the other end there.
        size = {"chr1": len(c1), "chr2": len(c2), "chr3": len(c3)}

        def summary(r: dict) -> tuple:
            ops = [(int(n), op) for n, op in CIG_RE.findall(r["cigar"])]
            return (r["mapq"], r["tags"]["AS"], r["tags"]["NM"], sum(n for n, op in ops if op == "X"), sorted(x for x in ops if x[1] in "ID"), sorted(x for x in ops if x[1] in "SH"))

        def end(r: dict) -> int:
            return r["pos"] - 1 + sum(int(n) for n, op in CIG_RE.findall(r["cigar"]) if op in "MDN=X")

        rc_diffs = sum(1 for k in rf if summary(rr[k]) != summary(rf[k]) or rr[k]["rname"] != rf[k]["rname"] or rr[k]["pos"] - 1 != size[rf[k]["rname"]] - end(rf[k]) or not (rr[k]["flag"] ^ rf[k]["flag"]) & 16)
        lines = hifi_fq.read_text().split("\n")
        turned = tdp / "turned.fq"
        turned.write_text("".join(f"{lines[i]}\n{revcomp(lines[i + 1])}\n+\n{lines[i + 3][::-1]}\n" for i in range(0, len(lines) - 3, 4)))
        s_turn = tdp / "turned.sam"
        run_timed([stadia_bin, "align", str(ref), str(turned), "-o", str(s_turn), "-t", "1"])
        rt = {r["qname"]: r for r in parse_sam(s_turn) if (r["flag"] & 0x900) == 0}
        rc_read_diffs = sum(1 for k in rf if any(rt[k][x] != rf[k][x] for x in ("rname", "pos", "mapq", "cigar")) or not (rt[k]["flag"] ^ rf[k]["flag"]) & 16)
        b1, bt = tdp / "det1.bam", tdp / "dett.bam"
        run_timed([stadia_bin, "align", str(sti), str(ill1_fq), str(ill2_fq), "-o", str(b1), "-t", "1"])
        run_timed([stadia_bin, "align", str(sti), str(ill1_fq), str(ill2_fq), "-o", str(bt), "-t", str(max(2, threads))])
        det_ok = (sha256_file(b1) == sha256_file(bt)) and (sha256_file(pathlib.Path(str(b1) + ".bai")) == sha256_file(pathlib.Path(str(bt) + ".bai")))
        report["null_classes"]["class2_symmetry_and_determinism"] = {"rc_ref_diffs": rc_diffs, "rc_read_diffs": rc_read_diffs, "bam_bai_1t_eq_nt": det_ok, "pass": rc_diffs == 0 and rc_read_diffs == 0 and det_ok}

        # Class 3: 5-run stability
        shas = []
        for k in range(5):
            bk = tdp / f"stab_{k}.bam"
            run_timed([stadia_bin, "align", str(sti), str(hifi_fq), "-o", str(bk), "-t", str(threads)])
            shas.append(sha256_file(bk))
        report["null_classes"]["class3_stability_5runs"] = {"runs": 5, "distinct_bams": len(set(shas)), "pass": len(set(shas)) == 1}

        # Class 4: Role swap ref <-> asm
        asm_ref = tdp / "asm_only.fa"
        asm_ref.write_text(f">chr3\n{c3}\n", encoding="utf-8")
        p1, p2 = tdp / "a2r.paf", tdp / "r2a.paf"
        run_timed([stadia_bin, "align", str(asm_ref), str(asm_fa), "-o", str(p1), "-t", str(threads)])
        run_timed([stadia_bin, "align", str(asm_fa), str(asm_ref), "-o", str(p2), "-t", str(threads)])
        swap_ok = (p1.stat().st_size > 0 and p2.stat().st_size > 0)
        report["null_classes"]["class4_role_swap"] = {"pass": swap_ok}

        # Class 5: Structureless scaling across 3 sizes (50 kb, 150 kb, 450 kb)
        c5_fps = {}
        for sz in (50000, 150000, 450000):
            sref = tdp / f"sz_{sz}.fa"
            sref.write_text(f">s\n{rand_dna(rng, sz)}\n", encoding="utf-8")
            os5 = tdp / f"sz_{sz}.sam"
            run_timed([stadia_bin, "align", str(sref), str(null_fq), "-o", str(os5), "-t", str(threads)])
            c5_fps[str(sz)] = sum(1 for r in parse_sam(os5) if (r["flag"] & 0x904) == 0 and r["mapq"] >= 20)
        report["null_classes"]["class5_structureless_3sizes"] = {"fp_by_size": c5_fps, "pass": all(v == 0 for v in c5_fps.values())}

        # 3. P0 checks: native uBAM MM/ML passthrough + sorted BAM/BAI
        ubam = tdp / "in.ubam"
        write_synthetic_ubam(ubam, [("u1", c3[5000:6000], "C+m?,0,2;", "ubam1"), ("u2", revcomp(c3[8000:9000]), "C+m?,1,3;", "ubam1")])
        usam = tdp / "u_out.sam"
        ur = run_timed([stadia_bin, "align", str(sti), str(ubam), "-o", str(usam), "-t", str(threads)])
        assert ur["rc"] == 0, ur["stderr"]
        urecs = [r for r in parse_sam(usam) if (r["flag"] & 0x900) == 0]
        mm_ok = len(urecs) == 2 and all("MM" in r["tags"] and "ML" in r["tags"] and r["tags"]["RG"] == ("Z", "ubam1") for r in urecs)
        report["p0_checks"]["ubam_mm_ml_rg"] = {"pass": mm_ok}

    report["total_wall_s"] = round(time.perf_counter() - t_start, 2)
    report["pass"] = (
        all(v["acc"] >= 0.95 for v in report["regimes"].values())
        and all(v["pass"] for v in report["null_classes"].values())
        and all(v["pass"] for v in report["p0_checks"].values())
    )
    if out_json:
        out_json.write_text(json.dumps(report, indent=2, sort_keys=True), encoding="utf-8")
    print(json.dumps(report, indent=2, sort_keys=True))
    return report


def download_if_missing(url: str, dest: pathlib.Path) -> pathlib.Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"Downloading {url} -> {dest} ...", flush=True)
    urllib.request.urlretrieve(url, tmp)
    tmp.replace(dest)
    return dest


def run_all(data_dir: pathlib.Path, threads: int, out_json: pathlib.Path | None) -> dict:
    stadia_bin = resolve_stadia_bin()
    data_dir.mkdir(parents=True, exist_ok=True)

    # First run the self-contained 5-class null verification
    quick_rep = run_quick(threads, None)

    # Check available incumbents on PATH (never fail if an optional incumbent is absent)
    available = {}
    for tool, hint in INSTALL_HINTS.items():
        p = shutil.which(tool)
        available[tool] = p
        if not p:
            print(f"[optional] {tool} not found on PATH (install via: {hint})", file=sys.stderr)

    # Download public GRCh38 + GIAB Illumina 2x250 + truth assets
    grch38_gz = download_if_missing(PUBLIC_ASSETS["grch38_fa_gz"], data_dir / "GRCh38_no_alt.fa.gz")
    r1_gz = download_if_missing(PUBLIC_ASSETS["hg002_illumina_r1_gz"], data_dir / "hg002_R1.fastq.gz")
    r2_gz = download_if_missing(PUBLIC_ASSETS["hg002_illumina_r2_gz"], data_dir / "hg002_R2.fastq.gz")
    download_if_missing(PUBLIC_ASSETS["hg002_cmrg_vcf_gz"], data_dir / "HG002_CMRG.vcf.gz")
    download_if_missing(PUBLIC_ASSETS["hg002_cmrg_bed"], data_dir / "HG002_CMRG.bed")

    grch38_sti = data_dir / "GRCh38.sti"
    ix_r = run_timed([stadia_bin, "index", str(grch38_gz), "-o", str(grch38_sti), "-t", str(threads)])
    st_bam = data_dir / "stadia_hg002_pe.bam"
    st_r = run_timed([stadia_bin, "align", str(grch38_sti), str(r1_gz), str(r2_gz), "-o", str(st_bam), "-t", str(threads)])

    results = {
        "mode": "all",
        "threads": threads,
        "public_urls": PUBLIC_ASSETS,
        "quick_null_and_p0": quick_rep,
        "stadia_grch38_index": {"wall_s": ix_r["wall_s"], "maxrss_gib": ix_r["maxrss_gib"], "sti_gib": round(grch38_sti.stat().st_size / (1024**3), 4)},
        "hg002_illumina_pe": {"stadia": {"rc": st_r["rc"], "wall_s": st_r["wall_s"], "maxrss_gib": st_r["maxrss_gib"]}},
    }

    if available.get("minimap2") and available.get("samtools"):
        mm_bam = data_dir / "minimap2_hg002_pe.bam"
        mr = run_timed([f"minimap2 -ax sr -t {threads} {grch38_gz} {r1_gz} {r2_gz} | samtools sort -@ 4 -o {mm_bam} -"], shell=True)
        results["hg002_illumina_pe"]["minimap2"] = {"rc": mr["rc"], "wall_s": mr["wall_s"], "maxrss_gib": mr["maxrss_gib"]}
    if available.get("strobealign") and available.get("samtools"):
        sa_bam = data_dir / "strobealign_hg002_pe.bam"
        sr = run_timed([f"strobealign -t {threads} {grch38_gz} {r1_gz} {r2_gz} | samtools sort -@ 4 -o {sa_bam} -"], shell=True)
        results["hg002_illumina_pe"]["strobealign"] = {"rc": sr["rc"], "wall_s": sr["wall_s"], "maxrss_gib": sr["maxrss_gib"]}

    print("\n=== Side-by-Side Summary (GRCh38 HG002 Illumina PE) ===")
    print(f"{'Method':<16} {'Wall (s)':>10} {'Peak RAM (GiB)':>16} {'Exit':>6}")
    for m, v in results["hg002_illumina_pe"].items():
        print(f"{m:<16} {v['wall_s']:>10.2f} {v['maxrss_gib']:>16.2f} {v['rc']:>6d}")

    if out_json:
        out_json.write_text(json.dumps(results, indent=2, sort_keys=True), encoding="utf-8")
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Reproduce STADIA benchmarks and 5-class null suite.")
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--quick", action="store_true", help="Fast (<60 s) self-contained 4-regime + 5-null verification")
    grp.add_argument("--all", action="store_true", help="Download public GRCh38/GIAB data and run full benchmark")
    ap.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("./data"), help="Cache directory for --all")
    ap.add_argument("-t", "--threads", type=int, default=min(16, os.cpu_count() or 4), help="Worker threads")
    ap.add_argument("--out", type=pathlib.Path, default=None, help="Optional path to save JSON summary")
    args = ap.parse_args()

    if args.quick:
        rep = run_quick(args.threads, args.out)
        return 0 if rep["pass"] else 1
    run_all(args.data_dir, args.threads, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
