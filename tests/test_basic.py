"""Self-contained clean-room regression suite for STADIA v0.1.1 (zero external paths)."""
from __future__ import annotations

import gzip
import os
import pathlib
import random
import re
import subprocess
import zlib
import stadia

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def rev_cigar(c: str) -> str:
    return "".join(f"{n}{op}" for n, op in reversed(CIG_RE.findall(c)))


def rand_dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng: random.Random, s: str, sub_rate: float = 0.01, indel_rate: float = 0.005) -> str:
    out = []
    i = 0
    while i < len(s):
        r = rng.random()
        if r < indel_rate * 0.5:
            out.append(rng.choice("ACGT"))
        elif r < indel_rate:
            i += 1
            continue
        elif r < indel_rate + sub_rate:
            out.append(rng.choice([b for b in "ACGT" if b != s[i]]))
            i += 1
        else:
            out.append(s[i])
            i += 1
    return "".join(out)


def parse_sam_records(sam_path: pathlib.Path):
    recs = []
    hdr = []
    for ln in sam_path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("@"):
            hdr.append(ln)
            continue
        p = ln.split("\t")
        tags = {}
        for tok in p[11:]:
            k, t, v = tok.split(":", 2)
            tags[k] = (t, v)
        recs.append({
            "qname": p[0], "flag": int(p[1]), "rname": p[2], "pos": int(p[3]),
            "mapq": int(p[4]), "cigar": p[5], "rnext": p[6], "pnext": int(p[7]),
            "tlen": int(p[8]), "seq": p[9], "tags": tags,
        })
    return hdr, recs


def test_se_pe_sti_sam_bam_paf_and_rg(tmp_path: pathlib.Path):
    rng = random.Random(101)
    c1 = rand_dna(rng, 25000)
    c2 = rand_dna(rng, 25000)
    ref = tmp_path / "ref.fa"
    ref.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n", encoding="utf-8")

    r1_fq = tmp_path / "r1.fq"
    r2_fq = tmp_path / "r2.fq"
    with r1_fq.open("w") as f1, r2_fq.open("w") as f2:
        for i in range(40):
            s = 1000 + i * 400
            frag = c1[s : s + 350]
            f1.write(f"@p{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            f2.write(f"@p{i}/2\n{revcomp(frag[-150:])}\n+\n{'I'*150}\n")

    sti = stadia.index(ref, output=tmp_path / "ref.sti", threads=2)
    assert sti.exists()

    # Check -R with substring "KID:1" before real "\tID:rg_real" (R1-B7!)
    rg = "@RG\\tDS:KID:1\\tID:rg_real\\tSM:S1\\tPL:ILLUMINA"
    out_sam = tmp_path / "pe.sam"
    out_bam = tmp_path / "pe.bam"
    out_paf = tmp_path / "pe.paf"
    stadia.align(sti, r1_fq, r2_fq, output=out_sam, threads=2, read_group=rg)
    stadia.align(sti, r1_fq, r2_fq, output=out_bam, threads=2, read_group=rg)
    stadia.align(sti, r1_fq, output=out_paf, threads=2)

    assert out_bam.exists() and (tmp_path / "pe.bam.bai").exists()
    assert out_paf.exists() and out_paf.stat().st_size > 100
    hdr, recs = parse_sam_records(out_sam)
    assert any(h.startswith("@RG\t") and "\tID:rg_real" in h for h in hdr)
    assert len(recs) == 80
    for r in recs:
        assert r["tags"]["RG"] == ("Z", "rg_real")
        assert "MD" in r["tags"] and "MC" in r["tags"] and "MQ" in r["tags"]


def test_r1_b2_exact_repeat_supplementary_mapq(tmp_path: pathlib.Path):
    """Exact 2-copy repeat supplementaries must NEVER get fabricated MAPQ=30 or MAPQ=60."""
    rng = random.Random(202)
    dupA = rand_dna(rng, 2000)
    dupB = rand_dna(rng, 2000)
    uniq = rand_dna(rng, 2000)
    c1 = rand_dna(rng, 3000) + dupA + rand_dna(rng, 3000) + uniq + rand_dna(rng, 3000)
    c2 = rand_dna(rng, 3000) + dupA + rand_dna(rng, 3000)
    c3 = rand_dna(rng, 3000) + dupB + rand_dna(rng, 3000)
    c4 = rand_dna(rng, 3000) + dupB + rand_dna(rng, 3000)
    ref = tmp_path / "rep_ref.fa"
    ref.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n>chr3\n{c3}\n>chr4\n{c4}\n", encoding="utf-8")

    # Read 1: repeat pri (dupA) + repeat supp (dupB) -> BOTH must have MAPQ == 0!
    # Read 2: unique pri (uniq) + exact-repeat supp (dupB) -> pri MAPQ == 60, supp MAPQ == 0!
    q = tmp_path / "chim.fq"
    r_rr = dupA[200:1400] + dupB[200:1400]
    r_ur = uniq[200:1400] + dupB[200:1400]
    q.write_text(
        f"@rep_rep\n{r_rr}\n+\n{'I'*len(r_rr)}\n"
        f"@uniq_rep\n{r_ur}\n+\n{'I'*len(r_ur)}\n",
        encoding="utf-8",
    )
    osam = tmp_path / "chim.sam"
    stadia.align(ref, q, output=osam, threads=2)
    _, recs = parse_sam_records(osam)
    by_q = {}
    for r in recs:
        by_q.setdefault(r["qname"], []).append(r)

    assert len(by_q["rep_rep"]) >= 2
    for r in by_q["rep_rep"]:
        assert r["mapq"] == 0, f"Exact-repeat segment got fabricated MAPQ={r['mapq']}: {r}"

    ur_prims = [r for r in by_q["uniq_rep"] if (r["flag"] & 0x800) == 0]
    ur_supps = [r for r in by_q["uniq_rep"] if (r["flag"] & 0x800) != 0]
    assert len(ur_prims) == 1 and ur_prims[0]["mapq"] == 60
    assert len(ur_supps) >= 1 and ur_supps[0]["mapq"] == 0, f"Exact-repeat supp got MAPQ={ur_supps[0]['mapq']}"


def test_r1_b4_78kb_rcref_symmetry_and_single_thread(tmp_path: pathlib.Path):
    """Above 65,536 bp, RC(ref) CIGAR symmetry must hold bit-for-bit."""
    rng = random.Random(303)
    c1 = rand_dna(rng, 100000)
    read = mutate(rng, c1[10000:88000], sub_rate=0.025, indel_rate=0.015)
    ref_f = tmp_path / "ref_f.fa"
    ref_r = tmp_path / "ref_r.fa"
    q = tmp_path / "ul.fq"
    ref_f.write_text(f">chr1\n{c1}\n", encoding="utf-8")
    ref_r.write_text(f">chr1\n{revcomp(c1)}\n", encoding="utf-8")
    q.write_text(f"@ul78k\n{read}\n+\n{'I'*len(read)}\n", encoding="utf-8")

    sf, sr = tmp_path / "f.sam", tmp_path / "r.sam"
    stadia.align(ref_f, q, output=sf, threads=1)
    stadia.align(ref_r, q, output=sr, threads=1)
    _, rf = parse_sam_records(sf)
    _, rr = parse_sam_records(sr)
    p0 = [x for x in rf if (x["flag"] & 0x900) == 0][0]
    p1 = [x for x in rr if (x["flag"] & 0x900) == 0][0]
    assert p1["cigar"] == rev_cigar(p0["cigar"]), "78kb RC(ref) CIGAR asymmetry!"
    assert p1["mapq"] == p0["mapq"]


def test_r1_b5_continuous_300_vs_301_split(tmp_path: pathlib.Path):
    """Zero 1-bp cliff at qlen=300 vs 301 for chimeric split reads."""
    rng = random.Random(404)
    c1, c2 = rand_dna(rng, 15000), rand_dna(rng, 15000)
    ref = tmp_path / "ref.fa"
    ref.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n", encoding="utf-8")
    q300 = c1[2000:2160] + c2[4000:4140]
    q301 = c1[2000:2161] + c2[4000:4140]
    q = tmp_path / "q.fq"
    q.write_text(f"@len300\n{q300}\n+\n{'I'*300}\n@len301\n{q301}\n+\n{'I'*301}\n", encoding="utf-8")
    osam = tmp_path / "out.sam"
    stadia.align(ref, q, output=osam, threads=2)
    _, recs = parse_sam_records(osam)
    for qn in ("len300", "len301"):
        supps = [r for r in recs if r["qname"] == qn and (r["flag"] & 0x800)]
        assert len(supps) >= 1, f"{qn} dropped supplementary due to cliff!"


def test_r1_b6_discordant_tlen_and_interchr_pe_split(tmp_path: pathlib.Path):
    """Discordant same-contig PE pair must emit signed TLEN; inter-chr split mate must emit 0x800 + SA without 0x2."""
    rng = random.Random(505)
    c1, c2 = rand_dna(rng, 25000), rand_dna(rng, 25000)
    ref = tmp_path / "ref.fa"
    ref.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n", encoding="utf-8")
    r1 = tmp_path / "r1.fq"
    r2 = tmp_path / "r2.fq"
    with r1.open("w") as f1, r2.open("w") as f2:
        # 20 normal ~350bp pairs to calibrate insert size
        for i in range(20):
            s = 10000 + i * 400
            frag = c1[s : s + 350]
            f1.write(f"@n{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            f2.write(f"@n{i}/2\n{revcomp(frag[-150:])}\n+\n{'I'*150}\n")
        # Discordant 5-kb deletion pair: R1 chr1:2000..2150 (+), R2 chr1:7150..7300 (-) -> TLEN = +-5300!
        f1.write(f"@disc5k/1\n{c1[2000:2150]}\n+\n{'I'*150}\n")
        f2.write(f"@disc5k/2\n{revcomp(c1[7150:7300])}\n+\n{'I'*150}\n")
        # Inter-chromosomal split R1 (75bp chr1 + 75bp chr2) with R2 on chr1!
        split_r1 = c1[4000:4075] + c2[6000:6075]
        f1.write(f"@split_ic/1\n{split_r1}\n+\n{'I'*150}\n")
        f2.write(f"@split_ic/2\n{revcomp(c1[4200:4350])}\n+\n{'I'*150}\n")

    osam = tmp_path / "pe.sam"
    stadia.align(ref, r1, r2, output=osam, threads=2)
    _, recs = parse_sam_records(osam)

    d5 = [r for r in recs if r["qname"] == "disc5k" and (r["flag"] & 0x900) == 0]
    assert len(d5) == 2
    assert sorted(abs(r["tlen"]) for r in d5) == [5300, 5300], f"Wrong discordant TLEN: {d5}"
    assert d5[0]["tlen"] == -d5[1]["tlen"]

    sp_r1 = [r for r in recs if r["qname"] == "split_ic" and (r["flag"] & 0x40)]
    sp_prim = [r for r in sp_r1 if (r["flag"] & 0x800) == 0]
    sp_supp = [r for r in sp_r1 if (r["flag"] & 0x800) != 0]
    assert len(sp_prim) == 1 and "SA" in sp_prim[0]["tags"]
    assert len(sp_supp) >= 1 and "SA" in sp_supp[0]["tags"]
    assert (sp_supp[0]["flag"] & 0x2) == 0, "Inter-chr 0x800 supp falsely set 0x2 PROPER_PAIR!"


def test_r1_b7_20k_pe_shuffle_invariance_and_gz_fifo(tmp_path: pathlib.Path):
    """Above BATCH_MAX_ITEMS=16384, shuffling 18,000 PE pairs must produce 0 diffs; gzipped FIFO must succeed."""
    rng = random.Random(606)
    c1 = rand_dna(rng, 40000)
    ref = tmp_path / "ref.fa"
    ref.write_text(f">chr1\n{c1}\n", encoding="utf-8")

    # 18,000 pairs (>16,384 batch boundary!): first 15k tight 300bp clean, last 3k wider 500bp noisy
    pairs = []
    for i in range(18000):
        if i < 15000:
            s = 500 + (i * 17) % 35000
            frag = c1[s : s + 300]
            s1, s2 = frag[:100], revcomp(frag[-100:])
        else:
            s = 500 + (i * 23) % 35000
            frag = c1[s : s + 520]
            s1, s2 = mutate(rng, frag[:100], 0.03, 0.0), mutate(rng, revcomp(frag[-100:]), 0.03, 0.0)
        pairs.append((f"p{i}", s1, s2))

    def write_pe(prefix, plist):
        p1, p2 = tmp_path / f"{prefix}_1.fq", tmp_path / f"{prefix}_2.fq"
        with p1.open("w") as f1, p2.open("w") as f2:
            for qn, a, b in plist:
                f1.write(f"@{qn}/1\n{a}\n+\n{'I'*len(a)}\n")
                f2.write(f"@{qn}/2\n{b}\n+\n{'I'*len(b)}\n")
        return p1, p2

    a1, a2 = write_pe("orig", pairs)
    b1, b2 = write_pe("rev", list(reversed(pairs)))
    sa, sb = tmp_path / "orig.sam", tmp_path / "rev.sam"
    stadia.align(ref, a1, a2, output=sa, threads=2)
    stadia.align(ref, b1, b2, output=sb, threads=2)

    def sigs(p):
        _, rs = parse_sam_records(p)
        return {(r["qname"], 1 if (r["flag"] & 0x40) else 2): (r["flag"], r["rname"], r["pos"], r["mapq"], r["cigar"])
                for r in rs if (r["flag"] & 0x900) == 0}

    assert sigs(sa) == sigs(sb), "Read-order permutation changed outputs above 16,384 reads!"

    # Gzipped process-substitution FIFO test (<(gzip -c ...))
    q_small = tmp_path / "small.fq"
    q_small.write_text(f"@r0\n{c1[1000:1200]}\n+\n{'I'*200}\n", encoding="utf-8")
    bin_p = str(stadia.binary_path())
    pr = subprocess.run(
        ["bash", "-c", f'"{bin_p}" align "{ref}" <(gzip -c "{q_small}") -o - -t 1'],
        capture_output=True, text=True, check=True,
    )
    assert "\tr0\t" in "\n" + pr.stdout or "\nr0\t" in pr.stdout


def test_r2_b1_no_supplementary_self_cloning(tmp_path: pathlib.Path):
    """Per-supplementary paralog search must NEVER clone primary or earlier 0x800 alignments."""
    rng = random.Random(707)
    pri_seg = rand_dna(rng, 415)
    junc = rand_dna(rng, 185)
    rep_tail = rand_dna(rng, 815)
    # Build reference with unique chr_pri + 25 mutated copies of (junc + rep_tail)
    parts = [f">chr_pri\n{rand_dna(rng, 2000)}{pri_seg}{junc}{rand_dna(rng, 2000)}\n"]
    # Also build 3-segment contig test (edge3d): 2000bp chr1 + 450bp chr2 + 145bp shared junc + 655bp mutated repeat
    seg1 = rand_dna(rng, 2000)
    seg2 = rand_dna(rng, 305)
    junc2 = rand_dna(rng, 145)
    rep2 = rand_dna(rng, 655)
    parts.append(f">chr1\n{rand_dna(rng, 2000)}{seg1}{rand_dna(rng, 2000)}\n")
    parts.append(f">chr2\n{rand_dna(rng, 2000)}{seg2}{junc2}{rand_dna(rng, 2000)}\n")
    def block_mut(s: str) -> str:
        out = []
        for i in range(0, len(s), 25):
            out.append(s[i:i+20])
            out.append("".join(rng.choice([b for b in "ACGT" if b != ch]) for ch in s[i+20:i+25]))
        return "".join(out)
    for k in range(25):
        mut_t = block_mut(rep_tail)
        mut_r2 = block_mut(rep2)
        parts.append(f">rep_{k}\n{rand_dna(rng, 500)}{junc}{mut_t}{rand_dna(rng, 500)}{junc2}{mut_r2}{rand_dna(rng, 500)}\n")
    ref = tmp_path / "clone_ref.fa"
    ref.write_text("".join(parts), encoding="utf-8")

    q = tmp_path / "clone_q.fq"
    q_pri2 = pri_seg + junc + rep_tail
    q_edge3d = seg1 + seg2 + junc2 + rep2
    q.write_text(
        f"@clone_pri2\n{q_pri2}\n+\n{'I'*len(q_pri2)}\n"
        f"@edge3d\n{q_edge3d}\n+\n{'I'*len(q_edge3d)}\n",
        encoding="utf-8",
    )
    osam = tmp_path / "clone_out.sam"
    stadia.align(ref, q, output=osam, threads=2)
    _, recs = parse_sam_records(osam)

    for qn in ("clone_pri2", "edge3d"):
        qrecs = [r for r in recs if r["qname"] == qn]
        assert len(qrecs) >= 1
        loci = [(r["rname"], r["pos"]) for r in qrecs]
        assert len(loci) == len(set(loci)), f"{qn} emitted duplicate cloned alignments: {loci}"
        for r in qrecs:
            sa = r["tags"].get("SA", ("", ""))[1]
            self_key = f"{r['rname']},{r['pos']},"
            assert self_key not in sa, f"{qn} emitted self-referential SA:Z: {sa}"


def test_r2_b2_tandem_vntr_mapq_calibration(tmp_path: pathlib.Path):
    """Shifted tandem-repeat chains must NOT exhaust competitor budgets and fabricate MAPQ=60."""
    rng = random.Random(808)
    vntr = "ACAGATAG" * 80  # 640-bp period-8 tandem array
    uniq = rand_dna(rng, 1000)
    c1 = rand_dna(rng, 20000) + uniq + rand_dna(rng, 20000)
    c2 = rand_dna(rng, 42000) + vntr + rand_dna(rng, 20000)
    c3 = rand_dna(rng, 42000) + vntr + rand_dna(rng, 20000)
    ref = tmp_path / "vntr_ref.fa"
    ref.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n>chr3\n{c3}\n", encoding="utf-8")

    q = tmp_path / "vntr_q.fq"
    lines = []
    # 1. Chimeric read: 1,000 bp unique chr1 + 320 bp exact 2-chr VNTR -> 0x800 supp MUST have MAPQ == 0!
    chim = uniq + vntr[:320]
    lines.append(f"@chim_uniq_vntr\n{chim}\n+\n{'I'*len(chim)}\n")
    # 2. 40 null chimeric VNTR reads (75 bp VNTR + 75 bp random) -> 0 false MAPQ >= 20 calls!
    for i in range(40):
        nr = vntr[:75] + rand_dna(rng, 75)
        lines.append(f"@null_vntr_{i}\n{nr}\n+\n{'I'*len(nr)}\n")
    q.write_text("".join(lines), encoding="utf-8")

    osam = tmp_path / "vntr_out.sam"
    stadia.align(ref, q, output=osam, threads=2)
    _, recs = parse_sam_records(osam)

    cv_prims = [r for r in recs if r["qname"] == "chim_uniq_vntr" and (r["flag"] & 0x800) == 0]
    cv_supps = [r for r in recs if r["qname"] == "chim_uniq_vntr" and (r["flag"] & 0x800) != 0]
    assert len(cv_prims) == 1 and cv_prims[0]["mapq"] == 60
    assert len(cv_supps) >= 1 and cv_supps[0]["mapq"] == 0, f"VNTR exact-repeat supp got MAPQ={cv_supps[0]['mapq']}"

    false_mq20 = [r for r in recs if r["qname"].startswith("null_vntr_") and (r["flag"] & 0x904) == 0 and r["mapq"] >= 20]
    assert len(false_mq20) == 0, f"VNTR chimeric nulls got {len(false_mq20)} false MAPQ>=20 calls!"


def test_r3_b2_tandem_dup_and_intrachr_dup_and_pe_inv(tmp_path: pathlib.Path):
    """Query-disjoint tandem duplications (DUP), intra-chromosomal DUPs, and PE INV splits MUST be preserved."""
    rng = random.Random(1010)
    c1 = rand_dna(rng, 140000)
    ref = tmp_path / "sv_ref.fa"
    ref.write_text(f">chr1\n{c1}\n", encoding="utf-8")

    # 1. 15-kb tandem duplication spanning read (tdup_15k_full): [2kb A][15kb B][15kb B][20kb C]
    tdup_full = c1[10000:12000] + c1[12000:27000] + c1[12000:27000] + c1[27000:47000]
    # 2. 15-kb intra-chromosomal dispersed duplication inside 100-kb primary span (disp_15k_inside_100k)
    disp_in = c1[50000:65000] + c1[10000:110000]
    q = tmp_path / "sv_lr.fq"
    q.write_text(
        f"@tdup_15k_full\n{tdup_full}\n+\n{'I'*len(tdup_full)}\n"
        f"@disp_15k_inside_100k\n{disp_in}\n+\n{'I'*len(disp_in)}\n",
        encoding="utf-8",
    )
    osam = tmp_path / "sv_lr.sam"
    stadia.align(ref, q, output=osam, threads=2)
    _, recs = parse_sam_records(osam)
    for qn in ("tdup_15k_full", "disp_15k_inside_100k"):
        prims = [r for r in recs if r["qname"] == qn and (r["flag"] & 0x800) == 0]
        supps = [r for r in recs if r["qname"] == qn and (r["flag"] & 0x800) != 0]
        assert len(prims) == 1 and "SA" in prims[0]["tags"], f"{qn} lost SA tag: {prims}"
        assert len(supps) >= 1 and supps[0]["mapq"] == 60, f"{qn} dropped 0x800 DUP supplementary!"

    # 3. PE intra-chromosomal inversion split read + concordant PE XS <= AS scale consistency!
    r1_fq, r2_fq = tmp_path / "pe_r1.fq", tmp_path / "pe_r2.fq"
    with r1_fq.open("w") as f1, r2_fq.open("w") as f2:
        for i in range(20):
            p = 15000 + i * 400
            frag = c1[p:p + 350]
            f1.write(f"@conc_{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            f2.write(f"@conc_{i}/2\n{revcomp(frag[-150:])}\n+\n{'I'*150}\n")
        inv_r1 = c1[80000:80075] + revcomp(c1[80010:80085])
        f1.write(f"@pe_inv_split/1\n{inv_r1}\n+\n{'I'*150}\n")
        f2.write(f"@pe_inv_split/2\n{revcomp(c1[80250:80400])}\n+\n{'I'*150}\n")
    pe_sam = tmp_path / "sv_pe.sam"
    stadia.align(ref, r1_fq, r2_fq, output=pe_sam, threads=2)
    _, precs = parse_sam_records(pe_sam)
    inv_supps = [r for r in precs if r["qname"] == "pe_inv_split" and (r["flag"] & 0x800) != 0]
    assert len(inv_supps) >= 1, f"PE intra-chr INV split dropped 0x800: {[r for r in precs if r['qname']=='pe_inv_split']}"
    for r in precs:
        if r["qname"].startswith("conc_") and (r["flag"] & 0x904) == 0:
            as_v = int(r["tags"]["AS"][1])
            xs_v = int(r["tags"]["XS"][1])
            assert xs_v <= as_v, f"Concordant PE XS ({xs_v}) exceeded single-mate AS ({as_v})!"


def test_r4_whitespace_fastx_and_end_proximal_35bp_del(tmp_path: pathlib.Path):
    """Whitespace in FASTA/FASTQ lines is stripped cleanly, and >24 bp end-proximal deletions are NOT truncated."""
    rng = random.Random(2020)
    c1 = rand_dna(rng, 20000)
    ref = tmp_path / "ws_ref.fa"
    ref.write_text(f">chr1\n{c1}\n", encoding="utf-8")

    s_clean = c1[4000:4200]
    q_ws = tmp_path / "ws.fa"
    q_ws.write_text(f">ws_read\n{s_clean[:100]}   \n{s_clean[100:150]} {s_clean[150:]}\n", encoding="utf-8")
    os_ws = tmp_path / "ws.sam"
    stadia.align(ref, q_ws, output=os_ws, threads=2)
    _, wrecs = parse_sam_records(os_ws)
    assert len(wrecs) == 1 and wrecs[0]["cigar"] == "200=" and wrecs[0]["tags"]["NM"] == ("i", "0"), f"Whitespace corrupted read: {wrecs}"

    s_del35 = c1[8000:8115] + c1[8150:8185]
    q_d35 = tmp_path / "d35.fq"
    q_d35.write_text(f"@del35_end\n{s_del35}\n+\n{'I'*len(s_del35)}\n", encoding="utf-8")
    os_d35 = tmp_path / "d35.sam"
    stadia.align(ref, q_d35, output=os_d35, threads=2)
    _, drecs = parse_sam_records(os_d35)
    assert len(drecs) == 1 and "35D" in drecs[0]["cigar"], f"End-proximal 35-bp deletion truncated: {drecs}"


def test_r5_long_cigar_hard_clipped_supp_bam(tmp_path: pathlib.Path):
    """SAMv1 §4.2.2: >65,535-op hard-clipped 0x800 supplementaries MUST emit strict 2-op kSmN placeholder + CG:B:I."""
    import gzip, shutil, struct
    rng = random.Random(5050)
    c1 = rand_dna(rng, 380000)
    c2 = rand_dna(rng, 340000)
    ref = tmp_path / "cg_ref.fa"
    ref.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n", encoding="utf-8")

    # 350-kb primary on chr1 + 310-kb supplementary on chr2 with 26-bp exact syncmer anchors + 6 SNPs per 50 bp -> >74,000 =/X ops + 350000H!
    pri_part = c1[10000:360000]
    supp_src = list(c2[10000:320000])
    for blk in range(50, len(supp_src) - 50, 50):
        for off_m in (26, 30, 34, 38, 42, 46):
            p = blk + off_m
            supp_src[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[supp_src[p]]
    supp_part = "".join(supp_src)
    q_fwd = pri_part + supp_part
    q_rc = revcomp(q_fwd)

    q_fa = tmp_path / "cg_q.fa"
    q_fa.write_text(f">lead_h\n{q_fwd}\n>trail_h\n{q_rc}\n", encoding="utf-8")
    out_bam = tmp_path / "cg_out.bam"
    stadia.align(ref, q_fa, output=out_bam, threads=2)

    # Pure-Python binary BAM inspection: verify strict 2-op kSmN placeholder AND H inside CG:B:I!
    raw = gzip.decompress(out_bam.read_bytes())
    assert raw[:4] == b"BAM\x01"
    l_text = struct.unpack_from("<I", raw, 4)[0]
    off = 8 + l_text
    n_ref = struct.unpack_from("<I", raw, off)[0]
    off += 4
    for _ in range(n_ref):
        l_nm = struct.unpack_from("<I", raw, off)[0]
        off += 4 + l_nm + 4

    seen_supps = {}
    while off < len(raw):
        bsz = struct.unpack_from("<I", raw, off)[0]
        rec = raw[off + 4 : off + 4 + bsz]
        off += 4 + bsz
        ref_id, pos, l_rn, mapq, b_bin, n_cig, flag, l_seq = struct.unpack_from("<iiBBHHHi", rec, 0)
        qn = rec[32 : 32 + l_rn - 1].decode()
        if (flag & 0x800) != 0:
            assert n_cig == 2, f"{qn} 0x800 long-CIGAR placeholder must have strictly n_cigar_op==2 (kSmN), got {n_cig}"
            c0, c1_op = struct.unpack_from("<II", rec, 32 + l_rn)
            assert (c0 & 0xF) == 4 and (c0 >> 4) == l_seq, f"{qn} cigar[0] must be {l_seq}S, got op={c0&0xF} len={c0>>4}"
            assert (c1_op & 0xF) == 3 and (c1_op >> 4) > 150000, f"{qn} cigar[1] must be <rspan>N, got op={c1_op&0xF} len={c1_op>>4}"
            # Locate CG:B:I tag in aux and verify >65535 ops + H clip preserved!
            aux_off = 32 + l_rn + n_cig * 4 + (l_seq + 1) // 2 + l_seq
            cg_idx = rec.find(b"CGBI", aux_off)
            assert cg_idx != -1, f"{qn} missing CG:B:I tag!"
            cg_cnt = struct.unpack_from("<I", rec, cg_idx + 4)[0]
            assert cg_cnt > 65535, f"{qn} CG:B:I count too small: {cg_cnt}"
            first_op = struct.unpack_from("<I", rec, cg_idx + 8)[0]
            last_op = struct.unpack_from("<I", rec, cg_idx + 8 + (cg_cnt - 1) * 4)[0]
            assert (first_op & 0xF) == 5 or (last_op & 0xF) == 5, f"{qn} CG:B:I lost hard-clip H!"
            seen_supps[qn] = (cg_cnt, first_op, last_op)
    assert set(seen_supps) == {"lead_h", "trail_h"}, f"Expected both lead_h & trail_h 0x800 supps, got {seen_supps}"
    assert seen_supps["lead_h"][0] == seen_supps["trail_h"][0], "RC BAM CG:B:I op count asymmetry!"

    # Also verify live htslib/samtools decoding if samtools is on PATH!
    if shutil.which("samtools"):
        sv = subprocess.run(["samtools", "view", str(out_bam)], capture_output=True, text=True, check=True)
        for ln in sv.stdout.splitlines():
            cols = ln.split("\t")
            flg = int(cols[1])
            if (flg & 0x800) != 0:
                cig = cols[5]
                assert "H" in cig and "=" in cig and "X" in cig, f"htslib failed to decode CG:B:I: {cols[0]} {cig[:80]}"
                assert "CG:B:I" not in ln, f"htslib left dangling raw CG:B:I tag on {cols[0]}!"

def test_v011_truncated_and_corrupted_inputs(tmp_path: pathlib.Path):
    """Truncated or corrupted .fastq.gz, .fa.gz, plain FASTQ, and .bam inputs MUST fail non-zero with no partial output."""
    rng = random.Random(1111)
    c1 = rand_dna(rng, 20000)
    c2 = rand_dna(rng, 20000)
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chr1\n{c1}\n>chr2\n{c2}\n", encoding="utf-8")

    # Build a multi-read FASTQ (~30 reads) so gzip streams have substantial deflate blocks
    fq_lines = []
    for i in range(30):
        s = 500 + i * 500
        seq = mutate(rng, c1[s : s + 600], sub_rate=0.01, indel_rate=0.002)
        fq_lines.append(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    fq_plain = tmp_path / "reads.fq"
    fq_text = "".join(fq_lines)
    fq_plain.write_text(fq_text, encoding="utf-8")
    fq_bytes = fq_text.encode("utf-8")

    # Produce a valid BGZF BAM via stadia itself to serve as valid uBAM/BAM input
    valid_bam = tmp_path / "valid_in.bam"
    stadia.align(ref_fa, fq_plain, output=valid_bam, threads=2)
    valid_bam_bytes = valid_bam.read_bytes()
    assert len(valid_bam_bytes) > 100

    bin_p = str(stadia.binary_path())

    def assert_fails_cleanly(cmd: list[str], out_path: pathlib.Path, label: str) -> None:
        assert not out_path.exists()
        pr = subprocess.run(cmd, capture_output=True, text=True)
        assert pr.returncode != 0, f"{label}: expected non-zero exit, got rc=0!"
        assert "Error:" in pr.stderr, f"{label}: expected diagnostic on stderr, got {pr.stderr!r}"
        assert not out_path.exists(), f"{label}: partial output {out_path} was left behind!"
        bai = pathlib.Path(f"{out_path}.bai")
        assert not bai.exists(), f"{label}: partial BAI {bai} was left behind!"

    # Case 1: Truncated .fastq.gz (cut in half mid-stream AND truncated in 8-byte trailer)
    fq_gz = gzip.compress(fq_bytes)
    trunc_half = tmp_path / "trunc_half.fq.gz"
    trunc_half.write_bytes(fq_gz[: len(fq_gz) // 2])
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(trunc_half), "-o", str(tmp_path / "o1a.bam"), "-t", "2"], tmp_path / "o1a.bam", "1a_trunc_half_fqgz")

    trunc_trailer = tmp_path / "trunc_trailer.fq.gz"
    trunc_trailer.write_bytes(fq_gz[:-4])
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(trunc_trailer), "-o", str(tmp_path / "o1b.bam"), "-t", "2"], tmp_path / "o1b.bam", "1b_trunc_trailer_fqgz")

    # Case 2: Mid-file corrupted .fastq.gz (40 zeroed bytes) + multi-member corrupted header boundary + trailing garbage
    corrupt40 = bytearray(fq_gz)
    mid = len(corrupt40) // 2
    corrupt40[mid : mid + 40] = b"\x00" * 40
    corrupt40_p = tmp_path / "corrupt40.fq.gz"
    corrupt40_p.write_bytes(bytes(corrupt40))
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(corrupt40_p), "-o", str(tmp_path / "o2a.bam"), "-t", "2"], tmp_path / "o2a.bam", "2a_corrupt40_fqgz")

    split_at = len(fq_bytes) // 2
    m1 = gzip.compress(fq_bytes[:split_at])
    m2 = gzip.compress(fq_bytes[split_at:])
    mm_bad = bytearray(m1 + m2)
    mm_bad[len(m1) : len(m1) + 40] = b"\x00" * 40
    mm_bad_p = tmp_path / "multimem_bad_hdr.fq.gz"
    mm_bad_p.write_bytes(bytes(mm_bad))
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(mm_bad_p), "-o", str(tmp_path / "o2b.bam"), "-t", "2"], tmp_path / "o2b.bam", "2b_multimem_bad_hdr")

    trail_p = tmp_path / "trailing_garbage.fq.gz"
    trail_p.write_bytes(m1 + b"NOT_GZIP_TRAILING_GARBAGE_BYTES")
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(trail_p), "-o", str(tmp_path / "o2c.bam"), "-t", "2"], tmp_path / "o2c.bam", "2c_trailing_garbage")

    # Case 3: Truncated .fa.gz reference (both stadia index and stadia align)
    ref_gz_bytes = gzip.compress(ref_fa.read_bytes())
    trunc_ref_gz = tmp_path / "trunc_ref.fa.gz"
    trunc_ref_gz.write_bytes(ref_gz_bytes[: len(ref_gz_bytes) // 2])
    assert_fails_cleanly([bin_p, "index", str(trunc_ref_gz), "-o", str(tmp_path / "o3a.sti"), "-t", "2"], tmp_path / "o3a.sti", "3a_trunc_fagz_index")
    assert_fails_cleanly([bin_p, "align", str(trunc_ref_gz), str(fq_plain), "-o", str(tmp_path / "o3b.bam"), "-t", "2"], tmp_path / "o3b.bam", "3b_trunc_fagz_align")

    # Case 4: Truncated plain FASTQ (missing '+' separator AND QUAL shorter than SEQ)
    lines4 = fq_text.splitlines(keepends=True)
    no_plus = tmp_path / "trunc_no_plus.fq"
    no_plus.write_text("".join(lines4[:6]), encoding="utf-8")
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(no_plus), "-o", str(tmp_path / "o4a.bam"), "-t", "2"], tmp_path / "o4a.bam", "4a_trunc_no_plus_fq")

    short_qual = tmp_path / "trunc_short_qual.fq"
    short_qual.write_text("".join(lines4[:7]) + lines4[7][: len(lines4[7]) // 2], encoding="utf-8")
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(short_qual), "-o", str(tmp_path / "o4b.bam"), "-t", "2"], tmp_path / "o4b.bam", "4b_trunc_short_qual_fq")

    # Case 5: Truncated / corrupted .bam input (half-cut, 40 zeroed bytes, AND missing 28-byte BGZF EOF marker!)
    trunc_bam = tmp_path / "trunc_in.bam"
    trunc_bam.write_bytes(valid_bam_bytes[: len(valid_bam_bytes) // 2])
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(trunc_bam), "-o", str(tmp_path / "o5a.bam"), "-t", "2"], tmp_path / "o5a.bam", "5a_trunc_bam")

    corrupt_bam = bytearray(valid_bam_bytes)
    bmid = len(corrupt_bam) // 2
    corrupt_bam[bmid : bmid + 40] = b"\x00" * 40
    corrupt_bam_p = tmp_path / "corrupt_in.bam"
    corrupt_bam_p.write_bytes(bytes(corrupt_bam))
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(corrupt_bam_p), "-o", str(tmp_path / "o5b.bam"), "-t", "2"], tmp_path / "o5b.bam", "5b_corrupt_bam")

    no_eof_bam = tmp_path / "no_bgzf_eof.bam"
    no_eof_bam.write_bytes(valid_bam_bytes[:-28])
    assert_fails_cleanly([bin_p, "align", str(ref_fa), str(no_eof_bam), "-o", str(tmp_path / "o5c.bam"), "-t", "2"], tmp_path / "o5c.bam", "5c_missing_bgzf_eof")

    # Safe cleanup: pre-existing output file MUST NOT be deleted when input fails
    keep_bam = tmp_path / "preexisting.bam"
    keep_bam.write_bytes(b"PREEXISTING_SENTINEL")
    pr_keep = subprocess.run([bin_p, "align", str(ref_fa), str(trunc_half), "-o", str(keep_bam), "-t", "2"], capture_output=True, text=True)
    assert pr_keep.returncode != 0
    assert keep_bam.read_bytes() == b"PREEXISTING_SENTINEL"

    # Positive sanity: valid multi-member .fq.gz, valid .fa.gz, and valid BGZF .bam MUST succeed
    valid_mm = tmp_path / "valid_mm.fq.gz"
    valid_mm.write_bytes(m1 + m2)
    valid_ref_gz = tmp_path / "valid_ref.fa.gz"
    valid_ref_gz.write_bytes(ref_gz_bytes)
    ok_bam = tmp_path / "ok_mm.bam"
    stadia.align(valid_ref_gz, valid_mm, output=ok_bam, threads=2)
    assert ok_bam.exists() and (tmp_path / "ok_mm.bam.bai").exists()
    ok_re = tmp_path / "ok_re.bam"
    stadia.align(ref_fa, valid_bam, output=ok_re, threads=2)
    assert ok_re.exists() and (tmp_path / "ok_re.bam.bai").exists()

