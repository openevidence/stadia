"""The same reads give the same alignments however they are stored, split up or sorted."""
from __future__ import annotations

import gzip
import pathlib
import random
import struct
import subprocess
import zlib

import pytest
import stadia

BGZF_END = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def bgzf(data: bytes, rng: random.Random) -> bytes:
    out, i = [], 0
    while i < len(data):
        n = rng.choice([1, 77, 5000, 60000, 65280])
        part = data[i : i + n]
        c = zlib.compressobj(1, zlib.DEFLATED, -15)
        z = c.compress(part) + c.flush()
        if len(z) > 65000:
            part = data[i : i + 5000]
            c = zlib.compressobj(1, zlib.DEFLATED, -15)
            z = c.compress(part) + c.flush()
        i += len(part)
        out.append(b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(z) + 25) + z + struct.pack("<II", zlib.crc32(part), len(part)))
    return b"".join(out) + BGZF_END


def ubam(reads: list[tuple[str, str, str]], tags: bytes = b"") -> bytes:
    code = {c: i for i, c in enumerate("=ACMGRSVTWYHKDBN")}
    text = b"@HD\tVN:1.6\n@RG\tID:lib7\tSM:s\n"
    out = [b"BAM\1" + struct.pack("<I", len(text)) + text + struct.pack("<I", 0)]
    for name, s, q in reads:
        nib = [code[c] for c in s] + [0]
        seq = bytes(nib[i] << 4 | nib[i + 1] for i in range(0, len(s), 2))
        body = struct.pack("<iiBBHHHiiii", -1, -1, len(name) + 1, 0, 4680, 0, 4, len(s), -1, -1, 0) + name.encode() + b"\0" + seq + bytes(ord(c) - 33 for c in q) + tags
        out.append(struct.pack("<I", len(body)) + body)
    return b"".join(out)


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("formats")
    rng = random.Random(1)
    chrom = dna(rng, 300000)
    (d / "ref.fa").write_text(">a one\n" + "\n".join(chrom[i : i + 61] for i in range(0, len(chrom), 61)) + "\n>b\n" + dna(rng, 5000) + "\n")
    reads = []
    for i in range(700):
        n = int(rng.choice([60, 150, 151, 1000, 9000, 40000]) * rng.uniform(0.9, 1.1))
        p = rng.randrange(0, len(chrom) - n)
        s = list(chrom[p : p + n])
        for _ in range(n // 200):
            s[rng.randrange(n)] = rng.choice("ACGTN")
        t = "".join(s)
        reads.append((f"r{i}", rc(t) if i & 1 else t, "".join(chr(33 + rng.randrange(2, 60)) for _ in t)))
    return d, chrom, reads


def sam(d: pathlib.Path, reads: pathlib.Path, *more: str, ref: str = "ref.fa", threads: int = 3) -> list[str]:
    p = subprocess.run([str(stadia.binary_path()), "align", str(d / ref), str(reads), *more, "-o", "-", "-t", str(threads)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return [x for x in p.stdout.splitlines() if not x.startswith("@")]


def test_every_format_gives_the_same_records(data):
    d, _, reads = data
    rng = random.Random(2)
    fq = "".join(f"@{n} extra words\n{s}\n+\n{q}\n" for n, s, q in reads).encode()
    crlf = fq.replace(b"\n", b"\r\n")
    many = "".join(f"@{n}\n" + "\n".join(s[i : i + 70] for i in range(0, len(s), 70)) + "\n+\n" + "\n".join(q[i : i + 70] for i in range(0, len(q), 70)) + "\n" for n, s, q in reads).encode()
    (d / "a.fq").write_bytes(fq)
    want = sam(d, d / "a.fq")
    assert len({x.split("\t")[0] for x in want}) == len(reads)
    forms = {"noend.fq": fq[:-1], "crlf.fq": crlf, "lines.fq": many, "a.fq.gz": gzip.compress(fq, 1), "two.fq.gz": gzip.compress(fq[: len(fq) // 2], 1) + gzip.compress(fq[len(fq) // 2 :], 1),
             "a.fq.bgz": bgzf(fq, rng), "a.bam": bgzf(ubam(reads), rng), "raw.bam": ubam(reads)}
    for name, b in forms.items():
        (d / name).write_bytes(b)
        assert sam(d, d / name, threads=rng.randrange(1, 6)) == want, name
    with open(d / "a.bam", "rb") as f:
        p = subprocess.run([str(stadia.binary_path()), "align", str(d / "ref.fa"), "-", "-o", "-", "-t", "2"], stdin=f, capture_output=True, text=True, check=True)
    assert [x for x in p.stdout.splitlines() if x[0] != "@"] == want
    assert "@RG\tID:lib7\tSM:s" in p.stdout


def test_reference_forms(data):
    d, _, reads = data
    (d / "a.fq").write_text("".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in reads))
    want = sam(d, d / "a.fq")
    fa = (d / "ref.fa").read_bytes()
    (d / "ref.fa.gz").write_bytes(gzip.compress(fa))
    (d / "ref2.fa.gz").write_bytes(bgzf(fa, random.Random(3)))
    (d / "ref3.fa").write_bytes(fa.replace(b"\n", b"\r\n").lower().replace(b">a one", b">a") + b"\n\n")
    subprocess.run([str(stadia.binary_path()), "index", str(d / "ref.fa"), "-o", str(d / "x.sti"), "-t", "2"], check=True)
    subprocess.run([str(stadia.binary_path()), "index", str(d / "ref2.fa.gz"), "-o", str(d / "y.sti"), "-t", "5"], check=True)
    assert (d / "x.sti").read_bytes() == (d / "y.sti").read_bytes()
    for r in ("ref.fa.gz", "ref2.fa.gz", "ref3.fa", "x.sti"):
        assert sam(d, d / "a.fq", ref=r) == want, r
    old = (d / "x.sti").read_bytes()  # an index of 0.2 has the same form, but another table of tandem repeats
    (d / "old.sti").write_bytes(old[:6] + b"\2" + old[7:])
    p = subprocess.run([str(stadia.binary_path()), "align", str(d / "old.sti"), str(d / "a.fq"), "-o", str(d / "old.sam")], capture_output=True, text=True)
    assert p.returncode and "build it again" in p.stderr


def test_damaged_input_is_refused(data):
    d, _, reads = data
    good = bgzf(ubam(reads), random.Random(4))
    fq = "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in reads).encode()
    bad = {"cut.bam": good[: len(good) // 2], "bit.bam": good[:200000] + bytes([good[200000] ^ 0x55]) + good[200001:], "cut.fq.gz": gzip.compress(fq)[:-3000],
           "cut.fq": fq[: len(fq) - 100], "word.fq": b"hello\n", "cutrec.bam": bgzf(ubam(reads)[:-7], random.Random(5))}
    for name, b in bad.items():
        (d / name).write_bytes(b)
        out = d / (name + ".out.bam")
        p = subprocess.run([str(stadia.binary_path()), "align", str(d / "ref.fa"), str(d / name), "-o", str(out), "-t", "3"], capture_output=True, text=True)
        assert p.returncode == 2 and not out.exists() and not list(d.glob(name + ".out.bam*")), (name, p.stderr)
    (d / "empty.fq").write_bytes(b"")
    assert sam(d, d / "empty.fq") == []


def test_methylation_tags_and_read_groups_are_kept(data):
    d, chrom, _ = data
    s = chrom[1000:3000]
    tags = b"MMZC+m,1,2;\0" + b"MLBC" + struct.pack("<I", 2) + bytes([7, 250]) + b"rqf" + struct.pack("<f", 0.5) + b"RGZlib7\0" + b"NMi" + struct.pack("<i", 99)
    split = rc(chrom[200000:202500]) + chrom[50000:51500]
    (d / "m.bam").write_bytes(bgzf(ubam([("m", rc(s), "I" * len(s)), ("t", split, "I" * len(split))], tags), random.Random(6)))
    r = [x.split("\t") for x in sam(d, d / "m.bam")]
    assert all("RG:Z:lib7" in x for x in r) and len(r) == 3
    for x in r:
        assert ("MM:Z:C+m,1,2;" in x and "ML:B:C,7,250" in x and "rq:f:0.5" in x) == (not int(x[1]) & 0x800)
        assert "NM:i:99" not in x
    over = sam(d, d / "m.bam", "-R", "@RG\\tID:new\\tSM:z")
    assert all(x.count("RG:Z:") == 1 and "RG:Z:new" in x for x in over)
