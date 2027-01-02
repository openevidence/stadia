"""MAPQ in a sorted BAM file. Once all reads are aligned, those of a place tell together which of them belong there. SAM and PAF
are written while reads come in, and hold what each read tells alone. Nothing else differs."""
from __future__ import annotations

import gzip
import pathlib
import random
import re
import struct

import pytest
import stadia


def dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def other(rng: random.Random, s: str, rate: float) -> str:
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in s)


def bam(path: pathlib.Path) -> list[list[str]]:
    """The records of a BAM file as fields of SAM."""
    b = gzip.decompress(path.read_bytes())
    at = 12 + struct.unpack_from("<I", b, 4)[0]
    names = []
    for _ in range(struct.unpack_from("<I", b, at - 4)[0]):
        n = struct.unpack_from("<I", b, at)[0]
        names.append(b[at + 4 : at + 3 + n].decode())
        at += 8 + n
    out = []
    while at < len(b):
        size, ref, pos, l_name, mapq, _, ops, flag, n, nref, npos, tlen = struct.unpack_from("<IiiBBHHHiiii", b, at)
        end = at + 4 + size
        at += 36
        name = b[at : at + l_name - 1].decode()
        at += l_name
        cigar = struct.unpack_from(f"<{ops}I", b, at)
        at += 4 * ops
        seq = "".join("=ACMGRSVTWYHKDBN"[x >> 4] + "=ACMGRSVTWYHKDBN"[x & 15] for x in b[at : at + (n + 1) // 2])[:n]
        at += (n + 1) // 2
        qual = "".join(chr(33 + x) for x in b[at : at + n])
        at += n
        tags = []
        while at < end:
            k, t = b[at : at + 2].decode(), chr(b[at + 2])
            at += 3
            if t == "Z":
                z = b.index(b"\0", at)
                tags.append(f"{k}:Z:{b[at:z].decode()}")
                at = z + 1
            else:
                assert t in "if"
                tags.append(f"{k}:{t}:{struct.unpack_from('<' + t, b, at)[0]}")
                at += 4
        assert at == end
        text = "".join(f"{v >> 4}{'MIDNSHP=X'[v & 15]}" for v in cigar) or "*"
        place = names[ref] if ref >= 0 else "*"
        out.append([name, str(flag), place, str(pos + 1), str(mapq), text, "*" if nref < 0 else "=" if nref == ref else names[nref], str(npos + 1), str(tlen), seq or "*", qual or "*", *tags])
    return out


def align(d: pathlib.Path, *reads: str) -> tuple[list[list[str]], list[list[str]]]:
    stadia.align(d / "r.fa", *(d / x for x in reads), output=d / "o.sam", threads=3)
    stadia.align(d / "r.fa", *(d / x for x in reads), output=d / "o.bam", threads=4)
    return [x.split("\t") for x in (d / "o.sam").read_text().splitlines() if x[0] != "@"], bam(d / "o.bam")


def without_mapq(x: list[str]) -> tuple[str, ...]:
    """A record without what repeats MAPQ, or is rounded in text."""
    tags = [re.sub(r",\d+,(\d+;)", r",,\1", t) for t in x[11:] if t[:2] not in ("MQ", "zp")]
    return (*x[:4], *x[5:11], *tags)


def check(sam: list[list[str]], bam: list[list[str]]) -> None:
    """The same records, and tags that say of other records what these say."""
    assert sorted(map(without_mapq, sam)) == sorted(map(without_mapq, bam))
    parts: dict[str, list[list[str]]] = {}
    for x in bam:
        parts.setdefault(x[0], []).append(x)
    for v in parts.values():
        for x in v:
            read = int(x[1]) & 0xC0
            for t in x[11:]:
                if t[:2] == "SA":
                    for y in t[5:-1].split(";"):
                        ref, pos, strand, cigar, q, _ = y.split(",")
                        (z,) = [z for z in v if int(z[1]) & 0xC0 == read and z[2:4] == [ref, pos] and z[5] == cigar and "+-"[int(z[1]) >> 4 & 1] == strand]
                        assert z[4] == q, (x[:6], z[:6])
                if t[:2] == "MQ":
                    (z,) = [z for z in v if int(z[1]) & 0xC0 != read and not int(z[1]) & 0x900]
                    assert z[4] == t[5:], (x[:6], z[:6])


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    """A reference with two copies of a segment, 2 % apart; a sample with two haplotypes of it, and with a third copy elsewhere."""
    d = tmp_path_factory.mktemp("look")
    rng = random.Random(4)
    copy = dna(rng, 30000)
    ref = dna(rng, 90000) + copy + dna(rng, 90000) + other(rng, copy, 0.02) + dna(rng, 90000)
    (d / "r.fa").write_text(f">c\n{ref}\n")
    third = other(rng, copy, 0.008)
    third = dna(rng, 15000) + third[:14000] + rc(third[14000:17000]) + third[17000:] + dna(rng, 15000)  # with an inversion: split reads
    return d, {"one": other(rng, ref, 0.0008), "two": other(rng, ref, 0.0008), "third": third}


def draw(rng: random.Random, sample: dict[str, str], depth: float, n: int, apart: int = 0) -> list[tuple[str, str, str]]:
    out = []
    for name, s in sample.items():
        for i in range(int(len(s) * depth / (2 * n if apart else n))):
            p = rng.randrange(len(s) - max(n, apart))
            x = s[p : p + max(n, apart)]
            if rng.random() < 0.5:
                x = rc(x)
            out.append((f"{name}:{i}", other(rng, x[:n], 0.001), other(rng, rc(x)[:n], 0.001)))
    rng.shuffle(out)
    return out


@pytest.mark.parametrize("paired", [False, True])
def test_a_copy_that_the_reference_lacks(sample, paired):
    d, hap = sample
    reads = draw(random.Random(7), hap, 15, *((150, 400) if paired else (8000,)))
    for k, f in enumerate(("1.fq", "2.fq")):
        (d / f).write_text("".join(f"@{x[0]}\n{x[1 + k]}\n+\n{'I' * len(x[1 + k])}\n" for x in reads))
    alone, together = align(d, "1.fq", *(["2.fq"] if paired else []))
    check(alone, together)
    q = [{}, {}]
    for k, v in enumerate((alone, together)):
        for x in v:
            if not int(x[1]) & 0x904 and 90000 < int(x[3]) < 112000:  # within the first copy
                q[k].setdefault(x[0].split(":")[0], []).append(int(x[4]))
    low = lambda v, most: sum(x <= most for x in v) / len(v)
    # Short reads show one difference each, or none, and hardly tell the haplotypes apart, and how many reads show a variant is
    # left to the caller, who sees them whole: then most keep what they have.
    assert low(q[0]["third"], 19) < 0.1 and low(q[1]["third"], 1) > (0.15 if paired else 0.9)
    assert all(low(q[1][x], 19) <= low(q[0][x], 19) + (0.05 if paired else 0.02) for x in ("one", "two"))


def test_low_depth_tells_nothing(sample):
    d, hap = sample
    (d / "few.fq").write_text("".join(f"@{x[0]}\n{x[1]}\n+\n{'I' * len(x[1])}\n" for x in draw(random.Random(8), hap, 0.8, 8000)))
    alone, together = align(d, "few.fq")
    check(alone, together)
    assert sorted((*x[:4], x[4]) for x in alone) == sorted((*x[:4], x[4]) for x in together)


def strange(rng: random.Random, s: str, rate: float) -> str:
    """Another old haplotype of a sequence: other bases, and now and then a gap."""
    out, i = [], 0
    while i < len(s):
        x = rng.random()
        if x < 0.002:
            out.append(dna(rng, rng.randrange(1, 12)))
        elif x < 0.004:
            i += rng.randrange(1, 12)
            continue
        out.append(rng.choice("ACGT".replace(s[i], "")) if rng.random() < rate else s[i])
        i += 1
    return "".join(out)


def test_far_from_the_reference(tmp_path):
    # Haplotypes that differ from the reference at every tenth base, and nothing in the reference is closer. At the first place
    # it is one of the two that belong there; at the second place it is a third one, from sequence that the reference lacks.
    rng = random.Random(5)
    ref = dna(rng, 300000)
    (tmp_path / "r.fa").write_text(f">c\n{ref}\n")
    a, b = slice(80000, 105000), slice(200000, 225000)
    old = ref[: a.start] + strange(rng, ref[a], 0.1) + ref[a.stop :]
    hap = {"one": other(rng, ref, 0.0008), "two": other(rng, old, 0.0008), "third": dna(rng, 15000) + strange(rng, ref[b], 0.1) + dna(rng, 15000)}
    reads = draw(random.Random(6), hap, 15, 9000)
    (tmp_path / "1.fq").write_text("".join(f"@{x[0]}\n{x[1]}\n+\n{'I' * len(x[1])}\n" for x in reads))
    alone, together = align(tmp_path, "1.fq")
    check(alone, together)
    where = {"old": (a.start, a.stop), "third": (b.start, b.stop)}
    q = {k: [int(x[4]) for x in together if not int(x[1]) & 0x904 and x[0].split(":")[0] == ("two" if k == "old" else k) and lo - 2000 < int(x[3]) < hi - 5000] for k, (lo, hi) in where.items()}
    assert sum(x >= 20 for x in q["old"]) > 0.9 * len(q["old"]) > 10
    assert sum(x <= 1 for x in q["third"]) > 0.8 * len(q["third"]) > 10
