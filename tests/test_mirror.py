"""A reference and its reverse complement are the same sequence: every read lies at the same place with the same MAPQ and score."""
from __future__ import annotations

import random
import re

import pytest
import stadia

OPS = re.compile(r"(\d+)([=XIDSHN])")
OTHER = str.maketrans("ACGTN", "TGCAN")


def back(s):
    return s.translate(OTHER)[::-1]


def changed(rng, s, rate, gaps=0.0):
    out = []
    i = 0
    while i < len(s):
        x = rng.random()
        if x < rate:
            out.append(rng.choice("ACGT".replace(s[i], "")))
        elif x < rate + gaps / 2:
            i += rng.choice([1, 1, 1, 2, 4])
            continue
        elif x < rate + gaps:
            out.append(s[i] + "".join(rng.choices("ACGT", k=rng.choice([1, 1, 2, 5]))))
        else:
            out.append(s[i])
        i += 1
    return "".join(out)


def genome(rng):
    """Six contigs with copies of 12 repeats, on both strands, short and long tandem repeats up to both ends, and N."""
    family = ["".join(rng.choices("ACGT", k=rng.randrange(300, 3000))) for _ in range(12)]
    contigs = {}
    for c in range(6):
        parts = []
        for _ in range(120):
            kind = rng.random()
            if kind < 0.45:
                s = changed(rng, rng.choice(family), rng.choice([0.0, 0.01, 0.1]), 0.002)
                parts.append(back(s) if rng.random() < 0.5 else s)
            elif kind < 0.75:
                unit = "".join(rng.choices("ACGT", k=rng.choice([1, 2, 3, 4, 5, 31, 171])))
                parts.append(changed(rng, unit * rng.randrange(8, 40), rng.choice([0.0, 0.03]), 0.003))
            elif kind < 0.77:
                parts.append("N" * rng.randrange(1, 300))
            parts.append("".join(rng.choices("ACGT", k=rng.randrange(20, 1200))))
        contigs[f"c{c}"] = "".join(parts)
    contigs["c1"] += "CA" * 60  # a repeat at the end of one contig, and the same at the start of the next
    contigs["c2"] = "CA" * 60 + contigs["c2"]
    return contigs


def aligned(path, length, mirrored):
    out = {}
    for line in path.read_text().splitlines():
        if line[0] == "@":
            continue
        f = line.split("\t")
        flag, at = int(f[1]), int(f[3]) - 1
        if flag & 4:
            place = ("*",)
        else:
            end = at + sum(int(n) for n, op in OPS.findall(f[5]) if op in "=XD")
            strand = bool(flag & 16)
            if mirrored:
                at, end, strand = length[f[2]] - end, length[f[2]] - at, not strand
            tags = {x[:2]: x[5:] for x in f[11:]}
            place = (f[2], at, end, strand, int(f[4]), tags["AS"], tags["NM"], bool(flag & 0x800))
        out.setdefault((f[0], flag & 0xC0), []).append(place)
    return {k: sorted(v) for k, v in out.items()}


def leftmost(path, contigs):
    """No insertion or deletion between matches could stand one base further left, and NM counts all differences."""
    n = 0
    for line in path.read_text().splitlines():
        f = line.split("\t")
        if line[0] == "@" or int(f[1]) & 4:
            continue
        ref, seq, o, q = contigs[f[2]], f[9], int(f[3]) - 1, 0
        ops = [(int(a), b) for a, b in OPS.findall(f[5])]
        nm = next(int(t[5:]) for t in f[11:] if t[:3] == "NM:")
        assert nm == sum(k for k, op in ops if op in "XID"), line[:300]
        for i, (k, op) in enumerate(ops):
            if op in "ID" and 0 < i < len(ops) - 1 and ops[i - 1][1] == "=" and ops[i - 1][0] > 1 and ops[i + 1][1] == "=":
                n += 1
                moves = ref[o - 1] == ref[o + k - 1] if op == "D" else seq[q - 1] == seq[q + k - 1]
                assert not moves, line[:300]
            if op in "=XD":
                o += k
            if op in "=XIS":
                q += k
    return n


@pytest.mark.parametrize("seed", [5, 16])  # reads at N, at the ends of contigs, and with gaps in each other's way
def test_mirror(tmp_path, seed):
    rng = random.Random(seed)
    contigs = genome(rng)
    length = {k: len(s) for k, s in contigs.items()}
    (tmp_path / "f.fa").write_text("".join(f">{k}\n{s}\n" for k, s in contigs.items()))
    (tmp_path / "r.fa").write_text("".join(f">{k}\n{back(s)}\n" for k, s in contigs.items()))

    def piece(n):
        s = contigs[rng.choice(list(contigs))]
        a = rng.randrange(len(s) - n)
        return s[a : a + n]

    def quality(n):
        return "".join(chr(33 + rng.choice([12, 23, 37, 37, 37])) for _ in range(n))

    reads = {name: [] for name in ("1", "2", "long")}
    for i in range(6000):
        s = piece(rng.randrange(250, 500))
        s = back(s) if rng.random() < 0.5 else s
        for name, x in (("1", s[:150]), ("2", back(s)[:150])):
            x = changed(rng, x, 0.01, 0.004)
            reads[name].append(f"@p{i}\n{x}\n+\n{quality(len(x))}\n")
    for i in range(3000):
        x = changed(rng, piece(rng.randrange(1000, 12000)), rng.choice([0.002, 0.01, 0.04]), rng.choice([0.002, 0.01, 0.04]))
        x = back(x) if rng.random() < 0.5 else x
        reads["long"].append(f"@l{i}\n{x}\n+\n{quality(len(x))}\n")
    for name, x in reads.items():
        (tmp_path / f"{name}.fq").write_text("".join(x))
    gaps = 0
    for files in (("1",), ("1", "2"), ("long",)):
        got = []
        for ref in "fr":
            out = tmp_path / f"{ref}.sam"
            stadia.align(tmp_path / f"{ref}.fa", *(tmp_path / f"{n}.fq" for n in files), output=out, threads=4)
            got.append(aligned(out, length, ref == "r"))
            gaps += leftmost(out, contigs if ref == "f" else {k: back(s) for k, s in contigs.items()})
        different = [k for k, v in got[0].items() if got[1][k] != v]
        print("different", len(different), "of", len(got[0]))
        assert not different, [(k, got[0][k], got[1][k]) for k in different[:5]]
    assert gaps > 1000


def test_differences_are_counted(tmp_path):
    """NM is the number of differences in the CIGAR, also where a gap finds a better place as the record is written."""
    rng = random.Random(5)
    s = "".join(rng.choices("ACGT", k=3000))
    unit = "".join(rng.choices("ACGT", k=5))
    for _ in range(20):
        s += changed(rng, unit * 800, 0.1, 0.01) + "".join(rng.choices("ACGT", k=1500))
    (tmp_path / "z.fa").write_text(f">a\n{s}\n>b\n{back(s[:len(s) // 2])}\n")
    with open(tmp_path / "z.fq", "w") as f:
        for i in range(4000):
            a = rng.randrange(len(s) - 8000)
            r = changed(rng, s[a : a + rng.randrange(1000, 3000)], 0.08, 0.08)
            f.write(f"@{i}\n{back(r) if i % 2 else r}\n+\n{''.join(chr(33 + rng.choice([4, 8, 12, 20])) for _ in r)}\n")
    stadia.align(tmp_path / "z.fa", tmp_path / "z.fq", output=tmp_path / "z.sam", threads=4)
    wrong = n = 0
    for line in (tmp_path / "z.sam").read_text().splitlines():
        f = line.split("\t")
        if line[0] != "@" and not int(f[1]) & 4:
            n += 1
            wrong += next(int(t[5:]) for t in f[11:] if t[:3] == "NM:") != sum(int(k) for k, op in OPS.findall(f[5]) if op in "XID")
    assert n > 3000 and not wrong, (wrong, n)


def test_the_read_before_does_not_matter(tmp_path):
    """Nothing that a thread has kept from one read changes the next one."""
    rng = random.Random(9)
    contigs = genome(rng)
    (tmp_path / "z.fa").write_text("".join(f">{n}\n{s}\n" for n, s in contigs.items()))
    reads = []
    for i in range(6000):
        s = rng.choice(list(contigs.values()))
        a = rng.randrange(max(1, len(s) - 9000))
        two = s[a : a + rng.randrange(500, 9000)]
        if i % 3 == 0:  # with other sequence in the place of a part of it, or behind a large gap
            k = rng.randrange(len(two))
            two = two[:k] + "".join(rng.choices("ACGT", k=rng.randrange(0, 800))) + two[k + rng.randrange(0, 800) :]
        r, qual = "", ""
        while two:  # bursts of errors that the qualities announce
            bad = rng.random() < 0.3
            n = rng.randrange(50, 600) if bad else rng.randrange(200, 3000)
            s = changed(rng, two[:n], *((0.2, 0.25) if bad else rng.choice([(0.001, 0.001), (0.02, 0.02)])))
            r, qual, two = r + s, qual + "".join(chr(33 + rng.choice([2, 3, 5] if bad else [12, 20, 30])) for _ in s), two[n:]
        reads.append(f"@{i}\n{r or 'A'}\n+\n{qual or 'I'}\n")
    seen = []
    for turn in range(2):
        (tmp_path / "z.fq").write_text("".join(reads))
        stadia.align(tmp_path / "z.fa", tmp_path / "z.fq", output=tmp_path / "z.sam", threads=1)
        seen.append(sorted(l for l in (tmp_path / "z.sam").read_text().splitlines() if l[0] != "@"))
        rng.shuffle(reads)
    different = {l.split("\t")[0] for l in set(seen[0]) ^ set(seen[1])}
    assert not different, sorted(different)[:10]
