"""Reads at every kind of edge: genomes that begin and end with N, contigs of a few bases, reads that hang over."""
from __future__ import annotations

import random
import re
import subprocess

import pytest
import stadia


def dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def noisy(rng: random.Random, s: str, rate: float) -> str:
    return "".join(rng.choice(["", c + rng.choice("ACGT"), rng.choice("ACGT")]) if rng.random() < rate else c for c in s)


def check(tmp_path, contigs: dict[str, str], reads: list[tuple[str, str]], pairs: bool = False) -> dict[str, list[list[str]]]:
    """Aligns; every record has to stay within its contig, account for its whole read, and have its differences right."""
    (tmp_path / "r.fa").write_text("".join(f">{n}\n{s}\n" for n, s in contigs.items()))
    args = ["q.fq"]
    fq = [f"@{n}\n{s}\n+\n{chr(33 + 20 + i % 70) * len(s)}\n" for i, (n, s) in enumerate(reads)]  # qualities up to 89
    (tmp_path / "q.fq").write_text("".join(fq))
    if pairs:
        (tmp_path / "m.fq").write_text("".join(f"@{n}\n{rc(s)}\n+\n{'I' * len(s)}\n" for n, s in reads))
        args.append("m.fq")
    r = subprocess.run([str(stadia.binary_path()), "align", "r.fa", *args, "-o", "-", "-t", "2"], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, f"exit {r.returncode}\n{r.stderr[-3000:]}"
    out: dict[str, list[list[str]]] = {n: [] for n, _ in reads}
    for x in (l.split("\t") for l in r.stdout.splitlines() if l[0] != "@"):
        out[x[0]].append(x)
        if x[5] == "*":
            continue
        ops = [(int(n), c) for n, c in re.findall(r"(\d+)([=XIDSH])", x[5])]
        q = sum(n for n, c in ops if c in "=XIS")
        t = sum(n for n, c in ops if c in "=XD")
        at = int(x[3]) - 1
        ref = contigs[x[2]].upper()
        assert q == len(x[9]) and at >= 0 and at + t <= len(ref), x[:6]
        assert any(c in "=X" for _, c in ops), x[:6]
        i = 0
        for n, c in ops:
            if c in "=X":
                for a, b in zip(x[9][i : i + n], ref[at : at + n]):
                    assert (a == b and a != "N") == (c == "="), x[:6]
            i += n if c in "=XIS" else 0
            at += n if c in "=XD" else 0
    assert all(out.values()), "a read has no record"
    return out


@pytest.mark.parametrize("tail", [1, 100, 16384, 110000])
@pytest.mark.parametrize("head", [0, 60000])
def test_the_last_contig_ends_in_N(tmp_path, head, tail):
    # Unknown bases end chr20, chrX, chrY and others of GRCh38: reads that hang over the last known base look into them.
    rng = random.Random(tail + head)
    s = dna(rng, 60000)
    n = 200
    reads = [(f"{w}{i}", f(d + noisy(rng, e, 0.05))) for i in range(n) for w, e, f, d in
             [("end", s[-rng.randrange(40, 400) :], str, ""), ("END", s[-rng.randrange(40, 400) :], rc, "")]]
    reads = [(k, v + dna(rng, 60) if k.startswith("end") else dna(rng, 60) + v) for k, v in reads]
    reads += [(f"all{i}", dna(rng, 300) + s + dna(rng, 300)) for i in range(2)]
    check(tmp_path, {"c": "N" * head + s + "N" * tail}, reads)


@pytest.mark.parametrize("seed", range(6))
def test_random_edges(tmp_path, seed):
    rng = random.Random(seed)
    contigs, known = {}, []
    for c in range(rng.randrange(1, 9)):
        s = ""
        for _ in range(rng.randrange(1, 5)):
            s += "N" * rng.choice([0, 0, 1, 5, 40, 300, 20000])
            piece = rng.choice([dna(rng, rng.choice([1, 9, 30, 200, 5000, 30000])), dna(rng, rng.randrange(1, 40)) * rng.randrange(1, 60)])
            if known and rng.random() < 0.4:
                piece = noisy(rng, rng.choice(known), rng.choice([0, 0.01, 0.1]))[:30000]
            s += piece
            known.append(piece or "A")
        contigs[f"c{c}"] = s + "N" * rng.choice([0, 1, 50, 20000])
    text = list(contigs.values())
    reads = []
    for i in range(400):
        c = rng.choice(text)
        n = rng.choice([1, 8, 17, 25, 40, 60, 150, 1000, 9000])
        p = rng.choice([0, len(c) - n, rng.randrange(-n, len(c) + 1)])  # at the start, at the end, anywhere
        s = noisy(rng, c[max(0, p) : max(0, p + n)], rng.choice([0, 0.01, 0.1, 0.25]))
        s = dna(rng, rng.choice([0, 0, 5, 80])) + s + dna(rng, rng.choice([0, 0, 5, 80])) or "A"
        if rng.random() < 0.15:
            s += noisy(rng, rng.choice(text)[:3000], 0.02)
        reads.append((f"r{i}", rc(s) if rng.random() < 0.5 else s))
    check(tmp_path, contigs, reads)
    check(tmp_path, contigs, [(n, s[:250]) for n, s in reads], pairs=True)


@pytest.mark.parametrize("seed", [7, 8, 26])
def test_arrays_that_the_reference_lacks(tmp_path, seed):
    # Copies of a satellite that differ from each other as much as from those of the reference. What is left of such a place once
    # its ends are given up may be nothing; the read is shown there all the same.
    rng = random.Random(seed)

    def array(n: int, rate: float, gaps: float) -> str:
        out, i = [], 0
        while len(out) < n:
            x = rng.random()
            if x < gaps:
                i += rng.randrange(-8, 12)
            out.append(rng.choice("ACGT") if gaps < x < gaps + rate else "AATGG"[i % 5])
            i += 1
        return "".join(out)

    genome = dna(rng, 30000) + array(25000, rng.choice([0.05, 0.1, 0.15]), 0.02) + dna(rng, 20000)
    reads = [(f"g{i}", genome[p : p + 10000]) for i, p in enumerate(rng.choices(range(len(genome) - 10000), k=100))]  # how different a sample is
    reads += [(f"r{i}", array(rng.randrange(5000, 15000), rng.choice([0.1, 0.15, 0.2, 0.25]), rng.choice([0.01, 0.02, 0.06]))) for i in range(100)]
    check(tmp_path, {"c": genome}, reads)
