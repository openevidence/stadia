"""Reads that come from nowhere in the genome match somewhere by chance, on 20 to 30 bases. Such a match is never sure."""
from __future__ import annotations

import random
import subprocess

import pytest
import stadia


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    d = tmp_path_factory.mktemp("nowhere")
    rng = random.Random(1)
    genome = "".join(rng.choices("ACGT", k=20_000_000))
    (d / "ref.fa").write_text(">c\n" + genome + "\n")
    subprocess.run([str(stadia.binary_path()), "index", str(d / "ref.fa"), "-o", str(d / "r.sti"), "-t", "4"], check=True, capture_output=True)
    return d, genome


def rows(d, *q):
    r = subprocess.run([str(stadia.binary_path()), "align", str(d / "r.sti"), *map(str, q), "-o", "-", "-t", "4"], capture_output=True, text=True, check=True)
    return [l.split("\t") for l in r.stdout.splitlines() if l[0] != "@" and not int(l.split("\t")[1]) & 0x900]


@pytest.mark.parametrize("paired", [False, True])
def test_chance_matches(world, tmp_path, paired):
    d, genome = world
    rng = random.Random(2)
    files = [tmp_path / "1.fq", tmp_path / "2.fq"][: 1 + paired]
    planted = 0
    with_match = {}
    for f in files:
        with f.open("w") as h:
            for i in range(30000):
                s = "".join(rng.choices("ACGT", k=150))
                if i % 10 == 0:  # what chance does once in a while, made frequent: the longest matches that 10^6 reads would see
                    n, p = rng.choice([18, 19, 20, 21, 22, 23]), rng.randrange(1, len(genome) - 40)
                    other = lambda c: "ACGT"["ACGT".index(c) - 1]  # the match ends where it is meant to end
                    s = genome[p : p + n] + other(genome[p + n]) + s[n + 1 :] if i % 20 else s[: 149 - n] + other(genome[p - 1]) + genome[p : p + n]
                    planted += 1
                h.write(f"@r{i}\n{s}\n+\n{'I' * 150}\n")
    sure = [r[:6] for r in rows(d, *files) if not int(r[1]) & 4 and int(r[4]) >= 20]
    assert planted and not sure, (len(sure), sure[:4])


def test_real_reads_with_a_foreign_end_stay_sure(world, tmp_path):
    """A read that crosses into inserted sequence has a break as well, but enough bases to be believed."""
    d, genome = world
    rng = random.Random(3)
    q = tmp_path / "q.fq"
    with q.open("w") as h:
        for i in range(2000):
            n, p = rng.choice([40, 50, 75, 100, 130, 150]), rng.randrange(len(genome) - 200)
            h.write(f"@r{i}_{p}_{n}\n{genome[p : p + n] + ''.join(rng.choices('ACGT', k=150 - n))}\n+\n{'I' * 150}\n")
    R = rows(d, q)
    assert len(R) == 2000
    for r in R:
        _, p, n = r[0].split("_")
        assert not int(r[1]) & 4 and int(r[4]) >= 40 and abs(int(r[3]) - 1 - int(p)) <= 3, r[:6]


@pytest.mark.parametrize("name, genome", [("no bases", "N" * 5000), ("one base", "A" * 5000), ("a short repeat", "ACGT" * 1000), ("too short", "ACGTTGCA")])
def test_a_reference_without_seeds(tmp_path, name, genome):
    (tmp_path / "r.fa").write_text(f">c\n{genome}\n")
    rng = random.Random(2)
    q = ["".join(rng.choices("ACGT", k=k)) for k in (1, 20, 150, 5000)] + ["A" * 200, "ACGT" * 50]
    (tmp_path / "q.fq").write_text("".join(f"@{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(q)))
    r = subprocess.run([str(stadia.binary_path()), "align", str(tmp_path / "r.fa"), str(tmp_path / "q.fq"), "-o", "-"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    rows = [l.split("\t") for l in r.stdout.splitlines() if l[0] != "@"]
    assert [x[0] for x in rows] == list("012345") and not any(int(x[4]) >= 20 for x in rows)
    assert not any("nan" in x or "inf" in x for l in rows for x in l[11:])


def test_scraps_of_a_satellite(tmp_path):
    """A stretch of other sequence in a read does not get a record for each scrap that looks like a satellite."""
    rng = random.Random(3)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    def changed(s, rate):
        return "".join(c if rng.random() > rate else rng.choice("ACGT") for c in s)

    unit = dna(171)
    row = "".join(changed(unit, 0.33) for _ in range(12))  # copies of a unit, and copies of the row
    array = "".join(changed(row, 0.02) for _ in range(60))
    text = dna(60000) + array + dna(60000)
    (tmp_path / "r.fa").write_text(f">a\n{text}\n>b\n{dna(100000)}\n")
    with open(tmp_path / "q.fq", "w") as f:
        for i in range(300):
            q = rng.randrange(len(array) - 160)
            s = text[54000:63000] + dna(800) + changed(array[q : q + 160], 0.1) + dna(900)
            f.write(f"@{i}\n{s}\n+\n{'I' * len(s)}\n")
    p = subprocess.run([str(stadia.binary_path()), "align", "r.fa", "q.fq", "-o", "o.sam"], cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    records = [line for line in (tmp_path / "o.sam").read_text().splitlines() if line[0] != "@"]
    # A stretch that no record holds is filled by what fits best, and such a record says of itself that it is as likely wrong as right.
    assert not [line for line in records if "\tzp:f:0.5\t" in line + "\t"]
