"""Single reads: the place of a read from a large family is not trusted more than its seeds can tell, and PAF names every part."""
from __future__ import annotations

import random

import stadia


def changed(rng, s, rate):
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in s)


def test_young_family_of_repeats(tmp_path):
    """3,000 copies that differ from each other by 2%: more places match any part of a read than its seeds can list. Where the
    origin may be among those left out, the read is not sure of its place."""
    rng = random.Random(5)
    parent = "".join(rng.choices("ACGT", k=300))
    parts, at = [], []
    for i in range(3000):
        parts += ["".join(rng.choices("ACGT", k=200)), changed(rng, parent, 0.01)]
        at.append(500 * i + 200)
    genome = "".join(parts)
    ref, q, out = tmp_path / "r.fa", tmp_path / "q.fq", tmp_path / "o.sam"
    ref.write_text(f">c\n{genome}\n")
    with open(q, "w") as f:
        for i in range(6000):
            p = rng.choice(at) + rng.randrange(150)
            f.write(f"@{i}:{p}\n{changed(rng, genome[p : p + 150], 0.01)}\n+\n{'5' * 150}\n")
    stadia.align(ref, q, output=out, threads=4)
    sure = [r for r in (line.split("\t") for line in out.read_text().splitlines() if line[0] != "@") if int(r[4]) >= 20]
    wrong = [r for r in sure if abs(int(r[3]) - 1 - int(r[0].split(":")[1])) > 20]
    assert len(sure) > 300 and len(wrong) <= 0.01 * len(sure), (len(wrong), len(sure))


def test_every_part_of_a_read_is_primary_in_paf(tmp_path):
    """The parts of a split read share no base, so none of them is an alternative to another."""
    rng = random.Random(6)
    a, b = ("".join(rng.choices("ACGT", k=20000)) for _ in range(2))
    ref, q, out = tmp_path / "r.fa", tmp_path / "q.fa", tmp_path / "o.paf"
    ref.write_text(f">a\n{a}\n>b\n{b}\n")
    q.write_text(f">q\n{a[3000:9000] + b[8000:17000]}\n")
    stadia.align(ref, q, output=out, threads=1)
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert sorted(r[5] for r in rows) == ["a", "b"] and all("tp:A:P" in r for r in rows), rows
