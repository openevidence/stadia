"""A read that lies at two places at once, over a junction, belongs to both of them."""

import random

import pytest

import stadia


def dna(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def back(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def records(path):
    for line in path.read_text().splitlines():
        if line[0] != "@":
            f = line.split("\t")
            yield f[0], int(f[1]), f[2], int(f[3]), int(f[4])


@pytest.mark.parametrize("n", [100, 150, 300, 512, 513, 700])
@pytest.mark.parametrize("paired", [False, True])
def test_split_reads_keep_their_mapq(tmp_path, n, paired):
    rng = random.Random(n)
    a, b = dna(rng, 60000), dna(rng, 60000)
    twice, again = dna(rng, 20000), dna(rng, 20000)
    (tmp_path / "r.fa").write_text(f">a\n{a}\n>b\n{b}\n>c\n{dna(rng, 9000)}{twice}{dna(rng, 9000)}{again}\n>d\n{dna(rng, 9000)}{twice}{dna(rng, 9000)}{again}\n")
    h = n * 11 // 20
    reads, mates = [], []
    for i in range(40):
        p = 2000 + 1300 * i
        q = 200 + 400 * i
        for name, s in (
            ("whole", a[p : p + n]),
            ("deletion", a[p : p + n // 2] + a[p + n // 2 + 1000 : p + 1000 + n]),
            ("chimera", a[p : p + n // 2] + b[p : p + n - n // 2]),
            ("onto_copy", a[p : p + h] + twice[q : q + n - h]),  # the shorter part has two places
            ("from_copy", twice[q : q + h] + a[p : p + n - h]),  # the longer part has two places
            ("both_copies", twice[q : q + n // 2] + again[q : q + n - n // 2]),
            ("cut_copy", twice[q : q + h] + twice[q + h + 3000 : q + 3000 + n]),
            ("turned_copy", twice[q : q + h] + back(twice[q + 2000 : q + 2000 + n - h])),  # both parts lie in the same one of two copies
        ):
            reads.append(f"@{name}:{p}:{i}\n{s}\n+\n{'I' * n}\n")
            m = a[p - 300 : p - 300 + n] if name not in ("from_copy", "both_copies", "turned_copy", "cut_copy") else dna(rng, n)
            mates.append(f"@{name}:{p}:{i}\n{m}\n+\n{'I' * n}\n")
    (tmp_path / "1.fq").write_text("".join(reads))
    (tmp_path / "2.fq").write_text("".join(mates))
    args = [tmp_path / "1.fq"] + ([tmp_path / "2.fq"] if paired else [])
    stadia.align(tmp_path / "r.fa", *args, output=tmp_path / "o.sam", threads=4)
    main, other = {}, {}
    for name, flag, _, _, q in records(tmp_path / "o.sam"):
        if not flag & 4 and not (paired and flag & 128):
            (other if flag & 0x900 else main).setdefault(name.split(":")[0], []).append(q)
    for name in ("whole", "deletion", "chimera", "onto_copy"):
        assert len(main[name]) == 40 and min(main[name]) >= 50, (name, sorted(main[name])[:5])
    assert min(other["chimera"]) >= 50
    assert len(other["from_copy"]) == 40 and min(other["from_copy"]) >= 30, sorted(other["from_copy"])[:5]  # it says where it is by itself
    assert max(main["cut_copy"]) <= 3 and max(other.get("cut_copy", [0])) <= 6, (sorted(main["cut_copy"])[-5:], sorted(other.get("cut_copy", [0]))[-5:])
    assert max(main["turned_copy"]) <= 3 and max(other["turned_copy"]) <= 6, (sorted(main["turned_copy"])[-5:], sorted(other["turned_copy"])[-5:])
    assert max(main["both_copies"]) <= 3, sorted(main["both_copies"])[-5:]
    assert max(other["onto_copy"]) <= 3 and max(main["from_copy"]) <= 3, (sorted(other["onto_copy"])[-5:], sorted(main["from_copy"])[-5:])
