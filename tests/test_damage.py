"""Damaged or cut-off input ends with an error and leaves no output behind; it never passes for a smaller file."""
from __future__ import annotations

import gzip
import pathlib
import random
import subprocess

import pytest
import stadia

from test_formats import BGZF_END, bgzf, dna, ubam

N = 3000


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("damage")
    rng = random.Random(5)
    genome = dna(rng, 200000)
    ref = d / "ref.fa"
    ref.write_text(">c\n" + "\n".join(genome[i : i + 70] for i in range(0, len(genome), 70)) + "\n")
    reads = []
    for i in range(N):
        p = rng.randrange(len(genome) - 400)
        reads.append((f"r{i}", genome[p : p + 400], "".join(rng.choices("5?FI", k=400))))
    fq = "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in reads).encode()
    fa = "".join(f">{n}\n{s}\n" for n, s, _ in reads).encode()
    return {"dir": d, "ref": ref, "fq": fq, "fa": fa, "bam": ubam(reads), "rng": rng}


def zero(b: bytes, at: int, n: int = 40) -> bytes:
    assert b[at : at + n] != bytes(n)
    return b[:at] + bytes(n) + b[at + n :]


def cases(x):
    rng = random.Random(9)
    fq, fa, bam = x["fq"], x["fa"], x["bam"]
    gz, bz, fagz = gzip.compress(fq, 6), bgzf(fq, rng), gzip.compress(fa, 6)
    zbam = bam if bam[:2] == b"\x1f\x8b" else bgzf(bam, rng)
    line = fq.index(b"@r2000\n")
    seq = line + len(b"@r2000\n")
    yield "gzip cut in half", "a.fq.gz", gz[: len(gz) // 2]
    yield "gzip without its last byte", "a.fq.gz", gz[:-1]
    yield "gzip without its check sum", "a.fq.gz", gz[:-8]
    yield "gzip cut inside its header", "a.fq.gz", gz[:7]
    yield "gzip with 40 zeros", "a.fq.gz", zero(gz, len(gz) // 2)
    yield "gzip with a wrong check sum", "a.fq.gz", gz[:-8] + bytes([gz[-8] ^ 1]) + gz[-7:]
    yield "gzip with a wrong length", "a.fq.gz", gz[:-4] + bytes([gz[-4] ^ 1]) + gz[-3:]
    yield "second member cut", "a.fq.gz", gz + gz[: len(gz) // 2]
    yield "gzip followed by garbage", "a.fq.gz", gz + b"this is not gzip data"
    yield "header of the second member damaged", "a.fq.gz", gz + zero(gz, 0, 4)
    yield "bgzf without its end mark", "a.fq.gz", bz[: -len(BGZF_END)]
    yield "bgzf cut in half", "a.fq.gz", bz[: len(bz) // 2]
    yield "bgzf cut between blocks", "a.fq.gz", bz[: bz.index(b"\x1f\x8b\x08\x04", len(bz) // 2)]
    yield "bgzf with 40 zeros", "a.fq.gz", zero(bz, len(bz) // 2)
    yield "fasta gzip cut in half", "a.fa.gz", fagz[: len(fagz) // 2]
    yield "fasta gzip with 40 zeros", "a.fa.gz", zero(fagz, len(fagz) // 2)
    yield "fastq cut after the name", "a.fq", fq[:seq]
    yield "fastq cut inside the bases", "a.fq", fq[: seq + 200]
    yield "fastq cut after the bases", "a.fq", fq[: seq + 401]
    yield "fastq cut after the plus", "a.fq", fq[: seq + 403]
    yield "fastq cut inside the qualities", "a.fq", fq[: seq + 403 + 100]
    yield "fastq record without a plus line", "a.fq", fq[: seq + 401] + fq[seq + 403 :]
    yield "fastq with short qualities", "a.fq", fq[: seq + 403 + 100] + fq[seq + 403 + 400 :]
    yield "bam cut in half", "a.bam", zbam[: len(zbam) // 2]
    yield "bam cut between blocks", "a.bam", zbam[: zbam.index(b"\x1f\x8b\x08\x04", len(zbam) // 2)]
    yield "bam without its end mark", "a.bam", zbam[: -len(BGZF_END)]
    yield "bam with 40 zeros", "a.bam", zero(zbam, len(zbam) // 2)
    yield "bam with the first bytes of one more record", "a.bam", zbam[: -len(BGZF_END)] + bgzf(b"\n\t ", rng)  # they look like white space


NAMES = [n for n, _, _ in cases({"fq": "".join(f"@r{i}\n{'ACGT' * 100}\n+\n{'I' * 400}\n" for i in range(N)).encode(), "fa": b">r\nACGT\n" * 2000, "bam": ubam([("r", "ACGT" * 100, "I" * 400)] * 50)})]


def run(args):
    return subprocess.run([str(stadia.binary_path()), *map(str, args)], capture_output=True, text=True)


@pytest.mark.parametrize("ext", ["bam", "sam", "paf"])
@pytest.mark.parametrize("case", NAMES)
def test_damaged_reads(data, tmp_path, case, ext):
    name, content = next((f, c) for n, f, c in cases(data) if n == case)
    q = tmp_path / name
    q.write_bytes(content)
    out = tmp_path / f"out.{ext}"
    for threads in (1, 4):
        r = run(["align", data["ref"], q, "-o", out, "-t", threads])
        assert r.returncode > 0, f"{case}: exit {r.returncode}\n{r.stderr[-500:]}"
        assert str(q) in r.stderr or name in r.stderr, r.stderr[-500:]
        assert sorted(p.name for p in tmp_path.iterdir()) == [name], "output was left behind"


@pytest.mark.parametrize("case", NAMES)
def test_damaged_pipe(data, case):
    content = next(c for n, _, c in cases(data) if n == case)
    r = subprocess.run([str(stadia.binary_path()), "align", str(data["ref"]), "-", "-o", "-"], input=content, capture_output=True)
    assert r.returncode > 0, f"{case}: exit {r.returncode}"


@pytest.mark.parametrize("good", ["a.fq", "a.fq.gz", "b.fq.gz", "a.bam", "two.fq.gz", "padded.fq.gz"])
def test_the_same_files_undamaged(data, tmp_path, good):
    rng = random.Random(3)
    q = tmp_path / good
    zbam = data["bam"] if data["bam"][:2] == b"\x1f\x8b" else bgzf(data["bam"], rng)
    q.write_bytes({"a.fq": data["fq"], "a.fq.gz": gzip.compress(data["fq"]), "b.fq.gz": bgzf(data["fq"], rng), "a.bam": zbam,
                   "two.fq.gz": gzip.compress(data["fq"][:99999]) + gzip.compress(data["fq"][99999:]), "padded.fq.gz": gzip.compress(data["fq"]) + bytes(1024)}[good])
    out = tmp_path / "o.sam"
    r = run(["align", data["ref"], q, "-o", out, "-t", 4])
    assert r.returncode == 0, r.stderr
    names = {l.split("\t")[0] for l in out.read_text().splitlines() if l[0] != "@"}
    assert len(names) == N
    piped = subprocess.run([str(stadia.binary_path()), "align", str(data["ref"]), "-", "-o", "-"], input=q.read_bytes(), capture_output=True)
    assert piped.returncode == 0, piped.stderr
    rows = lambda b: [l for l in b.splitlines() if l[:1] != b"@"]
    assert rows(piped.stdout) == rows(out.read_bytes())


@pytest.mark.parametrize("how", ["half", "zeros"])
def test_damaged_reference(data, tmp_path, how):
    z = gzip.compress(data["ref"].read_bytes(), 6)
    ref = tmp_path / "ref.fa.gz"
    ref.write_bytes(z[: len(z) // 2] if how == "half" else zero(z, len(z) // 2))
    q = tmp_path / "q.fq"
    q.write_bytes(data["fq"][: data["fq"].index(b"@r10\n")])
    for args, left in ((["align", ref, q, "-o", tmp_path / "o.bam"], None), (["index", ref, "-o", tmp_path / "o.sti"], None)):
        r = run(args)
        assert r.returncode > 0 and "ref.fa.gz" in r.stderr, (r.returncode, r.stderr[-300:])
        assert sorted(p.name for p in tmp_path.iterdir()) == ["q.fq", "ref.fa.gz"]


def test_an_earlier_result_survives_a_failure(data, tmp_path):
    q = tmp_path / "a.fq.gz"
    q.write_bytes(gzip.compress(data["fq"])[:5000])
    out = tmp_path / "o.bam"
    out.write_bytes(b"earlier result")
    assert run(["align", data["ref"], q, "-o", out]).returncode > 0
    assert out.read_bytes() == b"earlier result"


def test_second_file_of_mates_cut(data, tmp_path):
    a, b = tmp_path / "1.fq.gz", tmp_path / "2.fq.gz"
    z = gzip.compress(data["fq"])
    a.write_bytes(z)
    b.write_bytes(z[: len(z) // 2])
    r = run(["align", data["ref"], a, b, "-o", tmp_path / "o.bam"])
    assert r.returncode > 0 and "2.fq.gz" in r.stderr
    b.write_bytes(gzip.compress(data["fq"][: data["fq"].index(b"@r2000\n")]))  # whole, but with fewer reads
    r = run(["align", data["ref"], a, b, "-o", tmp_path / "o.bam"])
    assert r.returncode > 0, "a pair without a mate went unnoticed"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["1.fq.gz", "2.fq.gz"]
