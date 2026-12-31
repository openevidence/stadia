"""Text that nobody reads yet does not pile up in memory: the program waits for whoever reads its output."""
from __future__ import annotations

import hashlib
import pathlib
import random
import subprocess
import sys
import time

import pytest
import stadia

READS, LENGTH = 25000, 10000  # about 500 MB of SAM


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("pipe")
    rng = random.Random(6)
    genome = "".join(rng.choices("ACGT", k=300000))
    (d / "r.fa").write_text(f">c\n{genome}\n")
    with open(d / "q.fq", "w") as f:
        for i in range(READS):
            p = rng.randrange(len(genome) - LENGTH)
            f.write(f"@{i}\n{genome[p : p + LENGTH]}\n+\n{'I' * LENGTH}\n")
    subprocess.run([str(stadia.binary_path()), "align", str(d / "r.fa"), str(d / "q.fq"), "-o", str(d / "want.sam"), "-t", "4"], check=True, capture_output=True)
    return d


def body(data: bytes) -> str:
    return hashlib.sha256(b"\n".join(l for l in data.split(b"\n") if not l.startswith(b"@PG"))).hexdigest()


def in_use(pid: int) -> int:  # bytes
    for line in pathlib.Path(f"/proc/{pid}/status").read_text().splitlines():
        if line.startswith("VmRSS"):
            return int(line.split()[1]) * 1024
    return 0


@pytest.mark.skipif(sys.platform != "linux", reason="reads /proc")
@pytest.mark.parametrize("threads", [1, 4])
def test_a_reader_that_is_slow_to_start(data, threads):
    p = subprocess.Popen([str(stadia.binary_path()), "align", str(data / "r.fa"), str(data / "q.fq"), "-o", "-", "-t", str(threads), "-m", "0.1"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    most, still, last = 0, 0, -1
    while still < 10 and p.poll() is None:  # until it has nothing left to do but to wait
        time.sleep(0.2)
        ticks = sum(map(int, pathlib.Path(f"/proc/{p.pid}/stat").read_text().rsplit(")", 1)[1].split()[11:13]))
        still = still + 1 if ticks == last and ticks > 5 else 0
        last = ticks
        most = max(most, in_use(p.pid))
    assert p.poll() is None  # the pipe holds far less than the output
    out = p.stdout.read()
    assert p.wait() == 0
    assert body(out) == body((data / "want.sam").read_bytes())
    assert most < 380 * 2**20, f"{most >> 20} MB in use while nobody reads"  # about 200 MB; without the limit about 590 MB
