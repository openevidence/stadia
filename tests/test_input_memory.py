"""Reads are taken from the input only as fast as they are aligned: a long file is never in memory as a whole."""
from __future__ import annotations

import random
import subprocess
import sys
import time

import pytest
import stadia

from test_formats import bgzf
from test_pipe import in_use


@pytest.mark.skipif(sys.platform != "linux", reason="reads /proc")
@pytest.mark.parametrize("paired", [False, True])
def test_input_does_not_pile_up(tmp_path, paired):
    # Short reads in a BGZF file: unpacking is spread over all threads, and cutting it into reads is the work of one.
    rng = random.Random(3)
    genome = "".join(rng.choices("ACGT", k=300000))
    (tmp_path / "r.fa").write_text(f">c\n{genome}\n")
    text = "".join(f"@{i}\n{genome[p : p + 100]}\n+\n{'I' * 100}\n" for i in range(40000) for p in [rng.randrange(299000)]).encode()
    (tmp_path / "q.gz").write_bytes(bgzf(text, rng)[:-28] * (30 if paired else 60) + bgzf(b"", rng))  # 480 MB in all
    p = subprocess.Popen([str(stadia.binary_path()), "align", "r.fa", "q.gz", *["q.gz"] * paired, "-o", "o.paf", "-t", "4"], cwd=tmp_path, stderr=subprocess.DEVNULL)
    most = 0
    while p.poll() is None:
        try:
            most = max(most, in_use(p.pid))
        except OSError:
            break
        time.sleep(0.05)
    assert p.wait() == 0
    assert most < 240 * 2**20, f"{most >> 20} MB in use"  # about 170 MB; without the limit about 780 and 320 MB
