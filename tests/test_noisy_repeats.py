import random
import re
import subprocess

import stadia


def test_noisy_reads_over_repeats(tmp_path):
    """In reads with many errors most gaps are errors, not copies: no pairs of large gaps, but a true loss of copies is shown."""
    rng = random.Random(5)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    def noisy(s):
        out = []
        for c in s:
            x = rng.random()
            if x < 0.035:
                out.append(rng.choice("ACGT"))
            elif x >= 0.075:
                out.append(c if x >= 0.1 else c + rng.choice("ACGT"))
        return "".join(out)

    def copies(unit, n):
        return "".join(c if rng.random() > 0.1 else rng.choice("ACGT") for c in unit * n)

    parts = [dna(5000)]
    for _ in range(12):
        parts += [copies(dna(30), 40), dna(3000)]
    text = "".join(parts)
    lost = "".join(p[:300] + p[600:] if len(p) == 1200 else p for p in parts)  # 10 of 40 copies less in each repeat
    (tmp_path / "r.fa").write_text(f">a\n{text}\n")
    with open(tmp_path / "q.fq", "w") as f:
        for name, source in (("same", text), ("lost", lost)):
            for i in range(200):
                p = rng.randrange(len(source) - 15000)
                s = noisy(source[p : p + 15000])
                f.write(f"@{name}{i}\n{s}\n+\n{'+' * len(s)}\n")
    p = subprocess.run([str(stadia.binary_path()), "align", "r.fa", "q.fq", "-o", "o.sam"], cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    large = {"same": 0, "lost": 0}
    for line in (tmp_path / "o.sam").read_text().splitlines():
        if line[0] != "@":
            c = line.split("\t")
            large[c[0][:4]] += sum(int(n) >= 30 for n in re.findall(r"(\d+)[ID]", c[5]))
    assert large["same"] < 5, large
    assert 400 < large["lost"] < 800, large  # some three repeats in each read
