import pathlib
import tempfile
import stadia


def test_python_api_sam_bam_paf():
    fx = pathlib.Path("/data/skein-root/reports/chaperones/stadia/foundry/fixtures")
    ref = fx / "ref.fa"
    if not ref.exists():
        return
    with tempfile.TemporaryDirectory() as td:
        tdp = pathlib.Path(td)
        for ext in ("sam", "paf", "bam"):
            out = tdp / f"out.{ext}"
            stadia.align(ref, fx / "illumina_r1.fq", fx / "illumina_r2.fq", output=out, threads=2)
            assert out.exists() and out.stat().st_size > 100
        assert (tdp / "out.bam.bai").exists()
