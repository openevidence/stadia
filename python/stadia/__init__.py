"""STADIA: Universal zero-tuning genomic DNA read aligner."""
from __future__ import annotations

import os
import pathlib
import subprocess
from typing import Optional, Union

__version__ = "0.3.0"
__all__ = ["align", "index", "binary_path", "__version__"]


def binary_path() -> pathlib.Path:
    """Return path to the compiled native C++20 stadia binary."""
    p = pathlib.Path(__file__).resolve().parent / "bin" / "stadia-bin"
    if not p.exists():
        raise FileNotFoundError(f"Compiled STADIA binary not found at {p}. Run pip install .")
    return p


def index(
    ref: Union[str, os.PathLike[str]],
    *,
    output: Optional[Union[str, os.PathLike[str]]] = None,
    threads: int = 4,
) -> pathlib.Path:
    """Build a persistent mmap-able .sti reference index."""
    out = pathlib.Path(output) if output is not None else pathlib.Path(f"{ref}.sti")
    cmd = [str(binary_path()), "index", str(ref), "-o", str(out), "-t", str(int(threads))]
    subprocess.run(cmd, check=True)
    return out


def align(
    ref: Union[str, os.PathLike[str]],
    reads1: Union[str, os.PathLike[str]],
    reads2: Optional[Union[str, os.PathLike[str]]] = None,
    *,
    output: Union[str, os.PathLike[str]],
    threads: int = 4,
    read_group: Optional[str] = None,
    memory: Optional[float] = None,
) -> pathlib.Path:
    """Align DNA reads (FASTQ/FASTA/uBAM) or assemblies against a reference (.fa or .sti).

    memory: GB for output that is being sorted or waits for a slow reader; by default it follows the number of threads.
    """
    cmd = [str(binary_path()), "align", str(ref), str(reads1)]
    if reads2 is not None:
        cmd.append(str(reads2))
    if read_group:
        cmd.extend(["-R", read_group])
    if memory is not None:
        cmd.extend(["-m", str(float(memory))])
    cmd.extend(["-o", str(output), "-t", str(int(threads))])
    subprocess.run(cmd, check=True)
    return pathlib.Path(output)
