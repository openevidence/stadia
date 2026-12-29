import os
import pathlib
import subprocess
import sys
from setuptools import setup, find_packages
from setuptools.command.build_py import build_py as _build_py

ROOT = pathlib.Path(__file__).resolve().parent


class build_py(_build_py):
    def run(self):
        self._compile_native()
        super().run()

    def _compile_native(self):
        cxx = os.environ.get("CXX", "g++")
        src = ROOT / "src" / "stadia" / "main.cpp"
        bin_dir = ROOT / "python" / "stadia" / "bin"
        bin_dir.mkdir(parents=True, exist_ok=True)
        out_bin = bin_dir / "stadia-bin"
        cmd = [
            cxx, "-O3", "-std=c++20", "-fopenmp", "-Wall", "-Wextra",
            "-I", str(ROOT / "src"),
            str(src), "-o", str(out_bin), "-lz",
        ]
        print("Building native STADIA binary:", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)
        os.chmod(out_bin, 0o755)


setup(
    packages=find_packages(where="python"),
    package_dir={"": "python"},
    package_data={"stadia": ["bin/stadia-bin"]},
    cmdclass={"build_py": build_py},
)
