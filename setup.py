import os
import pathlib
import platform
import subprocess
from setuptools import setup, find_packages
from setuptools.command.build_py import build_py as _build_py
from setuptools.dist import Distribution

ROOT = pathlib.Path(__file__).resolve().parent


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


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
        is_x86 = platform.machine().lower() in ("x86_64", "amd64")
        portable = os.environ.get("STADIA_PORTABLE", "0") == "1"
        arch_flags = ["-mavx2", "-mbmi2"] if (is_x86 and not portable) else []
        cmd = [
            cxx, "-O3", "-std=c++20", "-pthread", "-Wall", "-Wextra",
            *arch_flags,
            "-I", str(ROOT / "src" / "stadia"),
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
    distclass=BinaryDistribution,
)
