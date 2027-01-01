import os
import pathlib
import platform
import shlex
import subprocess
import tempfile

from setuptools import find_packages, setup
from setuptools.command.build_py import build_py as _build_py
from setuptools.dist import Distribution

ROOT = pathlib.Path(__file__).resolve().parent


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


class build_py(_build_py):
    """Compiles the stadia program. CXX, CPPFLAGS and LDFLAGS are respected.

    libdeflate makes reading and writing compressed files faster and is used if the compiler finds it
    (STADIA_LIBDEFLATE=1 insists on it, STADIA_LIBDEFLATE=0 does without). The result is the same with both.
    STADIA_PORTABLE=1 builds for processors without AVX2; the program is then about four times slower.
    """

    def run(self):
        self._compile_native()
        super().run()

    def _compile_native(self):
        cxx = shlex.split(os.environ.get("CXX", "c++" if platform.system() == "Darwin" else "g++"))
        before, after = (shlex.split(os.environ.get(k, "")) for k in ("CPPFLAGS", "LDFLAGS"))
        out = ROOT / "python" / "stadia" / "bin" / "stadia-bin"
        out.parent.mkdir(parents=True, exist_ok=True)
        flags = ["-O3", "-std=c++20", "-pthread", "-ffp-contract=off", "-Wall", "-Wextra"]
        if os.environ.get("STADIA_PORTABLE", "0") == "1":
            flags += ["-DSTADIA_PORTABLE"]
        elif platform.machine().lower() in ("x86_64", "amd64"):
            flags += ["-mavx2", "-mbmi2"]
        if subprocess.run([*cxx, "-Wno-psabi", "-x", "c++", "-fsyntax-only", "-Werror", os.devnull], capture_output=True).returncode == 0:
            flags += ["-Wno-psabi"]
        libs = ["-lz"]
        wish = os.environ.get("STADIA_LIBDEFLATE", "")
        if wish != "0":
            if self._links(cxx, before, after):
                flags += ["-DSTADIA_LIBDEFLATE"]
                libs = ["-ldeflate", "-lz"]
            elif wish == "1":
                raise RuntimeError("STADIA_LIBDEFLATE=1, but the compiler does not find libdeflate")
            else:
                print("libdeflate not found: using zlib, which is slower on compressed files", flush=True)
        cmd = [*cxx, *flags, *before, str(ROOT / "src" / "stadia" / "main.cpp"), "-o", str(out), *after, *libs]
        print("Building the stadia program:", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)
        out.chmod(0o755)

    @staticmethod
    def _links(cxx, before, after):
        with tempfile.TemporaryDirectory() as d:
            src = pathlib.Path(d) / "t.cpp"
            src.write_text("#include <libdeflate.h>\nint main() { libdeflate_free_compressor(libdeflate_alloc_compressor(1)); }\n")
            return subprocess.run([*cxx, *before, str(src), "-o", str(pathlib.Path(d) / "t"), *after, "-ldeflate"], capture_output=True).returncode == 0


setup(
    packages=find_packages(where="python"),
    package_dir={"": "python"},
    package_data={"stadia": ["bin/stadia-bin"]},
    cmdclass={"build_py": build_py},
    distclass=BinaryDistribution,
)
