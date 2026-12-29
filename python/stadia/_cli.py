"""CLI entry point delegating to the native C++20 stadia binary."""
from __future__ import annotations

import os
import sys
from stadia import binary_path


def main() -> None:
    bin_p = str(binary_path())
    os.execv(bin_p, [bin_p, *sys.argv[1:]])
