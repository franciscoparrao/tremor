#!/usr/bin/env python3
"""Wrapper retrocompatible: validación Illapel 2015 vía shakemap_parity.py."""
import subprocess
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))
sys.exit(subprocess.run(
    [sys.executable, os.path.join(HERE, "shakemap_parity.py"),
     "--event", "illapel2015", *sys.argv[1:]],
).returncode)
