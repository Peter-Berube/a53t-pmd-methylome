#!/usr/bin/env python
"""Build every figure from the tables in data/. Outputs go to figures/output/ (main figures, graphical abstract) and
figures/output/supplement/ (Figures S1-S14), as PDF and PNG.

Usage:
    python run_all_figures.py
"""
import subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
scripts = [f"build_Figure{i}.py" for i in (1, 2, 3, 4)] + ["build_graphical_abstract.py"] + [f"supplement/build_FigureS{i}.py" for i in range(1, 15)]
failed = []
for s in scripts:
    r = subprocess.run([sys.executable, str(ROOT / "figures" / s)], capture_output=True, text=True, cwd=ROOT)
    print(("ok    " if r.returncode == 0 else "FAILED") + " " + s)
    if r.returncode:
        failed.append(s)
        print(r.stderr.strip().splitlines()[-1] if r.stderr.strip() else "")
sys.exit(1 if failed else 0)
