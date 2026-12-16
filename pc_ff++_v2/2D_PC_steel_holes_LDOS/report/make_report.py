#!/usr/bin/env python3
"""make_report.py -- compiles report.pdf from report.tex, sections/ and generated/.

generated/ (figures, tables, numbers.tex) is written by ../analyze.py; run that first, or use
    python3 ../run_all.py --analyze-only --report      (analysis + this compilation)
Uses latexmk if available, else pdflatex three times.
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    if not os.path.exists(os.path.join(HERE, "generated", "numbers.tex")):
        sys.exit("generated/numbers.tex is missing: run ../analyze.py first")
    if shutil.which("latexmk"):
        r = subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "report.tex"], cwd=HERE)
    elif shutil.which("pdflatex"):
        for _ in range(3):
            r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "report.tex"], cwd=HERE,
                               stdout=subprocess.DEVNULL)
    else:
        sys.exit("no LaTeX found (latexmk or pdflatex)")
    print("report.pdf written" if r.returncode == 0 else "LaTeX failed: see report.log")
    return r.returncode


if __name__ == "__main__":
    sys.exit(main())
