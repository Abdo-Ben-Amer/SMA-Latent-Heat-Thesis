"""Runs the four Python cross-check models and saves their console output to results_python.txt.
Requires Python 3 with NumPy and SciPy (pip install numpy scipy)."""
import subprocess, sys, pathlib
here = pathlib.Path(__file__).resolve().parent
out = []
for f in ["sma_baseline.py", "sma_heating.py", "sma_cooling.py", "sma_self_sensing.py"]:
    r = subprocess.run([sys.executable, str(here / f)], capture_output=True, text=True, check=True)
    out.append(r.stdout)
    print(r.stdout)
(here / "results_python.txt").write_text("\n".join(out), encoding="utf-8")
