"""Run all stages after public data retrieval, or skip download on populated cache."""

from pathlib import Path
import subprocess, sys, os

os.chdir(Path(__file__).resolve().parent)
for stage in "inputs hst motion ground predict controls maps external figures".split():
    subprocess.run([sys.executable, stage + ".py"], check=True)
