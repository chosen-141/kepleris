from pathlib import Path
import subprocess
import sys

def test_clock_predictions():
    path = Path(__file__).resolve().parents[1] / "research" / "clocktest"
    subprocess.run([sys.executable, "verify.py"], cwd=path, check=True)
