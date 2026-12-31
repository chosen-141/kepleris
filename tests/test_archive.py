"""Public timing and transfer results must be internally consistent."""
from pathlib import Path
import subprocess,sys
def test_campaign():
    subprocess.run([sys.executable,'verify.py'],cwd=Path(__file__).resolve().parents[1]/'research'/'extend',check=True)
