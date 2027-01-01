"""ROMS_test filtering diagnostics using the saved native-grid decompositions."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common/python_scripts"))
from filtering_case import run_case

if __name__ == "__main__":
    run_case(("roms", "roms_sigma"))
