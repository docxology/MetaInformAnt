"""Build the offline ant literature atlas and verify module coverage."""

import argparse
from pathlib import Path

from atlas import build

ROOT = Path(__file__).resolve().parent

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data/evidence.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "output")
    args = parser.parse_args()
    print(build(args.input, args.output))
