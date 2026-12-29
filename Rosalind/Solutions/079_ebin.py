from __future__ import annotations
from pathlib import Path


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_ebin.txt"
    lines = data_path.read_text(encoding="utf-8").strip().splitlines()
    n = int(lines[0].strip())
    probs = list(map(float, lines[1].split()))
    print(" ".join(f"{n * p:.6f}" for p in probs))