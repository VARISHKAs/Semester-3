from __future__ import annotations
from pathlib import Path


def count_nucleotides(dna: str) -> tuple[int, int, int, int]:
    return (dna.count("A"), dna.count("C"), dna.count("G"), dna.count("T"))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "data" / "rosalind_dna.txt"
    dna = data_path.read_text(encoding="utf-8").strip()
    print(*count_nucleotides(dna))