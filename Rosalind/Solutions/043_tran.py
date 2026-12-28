from __future__ import annotations
from pathlib import Path

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def parse_fasta(filepath: Path) -> list[str]:
    sequences: list[str] = []
    current: list[str] = []
    for line in filepath.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current:
                sequences.append("".join(current))
                current = []
        else:
            current.append(line)
    if current:
        sequences.append("".join(current))
    return sequences


def transition_transversion_ratio(s1: str, s2: str) -> float:
    transitions = 0
    transversions = 0
    for a, b in zip(s1, s2):
        if a != b:
            if (a, b) in TRANSITIONS:
                transitions += 1
            else:
                transversions += 1
    return transitions / transversions


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_tran.txt"
    s1, s2 = parse_fasta(data_path)
    print(f"{transition_transversion_ratio(s1, s2):.11f}")