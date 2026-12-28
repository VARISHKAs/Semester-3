from __future__ import annotations
from collections import Counter
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rev_comp(dna: str) -> str:
    return dna.translate(COMPLEMENT)[::-1]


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


def error_corrections(reads: list[str]) -> list[str]:
    canonical_counts = Counter(min(r, rev_comp(r)) for r in reads)
    correct: set[str] = set()
    incorrect: list[str] = []

    for r in reads:
        if canonical_counts[min(r, rev_comp(r))] >= 2:
            correct.add(r)
            correct.add(rev_comp(r))
        else:
            incorrect.append(r)

    corrections = []
    for r in incorrect:
        found = False
        for i in range(len(r)):
            for base in "ACGT":
                if base == r[i]:
                    continue
                candidate = r[:i] + base + r[i + 1:]
                if candidate in correct:
                    corrections.append(f"{r}->{candidate}")
                    found = True
                    break
            if found:
                break
    return corrections


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_corr.txt"
    reads = parse_fasta(data_path)
    for line in error_corrections(reads):
        print(line)