from __future__ import annotations
from pathlib import Path


def parse_fasta(filepath: Path) -> list[str]:
    sequences: list[str] = []
    current_parts: list[str] = []

    for line in filepath.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_parts:
                sequences.append("".join(current_parts))
                current_parts = []
        else:
            current_parts.append(line)

    if current_parts:
        sequences.append("".join(current_parts))
    return sequences


def longest_common_substring(sequences: list[str]) -> str:
    shortest = min(sequences, key=len)
    others = [seq for seq in sequences if seq is not shortest]

    low, high = 1, len(shortest)
    best = ""

    while low <= high:
        mid = (low + high) // 2
        found = None
        for i in range(len(shortest) - mid + 1):
            candidate = shortest[i:i + mid]
            if all(candidate in seq for seq in others):
                found = candidate
                break

        if found is not None:
            best = found
            low = mid + 1
        else:
            high = mid - 1

    return best


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_lcsm.txt"
    sequences = parse_fasta(data_path)
    print(longest_common_substring(sequences))