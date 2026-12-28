from __future__ import annotations
from pathlib import Path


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


def edit_distance(s: str, t: str) -> int:
    prev = list(range(len(t) + 1))
    for i, sc in enumerate(s, start=1):
        curr = [i] + [0] * len(t)
        for j, tc in enumerate(t, start=1):
            if sc == tc:
                curr[j] = prev[j - 1]
            else:
                curr[j] = 1 + min(prev[j], curr[j - 1], prev[j - 1])
        prev = curr
    return prev[-1]


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_edit.txt"
    s, t = parse_fasta(data_path)
    print(edit_distance(s, t))