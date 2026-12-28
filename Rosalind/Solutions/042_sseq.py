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


def find_spliced_motif(s: str, t: str) -> list[int]:
    indices = []
    j = 0
    for i, ch in enumerate(s):
        if j < len(t) and ch == t[j]:
            indices.append(i + 1)
            j += 1
    return indices


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_sseq.txt"
    s, t = parse_fasta(data_path)
    print(*find_spliced_motif(s, t))