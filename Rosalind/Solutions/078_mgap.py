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


def max_gaps_optimal_alignment(s: str, t: str) -> int:
    prev = [0] * (len(t) + 1)
    for sc in s:
        curr = [0] * (len(t) + 1)
        for j, tc in enumerate(t):
            if sc == tc:
                curr[j + 1] = prev[j] + 1
            else:
                curr[j + 1] = prev[j + 1] if prev[j + 1] >= curr[j] else curr[j]
        prev = curr
    lcs_len = prev[-1]
    return len(s) + len(t) - 2 * lcs_len


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_mgap.txt"
    s, t = parse_fasta(data_path)
    print(max_gaps_optimal_alignment(s, t))