from __future__ import annotations
from pathlib import Path


def find_motif(s: str, t: str) -> list[int]:
    positions = []
    for i in range(len(s) - len(t) + 1):
        if s[i:i + len(t)] == t:
            positions.append(i + 1)
    return positions


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_subs.txt"
    s, t = data_path.read_text(encoding="utf-8").strip().splitlines()
    print(*find_motif(s.strip(), t.strip()))