from __future__ import annotations
from pathlib import Path


def fix_character_set(rows: list[str]) -> list[str]:
    m = len(rows)
    conflicts = [0] * m
    total_conflicts = 0

    for i in range(m):
        ri = rows[i]
        for j in range(i + 1, m):
            if len(set(zip(ri, rows[j]))) == 4:
                conflicts[i] += 1
                conflicts[j] += 1
                total_conflicts += 1

    bad_idx = next(i for i, c in enumerate(conflicts) if c == total_conflicts)
    return [row for i, row in enumerate(rows) if i != bad_idx]


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_cset.txt"
    rows = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    for row in fix_character_set(rows):
        print(row)