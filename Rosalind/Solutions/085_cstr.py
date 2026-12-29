from __future__ import annotations
from pathlib import Path


def character_table_from_strings(strings: list[str]) -> list[str]:
    n = len(strings)
    table = []
    for col_idx in range(len(strings[0])):
        col = [s[col_idx] for s in strings]
        unique = set(col)
        if len(unique) == 2:
            count0 = col.count(col[0])
            if 2 <= count0 <= n - 2:
                table.append("".join("1" if ch == col[0] else "0" for ch in col))
    return table


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_cstr.txt"
    strings = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    for row in character_table_from_strings(strings):
        print(row)