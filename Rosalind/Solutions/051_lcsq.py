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


def longest_common_subsequence(s: str, t: str) -> str:
    n, m = len(s), len(t)
    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(n):
        row_prev = dp[i]
        row_curr = dp[i + 1]
        si = s[i]
        for j in range(m):
            if si == t[j]:
                row_curr[j + 1] = row_prev[j] + 1
            else:
                row_curr[j + 1] = row_prev[j + 1] if row_prev[j + 1] >= row_curr[j] else row_curr[j]

    res = []
    i, j = n, m
    while i > 0 and j > 0:
        if s[i - 1] == t[j - 1]:
            res.append(s[i - 1])
            i -= 1
            j -= 1
        elif dp[i - 1][j] >= dp[i][j - 1]:
            i -= 1
        else:
            j -= 1
    return "".join(reversed(res))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_lcsq.txt"
    s, t = parse_fasta(data_path)
    print(longest_common_subsequence(s, t))