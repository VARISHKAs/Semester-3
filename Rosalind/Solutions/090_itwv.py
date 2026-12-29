from __future__ import annotations
from collections import Counter
from pathlib import Path


def can_interweave(u: str, p1: str, p2: str) -> bool:
    n, m = len(p1), len(p2)
    dp = [False] * (m + 1)
    dp[0] = True
    for j in range(1, m + 1):
        dp[j] = dp[j - 1] and p2[j - 1] == u[j - 1]

    for i in range(1, n + 1):
        new_dp = [False] * (m + 1)
        new_dp[0] = dp[0] and p1[i - 1] == u[i - 1]
        for j in range(1, m + 1):
            ch = u[i + j - 1]
            new_dp[j] = (dp[j] and p1[i - 1] == ch) or (new_dp[j - 1] and p2[j - 1] == ch)
        dp = new_dp
    return dp[m]


def has_disjoint_motifs(s: str, p1: str, p2: str) -> int:
    total_len = len(p1) + len(p2)
    if total_len > len(s):
        return 0

    target = Counter(p1) + Counter(p2)
    window = Counter(s[:total_len])
    if window == target and can_interweave(s[:total_len], p1, p2):
        return 1

    for idx in range(total_len, len(s)):
        out_ch = s[idx - total_len]
        window[out_ch] -= 1
        if window[out_ch] == 0:
            del window[out_ch]
        window[s[idx]] += 1

        if window == target:
            sub = s[idx - total_len + 1:idx + 1]
            if can_interweave(sub, p1, p2):
                return 1
    return 0


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_itwv.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    s = lines[0]
    patterns = lines[1:]
    k = len(patterns)

    matrix = [[0] * k for _ in range(k)]
    for i in range(k):
        for j in range(i, k):
            val = has_disjoint_motifs(s, patterns[i], patterns[j])
            matrix[i][j] = val
            matrix[j][i] = val

    for row in matrix:
        print(*row)