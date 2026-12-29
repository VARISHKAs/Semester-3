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


def global_dp_table(s: str, t: str) -> list[list[int]]:
    n, m = len(s), len(t)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = -i
    for j in range(1, m + 1):
        dp[0][j] = -j
    for i in range(1, n + 1):
        si = s[i - 1]
        prev = dp[i - 1]
        curr = dp[i]
        for j in range(1, m + 1):
            diag = prev[j - 1] + (1 if si == t[j - 1] else -1)
            up = prev[j] - 1
            left = curr[j - 1] - 1
            curr[j] = max(diag, up, left)
    return dp


def isolating_symbols(s: str, t: str) -> tuple[int, int]:
    n, m = len(s), len(t)
    pref = global_dp_table(s, t)
    suff_rev = global_dp_table(s[::-1], t[::-1])

    total_sum = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            pair_score = 1 if s[i - 1] == t[j - 1] else -1
            m_ij = pref[i - 1][j - 1] + pair_score + suff_rev[n - i][m - j]
            total_sum += m_ij

    return pref[n][m], total_sum


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_osym.txt"
    s, t = parse_fasta(data_path)
    max_score, sum_m = isolating_symbols(s, t)
    print(max_score)
    print(sum_m)