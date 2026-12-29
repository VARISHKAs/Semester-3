from __future__ import annotations
from pathlib import Path

MOD = 134_217_727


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


def count_optimal_alignments(s: str, t: str) -> int:
    m = len(t)
    prev_dp = list(range(m + 1))
    prev_cnt = [1] * (m + 1)

    for i, sc in enumerate(s, start=1):
        curr_dp = [i] + [0] * m
        curr_cnt = [1] + [0] * m

        for j, tc in enumerate(t, start=1):
            d_diag = prev_dp[j - 1] + (0 if sc == tc else 1)
            d_up = prev_dp[j] + 1
            d_left = curr_dp[j - 1] + 1

            best = d_diag
            if d_up < best:
                best = d_up
            if d_left < best:
                best = d_left

            curr_dp[j] = best
            ways = 0
            if d_diag == best:
                ways += prev_cnt[j - 1]
            if d_up == best:
                ways += prev_cnt[j]
            if d_left == best:
                ways += curr_cnt[j - 1]
            curr_cnt[j] = ways % MOD

        prev_dp, prev_cnt = curr_dp, curr_cnt

    return prev_cnt[m]


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_ctea.txt"
    s, t = parse_fasta(data_path)
    print(count_optimal_alignments(s, t))