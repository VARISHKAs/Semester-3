from __future__ import annotations
import math
from pathlib import Path


def founder_effect(n: int, m: int, initial_counts: list[int]) -> list[list[float]]:
    total_alleles = 2 * n
    table = [[0.0] * len(initial_counts) for _ in range(m)]

    for col, start_copies in enumerate(initial_counts):
        dp = [0.0] * (total_alleles + 1)
        dp[start_copies] = 1.0

        for gen in range(m):
            next_dp = [0.0] * (total_alleles + 1)
            for i, prob_i in enumerate(dp):
                if prob_i == 0.0:
                    continue
                p = i / total_alleles
                for j in range(total_alleles + 1):
                    trans = math.comb(total_alleles, j) * (p ** j) * ((1.0 - p) ** (total_alleles - j))
                    next_dp[j] += prob_i * trans
            dp = next_dp
            table[gen][col] = math.log10(dp[0])

    return table


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_foun.txt"
    lines = data_path.read_text(encoding="utf-8").strip().splitlines()
    n, m = map(int, lines[0].split())
    a = list(map(int, lines[1].split()))

    matrix = founder_effect(n, m, a)
    for row in matrix:
        print(" ".join(f"{val:.6f}" for val in row))