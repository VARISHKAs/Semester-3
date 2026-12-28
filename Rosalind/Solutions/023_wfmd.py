import math
from pathlib import Path


def wright_fisher_recessive(n: int, m: int, g: int, k: int) -> float:
    total_alleles = 2 * n
    dp = [0.0] * (total_alleles + 1)
    dp[total_alleles - m] = 1.0  # стартовое число рецессивных аллелей

    for _ in range(g):
        next_dp = [0.0] * (total_alleles + 1)
        for i, prob_i in enumerate(dp):
            if prob_i == 0.0:
                continue
            p = i / total_alleles
            for j in range(total_alleles + 1):
                trans = math.comb(total_alleles, j) * (p ** j) * ((1.0 - p) ** (total_alleles - j))
                next_dp[j] += prob_i * trans
        dp = next_dp

    return sum(dp[k:])


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_wfmd.txt"
    n, m, g, k = map(int, data_path.read_text(encoding="utf-8").split())
    print(f"{wright_fisher_recessive(n, m, g, k):.6f}")