import math
from pathlib import Path


def independent_alleles_prob(k: int, n: int) -> float:
    total = 2 ** k
    p = 0.25
    return sum(
        math.comb(total, i) * (p ** i) * ((1 - p) ** (total - i))
        for i in range(n, total + 1)
    )


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_lia.txt"
    k, n = map(int, data_path.read_text(encoding="utf-8").split())
    print(f"{independent_alleles_prob(k, n):.3f}")