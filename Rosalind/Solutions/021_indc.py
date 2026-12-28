from __future__ import annotations
import math
from pathlib import Path


def independent_segregation(n: int) -> list[float]:
    total = 2 * n
    p = 0.5 ** total
    result = []
    for k in range(1, total + 1):
        prob = sum(math.comb(total, i) for i in range(k, total + 1)) * p
        result.append(math.log10(prob))
    return result


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_indc.txt"
    n = int(data_path.read_text(encoding="utf-8").strip())
    ans = independent_segregation(n)
    print(" ".join(f"{x:.4f}" for x in ans))