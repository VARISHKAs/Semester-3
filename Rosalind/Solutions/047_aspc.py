import math
from pathlib import Path


def sum_combinations(n: int, m: int) -> int:
    return sum(math.comb(n, k) for k in range(m, n + 1)) % 1_000_000


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_aspc.txt"
    n, m = map(int, data_path.read_text(encoding="utf-8").split())
    print(sum_combinations(n, m))