import math
from pathlib import Path


def partial_permutations(n: int, k: int) -> int:
    return math.perm(n, k) % 1_000_000


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_pper.txt"
    n, k = map(int, data_path.read_text(encoding="utf-8").split())
    print(partial_permutations(n, k))