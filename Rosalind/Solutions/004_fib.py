from pathlib import Path


def rabbits(n: int, k: int) -> int:
    if n <= 2:
        return 1
    prev2, prev1 = 1, 1
    for _ in range(3, n + 1):
        prev2, prev1 = prev1, prev1 + k * prev2
    return prev1


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "data" / "rosalind_fib.txt"
    n, k = map(int, data_path.read_text(encoding="utf-8").split())
    print(rabbits(n, k))