from pathlib import Path

MOD = 1_000_000


def count_unrooted_binary_trees(n: int) -> int:
    res = 1
    for k in range(3, 2 * n - 4, 2):
        res = (res * k) % MOD
    return res


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_cunr.txt"
    n = int(data_path.read_text(encoding="utf-8").strip())
    print(count_unrooted_binary_trees(n))