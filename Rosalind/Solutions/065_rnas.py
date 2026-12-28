from functools import lru_cache
from pathlib import Path

VALID_PAIRS = {
    ("A", "U"), ("U", "A"),
    ("C", "G"), ("G", "C"),
    ("G", "U"), ("U", "G"),
}


def count_wobble_matchings(rna: str) -> int:
    @lru_cache(maxsize=None)
    def dp(i: int, j: int) -> int:
        if j - i <= 4:
            return 1
        total = dp(i + 1, j)
        for k in range(i + 4, j):
            if (rna[i], rna[k]) in VALID_PAIRS:
                total += dp(i + 1, k) * dp(k + 1, j)
        return total

    return dp(0, len(rna))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_rnas.txt"
    rna = "".join(data_path.read_text(encoding="utf-8").split())
    print(count_wobble_matchings(rna))