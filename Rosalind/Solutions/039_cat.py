from functools import lru_cache
from pathlib import Path

COMPLEMENT = {"A": "U", "U": "A", "C": "G", "G": "C"}
MOD = 1_000_000


def parse_fasta_single(filepath: Path) -> str:
    lines = filepath.read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if line.strip() and not line.startswith(">"))


def count_noncrossing_matchings(rna: str) -> int:
    @lru_cache(maxsize=None)
    def dp(i: int, j: int) -> int:
        if i >= j:
            return 1
        total = 0
        target = COMPLEMENT[rna[i]]
        for k in range(i + 1, j, 2):
            if rna[k] == target:
                total = (total + dp(i + 1, k) * dp(k + 1, j)) % MOD
        return total

    return dp(0, len(rna))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_cat.txt"
    rna = parse_fasta_single(data_path)
    print(count_noncrossing_matchings(rna))