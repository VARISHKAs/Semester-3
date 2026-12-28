from pathlib import Path


def dominant_phenotype_prob(k: int, m: int, n: int) -> float:
    total = k + m + n
    total_pairs = total * (total - 1)
    recessive_outcomes = (
        n * (n - 1)
        + 2 * m * n * 0.5
        + m * (m - 1) * 0.25
    )
    return 1.0 - (recessive_outcomes / total_pairs)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_iprb.txt"
    k, m, n = map(int, data_path.read_text(encoding="utf-8").split())
    print(f"{dominant_phenotype_prob(k, m, n):.5f}")