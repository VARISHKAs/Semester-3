from pathlib import Path


def expected_dominant_offspring(counts: list[int]) -> float:
    probs = (1.0, 1.0, 1.0, 0.75, 0.5, 0.0)
    return 2.0 * sum(c * p for c, p in zip(counts, probs))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_iev.txt"
    counts = list(map(int, data_path.read_text(encoding="utf-8").split()))
    print(expected_dominant_offspring(counts))