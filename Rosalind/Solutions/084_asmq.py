from __future__ import annotations
from pathlib import Path


def n_statistic(lengths: list[int], threshold_ratio: float) -> int:
    total = sum(lengths)
    target = total * threshold_ratio
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= target:
            return length
    return 0


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_asmq.txt"
    lengths = [len(line.strip()) for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    print(n_statistic(lengths, 0.5), n_statistic(lengths, 0.75))