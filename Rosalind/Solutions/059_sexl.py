from __future__ import annotations
from pathlib import Path


def female_carrier_probs(male_affected: list[float]) -> list[float]:
    return [2.0 * q * (1.0 - q) for q in male_affected]


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_sexl.txt"
    a = list(map(float, data_path.read_text(encoding="utf-8").split()))
    print(" ".join(f"{p:.6f}" for p in female_carrier_probs(a)))