from __future__ import annotations
import math
from pathlib import Path


def carrier_probabilities(recessive_homozygous: list[float]) -> list[float]:
    result = []
    for q2 in recessive_homozygous:
        q = math.sqrt(q2)
        result.append(2.0 * q - q2)
    return result


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_afrq.txt"
    a = list(map(float, data_path.read_text(encoding="utf-8").split()))
    print(" ".join(f"{x:.3f}" for x in carrier_probabilities(a)))