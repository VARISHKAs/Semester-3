from __future__ import annotations
from collections import Counter
from pathlib import Path


def spectral_convolution(s1: list[float], s2: list[float]) -> tuple[int, float]:
    diffs = Counter(round(a - b, 5) for a in s1 for b in s2)
    shift, count = diffs.most_common(1)[0]
    return count, abs(shift)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_conv.txt"
    lines = data_path.read_text(encoding="utf-8").strip().splitlines()
    s1 = list(map(float, lines[0].split()))
    s2 = list(map(float, lines[1].split()))

    count, shift = spectral_convolution(s1, s2)
    print(count)
    print(shift)