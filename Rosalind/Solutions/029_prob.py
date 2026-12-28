from __future__ import annotations
import math
from pathlib import Path


def random_string_log_probs(dna: str, gc_contents: list[float]) -> list[float]:
    gc_count = dna.count("G") + dna.count("C")
    at_count = len(dna) - gc_count

    result = []
    for gc in gc_contents:
        log_p = gc_count * math.log10(gc / 2.0) + at_count * math.log10((1.0 - gc) / 2.0)
        result.append(log_p)
    return result


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_prob.txt"
    lines = data_path.read_text(encoding="utf-8").strip().splitlines()
    dna = lines[0].strip()
    a = list(map(float, lines[1].split()))

    ans = random_string_log_probs(dna, a)
    print(" ".join(f"{x:.3f}" for x in ans))