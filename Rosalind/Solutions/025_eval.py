from __future__ import annotations
from pathlib import Path


def expected_restriction_sites(n: int, s: str, gc_contents: list[float]) -> list[float]:
    windows = max(0, n - len(s) + 1)
    gc_count = s.count("G") + s.count("C")
    at_count = len(s) - gc_count

    results = []
    for gc in gc_contents:
        p_gc = gc / 2.0
        p_at = (1.0 - gc) / 2.0
        prob = (p_gc ** gc_count) * (p_at ** at_count)
        results.append(windows * prob)
    return results


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_eval.txt"
    lines = data_path.read_text(encoding="utf-8").strip().splitlines()
    n = int(lines[0].strip())
    s = lines[1].strip()
    a = list(map(float, lines[2].split()))

    ans = expected_restriction_sites(n, s, a)
    print(" ".join(f"{val:.6f}" for val in ans))