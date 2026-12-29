from __future__ import annotations
from collections import Counter
from pathlib import Path


def turnpike(distances: list[int]) -> list[int]:
    counts = Counter(distances)
    width = max(counts)
    counts[width] -= 1
    if counts[width] == 0:
        del counts[width]

    x = [0, width]

    def backtrack() -> list[int] | None:
        if not counts:
            return sorted(x)
        y = max(counts)
        for cand in (y, width - y):
            diffs = Counter(abs(cand - pt) for pt in x)
            if all(counts[d] >= cnt for d, cnt in diffs.items()):
                for d, cnt in diffs.items():
                    counts[d] -= cnt
                    if counts[d] == 0:
                        del counts[d]
                x.append(cand)
                res = backtrack()
                if res is not None:
                    return res
                x.pop()
                for d, cnt in diffs.items():
                    counts[d] += cnt
        return None

    return backtrack() or []


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_pdpl.txt"
    distances = list(map(int, data_path.read_text(encoding="utf-8").split()))
    print(*turnpike(distances))