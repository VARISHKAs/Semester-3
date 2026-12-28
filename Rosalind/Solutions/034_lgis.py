from __future__ import annotations
from bisect import bisect_left
from pathlib import Path


def longest_increasing_subsequence(seq: list[int]) -> list[int]:
    tails_val: list[int] = []
    tails_idx: list[int] = []
    parent = [-1] * len(seq)

    for i, x in enumerate(seq):
        pos = bisect_left(tails_val, x)
        if pos == len(tails_val):
            tails_val.append(x)
            tails_idx.append(i)
        else:
            tails_val[pos] = x
            tails_idx[pos] = i
        if pos > 0:
            parent[i] = tails_idx[pos - 1]

    result = []
    curr = tails_idx[-1]
    while curr != -1:
        result.append(seq[curr])
        curr = parent[curr]
    result.reverse()
    return result


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_lgis.txt"
    numbers = list(map(int, data_path.read_text(encoding="utf-8").split()))
    perm = numbers[1:]

    inc = longest_increasing_subsequence(perm)
    dec = [-x for x in longest_increasing_subsequence([-x for x in perm])]

    print(*inc)
    print(*dec)