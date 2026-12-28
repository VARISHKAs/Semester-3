from __future__ import annotations
import heapq
from pathlib import Path


def breakpoints(arr: tuple[int, ...]) -> int:
    n = len(arr)
    bp = (arr[0] != 1) + (arr[-1] != n)
    for i in range(n - 1):
        if abs(arr[i] - arr[i + 1]) != 1:
            bp += 1
    return bp


def sort_by_reversals(p: list[int], q: list[int]) -> list[tuple[int, int]]:
    pos_in_q = {val: idx + 1 for idx, val in enumerate(q)}
    start = tuple(pos_in_q[x] for x in p)
    n = len(start)
    target = tuple(range(1, n + 1))

    if start == target:
        return []

    h0 = (breakpoints(start) + 1) // 2
    heap: list[tuple[int, int, tuple[int, ...]]] = [(h0, 0, start)]
    best_g = {start: 0}
    parent: dict[tuple[int, ...], tuple[tuple[int, ...], int, int]] = {}

    while heap:
        _, g, state = heapq.heappop(heap)
        if state == target:
            break
        if g > best_g[state]:
            continue

        ng = g + 1
        for i in range(n - 1):
            for j in range(i + 2, n + 1):
                nxt = state[:i] + state[i:j][::-1] + state[j:]
                if ng < best_g.get(nxt, 100):
                    best_g[nxt] = ng
                    parent[nxt] = (state, i + 1, j)
                    h = (breakpoints(nxt) + 1) // 2
                    heapq.heappush(heap, (ng + h, ng, nxt))

    moves = []
    curr = target
    while curr != start:
        prev, l, r = parent[curr]
        moves.append((l, r))
        curr = prev
    moves.reverse()
    return moves


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_sort.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    p = list(map(int, lines[0].split()))
    q = list(map(int, lines[1].split()))

    moves = sort_by_reversals(p, q)
    print(len(moves))
    for l, r in moves:
        print(l, r)