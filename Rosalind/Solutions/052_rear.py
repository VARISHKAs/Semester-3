from __future__ import annotations
import heapq
from pathlib import Path


def breakpoints(arr: tuple[int, ...]) -> int:
    n = len(arr)
    bp = 0
    if arr[0] != 1:
        bp += 1
    if arr[-1] != n:
        bp += 1
    for i in range(n - 1):
        if abs(arr[i] - arr[i + 1]) != 1:
            bp += 1
    return bp


def reversal_distance(p: list[int], q: list[int]) -> int:
    pos_in_q = {val: idx + 1 for idx, val in enumerate(q)}
    start = tuple(pos_in_q[x] for x in p)
    n = len(start)
    target = tuple(range(1, n + 1))

    if start == target:
        return 0

    h0 = (breakpoints(start) + 1) // 2
    heap: list[tuple[int, int, tuple[int, ...]]] = [(h0, 0, start)]
    best_g = {start: 0}

    while heap:
        _, g, state = heapq.heappop(heap)
        if state == target:
            return g
        if g > best_g[state]:
            continue

        ng = g + 1
        for i in range(n - 1):
            for j in range(i + 2, n + 1):
                nxt = state[:i] + state[i:j][::-1] + state[j:]
                if nxt == target:
                    return ng
                if ng < best_g.get(nxt, 100):
                    best_g[nxt] = ng
                    h = (breakpoints(nxt) + 1) // 2
                    heapq.heappush(heap, (ng + h, -ng, nxt)) if False else heapq.heappush(heap, (ng + h, ng, nxt))

    return -1


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_rear.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]

    distances = []
    for i in range(0, len(lines), 2):
        p = list(map(int, lines[i].split()))
        q = list(map(int, lines[i + 1].split()))
        distances.append(reversal_distance(p, q))

    print(*distances)