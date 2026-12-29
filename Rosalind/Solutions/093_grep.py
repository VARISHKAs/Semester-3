from __future__ import annotations
from collections import Counter, defaultdict
from pathlib import Path


def assemble_all_circular(kmers: list[str]) -> list[str]:
    k = len(kmers[0]) - 1
    total_edges = len(kmers)
    adj: dict[str, list[str]] = defaultdict(list)
    edge_counts: Counter[tuple[str, str]] = Counter()

    for km in kmers[1:]:
        u, v = km[:-1], km[1:]
        if edge_counts[(u, v)] == 0:
            adj[u].append(v)
        edge_counts[(u, v)] += 1

    start_node = kmers[0][:-1]
    curr_node = kmers[0][1:]
    results: set[str] = set()
    path = [kmers[0]]

    def dfs(u: str, used: int) -> None:
        if used == total_edges:
            if u == start_node:
                results.add("".join(path)[:total_edges])
            return
        for v in adj[u]:
            if edge_counts[(u, v)] > 0:
                edge_counts[(u, v)] -= 1
                path.append(v[-1])
                dfs(v, used + 1)
                path.pop()
                edge_counts[(u, v)] += 1

    dfs(curr_node, 1)
    return sorted(results)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_grep.txt"
    kmers = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    for res in assemble_all_circular(kmers):
        print(res)