from __future__ import annotations
from collections import defaultdict
from pathlib import Path


def longest_multiple_repeat(s: str, k: int, edges: list[tuple[str, str, int, int]]) -> str:
    children: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    all_children: set[str] = set()
    all_parents: set[str] = set()
    parent_edge: dict[str, tuple[str, int, int]] = {}

    for u, v, loc, length in edges:
        children[u].append((v, loc, length))
        all_parents.add(u)
        all_children.add(v)
        parent_edge[v] = (u, loc, length)

    root = (all_parents - all_children).pop()

    # Итеративный обход в прямом и обратном порядке (без переполнения стека)
    order: list[str] = []
    path_len: dict[str, int] = {root: 0}
    stack = [root]
    while stack:
        node = stack.pop()
        order.append(node)
        for ch, _, length in children[node]:
            path_len[ch] = path_len[node] + length
            stack.append(ch)

    leaf_count: dict[str, int] = {}
    best_node = root
    best_len = 0

    for node in reversed(order):
        if not children[node]:
            leaf_count[node] = 1
        else:
            leaf_count[node] = sum(leaf_count[ch] for ch, _, _ in children[node])
            if node != root and leaf_count[node] >= k and path_len[node] > best_len:
                best_len = path_len[node]
                best_node = node

    parts = []
    curr = best_node
    while curr != root:
        p, loc, length = parent_edge[curr]
        parts.append(s[loc - 1:loc - 1 + length])
        curr = p
    return "".join(reversed(parts))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_lrep.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    s = lines[0]
    k = int(lines[1])
    edges = []
    for line in lines[2:]:
        u, v, loc_s, len_s = line.split()
        edges.append((u, v, int(loc_s), int(len_s)))

    print(longest_multiple_repeat(s, k, edges))