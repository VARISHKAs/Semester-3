from __future__ import annotations
from pathlib import Path


def maximal_repeats(s: str, min_len: int = 20) -> list[str]:
    text = s + "$"
    n = len(text)
    children: list[dict[str, int]] = [{}]
    leaf_start: dict[int, int] = {}

    for start in range(n):
        curr = 0
        for ch in text[start:]:
            if ch not in children[curr]:
                children[curr][ch] = len(children)
                children.append({})
            curr = children[curr][ch]
        leaf_start[curr] = start

    # Сжимаем неразветвляющиеся цепочки
    comp_children: dict[int, list[tuple[int, str]]] = {0: []}
    stack: list[tuple[int, int, str]] = [(0, child, ch) for ch, child in children[0].items()]
    depth: dict[int, int] = {0: 0}
    comp_leaf: dict[int, int] = {}

    while stack:
        parent, node, label = stack.pop()
        while len(children[node]) == 1:
            next_ch, next_node = next(iter(children[node].items()))
            label += next_ch
            node = next_node
        comp_children.setdefault(parent, []).append((node, label))
        comp_children.setdefault(node, [])
        depth[node] = depth[parent] + len(label)
        if not children[node]:
            comp_leaf[node] = leaf_start[node]
        else:
            for next_ch, next_node in children[node].items():
                stack.append((node, next_node, next_ch))

    # Итеративный обход снизу вверх для сбора левых символов
    order: list[int] = []
    parent_edge: dict[int, tuple[int, str]] = {}
    dfs_stack = [0]
    while dfs_stack:
        u = dfs_stack.pop()
        order.append(u)
        for v, label in comp_children[u]:
            parent_edge[v] = (u, label)
            dfs_stack.append(v)

    left_chars: dict[int, set[str]] = {}
    repeats: list[str] = []

    for u in reversed(order):
        if u in comp_leaf:
            pos = comp_leaf[u]
            left_chars[u] = {"^" if pos == 0 else text[pos - 1]}
        else:
            chars: set[str] = set()
            for v, _ in comp_children[u]:
                chars |= left_chars[v]
            left_chars[u] = chars
            if u != 0 and depth[u] >= min_len and len(chars) >= 2:
                parts = []
                cur = u
                while cur != 0:
                    p, lbl = parent_edge[cur]
                    parts.append(lbl)
                    cur = p
                repeats.append("".join(reversed(parts)))

    return repeats


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_mrep.txt"
    s = data_path.read_text(encoding="utf-8").strip()
    for rep in maximal_repeats(s, min_len=20):
        print(rep)