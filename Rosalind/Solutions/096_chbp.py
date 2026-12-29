from __future__ import annotations
from pathlib import Path
from typing import Any


def build_tree_from_characters(species: list[str], rows: list[str]) -> str:
    n = len(species)
    clades: set[frozenset[int]] = {frozenset(range(1, n))}
    for i in range(1, n):
        clades.add(frozenset([i]))

    for row in rows:
        if row[0] == "1":
            clade = frozenset(i for i in range(1, n) if row[i] == "0")
        else:
            clade = frozenset(i for i in range(1, n) if row[i] == "1")
        if 1 <= len(clade) <= n - 2:
            clades.add(clade)

    sorted_clades = sorted(clades, key=len)
    children: dict[frozenset[int], list[frozenset[int]]] = {c: [] for c in sorted_clades}

    for idx, c in enumerate(sorted_clades):
        if len(c) == 1:
            continue
        # Находим максимальные собственные подклады внутри c
        sub = []
        for prev in reversed(sorted_clades[:idx]):
            if prev < c and not any(prev < already for already in sub):
                sub.append(prev)
        children[c] = sub

    def to_binary_node(clade: frozenset[int]) -> Any:
        if len(clade) == 1:
            return species[next(iter(clade))]
        sub_nodes = [to_binary_node(ch) for ch in children[clade]]
        curr = sub_nodes[0]
        for nxt in sub_nodes[1:]:
            curr = (curr, nxt)
        return curr

    def format_node(node: Any) -> str:
        if isinstance(node, str):
            return node
        return f"({format_node(node[0])},{format_node(node[1])})"

    root_sub = to_binary_node(frozenset(range(1, n)))
    if isinstance(root_sub, tuple):
        return f"({species[0]},{format_node(root_sub[0])},{format_node(root_sub[1])});"
    return f"({species[0]},{format_node(root_sub)});"


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_chbp.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    species = lines[0].split()
    rows = lines[1:]
    print(build_tree_from_characters(species, rows))