from __future__ import annotations
from pathlib import Path
from typing import Any


def insert_leaf(node: Any, new_leaf: str) -> list[Any]:
    results: list[Any] = [(node, new_leaf)]
    if isinstance(node, tuple):
        left, right = node
        for new_left in insert_leaf(left, new_leaf):
            results.append((new_left, right))
        for new_right in insert_leaf(right, new_leaf):
            results.append((left, new_right))
    return results


def format_subtree(node: Any) -> str:
    if isinstance(node, str):
        return node
    return f"({format_subtree(node[0])},{format_subtree(node[1])})"


def enumerate_unrooted_trees(species: list[str]) -> list[str]:
    trees: list[tuple[Any, Any, Any]] = [(species[0], species[1], species[2])]

    for leaf in species[3:]:
        next_trees: list[tuple[Any, Any, Any]] = []
        for a, b, c in trees:
            for na in insert_leaf(a, leaf):
                next_trees.append((na, b, c))
            for nb in insert_leaf(b, leaf):
                next_trees.append((a, nb, c))
            for nc in insert_leaf(c, leaf):
                next_trees.append((a, b, nc))
        trees = next_trees

    return [f"({format_subtree(a)},{format_subtree(b)},{format_subtree(c)});" for a, b, c in trees]


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    species = (data_dir / "rosalind_eubt.txt").read_text(encoding="utf-8").split()

    out = enumerate_unrooted_trees(species)
    out_path = data_dir / "rosalind_eubt_out.txt"
    out_path.write_text("\n".join(out), encoding="utf-8")
    print(f"Готово! Деревьев: {len(out)}. Ответ сохранён в {out_path}")