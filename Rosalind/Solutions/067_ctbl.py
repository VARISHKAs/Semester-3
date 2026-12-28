from __future__ import annotations
from pathlib import Path


def parse_newick_children(tree_str: str) -> tuple[list[list[int]], dict[int, str]]:
    children: list[list[int]] = [[]]
    names: dict[int, str] = {}
    stack: list[int] = []
    curr = 0
    i = 0
    n = len(tree_str)

    while i < n:
        ch = tree_str[i]
        if ch in " \t\r\n":
            i += 1
        elif ch == "(":
            child = len(children)
            children.append([])
            children[curr].append(child)
            stack.append(curr)
            curr = child
            i += 1
        elif ch == ",":
            sib = len(children)
            children.append([])
            children[stack[-1]].append(sib)
            curr = sib
            i += 1
        elif ch == ")":
            curr = stack.pop()
            i += 1
        elif ch == ";":
            break
        else:
            j = i
            while j < n and tree_str[j] not in "(),;":
                j += 1
            label = tree_str[i:j].strip()
            if label:
                names[curr] = label
            i = j

    return children, names


def character_table(tree_str: str) -> list[str]:
    children, names = parse_newick_children(tree_str)
    taxa = sorted(names.values())
    taxon_to_idx = {name: idx for idx, name in enumerate(taxa)}
    total_taxa = len(taxa)

    splits: set[str] = set()

    def collect_leaves(node: int) -> set[int]:
        if not children[node]:
            return {taxon_to_idx[names[node]]}
        leaves: set[int] = set()
        for ch in children[node]:
            leaves |= collect_leaves(ch)
        if node != 0 and 2 <= len(leaves) <= total_taxa - 2:
            flip = 0 in leaves
            row = "".join(("0" if flip else "1") if i in leaves else ("1" if flip else "0") for i in range(total_taxa))
            splits.add(row)
        return leaves

    collect_leaves(0)
    return sorted(splits)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_ctbl.txt"
    tree_str = data_path.read_text(encoding="utf-8").strip()
    for row in character_table(tree_str):
        print(row)