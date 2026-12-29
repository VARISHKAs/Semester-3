from __future__ import annotations
from pathlib import Path


def parse_newick_splits(tree_str: str, taxon_to_idx: dict[str, int]) -> set[str]:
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

    total_taxa = len(taxon_to_idx)
    splits: set[str] = set()

    def dfs(node: int) -> set[int]:
        if not children[node]:
            return {taxon_to_idx[names[node]]}
        leaves: set[int] = set()
        for ch in children[node]:
            leaves |= dfs(ch)
        if node != 0 and 2 <= len(leaves) <= total_taxa - 2:
            flip = 0 in leaves
            row = "".join(("0" if flip else "1") if idx in leaves else ("1" if flip else "0") for idx in range(total_taxa))
            splits.add(row)
        return leaves

    dfs(0)
    return splits


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_sptd.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    taxa = lines[0].split()
    taxon_to_idx = {name: idx for idx, name in enumerate(taxa)}

    s1 = parse_newick_splits(lines[1], taxon_to_idx)
    s2 = parse_newick_splits(lines[2], taxon_to_idx)
    print(len(s1 ^ s2))