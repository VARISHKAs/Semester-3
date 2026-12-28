from __future__ import annotations
from pathlib import Path


def newick_distance(tree_str: str, x: str, y: str) -> int:
    parent = [-1]
    depth = [0]
    names: dict[str, int] = {}
    stack: list[int] = []
    curr = 0
    i = 0
    n = len(tree_str)

    while i < n:
        ch = tree_str[i]
        if ch in " \t\r\n":
            i += 1
        elif ch == "(":
            child = len(parent)
            parent.append(curr)
            depth.append(depth[curr] + 1)
            stack.append(curr)
            curr = child
            i += 1
        elif ch == ",":
            sib = len(parent)
            p = stack[-1]
            parent.append(p)
            depth.append(depth[p] + 1)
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
                names[label] = curr
            i = j

    u, v = names[x], names[y]
    dist = 0
    while depth[u] > depth[v]:
        u = parent[u]
        dist += 1
    while depth[v] > depth[u]:
        v = parent[v]
        dist += 1
    while u != v:
        u = parent[u]
        v = parent[v]
        dist += 2
    return dist


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_nwck.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]

    ans = []
    for i in range(0, len(lines), 2):
        tree_str = lines[i]
        x, y = lines[i + 1].split()
        ans.append(newick_distance(tree_str, x, y))

    print(*ans)