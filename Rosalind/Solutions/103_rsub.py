from __future__ import annotations
from pathlib import Path


def parse_newick_named(tree_str: str) -> tuple[list[list[int]], dict[int, str]]:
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


def parse_fasta_dict(lines: list[str]) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    curr_id: str | None = None
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            curr_id = line[1:].strip()
            records[curr_id] = []
        elif curr_id is not None:
            records[curr_id].append(line)
    return {k: "".join(v) for k, v in records.items()}


def find_reversing_substitutions(tree_str: str, seqs: dict[str, str]) -> list[str]:
    children, names = parse_newick_named(tree_str)
    seq_len = len(next(iter(seqs.values())))
    results: list[str] = []

    for pos in range(seq_len):
        stack: list[tuple[int, tuple[str, str, str] | None]] = [(0, None)]
        while stack:
            u, last_mut = stack.pop()
            u_name = names[u]
            u_base = seqs[u_name][pos]

            for v in children[u]:
                v_name = names[v]
                v_base = seqs[v_name][pos]
                if v_base == u_base:
                    stack.append((v, last_mut))
                else:
                    if last_mut is not None and v_base == last_mut[1]:
                        mut_node, from_b, to_b = last_mut
                        results.append(f"{mut_node} {v_name} {pos + 1} {from_b}->{to_b}->{v_base}")
                    stack.append((v, (v_name, u_base, v_base)))

    return results


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_rsub.txt"
    lines = data_path.read_text(encoding="utf-8").splitlines()
    tree_lines = []
    fasta_start = 0
    for idx, line in enumerate(lines):
        if line.strip().startswith(">"):
            fasta_start = idx
            break
        if line.strip():
            tree_lines.append(line.strip())

    tree_str = "".join(tree_lines)
    seqs = parse_fasta_dict(lines[fasta_start:])
    for item in find_reversing_substitutions(tree_str, seqs):
        print(item)