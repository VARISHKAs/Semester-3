from __future__ import annotations
from pathlib import Path

ALPHABET = "ACGT-"
CHAR_TO_IDX = {c: i for i, c in enumerate(ALPHABET)}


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


def small_parsimony(tree_str: str, leaf_seqs: dict[str, str]) -> tuple[int, dict[str, str]]:
    children, names = parse_newick_named(tree_str)
    num_nodes = len(children)
    seq_len = len(next(iter(leaf_seqs.values())))
    internal_nodes = [u for u in range(num_nodes) if children[u]]

    # Постпорядок для обхода снизу вверх и сверху вниз
    postorder: list[int] = []
    dfs_stack: list[tuple[int, bool]] = [(0, False)]
    while dfs_stack:
        u, seen = dfs_stack.pop()
        if seen:
            postorder.append(u)
            continue
        dfs_stack.append((u, True))
        for v in children[u]:
            dfs_stack.append((v, False))
    preorder = list(reversed(postorder))

    reconstructed: dict[int, list[str]] = {u: [] for u in internal_nodes}
    total_score = 0
    inf = 10**9

    for col in range(seq_len):
        dp = [[inf] * 5 for _ in range(num_nodes)]
        for u in postorder:
            if not children[u]:
                dp[u][CHAR_TO_IDX[leaf_seqs[names[u]][col]]] = 0
            else:
                for b in range(5):
                    s = 0
                    for v in children[u]:
                        best_v = inf
                        for b2 in range(5):
                            c = dp[v][b2] + (0 if b == b2 else 1)
                            if c < best_v:
                                best_v = c
                        s += best_v
                    dp[u][b] = s

        chosen = [0] * num_nodes
        root_b = min(range(5), key=lambda b: dp[0][b])
        chosen[0] = root_b
        total_score += dp[0][root_b]
        reconstructed[0].append(ALPHABET[root_b])

        for u in preorder:
            pu_b = chosen[u]
            for v in children[u]:
                if not children[v]:
                    chosen[v] = CHAR_TO_IDX[leaf_seqs[names[v]][col]]
                else:
                    best_b = min(range(5), key=lambda b: dp[v][b] + (0 if b == pu_b else 1))
                    chosen[v] = best_b
                    reconstructed[v].append(ALPHABET[best_b])

    internal_fasta = {names[u]: "".join(reconstructed[u]) for u in internal_nodes}
    return total_score, internal_fasta


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    lines = (data_dir / "rosalind_alph.txt").read_text(encoding="utf-8").splitlines()
    tree_lines = []
    fasta_start = 0
    for idx, line in enumerate(lines):
        if line.strip().startswith(">"):
            fasta_start = idx
            break
        if line.strip():
            tree_lines.append(line.strip())

    tree_str = "".join(tree_lines)
    leaf_seqs = parse_fasta_dict(lines[fasta_start:])
    score, internal_seqs = small_parsimony(tree_str, leaf_seqs)

    out_lines = [str(score)]
    for name, seq in internal_seqs.items():
        out_lines.append(f">{name}")
        out_lines.append(seq)

    out_path = data_dir / "rosalind_alph_out.txt"
    out_path.write_text("\n".join(out_lines), encoding="utf-8")
    print(f"Готово! Счёт парсимонии: {score}. Ответ сохранён в {out_path}")