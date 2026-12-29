from __future__ import annotations
from pathlib import Path


def parse_unrooted_binary(tree_str: str, taxon_to_idx: dict[str, int]) -> tuple[list[tuple[int, int]], list[int], int]:
    n = len(taxon_to_idx)
    adj: list[list[int]] = [[]]
    names: dict[int, int] = {}
    stack: list[int] = []
    curr = 0
    i = 0
    length = len(tree_str)

    while i < length:
        ch = tree_str[i]
        if ch in " \t\r\n":
            i += 1
        elif ch == "(":
            child = len(adj)
            adj.append([])
            adj[curr].append(child)
            adj[child].append(curr)
            stack.append(curr)
            curr = child
            i += 1
        elif ch == ",":
            sib = len(adj)
            adj.append([])
            p = stack[-1]
            adj[p].append(sib)
            adj[sib].append(p)
            curr = sib
            i += 1
        elif ch == ")":
            curr = stack.pop()
            i += 1
        elif ch == ";":
            break
        else:
            j = i
            while j < length and tree_str[j] not in "(),;":
                j += 1
            label = tree_str[i:j].strip()
            if label:
                names[curr] = taxon_to_idx[label]
            i = j

    # Убираем фиктивный корень степени 2, если такой есть
    if len(adj[0]) == 2:
        a, b = adj[0]
        adj[a] = [x for x in adj[a] if x != 0] + [b]
        adj[b] = [x for x in adj[b] if x != 0] + [a]
        adj[0] = []

    leaf_node = next(node for node, tid in names.items() if tid == 0)
    root = adj[leaf_node][0]

    # Переподвешиваем дерево так, чтобы лист 0 был снаружи root
    children: list[tuple[int, int]] = [(-1, -1)] * len(adj)
    postorder: list[int] = []
    dfs_stack: list[tuple[int, int, bool]] = [(root, leaf_node, False)]

    while dfs_stack:
        u, p, visited = dfs_stack.pop()
        if visited:
            postorder.append(u)
            continue
        dfs_stack.append((u, p, True))
        nbrs = [v for v in adj[u] if v != p]
        if len(nbrs) == 2:
            children[u] = (nbrs[0], nbrs[1])
            dfs_stack.append((nbrs[0], u, False))
            dfs_stack.append((nbrs[1], u, False))

    # Перенумеровываем вершины: листья 0..n-1 (без 0: 1..n-1), внутренние дальше
    # Но проще хранить отображение node -> leaf_id (если лист) и считать dp
    leaf_id = [-1] * len(adj)
    for node, tid in names.items():
        leaf_id[node] = tid

    return children, postorder, leaf_id


def quartet_distance(taxa: list[str], t1_str: str, t2_str: str) -> int:
    n = len(taxa)
    taxon_to_idx = {name: i for i, name in enumerate(taxa)}

    ch1, post1, leaf1 = parse_unrooted_binary(t1_str, taxon_to_idx)
    ch2, post2, leaf2 = parse_unrooted_binary(t2_str, taxon_to_idx)

    # Компактные ID для узлов (листья 0..n-1 не считая 0, и внутренние узлы)
    internal1 = [u for u in post1 if ch1[u][0] != -1]
    internal2 = [v for v in post2 if ch2[v][0] != -1]

    size1 = [0] * len(ch1)
    for u in post1:
        if ch1[u][0] == -1:
            size1[u] = 1
        else:
            size1[u] = size1[ch1[u][0]] + size1[ch1[u][1]]

    size2 = [0] * len(ch2)
    for v in post2:
        if ch2[v][0] == -1:
            size2[v] = 1
        else:
            size2[v] = size2[ch2[v][0]] + size2[ch2[v][1]]

    # Положение каждого листа (1..n-1) в дереве T2
    leaf_node2 = [0] * n
    for v in post2:
        if ch2[v][0] == -1:
            leaf_node2[leaf2[v]] = v

    # dp[u][v] = размер пересечения поддеревьев u в T1 и v в T2
    dp: list[list[int]] = [[0] * len(ch2) for _ in range(len(ch1))]

    for u in post1:
        if ch1[u][0] == -1:
            tid = leaf1[u]
            v = leaf_node2[tid]
            dp[u][v] = 1
        else:
            lu, ru = ch1[u]
            row_u = dp[u]
            row_l = dp[lu]
            row_r = dp[ru]
            for v in post2:
                row_u[v] = row_l[v] + row_r[v]

    # Достраиваем dp по дереву T2 (выше уже посчитаны листья T2, но нужно суммирование по T2!)
    # Пересчитаем чисто снизу вверх по T1 и T2:
    for u in post1:
        row_u = dp[u]
        if ch1[u][0] == -1:
            tid = leaf1[u]
            for v in post2:
                if ch2[v][0] != -1:
                    lv, rv = ch2[v]
                    row_u[v] = row_u[lv] + row_u[rv]
        else:
            lu, ru = ch1[u]
            row_l = dp[lu]
            row_r = dp[ru]
            for v in post2:
                row_u[v] = row_l[v] + row_r[v]

    shared_x2 = 0
    for u in internal1:
        lu, ru = ch1[u]
        sl, sr = size1[lu], size1[ru]
        sp = n - sl - sr
        row_l = dp[lu]
        row_r = dp[ru]

        for v in internal2:
            lv, rv = ch2[v]
            tl, tr = size2[lv], size2[rv]
            m00 = row_l[lv]
            m01 = row_l[rv]
            m02 = sl - m00 - m01
            m10 = row_r[lv]
            m11 = row_r[rv]
            m12 = sr - m10 - m11
            m20 = tl - m00 - m10
            m21 = tr - m01 - m11
            m22 = sp - m20 - m21

            if m00 >= 2:
                shared_x2 += (m00 * (m00 - 1) // 2) * (m11 * m22 + m12 * m21)
            if m01 >= 2:
                shared_x2 += (m01 * (m01 - 1) // 2) * (m10 * m22 + m12 * m20)
            if m02 >= 2:
                shared_x2 += (m02 * (m02 - 1) // 2) * (m10 * m21 + m11 * m20)
            if m10 >= 2:
                shared_x2 += (m10 * (m10 - 1) // 2) * (m01 * m22 + m02 * m21)
            if m11 >= 2:
                shared_x2 += (m11 * (m11 - 1) // 2) * (m00 * m22 + m02 * m20)
            if m12 >= 2:
                shared_x2 += (m12 * (m12 - 1) // 2) * (m00 * m21 + m01 * m20)
            if m20 >= 2:
                shared_x2 += (m20 * (m20 - 1) // 2) * (m01 * m12 + m02 * m11)
            if m21 >= 2:
                shared_x2 += (m21 * (m21 - 1) // 2) * (m00 * m12 + m02 * m10)
            if m22 >= 2:
                shared_x2 += (m22 * (m22 - 1) // 2) * (m00 * m11 + m01 * m10)

    total_quartets = n * (n - 1) * (n - 2) * (n - 3) // 24
    return 2 * total_quartets - shared_x2


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_qrtd.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    taxa = lines[0].split()
    print(quartet_distance(taxa, lines[1], lines[2]))