from __future__ import annotations
from pathlib import Path


def suffix_tree_edges(s: str) -> list[str]:
    # Сначала строим суффиксный бор (trie), храним переходы как [словарь_детей]
    children: list[dict[str, int]] = [{}]
    for start in range(len(s)):
        curr = 0
        for ch in s[start:]:
            if ch not in children[curr]:
                children[curr][ch] = len(children)
                children.append({})
            curr = children[curr][ch]

    # Сжимаем неразветвляющиеся цепочки (итеративно, без риска переполнить стек)
    edges: list[str] = []
    stack: list[tuple[int, str]] = [(child, ch) for ch, child in children[0].items()]

    while stack:
        node, label = stack.pop()
        while len(children[node]) == 1:
            next_ch, next_node = next(iter(children[node].items()))
            label += next_ch
            node = next_node
        edges.append(label)
        for next_ch, next_node in children[node].items():
            stack.append((next_node, next_ch))

    return edges


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    s = (data_dir / "rosalind_suff.txt").read_text(encoding="utf-8").strip()

    edges = suffix_tree_edges(s)
    out_path = data_dir / "rosalind_suff_out.txt"
    out_path.write_text("\n".join(edges), encoding="utf-8")
    print(f"Готово! Рёбер: {len(edges)}. Ответ сохранён в {out_path}")