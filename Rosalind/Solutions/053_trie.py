from __future__ import annotations
from pathlib import Path


def build_trie(patterns: list[str]) -> list[tuple[int, int, str]]:
    edges: list[tuple[int, int, str]] = []
    children: list[dict[str, int]] = [{}]  # узел 1 хранится под индексом 0
    next_id = 2

    for pattern in patterns:
        curr_idx = 0
        for ch in pattern:
            if ch not in children[curr_idx]:
                children[curr_idx][ch] = next_id - 1
                edges.append((curr_idx + 1, next_id, ch))
                children.append({})
                next_id += 1
            curr_idx = children[curr_idx][ch]

    return edges


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    patterns = [line.strip() for line in (data_dir / "rosalind_trie.txt").read_text(encoding="utf-8").splitlines() if line.strip()]

    edges = build_trie(patterns)
    out_path = data_dir / "rosalind_trie_out.txt"
    out_path.write_text("\n".join(f"{u} {v} {ch}" for u, v, ch in edges), encoding="utf-8")
    print(f"Готово! Рёбер: {len(edges)}. Ответ сохранён в {out_path}")