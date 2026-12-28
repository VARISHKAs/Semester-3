from __future__ import annotations
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rev_comp(dna: str) -> str:
    return dna.translate(COMPLEMENT)[::-1]


def de_bruijn_edges(kmers: list[str]) -> list[tuple[str, str]]:
    all_kmers = set(kmers) | {rev_comp(k) for k in kmers}
    edges = sorted((k[:-1], k[1:]) for k in all_kmers)
    return edges


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    kmers = [line.strip() for line in (data_dir / "rosalind_dbru.txt").read_text(encoding="utf-8").splitlines() if line.strip()]

    edges = de_bruijn_edges(kmers)
    out_path = data_dir / "rosalind_dbru_out.txt"
    out_path.write_text("\n".join(f"({u}, {v})" for u, v in edges), encoding="utf-8")
    print(f"Готово! Рёбер: {len(edges)}. Ответ сохранён в {out_path}")