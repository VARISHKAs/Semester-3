from __future__ import annotations
from itertools import combinations
from pathlib import Path


def extract_quartets(taxa: list[str], rows: list[str]) -> list[str]:
    seen: set[tuple[tuple[str, str], tuple[str, str]]] = set()

    for row in rows:
        zeros = [taxa[i] for i, ch in enumerate(row) if ch == "0"]
        ones = [taxa[i] for i, ch in enumerate(row) if ch == "1"]
        if len(zeros) < 2 or len(ones) < 2:
            continue

        pairs_0 = [tuple(sorted(p)) for p in combinations(zeros, 2)]
        pairs_1 = [tuple(sorted(p)) for p in combinations(ones, 2)]
        for p0 in pairs_0:
            for p1 in pairs_1:
                canon = (p0, p1) if p0 < p1 else (p1, p0)
                seen.add(canon)

    return [f"{{{a}, {b}}} {{{c}, {d}}}" for (a, b), (c, d) in sorted(seen)]


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    lines = [line.strip() for line in (data_dir / "rosalind_qrt.txt").read_text(encoding="utf-8").splitlines() if line.strip()]
    taxa = lines[0].split()
    rows = lines[1:]

    out = extract_quartets(taxa, rows)
    out_path = data_dir / "rosalind_qrt_out.txt"
    out_path.write_text("\n".join(out), encoding="utf-8")
    print(f"Готово! Квартетов: {len(out)}. Ответ сохранён в {out_path}")