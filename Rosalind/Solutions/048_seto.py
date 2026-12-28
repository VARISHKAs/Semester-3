from __future__ import annotations
from pathlib import Path


def parse_set(line: str) -> set[int]:
    inner = line.strip().strip("{}").strip()
    if not inner:
        return set()
    return {int(x.strip()) for x in inner.split(",")}


def format_set(s: set[int]) -> str:
    return "{" + ", ".join(map(str, sorted(s))) + "}"


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    lines = (data_dir / "rosalind_seto.txt").read_text(encoding="utf-8").strip().splitlines()

    n = int(lines[0].strip())
    u = set(range(1, n + 1))
    a = parse_set(lines[1])
    b = parse_set(lines[2])

    outputs = [
        format_set(a | b),
        format_set(a & b),
        format_set(a - b),
        format_set(b - a),
        format_set(u - a),
        format_set(u - b),
    ]

    out_path = data_dir / "rosalind_seto_out.txt"
    out_path.write_text("\n".join(outputs), encoding="utf-8")
    print(f"Готово! Ответ сохранён в {out_path}")