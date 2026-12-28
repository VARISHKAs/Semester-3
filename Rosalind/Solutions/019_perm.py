from itertools import permutations
from pathlib import Path


def generate_permutations(n: int) -> list[tuple[int, ...]]:
    return list(permutations(range(1, n + 1)))


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    n = int((data_dir / "rosalind_perm.txt").read_text(encoding="utf-8").strip())

    perms = generate_permutations(n)
    lines = [str(len(perms))] + [" ".join(map(str, p)) for p in perms]

    out_path = data_dir / "rosalind_perm_out.txt"
    out_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Готово! Строк: {len(lines)}. Ответ сохранён в {out_path}")