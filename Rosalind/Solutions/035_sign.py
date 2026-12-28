from itertools import permutations, product
from pathlib import Path


def signed_permutations(n: int) -> list[tuple[int, ...]]:
    result = []
    for perm in permutations(range(1, n + 1)):
        for signs in product((-1, 1), repeat=n):
            result.append(tuple(s * x for s, x in zip(signs, perm)))
    return result


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    n = int((data_dir / "rosalind_sign.txt").read_text(encoding="utf-8").strip())

    perms = signed_permutations(n)
    lines = [str(len(perms))] + [" ".join(map(str, p)) for p in perms]

    out_path = data_dir / "rosalind_sign_out.txt"
    out_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Готово! Строк: {len(lines)}. Ответ сохранён в {out_path}")