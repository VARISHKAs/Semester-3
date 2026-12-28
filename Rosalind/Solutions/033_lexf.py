from itertools import product
from pathlib import Path


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    lines = (data_dir / "rosalind_lexf.txt").read_text(encoding="utf-8").strip().splitlines()
    alphabet = lines[0].split()
    n = int(lines[1].strip())

    words = ["".join(p) for p in product(alphabet, repeat=n)]
    out_path = data_dir / "rosalind_lexf_out.txt"
    out_path.write_text("\n".join(words), encoding="utf-8")
    print(f"Готово! Слов: {len(words)}. Ответ сохранён в {out_path}")