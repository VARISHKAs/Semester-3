from __future__ import annotations
from pathlib import Path


def generate_varying_length(alphabet: list[str], max_len: int) -> list[str]:
    result: list[str] = []

    def dfs(prefix: str) -> None:
        if prefix:
            result.append(prefix)
        if len(prefix) == max_len:
            return
        for ch in alphabet:
            dfs(prefix + ch)

    dfs("")
    return result


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    lines = (data_dir / "rosalind_lexv.txt").read_text(encoding="utf-8").strip().splitlines()
    alphabet = lines[0].split()
    n = int(lines[1].strip())

    words = generate_varying_length(alphabet, n)
    out_path = data_dir / "rosalind_lexv_out.txt"
    out_path.write_text("\n".join(words), encoding="utf-8")
    print(f"Готово! Слов: {len(words)}. Ответ сохранён в {out_path}")