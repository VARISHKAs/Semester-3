from __future__ import annotations
from pathlib import Path


def parse_fasta_single(filepath: Path) -> str:
    lines = filepath.read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if line.strip() and not line.startswith(">"))


def failure_array(s: str) -> list[int]:
    pi = [0] * len(s)
    for i in range(1, len(s)):
        j = pi[i - 1]
        while j > 0 and s[i] != s[j]:
            j = pi[j - 1]
        if s[i] == s[j]:
            j += 1
        pi[i] = j
    return pi


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    dna = parse_fasta_single(data_dir / "rosalind_kmp.txt")
    arr = failure_array(dna)

    out_path = data_dir / "rosalind_kmp_out.txt"
    out_path.write_text(" ".join(map(str, arr)), encoding="utf-8")
    print(f"Готово! Чисел: {len(arr)}. Ответ сохранён в {out_path}")