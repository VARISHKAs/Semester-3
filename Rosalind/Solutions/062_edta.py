from __future__ import annotations
from pathlib import Path


def parse_fasta(filepath: Path) -> list[str]:
    sequences: list[str] = []
    current: list[str] = []
    for line in filepath.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current:
                sequences.append("".join(current))
                current = []
        else:
            current.append(line)
    if current:
        sequences.append("".join(current))
    return sequences


def edit_alignment(s: str, t: str) -> tuple[int, str, str]:
    n, m = len(s), len(t)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        dp[i][0] = i
    for j in range(m + 1):
        dp[0][j] = j

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            cost = 0 if s[i - 1] == t[j - 1] else 1
            dp[i][j] = min(
                dp[i - 1][j - 1] + cost,
                dp[i - 1][j] + 1,
                dp[i][j - 1] + 1,
            )

    aligned_s, aligned_t = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and dp[i][j] == dp[i - 1][j - 1] + (0 if s[i - 1] == t[j - 1] else 1):
            aligned_s.append(s[i - 1])
            aligned_t.append(t[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and dp[i][j] == dp[i - 1][j] + 1:
            aligned_s.append(s[i - 1])
            aligned_t.append("-")
            i -= 1
        else:
            aligned_s.append("-")
            aligned_t.append(t[j - 1])
            j -= 1

    return dp[n][m], "".join(reversed(aligned_s)), "".join(reversed(aligned_t))


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    s, t = parse_fasta(data_dir / "rosalind_edit.txt" if False else data_dir / "rosalind_edta.txt")
    dist, a_s, a_t = edit_alignment(s, t)

    assert len(a_s) == len(a_t)
    assert sum(x != y for x, y in zip(a_s, a_t)) == dist

    out_path = data_dir / "rosalind_edta_out.txt"
    out_path.write_text(f"{dist}\n{a_s}\n{a_t}", encoding="utf-8")
    print(f"Готово! Дистанция: {dist}. Ответ сохранён в {out_path}")