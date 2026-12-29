from __future__ import annotations
from pathlib import Path

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
PAM250_ROWS = [
    [ 2, -2,  0,  0, -2,  0,  0,  1, -1, -1, -2, -1, -1, -3,  1,  1,  1, -6, -3,  0],
    [-2,  6,  0, -1, -4,  1, -1, -3,  2, -2, -3,  3,  0, -4,  0,  0, -1,  2, -4, -2],
    [ 0,  0,  2,  2, -4,  1,  1,  0,  2, -2, -3,  1, -2, -3,  0,  1,  0, -4, -2, -2],
    [ 0, -1,  2,  4, -5,  2,  3,  1,  1, -2, -4,  0, -3, -6, -1,  0,  0, -7, -4, -2],
    [-2, -4, -4, -5, 12, -5, -5, -3, -3, -2, -6, -5, -5, -4, -3,  0, -2, -8,  0, -2],
    [ 0,  1,  1,  2, -5,  4,  2, -1,  3, -2, -2,  1, -1, -5,  0, -1, -1, -5, -4, -2],
    [ 0, -1,  1,  3, -5,  2,  4,  0,  1, -2, -3,  0, -2, -5, -1,  0,  0, -7, -4, -2],
    [ 1, -3,  0,  1, -3, -1,  0,  5, -2, -3, -4, -2, -3, -5,  0,  1,  0, -7, -5, -1],
    [-1,  2,  2,  1, -3,  3,  1, -2,  6, -2, -2,  0, -2, -2,  0, -1, -1, -3,  0, -2],
    [-1, -2, -2, -2, -2, -2, -2, -3, -2,  5,  2, -2,  2,  1, -2, -1,  0, -5, -1,  4],
    [-2, -3, -3, -4, -6, -2, -3, -4, -2,  2,  6, -3,  4,  2, -3, -3, -2, -2, -1,  2],
    [-1,  3,  1,  0, -5,  1,  0, -2,  0, -2, -3,  5,  0, -5, -1,  0,  0, -3, -4, -2],
    [-1,  0, -2, -3, -5, -1, -2, -3, -2,  2,  4,  0,  6,  0, -2, -2, -1, -4, -2,  2],
    [-3, -4, -3, -6, -4, -5, -5, -5, -2,  1,  2, -5,  0,  9, -5, -3, -3,  0,  7, -1],
    [ 1,  0,  0, -1, -3,  0, -1,  0,  0, -2, -3, -1, -2, -5,  6,  1,  0, -6, -5, -1],
    [ 1,  0,  1,  0,  0, -1,  0,  1, -1, -1, -3,  0, -2, -3,  1,  2,  1, -2, -3, -1],
    [ 1, -1,  0,  0, -2, -1,  0,  0, -1,  0, -2,  0, -1, -3,  0,  1,  3, -5, -3,  0],
    [-6,  2, -4, -7, -8, -5, -7, -7, -3, -5, -2, -3, -4,  0, -6, -2, -5, 17,  0, -6],
    [-3, -4, -2, -4,  0, -4, -4, -5,  0, -1, -1, -4, -2,  7, -5, -3, -3,  0, 10, -2],
    [ 0, -2, -2, -2, -2, -2, -2, -1, -2,  4,  2, -2,  2, -1, -1, -1,  0, -6, -2,  4],
]
AA_IDX = {aa: idx for idx, aa in enumerate(AA_ORDER)}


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


def local_alignment(s: str, t: str, gap_penalty: int = 5) -> tuple[int, str, str]:
    n, m = len(s), len(t)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    best_score = 0
    end_i = end_j = 0

    for i in range(1, n + 1):
        row_scores = PAM250_ROWS[AA_IDX[s[i - 1]]]
        row_prev = dp[i - 1]
        row_curr = dp[i]
        for j in range(1, m + 1):
            val = max(
                0,
                row_prev[j - 1] + row_scores[AA_IDX[t[j - 1]]],
                row_prev[j] - gap_penalty,
                row_curr[j - 1] - gap_penalty,
            )
            row_curr[j] = val
            if val > best_score:
                best_score = val
                end_i, end_j = i, j

    i, j = end_i, end_j
    while dp[i][j] > 0:
        score = PAM250_ROWS[AA_IDX[s[i - 1]]][AA_IDX[t[j - 1]]]
        if dp[i][j] == dp[i - 1][j - 1] + score:
            i -= 1
            j -= 1
        elif dp[i][j] == dp[i - 1][j] - gap_penalty:
            i -= 1
        else:
            j -= 1

    return best_score, s[i:end_i], t[j:end_j]


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    s, t = parse_fasta(data_dir / "rosalind_loca.txt")
    score, sub_s, sub_t = local_alignment(s, t, gap_penalty=5)

    out_path = data_dir / "rosalind_loca_out.txt"
    out_path.write_text(f"{score}\n{sub_s}\n{sub_t}", encoding="utf-8")
    print(f"Готово! Счёт: {score}. Ответ сохранён в {out_path}")