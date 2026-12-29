from __future__ import annotations
from pathlib import Path

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
BLOSUM62_ROWS = [
    [ 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0],
    [-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3],
    [-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3],
    [ 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2],
    [-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2],
    [ 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3],
    [-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1],
    [-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2],
    [ 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2],
    [ 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1],
    [ 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4],
]
AA_IDX = {aa: idx for idx, aa in enumerate(AA_ORDER)}
NEG_INF = -10**9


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


def affine_global_alignment(s: str, t: str, gap_open: int = 11, gap_ext: int = 1) -> tuple[int, str, str]:
    n, m = len(s), len(t)
    M = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    X = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    bt_m = [[0] * (m + 1) for _ in range(n + 1)]
    bt_x = [[0] * (m + 1) for _ in range(n + 1)]
    bt_y = [[0] * (m + 1) for _ in range(n + 1)]

    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = -(gap_open + (i - 1) * gap_ext)
        bt_x[i][0] = 1
    for j in range(1, m + 1):
        Y[0][j] = -(gap_open + (j - 1) * gap_ext)
        bt_y[0][j] = 2

    for i in range(1, n + 1):
        row_scores = BLOSUM62_ROWS[AA_IDX[s[i - 1]]]
        for j in range(1, m + 1):
            sc = row_scores[AA_IDX[t[j - 1]]]
            m_cands = (M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
            best_m = max(range(3), key=lambda k: m_cands[k])
            M[i][j] = m_cands[best_m] + sc
            bt_m[i][j] = best_m

            x_cands = (M[i - 1][j] - gap_open, X[i - 1][j] - gap_ext, Y[i - 1][j] - gap_open)
            best_x = max(range(3), key=lambda k: x_cands[k])
            X[i][j] = x_cands[best_x]
            bt_x[i][j] = best_x

            y_cands = (M[i][j - 1] - gap_open, X[i][j - 1] - gap_open, Y[i][j - 1] - gap_ext)
            best_y = max(range(3), key=lambda k: y_cands[k])
            Y[i][j] = y_cands[best_y]
            bt_y[i][j] = best_y

    end_vals = (M[n][m], X[n][m], Y[n][m])
    state = max(range(3), key=lambda k: end_vals[k])
    score = end_vals[state]

    a_s, a_t = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0:
            state = bt_m[i][j]
            a_s.append(s[i - 1])
            a_t.append(t[j - 1])
            i -= 1
            j -= 1
        elif state == 1:
            state = bt_x[i][j]
            a_s.append(s[i - 1])
            a_t.append("-")
            i -= 1
        else:
            state = bt_y[i][j]
            a_s.append("-")
            a_t.append(t[j - 1])
            j -= 1

    return score, "".join(reversed(a_s)), "".join(reversed(a_t))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_gaff.txt"
    s, t = parse_fasta(data_path)
    score, a_s, a_t = affine_global_alignment(s, t)
    print(score)
    print(a_s)
    print(a_t)