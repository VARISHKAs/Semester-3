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


def local_affine_alignment(s: str, t: str, gap_open: int = 11, gap_ext: int = 1) -> tuple[int, str, str]:
    s_idx = [AA_IDX[c] for c in s]
    t_idx = [AA_IDX[c] for c in t]
    m = len(t_idx)

    prev_m = [0] * (m + 1)
    prev_x = [NEG_INF] * (m + 1)
    prev_y = [NEG_INF] * (m + 1)

    best_score = 0
    end_i = end_j = 0

    for i, si in enumerate(s_idx, start=1):
        row_scores = BLOSUM62_ROWS[si]
        curr_m = [0] * (m + 1)
        curr_x = [NEG_INF] * (m + 1)
        curr_y = [NEG_INF] * (m + 1)

        for j in range(1, m + 1):
            a = prev_m[j] - gap_open
            b = prev_x[j] - gap_ext
            cx = a if a >= b else b
            curr_x[j] = cx

            a = curr_m[j - 1] - gap_open
            b = curr_y[j - 1] - gap_ext
            cy = a if a >= b else b
            curr_y[j] = cy

            p = prev_m[j - 1]
            if prev_x[j - 1] > p:
                p = prev_x[j - 1]
            if prev_y[j - 1] > p:
                p = prev_y[j - 1]
            cm = p + row_scores[t_idx[j - 1]]
            if cx > cm:
                cm = cx
            if cy > cm:
                cm = cy
            if cm < 0:
                cm = 0
            curr_m[j] = cm

            if cm > best_score:
                best_score = cm
                end_i, end_j = i, j

        prev_m, prev_x, prev_y = curr_m, curr_x, curr_y

    # Обратный проход от (end_i, end_j) для нахождения точного начала выравнивания
    rs_idx = s_idx[:end_i][::-1]
    rt_idx = t_idx[:end_j][::-1]
    rm = len(rt_idx)

    prev_m = [0] + [NEG_INF] * rm
    prev_x = [NEG_INF] * (rm + 1)
    prev_y = [NEG_INF] * (rm + 1)

    start_i = end_i
    start_j = end_j
    found = False

    for i, si in enumerate(rs_idx, start=1):
        row_scores = BLOSUM62_ROWS[si]
        curr_m = [NEG_INF] * (rm + 1)
        curr_x = [NEG_INF] * (rm + 1)
        curr_y = [NEG_INF] * (rm + 1)
        curr_x[0] = -(gap_open + (i - 1) * gap_ext)

        for j in range(1, rm + 1):
            a = prev_m[j] - gap_open
            b = prev_x[j] - gap_ext
            curr_x[j] = a if a >= b else b

            a = curr_m[j - 1] - gap_open
            b = curr_y[j - 1] - gap_ext
            curr_y[j] = a if a >= b else b

            p = prev_m[j - 1]
            if prev_x[j - 1] > p:
                p = prev_x[j - 1]
            if prev_y[j - 1] > p:
                p = prev_y[j - 1]
            cm = p + row_scores[rt_idx[j - 1]]
            curr_m[j] = cm

            if cm == best_score:
                start_i = end_i - i
                start_j = end_j - j
                found = True
                break

        if found:
            break
        prev_m, prev_x, prev_y = curr_m, curr_x, curr_y

    return best_score, s[start_i:end_i], t[start_j:end_j]


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    s, t = parse_fasta(data_dir / "rosalind_laff.txt")
    score, sub_s, sub_t = local_affine_alignment(s, t)

    out_path = data_dir / "rosalind_laff_out.txt"
    out_path.write_text(f"{score}\n{sub_s}\n{sub_t}", encoding="utf-8")
    print(f"Готово! Счёт: {score}. Ответ сохранён в {out_path}")