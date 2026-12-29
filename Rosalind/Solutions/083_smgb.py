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


def semiglobal_alignment(s: str, t: str) -> tuple[int, str, str]:
    n, m = len(s), len(t)
    prev = [0] * (m + 1)
    bt = [bytearray([2] * (m + 1))]
    best_score = -10**9
    end_i = end_j = 0

    for i in range(1, n + 1):
        si = s[i - 1]
        curr = [0] * (m + 1)
        bt_row = bytearray(m + 1)
        bt_row[0] = 1

        for j in range(1, m + 1):
            diag = prev[j - 1] + (1 if si == t[j - 1] else -1)
            up = prev[j] - 1
            left = curr[j - 1] - 1
            if diag >= up and diag >= left:
                curr[j] = diag
                bt_row[j] = 0
            elif up >= left:
                curr[j] = up
                bt_row[j] = 1
            else:
                curr[j] = left
                bt_row[j] = 2

        prev = curr
        bt.append(bt_row)
        if prev[m] > best_score:
            best_score = prev[m]
            end_i, end_j = i, m

    for j in range(m + 1):
        if prev[j] > best_score:
            best_score = prev[j]
            end_i, end_j = n, j

    a_s, a_t = [], []
    if end_i < n:
        for ch in reversed(s[end_i:]):
            a_s.append(ch)
            a_t.append("-")
    elif end_j < m:
        for ch in reversed(t[end_j:]):
            a_s.append("-")
            a_t.append(ch)

    i, j = end_i, end_j
    while i > 0 and j > 0:
        move = bt[i][j]
        if move == 0:
            a_s.append(s[i - 1])
            a_t.append(t[j - 1])
            i -= 1
            j -= 1
        elif move == 1:
            a_s.append(s[i - 1])
            a_t.append("-")
            i -= 1
        else:
            a_s.append("-")
            a_t.append(t[j - 1])
            j -= 1

    while i > 0:
        a_s.append(s[i - 1])
        a_t.append("-")
        i -= 1
    while j > 0:
        a_s.append("-")
        a_t.append(t[j - 1])
        j -= 1

    return best_score, "".join(reversed(a_s)), "".join(reversed(a_t))


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    s, t = parse_fasta(data_dir / "rosalind_smgb.txt")
    score, a_s, a_t = semiglobal_alignment(s, t)

    out_path = data_dir / "rosalind_smgb_out.txt"
    out_path.write_text(f"{score}\n{a_s}\n{a_t}", encoding="utf-8")
    print(f"Готово! Счёт: {score}. Ответ сохранён в {out_path}")