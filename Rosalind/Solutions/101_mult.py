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


def col_score(chars: tuple[str, str, str, str]) -> int:
    score = 0
    for a in range(4):
        for b in range(a + 1, 4):
            if chars[a] != chars[b]:
                score -= 1
    return score


def multiple_alignment_4(seqs: list[str]) -> tuple[int, list[str]]:
    s0, s1, s2, s3 = seqs
    n0, n1, n2, n3 = len(s0), len(s1), len(s2), len(s3)
    neg_inf = -10**9

    dp = [[[[neg_inf] * (n3 + 1) for _ in range(n2 + 1)] for _ in range(n1 + 1)] for _ in range(n0 + 1)]
    bt = [[[[0] * (n3 + 1) for _ in range(n2 + 1)] for _ in range(n1 + 1)] for _ in range(n0 + 1)]
    dp[0][0][0][0] = 0

    for i in range(n0 + 1):
        for j in range(n1 + 1):
            for k in range(n2 + 1):
                for l in range(n3 + 1):
                    if i == j == k == l == 0:
                        continue
                    best = neg_inf
                    best_mask = 0
                    for mask in range(1, 16):
                        di = 1 if (mask & 8) else 0
                        dj = 1 if (mask & 4) else 0
                        dk = 1 if (mask & 2) else 0
                        dl = 1 if (mask & 1) else 0
                        pi, pj, pk, pl = i - di, j - dj, k - dk, l - dl
                        if pi < 0 or pj < 0 or pk < 0 or pl < 0:
                            continue
                        chars = (
                            s0[pi] if di else "-",
                            s1[pj] if dj else "-",
                            s2[pk] if dk else "-",
                            s3[pl] if dl else "-",
                        )
                        val = dp[pi][pj][pk][pl] + col_score(chars)
                        if val > best:
                            best = val
                            best_mask = mask
                    dp[i][j][k][l] = best
                    bt[i][j][k][l] = best_mask

    aligned = [[], [], [], []]
    i, j, k, l = n0, n1, n2, n3
    while i > 0 or j > 0 or k > 0 or l > 0:
        mask = bt[i][j][k][l]
        di = 1 if (mask & 8) else 0
        dj = 1 if (mask & 4) else 0
        dk = 1 if (mask & 2) else 0
        dl = 1 if (mask & 1) else 0
        i -= di
        j -= dj
        k -= dk
        l -= dl
        aligned[0].append(s0[i] if di else "-")
        aligned[1].append(s1[j] if dj else "-")
        aligned[2].append(s2[k] if dk else "-")
        aligned[3].append(s3[l] if dl else "-")

    return dp[n0][n1][n2][n3], ["".join(reversed(row)) for row in aligned]


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_mult.txt"
    seqs = parse_fasta(data_path)
    score, aligned = multiple_alignment_4(seqs)
    print(score)
    for line in aligned:
        print(line)