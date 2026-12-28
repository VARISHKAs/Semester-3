from pathlib import Path


def shortest_common_supersequence(s: str, t: str) -> str:
    n, m = len(s), len(t)
    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(n):
        for j in range(m):
            if s[i] == t[j]:
                dp[i + 1][j + 1] = dp[i][j] + 1
            else:
                dp[i + 1][j + 1] = max(dp[i][j + 1], dp[i + 1][j])

    lcs = []
    i, j = n, m
    while i > 0 and j > 0:
        if s[i - 1] == t[j - 1]:
            lcs.append(s[i - 1])
            i -= 1
            j -= 1
        elif dp[i - 1][j] >= dp[i][j - 1]:
            i -= 1
        else:
            j -= 1
    lcs.reverse()

    res = []
    i = j = 0
    for ch in lcs:
        while s[i] != ch:
            res.append(s[i])
            i += 1
        while t[j] != ch:
            res.append(t[j])
            j += 1
        res.append(ch)
        i += 1
        j += 1
    res.append(s[i:])
    res.append(t[j:])
    return "".join(res)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_scsp.txt"
    s, t = data_path.read_text(encoding="utf-8").strip().splitlines()
    print(shortest_common_supersequence(s.strip(), t.strip()))