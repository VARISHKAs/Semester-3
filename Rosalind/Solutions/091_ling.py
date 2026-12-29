from __future__ import annotations
from pathlib import Path


def count_distinct_substrings(s: str) -> int:
    next_st: list[dict[str, int]] = [{}]
    link = [-1]
    length = [0]
    last = 0

    for ch in s:
        cur = len(next_st)
        next_st.append({})
        length.append(length[last] + 1)
        link.append(0)
        p = last
        while p != -1 and ch not in next_st[p]:
            next_st[p][ch] = cur
            p = link[p]
        if p == -1:
            link[cur] = 0
        else:
            q = next_st[p][ch]
            if length[p] + 1 == length[q]:
                link[cur] = q
            else:
                clone = len(next_st)
                next_st.append(next_st[q].copy())
                length.append(length[p] + 1)
                link.append(link[q])
                while p != -1 and next_st[p].get(ch) == q:
                    next_st[p][ch] = clone
                    p = link[p]
                link[q] = link[cur] = clone
        last = cur

    return sum(length[i] - length[link[i]] for i in range(1, len(next_st)))


def linguistic_complexity(s: str) -> float:
    n = len(s)
    sub_count = count_distinct_substrings(s)

    max_count = 0
    k = 1
    pow4 = 4
    while k <= n and pow4 < n - k + 1:
        max_count += pow4
        k += 1
        pow4 *= 4
    if k <= n:
        rem = n - k + 1
        max_count += rem * (rem + 1) // 2

    return sub_count / max_count


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_ling.txt"
    s = data_path.read_text(encoding="utf-8").strip()
    print(f"{linguistic_complexity(s):.6f}")