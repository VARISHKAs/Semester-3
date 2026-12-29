from __future__ import annotations
from collections import defaultdict
from pathlib import Path


def find_similar_motifs(k: int, s: str, t: str) -> list[tuple[int, int]]:
    n = len(s)
    m = len(t)
    seed_len = max(1, n // (k + 1))

    index: dict[str, list[int]] = defaultdict(list)
    for i in range(m - seed_len + 1):
        index[t[i:i + seed_len]].append(i)

    cand_windows: list[tuple[int, int]] = []
    for c in range(k + 1):
        s_off = c * seed_len
        if s_off + seed_len > n:
            break
        seed = s[s_off:s_off + seed_len]
        for t_pos in index.get(seed, ()):
            ws = max(0, t_pos - s_off - k)
            we = min(m, t_pos - s_off + n + k)
            cand_windows.append((ws, we))

    # Убираем дубликаты окон
    cand_windows = sorted(set(cand_windows))
    checked_ends: set[int] = set()
    results: set[tuple[int, int]] = set()
    inf = k + 1

    for ws, we in cand_windows:
        w = t[ws:we]
        lw = len(w)
        prev = [0] * (lw + 1)

        for i in range(1, n + 1):
            si = s[i - 1]
            curr = [inf] * (lw + 1)
            j_start = max(1, i - k)
            j_end = min(lw, i + 3 * k)
            if j_start == 1:
                curr[0] = i if i <= k else inf
            for j in range(j_start, j_end + 1):
                cost = 0 if si == w[j - 1] else 1
                v = prev[j - 1] + cost
                if prev[j] + 1 < v:
                    v = prev[j] + 1
                if curr[j - 1] + 1 < v:
                    v = curr[j - 1] + 1
                curr[j] = v
            prev = curr

        for j in range(max(0, n - k), lw + 1):
            if prev[j] <= k:
                b = ws + j
                if b in checked_ends:
                    continue
                checked_ends.add(b)

                sub_start = max(0, b - n - k)
                rw = t[sub_start:b][::-1]
                rs = s[::-1]
                lr = len(rw)

                r_prev = [j_idx if j_idx <= k else inf for j_idx in range(lr + 1)]
                for i in range(1, n + 1):
                    si = rs[i - 1]
                    r_curr = [inf] * (lr + 1)
                    if i <= k:
                        r_curr[0] = i
                    j_s = max(1, i - k)
                    j_e = min(lr, i + k)
                    for j_idx in range(j_s, j_e + 1):
                        cost = 0 if si == rw[j_idx - 1] else 1
                        v = r_prev[j_idx - 1] + cost
                        if r_prev[j_idx] + 1 < v:
                            v = r_prev[j_idx] + 1
                        if r_curr[j_idx - 1] + 1 < v:
                            v = r_curr[j_idx - 1] + 1
                        r_curr[j_idx] = v
                    r_prev = r_curr

                for length in range(max(1, n - k), min(lr, n + k) + 1):
                    if r_prev[length] <= k:
                        results.add((b - length + 1, length))

    return sorted(results)


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "Data"
    lines = [line.strip() for line in (data_dir / "rosalind_ksim.txt").read_text(encoding="utf-8").splitlines() if line.strip()]
    k = int(lines[0])
    s, t = lines[1], lines[2]

    hits = find_similar_motifs(k, s, t)
    out_path = data_dir / "rosalind_ksim_out.txt"
    out_path.write_text("\n".join(f"{pos} {length}" for pos, length in hits), encoding="utf-8")
    print(f"Готово! Совпадений: {len(hits)}. Ответ сохранён в {out_path}")