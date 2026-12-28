from __future__ import annotations
from pathlib import Path

MASS_TABLE = {
    "A": 71.03711, "C": 103.00919, "D": 115.02694, "E": 129.04259,
    "F": 147.06841, "G": 57.02146, "H": 137.05891, "I": 113.08406,
    "K": 128.09496, "L": 113.08406, "M": 131.04049, "N": 114.04293,
    "P": 97.05276, "Q": 128.05858, "R": 156.10111, "S": 87.03203,
    "T": 101.04768, "V": 99.06841, "W": 186.07931, "Y": 163.06333,
}


def infer_peptide_full(parent_mass: float, ions: list[float]) -> str:
    masses = sorted(ions)
    m = len(masses)
    n = (m - 2) // 2

    adj: list[list[tuple[int, str]]] = [[] for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            diff = masses[j] - masses[i]
            for aa, aa_mass in MASS_TABLE.items():
                if abs(diff - aa_mass) < 1e-3:
                    adj[i].append((j, aa))
                    break

    def pair_id(idx: int) -> int:
        return min(idx, m - 1 - idx)

    def dfs(node: int, used_pairs: set[int], path: list[str]) -> str | None:
        if len(path) == n:
            return "".join(path)
        for nxt, aa in adj[node]:
            pid = pair_id(nxt)
            if pid not in used_pairs:
                used_pairs.add(pid)
                path.append(aa)
                res = dfs(nxt, used_pairs, path)
                if res is not None:
                    return res
                path.pop()
                used_pairs.remove(pid)
        return None

    return dfs(0, {pair_id(0)}, []) or ""


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_full.txt"
    nums = [float(line.strip()) for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    print(infer_peptide_full(nums[0], nums[1:]))