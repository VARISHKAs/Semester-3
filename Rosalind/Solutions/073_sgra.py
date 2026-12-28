from __future__ import annotations
from pathlib import Path

MASS_TABLE = {
    "A": 71.03711, "C": 103.00919, "D": 115.02694, "E": 129.04259,
    "F": 147.06841, "G": 57.02146, "H": 137.05891, "I": 113.08406,
    "K": 128.09496, "L": 113.08406, "M": 131.04049, "N": 114.04293,
    "P": 97.05276, "Q": 128.05858, "R": 156.10111, "S": 87.03203,
    "T": 101.04768, "V": 99.06841, "W": 186.07931, "Y": 163.06333,
}


def longest_peptide_from_spectrum(masses: list[float]) -> str:
    masses = sorted(masses)
    n = len(masses)
    dp = [""] * n

    for i in range(n):
        for j in range(i + 1, n):
            diff = masses[j] - masses[i]
            for aa, aa_mass in MASS_TABLE.items():
                if abs(diff - aa_mass) < 1e-3:
                    candidate = dp[i] + aa
                    if len(candidate) > len(dp[j]):
                        dp[j] = candidate
                    break

    return max(dp, key=len)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_sgra.txt"
    masses = [float(line.strip()) for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    print(longest_peptide_from_spectrum(masses))