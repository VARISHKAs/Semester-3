from __future__ import annotations
from pathlib import Path

MASS_TABLE = {
    "A": 71.03711, "C": 103.00919, "D": 115.02694, "E": 129.04259,
    "F": 147.06841, "G": 57.02146, "H": 137.05891, "I": 113.08406,
    "K": 128.09496, "L": 113.08406, "M": 131.04049, "N": 114.04293,
    "P": 97.05276, "Q": 128.05858, "R": 156.10111, "S": 87.03203,
    "T": 101.04768, "V": 99.06841, "W": 186.07931, "Y": 163.06333,
}


def protein_from_spectrum(masses: list[float]) -> str:
    protein = []
    for i in range(len(masses) - 1):
        diff = masses[i + 1] - masses[i]
        aa = min(MASS_TABLE, key=lambda k: abs(MASS_TABLE[k] - diff))
        protein.append(aa)
    return "".join(protein)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_spec.txt"
    masses = [float(line.strip()) for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    print(protein_from_spectrum(masses))