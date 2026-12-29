from __future__ import annotations
from collections import Counter
from pathlib import Path

MASS_TABLE = {
    "A": 71.03711, "C": 103.00919, "D": 115.02694, "E": 129.04259,
    "F": 147.06841, "G": 57.02146, "H": 137.05891, "I": 113.08406,
    "K": 128.09496, "L": 113.08406, "M": 131.04049, "N": 114.04293,
    "P": 97.05276, "Q": 128.05858, "R": 156.10111, "S": 87.03203,
    "T": 101.04768, "V": 99.06841, "W": 186.07931, "Y": 163.06333,
}


def complete_spectrum(protein: str) -> list[float]:
    weights = []
    prefix = 0.0
    for aa in protein:
        prefix += MASS_TABLE[aa]
        weights.append(prefix)
    suffix = 0.0
    for aa in reversed(protein[1:]):
        suffix += MASS_TABLE[aa]
        weights.append(suffix)
    return weights


def match_spectrum_to_protein(proteins: list[str], spectrum: list[float]) -> tuple[int, str]:
    best_count = -1
    best_protein = ""
    for protein in proteins:
        s = complete_spectrum(protein)
        diffs = Counter(round(r - w, 5) for r in spectrum for w in s)
        count = diffs.most_common(1)[0][1]
        if count > best_count:
            best_count = count
            best_protein = protein
    return best_count, best_protein


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_prsm.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    n = int(lines[0])
    proteins = lines[1:1 + n]
    spectrum = [float(x) for x in lines[1 + n:]]

    count, protein = match_spectrum_to_protein(proteins, spectrum)
    print(count)
    print(protein)