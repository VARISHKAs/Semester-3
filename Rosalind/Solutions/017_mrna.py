from pathlib import Path

CODON_COUNTS = {
    "F": 2, "L": 6, "I": 3, "M": 1, "V": 4,
    "S": 6, "P": 4, "T": 4, "A": 4, "Y": 2,
    "H": 2, "Q": 2, "N": 2, "K": 2, "D": 2,
    "E": 2, "C": 2, "W": 1, "R": 6, "G": 4,
}
MOD = 1_000_000


def count_possible_mrna(protein: str) -> int:
    total = 3  # 3 возможных стоп-кодона в конце
    for aa in protein:
        total = (total * CODON_COUNTS[aa]) % MOD
    return total


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_mrna.txt"
    protein = data_path.read_text(encoding="utf-8").strip()
    print(count_possible_mrna(protein))