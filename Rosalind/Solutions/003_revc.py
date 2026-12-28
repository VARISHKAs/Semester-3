from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(dna: str) -> str:
    return dna.translate(COMPLEMENT)[::-1]


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "data" / "rosalind_revc.txt"
    dna = data_path.read_text(encoding="utf-8").strip()
    print(reverse_complement(dna))