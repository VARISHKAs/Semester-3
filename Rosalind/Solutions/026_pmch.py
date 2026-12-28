import math
from pathlib import Path


def parse_fasta_single(filepath: Path) -> str:
    lines = filepath.read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if line.strip() and not line.startswith(">"))


def perfect_matchings(rna: str) -> int:
    return math.factorial(rna.count("A")) * math.factorial(rna.count("C"))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_pmch.txt"
    rna = parse_fasta_single(data_path)
    print(perfect_matchings(rna))