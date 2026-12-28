import math
from pathlib import Path


def parse_fasta_single(filepath: Path) -> str:
    lines = filepath.read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if line.strip() and not line.startswith(">"))


def maximum_matchings(rna: str) -> int:
    a, u = rna.count("A"), rna.count("U")
    c, g = rna.count("C"), rna.count("G")
    return math.perm(max(a, u), min(a, u)) * math.perm(max(c, g), min(c, g))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_mmch.txt"
    rna = parse_fasta_single(data_path)
    print(maximum_matchings(rna))