from __future__ import annotations
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def parse_fasta_single(filepath: Path) -> str:
    lines = filepath.read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if line.strip() and not line.startswith(">"))


def find_restriction_sites(dna: str) -> list[tuple[int, int]]:
    sites = []
    n = len(dna)
    for i in range(n):
        for length in range(4, 13, 2):
            if i + length > n:
                break
            sub = dna[i:i + length]
            if sub == sub.translate(COMPLEMENT)[::-1]:
                sites.append((i + 1, length))
    return sites


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_revp.txt"
    dna = parse_fasta_single(data_path)
    for pos, length in find_restriction_sites(dna):
        print(pos, length)