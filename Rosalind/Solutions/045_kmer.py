from __future__ import annotations
from itertools import product
from pathlib import Path


def parse_fasta_single(filepath: Path) -> str:
    lines = filepath.read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if line.strip() and not line.startswith(">"))


def kmer_composition(dna: str, k: int = 4) -> list[int]:
    counts = {"".join(p): 0 for p in product("ACGT", repeat=k)}
    for i in range(len(dna) - k + 1):
        counts[dna[i:i + k]] += 1
    return list(counts.values())


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_kmer.txt"
    dna = parse_fasta_single(data_path)
    print(*kmer_composition(dna, k=4))