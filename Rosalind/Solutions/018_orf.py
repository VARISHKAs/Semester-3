from __future__ import annotations
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")

RNA_CODON_TABLE = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "UAU": "Y", "UAC": "Y", "UAA": "Stop", "UAG": "Stop",
    "UGU": "C", "UGC": "C", "UGA": "Stop", "UGG": "W",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def parse_fasta_single(filepath: Path) -> str:
    lines = filepath.read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if line.strip() and not line.startswith(">"))


def find_orfs(dna: str) -> set[str]:
    rev_comp = dna.translate(COMPLEMENT)[::-1]
    proteins: set[str] = set()

    for strand in (dna, rev_comp):
        rna = strand.replace("T", "U")
        for i in range(len(rna) - 2):
            if rna[i:i + 3] == "AUG":
                protein = []
                for j in range(i, len(rna) - 2, 3):
                    aa = RNA_CODON_TABLE[rna[j:j + 3]]
                    if aa == "Stop":
                        proteins.add("".join(protein))
                        break
                    protein.append(aa)

    return proteins


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_orf.txt"
    dna = parse_fasta_single(data_path)
    for p in find_orfs(dna):
        print(p)