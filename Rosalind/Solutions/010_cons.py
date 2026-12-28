from __future__ import annotations
from pathlib import Path


def parse_fasta(filepath: Path) -> list[str]:
    sequences: list[str] = []
    current_parts: list[str] = []

    for line in filepath.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_parts:
                sequences.append("".join(current_parts))
                current_parts = []
        else:
            current_parts.append(line)

    if current_parts:
        sequences.append("".join(current_parts))
    return sequences


def consensus_and_profile(sequences: list[str]) -> tuple[str, dict[str, list[int]]]:
    length = len(sequences[0])
    profile = {base: [0] * length for base in "ACGT"}

    for seq in sequences:
        for i, base in enumerate(seq):
            profile[base][i] += 1

    consensus = "".join(
        max("ACGT", key=lambda base: profile[base][i])
        for i in range(length)
    )
    return consensus, profile


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_cons.txt"
    sequences = parse_fasta(data_path)
    consensus, profile = consensus_and_profile(sequences)

    print(consensus)
    for base in "ACGT":
        print(f"{base}: " + " ".join(map(str, profile[base])))