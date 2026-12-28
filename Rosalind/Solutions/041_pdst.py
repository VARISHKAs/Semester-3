from __future__ import annotations
from pathlib import Path


def parse_fasta(filepath: Path) -> list[str]:
    sequences: list[str] = []
    current: list[str] = []
    for line in filepath.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current:
                sequences.append("".join(current))
                current = []
        else:
            current.append(line)
    if current:
        sequences.append("".join(current))
    return sequences


def p_distance_matrix(sequences: list[str]) -> list[list[float]]:
    n = len(sequences)
    length = len(sequences[0])
    matrix = [[0.0] * n for _ in range(n)]

    for i in range(n):
        for j in range(i + 1, n):
            diff = sum(a != b for a, b in zip(sequences[i], sequences[j]))
            dist = diff / length
            matrix[i][j] = dist
            matrix[j][i] = dist
    return matrix


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_pdst.txt"
    seqs = parse_fasta(data_path)
    matrix = p_distance_matrix(seqs)
    for row in matrix:
        print(" ".join(f"{val:.5f}" for val in row))