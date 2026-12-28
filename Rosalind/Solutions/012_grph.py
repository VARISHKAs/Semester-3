from __future__ import annotations
from pathlib import Path


def parse_fasta(filepath: Path) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current_id: str | None = None

    for line in filepath.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            current_id = line[1:].strip()
            sequences[current_id] = []
        elif current_id is not None:
            sequences[current_id].append(line)

    return {seq_id: "".join(parts) for seq_id, parts in sequences.items()}


def overlap_graph(records: dict[str, str], k: int = 3) -> list[tuple[str, str]]:
    edges = []
    for id1, seq1 in records.items():
        suffix = seq1[-k:]
        for id2, seq2 in records.items():
            if id1 != id2 and suffix == seq2[:k]:
                edges.append((id1, id2))
    return edges


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_grph.txt"
    records = parse_fasta(data_path)
    for u, v in overlap_graph(records, k=3):
        print(u, v)