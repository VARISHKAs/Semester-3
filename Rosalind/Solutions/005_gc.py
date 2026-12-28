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


def gc_content(dna: str) -> float:
    if not dna:
        return 0.0
    return ((dna.count("G") + dna.count("C")) / len(dna)) * 100.0


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "data" / "rosalind_gc.txt"
    records = parse_fasta(data_path)
    best_id, best_seq = max(records.items(), key=lambda item: gc_content(item[1]))
    print(best_id)
    print(f"{gc_content(best_seq):.6f}")