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


def assemble_superstring(reads: list[str]) -> str:
    superstring = reads[0]
    remaining = reads[1:]

    while remaining:
        best_overlap = 0
        best_idx = -1
        best_side = ""

        for idx, read in enumerate(remaining):
            if read in superstring:
                best_idx = idx
                best_side = "inside"
                break

            min_ov = len(read) // 2 + 1
            max_ov = min(len(superstring), len(read))
            for k in range(max_ov, min_ov - 1, -1):
                if superstring.endswith(read[:k]) and k > best_overlap:
                    best_overlap = k
                    best_idx = idx
                    best_side = "right"
                    break
                if superstring.startswith(read[-k:]) and k > best_overlap:
                    best_overlap = k
                    best_idx = idx
                    best_side = "left"
                    break

        read = remaining.pop(best_idx)
        if best_side == "right":
            superstring += read[best_overlap:]
        elif best_side == "left":
            superstring = read[:-best_overlap] + superstring

    return superstring


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_long.txt"
    reads = parse_fasta(data_path)
    print(assemble_superstring(reads))