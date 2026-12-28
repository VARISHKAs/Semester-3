from __future__ import annotations
from pathlib import Path
from urllib.request import urlopen


def fetch_uniprot_sequence(protein_id: str) -> str:
    accession = protein_id.split("_")[0]
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    with urlopen(url, timeout=15) as response:
        lines = response.read().decode("utf-8").splitlines()
    return "".join(line.strip() for line in lines if line and not line.startswith(">"))


def find_n_glycosylation_motifs(seq: str) -> list[int]:
    positions = []
    for i in range(len(seq) - 3):
        if (
            seq[i] == "N"
            and seq[i + 1] != "P"
            and seq[i + 2] in ("S", "T")
            and seq[i + 3] != "P"
        ):
            positions.append(i + 1)
    return positions


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_mprt.txt"
    protein_ids = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]

    for pid in protein_ids:
        seq = fetch_uniprot_sequence(pid)
        positions = find_n_glycosylation_motifs(seq)
        if positions:
            print(pid)
            print(*positions)