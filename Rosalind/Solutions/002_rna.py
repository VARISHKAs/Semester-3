from pathlib import Path


def transcribe(dna: str) -> str:
    return dna.replace("T", "U")


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "data" / "rosalind_rna.txt"
    dna = data_path.read_text(encoding="utf-8").strip()
    print(transcribe(dna))