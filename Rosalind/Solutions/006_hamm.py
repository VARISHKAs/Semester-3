from pathlib import Path


def hamming_distance(s: str, t: str) -> int:
    return sum(a != b for a, b in zip(s, t))


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_hamm.txt"
    s, t = data_path.read_text(encoding="utf-8").strip().splitlines()
    print(hamming_distance(s.strip(), t.strip()))