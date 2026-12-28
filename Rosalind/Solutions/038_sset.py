from pathlib import Path


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_sset.txt"
    n = int(data_path.read_text(encoding="utf-8").strip())
    print(pow(2, n, 1_000_000))