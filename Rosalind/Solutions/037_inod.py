from pathlib import Path


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_inod.txt"
    n = int(data_path.read_text(encoding="utf-8").strip())
    print(n - 2)