from pathlib import Path


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_tree.txt"
    lines = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    n = int(lines[0])
    edges_count = len(lines) - 1
    print(n - 1 - edges_count)