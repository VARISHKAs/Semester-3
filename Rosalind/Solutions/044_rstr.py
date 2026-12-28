from pathlib import Path


def matching_random_motifs(n: int, gc: float, s: str) -> float:
    gc_count = s.count("G") + s.count("C")
    at_count = len(s) - gc_count
    p_match = ((gc / 2.0) ** gc_count) * (((1.0 - gc) / 2.0) ** at_count)
    return 1.0 - (1.0 - p_match) ** n


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_rstr.txt"
    lines = data_path.read_text(encoding="utf-8").strip().splitlines()
    n_str, gc_str = lines[0].split()
    s = lines[1].strip()
    print(f"{matching_random_motifs(int(n_str), float(gc_str), s):.3f}")