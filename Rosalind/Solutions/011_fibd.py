from pathlib import Path


def mortal_rabbits(n: int, m: int) -> int:
    ages = [1] + [0] * (m - 1)
    for _ in range(1, n):
        newborns = sum(ages[1:])
        ages = [newborns] + ages[:-1]
    return sum(ages)


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_fibd.txt"
    n, m = map(int, data_path.read_text(encoding="utf-8").split())
    print(mortal_rabbits(n, m))