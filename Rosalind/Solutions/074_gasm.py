from __future__ import annotations
from collections import defaultdict
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rev_comp(dna: str) -> str:
    return dna.translate(COMPLEMENT)[::-1]


def assemble_from_reads(reads: list[str]) -> str:
    read_len = len(reads[0])
    both_strands = reads + [rev_comp(r) for r in reads]

    for k in range(read_len, 1, -1):
        kmers = {s[i:i + k] for s in both_strands for i in range(read_len - k + 1)}
        adj: dict[str, list[str]] = defaultdict(list)
        in_deg: dict[str, int] = defaultdict(int)

        for km in kmers:
            u, v = km[:-1], km[1:]
            adj[u].append(v)
            in_deg[v] += 1

        if any(len(adj[u]) != 1 or in_deg[u] != 1 for u in adj):
            continue

        start = next(iter(adj))
        curr = start
        cycle = []
        visited = set()
        while curr not in visited:
            visited.add(curr)
            cycle.append(curr[-1])
            curr = adj[curr][0]

        if curr == start and len(cycle) == len(kmers) // 2:
            return "".join(cycle)

    return ""


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_gasm.txt"
    reads = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    print(assemble_from_reads(reads))