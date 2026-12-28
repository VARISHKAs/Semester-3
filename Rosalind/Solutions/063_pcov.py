from __future__ import annotations
from collections import defaultdict
from pathlib import Path


def assemble_circular_genome(kmers: list[str]) -> str:
    adj: dict[str, list[str]] = defaultdict(list)
    for kmer in kmers:
        adj[kmer[:-1]].append(kmer[1:])

    start = kmers[0][:-1]
    stack = [start]
    cycle = []

    while stack:
        curr = stack[-1]
        if adj[curr]:
            stack.append(adj[curr].pop())
        else:
            cycle.append(stack.pop())

    cycle.reverse()
    return "".join(node[-1] for node in cycle[:-1])


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_pcov.txt"
    kmers = [line.strip() for line in data_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    print(assemble_circular_genome(kmers))