from __future__ import annotations
from pathlib import Path

LEAF_PROBS = {
    "AA": (1.0, 0.0, 0.0),
    "Aa": (0.0, 1.0, 0.0),
    "aa": (0.0, 0.0, 1.0),
}


def combine_parents(
    u: tuple[float, float, float],
    v: tuple[float, float, float],
) -> tuple[float, float, float]:
    pa_u = u[0] + 0.5 * u[1]
    pa_v = v[0] + 0.5 * v[1]
    p_aa_dom = pa_u * pa_v
    p_het = pa_u * (1.0 - pa_v) + (1.0 - pa_u) * pa_v
    p_aa_rec = (1.0 - pa_u) * (1.0 - pa_v)
    return (p_aa_dom, p_het, p_aa_rec)


def parse_newick(s: str, pos: int = 0) -> tuple[tuple[float, float, float], int]:
    if s[pos] == "(":
        left, pos = parse_newick(s, pos + 1)
        pos += 1  # пропуск ','
        right, pos = parse_newick(s, pos)
        pos += 1  # пропуск ')'
        while pos < len(s) and s[pos] not in (",", ")", ";"):
            pos += 1
        return combine_parents(left, right), pos

    end = pos
    while end < len(s) and s[end] not in (",", ")", ";"):
        end += 1
    label = s[pos:end].strip()
    return LEAF_PROBS[label], end


if __name__ == "__main__":
    data_path = Path(__file__).resolve().parent.parent / "Data" / "rosalind_mend.txt"
    newick = "".join(data_path.read_text(encoding="utf-8").split())
    probs, _ = parse_newick(newick)
    print(" ".join(f"{p:.6f}" for p in probs))