import random
from .rabin_karp import rabin_karp, get_alphabet
from .naive import naive_search

def generate_sequence(n, kind="dna", mode="random", seed=42):
    alphabet = get_alphabet(kind)
    rng = random.Random(seed)
    if mode == "repetitive":
        return alphabet[0] * n
    return "".join(rng.choice(alphabet) for _ in range(n))

def generate_pattern(m, kind="dna", mode="random", seed=7):
    alphabet = get_alphabet(kind)
    rng = random.Random(seed)
    if mode == "repetitive":
        return alphabet[0] * (m - 1) + alphabet[-1]
    return "".join(rng.choice(alphabet) for _ in range(m))

def run_benchmark(sizes=None, m=20, kind="dna", mode="random"):
    if sizes is None:
        sizes = [5000, 10000, 20000, 40000]
    rows = []
    for n in sizes:
        text = generate_sequence(n, kind, mode)
        pattern = generate_pattern(m, kind, mode)
        pos = max(0, n - m)
        text = text[:pos] + pattern + text[pos + m:]
        rk = rabin_karp(text, pattern, kind, record_steps=False)
        nv = naive_search(text, pattern, kind)
        speedup = (nv["timeMs"] / rk["timeMs"]) if rk["timeMs"] > 0 else None
        rows.append({
            "n": n,
            "m": m,
            "rabinKarpMs": rk["timeMs"],
            "naiveMs": nv["timeMs"],
            "speedup": round(speedup, 2) if speedup else None,
            "collisions": rk["collisions"],
            "rkHashComparisons": rk["hashComparisons"],
            "naiveCharComparisons": nv["charComparisons"],
            "matchesAgree": rk["matches"] == nv["matches"],
        })
    return {"mode": mode, "alphabet": kind, "patternLength": m, "rows": rows}