import time
from .rabin_karp import validate

def naive_search(text, pattern, kind="dna"):
    text = validate(text, kind, "sequence")
    pattern = validate(pattern, kind, "pattern")
    n, m = len(text), len(pattern)
    matches = []
    char_comparisons = 0
    if m == 0 or m > n:
        return {"matches": [], "charComparisons": 0, "timeMs": 0.0,
                "n": n, "m": m}
    start = time.perf_counter()
    for s in range(n - m + 1):
        j = 0
        while j < m and text[s + j] == pattern[j]:
            char_comparisons += 1
            j += 1
        if j < m:
            char_comparisons += 1   
        if j == m:
            matches.append(s)
    elapsed = (time.perf_counter() - start) * 1000
    return {
        "matches": matches,
        "charComparisons": char_comparisons,
        "timeMs": round(elapsed, 4),
        "n": n, "m": m,
    }