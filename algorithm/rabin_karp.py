import time
ALPHABETS = {
    "dna": "ACGT",
    "protein": "ACDEFGHIKLMNPQRSTVWY",
}
DEFAULT_PRIME = 1_000_000_007
def get_alphabet(kind):
    if kind not in ALPHABETS:
        raise ValueError(f"Unknown alphabet '{kind}'. Use 'dna' or 'protein'.")
    return ALPHABETS[kind]

def validate(sequence, kind, label="sequence"):
    alphabet = set(get_alphabet(kind))
    bad = sorted({ch for ch in sequence.upper() if ch not in alphabet})
    if bad:
        raise ValueError(
            f"Invalid character(s) in {label}: {', '.join(bad)}. "
            f"Allowed for {kind}: {get_alphabet(kind)}"
        )
    return sequence.upper()

def rabin_karp(text, pattern, kind="dna", prime=DEFAULT_PRIME,
               record_steps=False, max_steps=1500):
    text = validate(text, kind, "sequence")
    pattern = validate(pattern, kind, "pattern")
    alphabet = get_alphabet(kind)
    idx = {ch: i for i, ch in enumerate(alphabet)}
    d = len(alphabet)
    n, m = len(text), len(pattern)
    matches, steps = [], []
    collisions = 0
    hash_comparisons = 0
    char_comparisons = 0
    if m == 0 or m > n:
        return {
            "matches": [], "collisions": 0, "hashComparisons": 0,
            "charComparisons": 0, "timeMs": 0.0, "steps": [],
            "n": n, "m": m, "patternHash": None,
        }
    start = time.perf_counter()
    high_order = pow(d, m - 1, prime)
    pattern_hash = 0
    window_hash = 0
    for i in range(m):
        pattern_hash = (d * pattern_hash + idx[pattern[i]]) % prime
        window_hash = (d * window_hash + idx[text[i]]) % prime
    for s in range(n - m + 1):
        hash_comparisons += 1
        hash_hit = (pattern_hash == window_hash)
        is_match = False
        if hash_hit:
            j = 0
            while j < m and text[s + j] == pattern[j]:
                char_comparisons += 1
                j += 1
            if j < m:
                char_comparisons += 1
            if j == m:
                matches.append(s)
                is_match = True
            else:
                collisions += 1
        if record_steps and len(steps) < max_steps:
            steps.append({
                "index": s,
                "window": text[s:s + m],
                "windowHash": window_hash,
                "hashHit": hash_hit,
                "isMatch": is_match,
                "isCollision": hash_hit and not is_match,
            })
        if s < n - m:
            window_hash = (d * (window_hash - idx[text[s]] * high_order)
                           + idx[text[s + m]]) % prime
            if window_hash < 0:
                window_hash += prime
    elapsed = (time.perf_counter() - start) * 1000
    return {
        "matches": matches,
        "collisions": collisions,
        "hashComparisons": hash_comparisons,
        "charComparisons": char_comparisons,
        "timeMs": round(elapsed, 4),
        "steps": steps,
        "stepsTruncated": record_steps and (n - m + 1) > max_steps,
        "n": n, "m": m,
        "patternHash": pattern_hash,
    }

def rabin_karp_multi(text, patterns, kind="dna", prime=DEFAULT_PRIME, record_steps=False, max_steps=1500):
    text = validate(text, kind, "sequence")
    patterns = [validate(p, kind, "pattern") for p in patterns if p]
    alphabet = get_alphabet(kind)
    idx = {ch: i for i, ch in enumerate(alphabet)}
    d = len(alphabet)
    n = len(text)
    results = {p: [] for p in patterns}
    collisions = 0
    hash_comparisons = 0
    tracks = [] 
    by_length = {}
    for p in patterns:
        by_length.setdefault(len(p), []).append(p)
    start = time.perf_counter()
    for m, group in sorted(by_length.items()):
        if m > n:
            continue
        high_order = pow(d, m - 1, prime)
        hash_table = {}
        for p in group:
            h = 0
            for ch in p:
                h = (d * h + idx[ch]) % prime
            hash_table.setdefault(h, []).append(p)
        window_hash = 0
        for i in range(m):
            window_hash = (d * window_hash + idx[text[i]]) % prime
        steps = []
        for s in range(n - m + 1):
            hash_comparisons += 1
            hash_hit = window_hash in hash_table
            matched_pattern = None
            is_collision = False
            if hash_hit:
                window = text[s:s + m]
                for p in hash_table[window_hash]:
                    if window == p:
                        results[p].append(s)
                        matched_pattern = p
                        break
                if matched_pattern is None:
                    collisions += 1
                    is_collision = True
            if record_steps and len(steps) < max_steps:
                steps.append({
                    "index": s,
                    "window": text[s:s + m],
                    "windowHash": window_hash,
                    "hashHit": hash_hit,
                    "isMatch": matched_pattern is not None,
                    "isCollision": is_collision,
                    "matchedPattern": matched_pattern,
                })
            if s < n - m:
                window_hash = (d * (window_hash - idx[text[s]] * high_order)
                               + idx[text[s + m]]) % prime
                if window_hash < 0:
                    window_hash += prime
        if record_steps:
            tracks.append({
                "length": m,
                "patterns": group,
                "steps": steps,
                "stepsTruncated": (n - m + 1) > max_steps,
            })
    elapsed = (time.perf_counter() - start) * 1000
    return {
        "results": [
            {"pattern": p, "positions": results[p], "count": len(results[p])}
            for p in patterns
        ],
        "collisions": collisions,
        "hashComparisons": hash_comparisons,
        "timeMs": round(elapsed, 4),
        "n": n,
        "patternCount": len(patterns),
        "tracks": tracks,
    }