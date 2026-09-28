import re
import urllib.request
import urllib.error

_COMPLEMENT = str.maketrans("ACGT", "TGCA")

def reverse_complement(seq):
    return seq.translate(_COMPLEMENT)[::-1]

def parse_fasta(raw):
    header = None
    parts = []
    multi = False
    for line in raw.strip().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is None and not parts:
                header = line[1:].strip()
            else:
                multi = True
                break
        else:
            parts.append(line)
    sequence = re.sub(r"\s+", "", "".join(parts)).upper()
    return header, sequence, multi

def sequence_stats(seq, kind="dna"):
    n = len(seq)
    composition = {}
    for ch in seq:
        composition[ch] = composition.get(ch, 0) + 1
    stats = {"length": n, "composition": composition}
    if kind == "dna" and n:
        gc = composition.get("G", 0) + composition.get("C", 0)
        stats["gcContent"] = round(100 * gc / n, 2)
    return stats

def fetch_ncbi_fasta(accession, db="nuccore", timeout=20):
    accession = accession.strip()
    if not re.fullmatch(r"[A-Za-z0-9_.]+", accession):
        raise ValueError("Invalid accession format. Example: NC_045512.2")
    if db not in ("nuccore", "protein"):
        raise ValueError("db must be 'nuccore' or 'protein'.")
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db={db}&id={accession}&rettype=fasta&retmode=text"
    )
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            text = resp.read().decode("utf-8")
    except urllib.error.HTTPError as e:
        raise ValueError(f"NCBI returned HTTP {e.code} for '{accession}'.")
    except urllib.error.URLError:
        raise ValueError("Could not reach NCBI. Check your internet connection.")
    if not text.startswith(">"):
        raise ValueError(f"No sequence found for accession '{accession}'.")
    return text

def build_contexts(text, positions, m, flank=12, cap=200):
    contexts = []
    for pos in positions[:cap]:
        contexts.append({
            "position": pos,
            "left": text[max(0, pos - flank):pos],
            "match": text[pos:pos + m],
            "right": text[pos + m:pos + m + flank],
        })
    return contexts