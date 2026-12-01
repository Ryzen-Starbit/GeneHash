from flask import Flask, request, jsonify, send_from_directory
from flask_cors import CORS

from algorithm.rabin_karp import rabin_karp, rabin_karp_multi, ALPHABETS, validate
from algorithm.naive import naive_search
from algorithm.benchmark import generate_sequence
from algorithm.bio_utils import (
    reverse_complement, parse_fasta, sequence_stats, fetch_ncbi_fasta, build_contexts,
)
import os
app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 5 * 1024 * 1024  # 5 MB request cap
CORS(app)
@app.route("/")
def index():
    return send_from_directory(os.path.dirname(os.path.abspath(__file__)), "index.html")

@app.errorhandler(ValueError)
def handle_value_error(err):
    return jsonify({"error": str(err)}), 400

@app.route("/api/alphabets", methods=["GET"])
def alphabets():
    return jsonify({k: v for k, v in ALPHABETS.items()})

@app.route("/api/search", methods=["POST"])
def search():
    data = request.get_json(force=True)
    text = data.get("sequence", "")
    pattern = data.get("pattern", "")
    kind = data.get("alphabet", "dna")
    record_steps = bool(data.get("recordSteps", True))
    both_strands = bool(data.get("bothStrands", False)) and kind == "dna"
    if not text or not pattern:
        return jsonify({"error": "Both 'sequence' and 'pattern' are required."}), 400
    result = rabin_karp(text, pattern, kind, record_steps=record_steps)
    clean_text = text.upper()
    clean_pattern = pattern.upper()
    result["contexts"] = build_contexts(clean_text, result["matches"], len(clean_pattern))
    if both_strands:
        rc = reverse_complement(clean_pattern)
        result["reverseComplement"] = rc
        result["palindromic"] = (rc == clean_pattern)
        if result["palindromic"]:
            result["reverseMatches"] = []
            result["reverseContexts"] = []
        else:
            rev = rabin_karp(text, rc, kind, record_steps=False)
            result["reverseMatches"] = rev["matches"]
            result["reverseContexts"] = build_contexts(clean_text, rev["matches"], len(rc))
    return jsonify(result)

@app.route("/api/search-multi", methods=["POST"])
def search_multi():
    data = request.get_json(force=True)
    text = data.get("sequence", "")
    patterns = data.get("patterns", [])
    kind = data.get("alphabet", "dna")
    record_steps = bool(data.get("recordSteps", True))
    if not text or not patterns:
        return jsonify({"error": "'sequence' and 'patterns' are required."}), 400
    result = rabin_karp_multi(text, patterns, kind, record_steps=record_steps)
    return jsonify(result)

@app.route("/api/compare", methods=["POST"])
def compare():
    data = request.get_json(force=True)
    text = data.get("sequence", "")
    pattern = data.get("pattern", "")
    kind = data.get("alphabet", "dna")
    if not text or not pattern:
        return jsonify({"error": "Both 'sequence' and 'pattern' are required."}), 400
    rk = rabin_karp(text, pattern, kind, record_steps=False)
    nv = naive_search(text, pattern, kind)
    return jsonify({
        "rabinKarp": {
            "timeMs": rk["timeMs"],
            "matches": rk["matches"],
            "collisions": rk["collisions"],
            "hashComparisons": rk["hashComparisons"],
            "charComparisons": rk["charComparisons"],
        },
        "naive": {
            "timeMs": nv["timeMs"],
            "matches": nv["matches"],
            "charComparisons": nv["charComparisons"],
        },
        "matchesAgree": rk["matches"] == nv["matches"],
        "speedup": round(nv["timeMs"] / rk["timeMs"], 2) if rk["timeMs"] > 0 else None,
    })

@app.route("/api/sample", methods=["POST"])
def sample():
    data = request.get_json(force=True) or {}
    n = max(1, min(int(data.get("length", 300)), 1_000_000))
    kind = data.get("alphabet", "dna")
    mode = data.get("mode", "random")
    return jsonify({"sequence": generate_sequence(n, kind, mode)})

def _parsed_response(raw, kind):
    header, sequence, multi = parse_fasta(raw)
    if not sequence:
        raise ValueError("No sequence found in the input.")
    validate(sequence, kind, "sequence")
    return jsonify({
        "header": header,
        "sequence": sequence,
        "multiRecord": multi,
        "stats": sequence_stats(sequence, kind),
    })

@app.route("/api/parse", methods=["POST"])
def parse():
    data = request.get_json(force=True)
    raw = data.get("raw", "")
    kind = data.get("alphabet", "dna")
    if not raw.strip():
        return jsonify({"error": "Nothing to parse - paste a sequence or FASTA."}), 400
    return _parsed_response(raw, kind)

@app.route("/api/fetch", methods=["POST"])
def fetch():
    data = request.get_json(force=True)
    accession = data.get("accession", "")
    kind = data.get("alphabet", "dna")
    db = "protein" if kind == "protein" else "nuccore"
    raw = fetch_ncbi_fasta(accession, db)
    return _parsed_response(raw, kind)

if __name__ == "__main__":
    port = int(os.environ.get("PORT", 5000))
    app.run(host="0.0.0.0", port=port, debug=os.environ.get("FLASK_DEBUG") == "1")