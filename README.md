# 🧬 GeneHash - DNA & Protein Pattern Search with Rabin–Karp

We had to implement a string-matching algorithm for our DAA project, and I didn't want it to be another console program that prints `found at [0, 9, 17]` and stops. So we built GeneHash around real biology instead. You can pull a genome straight from NCBI, search it for motifs like TATA boxes or restriction sites on both DNA strands, and watch the Rabin–Karp rolling hash slide across the sequence window by window, with every hash hit, collision and verification visible.

**🔗 Live demo:** https://genehash.onrender.com
> Hosted on Render's free tier. The first load after a period of inactivity can take about a minute while the server wakes up.

![GeneHash home - SARS-CoV-2 genome loaded from NCBI](Screenshots/home-ncbi-fetch.jpg)

---

## The problem I was trying to solve

Most string-matching projects stop at "the algorithm returns the right indices" and never show *why* it's fast or where it can go wrong:

- **The rolling hash is invisible.** The O(1) window update is the entire point of Rabin–Karp, but you never actually get to see it happen.
- **Collisions are hand-waved.** Spurious hash hits are mentioned in theory but never counted or shown.
- **Toy inputs only.** Demos run on a hardcoded 20-character string instead of a real genome.
- **Biology is ignored.** DNA is double-stranded, so a motif can sit on the opposite strand as its reverse complement. Searching only one strand misses half the answer.
- **"It's faster" is just asserted.** There's no side-by-side measurement against the naive method on the same input.

GeneHash addresses each of these. It has a step-by-step visualizer, collision counting, NCBI and FASTA import, both-strand search, and a built-in benchmark against naive matching.

---

## What it does

### Load a real sequence
You can paste raw sequence or FASTA, upload a `.fasta` file, generate a random sample, or **fetch a sequence directly from NCBI** by accession number. One-click presets cover SARS-CoV-2 (`NC_045512.2`), Phage λ (`NC_001416.1`) and human mtDNA (`NC_012920.1`). Once a sequence is loaded, the app shows its length, base composition and GC content.

![Fetching a genome from NCBI](Screenshots/home-ncbi-fetch.jpg)

### Single-pattern search
Type a motif or pick a common one: EcoRI, BamHI, HindIII, TATA box, start codon or telomere repeat. Results show forward and reverse matches, spurious collisions, hash comparisons, character verifications and execution time. A **match track** shows where each hit falls along the sequence, and a **match context** table shows the flanking bases around every hit. Results can be exported as CSV.

![Search results, match track and context](Screenshots/search-results.jpg)

### Both-strand search on whole genomes
For DNA, GeneHash also searches the **reverse complement** of the motif, so you find sites on the opposite strand too. Palindromic motifs (like `GAATTC`) are detected and not double-counted. The example below is the TATA box (`TATAAA` / `TTTATA`) across the 48,502-base Phage λ genome: 12 forward-strand hits, 16 reverse-strand hits and zero spurious collisions.

![Both-strand TATA box search on Phage λ](Screenshots/both-strands-genome.jpg)

### Rolling hash visualizer
This is the part I spent the most time on. You can step through (or auto-play) the algorithm window by window. At each step the visualizer shows:
- the current window hash next to the pattern hash
- whether this window is a verified match or a hash collision
- the full O(1) update formula with real numbers plugged in, so you can check each step by hand

![Rolling hash visualizer](Screenshots/rolling-hash-visualizer.jpg)

### Multi-pattern search
You can search several motifs in a single pass. Patterns are grouped by length and their hashes are stored in a lookup table, so each window is checked against all of them at once. Each motif gets its own lane on the match track, and the visualizer has a tab per pattern length.

![Multi-pattern search](Screenshots/multi-pattern.jpg)

### Protein search
The same engine works on the 20-letter amino-acid alphabet: switching to protein changes the base from `d = 4` to `d = 20`. Presets cover common protein tags (His-tag, FLAG, HA, Myc, Strep-tag II), and accessions are fetched from NCBI's protein database.

![Protein motif search - His-tag](Screenshots/protein-search.jpg)

### Rabin–Karp vs Naive
The app runs both algorithms on the same input and compares:
- execution time
- character comparisons
- hash comparisons
- spurious collisions
- matches found

It also checks that both algorithms return identical matches. On short random input, naive search is often just as fast, because mismatches end each comparison after a character or two, and the app says so honestly. The **Worst-case demo** loads a highly repetitive sequence (poly-A with an `A…AT` pattern), where naive search degrades toward O(n·m) while Rabin–Karp stays close to linear.

![Rabin–Karp vs Naive comparison](Screenshots/rabin-karp-vs-naive.jpg)

---

## How the algorithm works here

1. Each symbol is mapped to its index in the alphabet (`ACGT` for DNA, 20 amino acids for protein), giving base `d = 4` or `d = 20`.
2. The pattern and the first window are hashed as base-`d` numbers mod a large prime `q = 1,000,000,007`.
3. The window rolls in O(1): `new = (d × (old − out × h) + in) mod q`, where `h = d^(m−1) mod q`.
4. Characters are compared only when the window hash equals the pattern hash. Every hit is verified, so collisions slow the search down but never produce a wrong result.

| Operation | Time | Space |
|---|---|---|
| Pattern hash | O(m) | O(1) |
| Window update | O(1) | O(1) |
| Expected search | O(n + m) | O(1) |
| Worst case (adversarial collisions) | O(n·m) | O(1) |
| Multi-pattern (k patterns) | O(n + Σmᵢ) average | O(k) |

---

## 🏗️ Architecture

```text
┌───────────────────────────────────┐
│          Browser / Client         │
│   index.html  (HTML + CSS + JS)   │
│  visualizer · match track · CSV   │
└─────────────────┬─────────────────┘
                  │  fetch('/api/...')  JSON
                  ▼
┌─────────────────────────────────────────┐
│        Flask API (Gunicorn)  :5000      │
├─────────────────────────────────────────┤
│  /api/search        single pattern      │
│  /api/search-multi  multi pattern       │
│  /api/compare       RK vs naive         │
│  /api/sample        sample sequences    │
│  /api/parse         FASTA + stats       │
│  /api/fetch         NCBI import         │
│  /api/alphabets     DNA / protein       │
└───────┬───────────────────────┬─────────┘
        │                       │
        ▼                       ▼
┌──────────────────────┐ ┌──────────────────────┐
│   algorithm/         │ │   NCBI E-utilities   │
│  rabin_karp.py       │ │   (efetch, FASTA)    │
│  naive.py            │ │  nuccore / protein   │
│  benchmark.py        │ └──────────────────────┘
│  bio_utils.py        │
└──────────────────────┘
```

---

## Tech stack

**Backend**
- Python 3
- Flask + Flask-CORS
- Gunicorn (production server)
- Pure-Python algorithms, no external bio libraries

**Frontend**
- HTML5, CSS3, vanilla JavaScript
- SVG for the match track

**Data**
- NCBI E-utilities (`efetch`) for nucleotide and protein sequences

---

## Getting it running

### 1. Clone it

```bash
git clone https://github.com/Ryzen-Starbit/GeneHash
cd GeneHash
```

### 2. Set up a virtual environment

```bash
python -m venv venv
# Windows
venv\Scripts\activate
# Linux / macOS
source venv/bin/activate
```

### 3. Install and run

```bash
pip install -r requirements.txt
python app.py
```

Open `http://localhost:5000`. Flask serves the frontend and the API from the same server, so there's nothing else to start. Set `FLASK_DEBUG=1` if you want debug mode.

---

## Deploying

**Render (free tier):** create a Web Service from this repo with:

- Build command: `pip install -r requirements.txt`
- Start command: `gunicorn app:app --bind 0.0.0.0:$PORT --workers 2 --timeout 120`

A `render.yaml` and a `Procfile` are included. Every push to `main` redeploys automatically.

---

## How to use it

1. Click the **SARS-CoV-2** preset and press **Fetch** to load the ~29.9k-base genome from NCBI.
2. Pick **TATA box** from the common motifs, keep *reverse strand* checked, and hit **Run Rabin–Karp**.
3. Look at the match track and context table for hits on both strands.
4. Switch to a short sequence (try `GATTACACAGATTACAGGATTACAAATTGCAGGTACCGATTACATTGCA` with `GATTACA`) and press **Play** in the rolling hash visualizer.
5. Click **Compare vs Naive**, then **Worst-case demo**, and see how the gap between the two algorithms changes.
6. Open the **Multi-Pattern** tab and search `GATTACA`, `TTGCA` and `ACGT` together.
7. Switch the alphabet to **Protein** and search for a His-tag (`HHHHHH`).

### API example

```bash
curl -X POST https://genehash.onrender.com/api/search \
  -H "Content-Type: application/json" \
  -d '{"sequence":"GATTACACAGATTACAGGATTACA","pattern":"GATTACA","alphabet":"dna","bothStrands":true}'
```

---

## 🔗 Project Structure

```text
GeneHash/
├── app.py                 # Flask app - serves index.html + REST API
├── index.html             # Frontend: UI, visualizer, match track, CSV export
├── algorithm/
│   ├── rabin_karp.py      # Rabin–Karp (single + multi pattern), validation, step recording
│   ├── naive.py           # Naive search baseline
│   ├── benchmark.py       # Random / repetitive sequence generation, benchmarks
│   └── bio_utils.py       # FASTA parsing, reverse complement, stats, NCBI fetch
├── Screenshots/
├── test.fasta
├── requirements.txt
├── Procfile
├── render.yaml
└── README.md
```

---

## Known limitations / things I'd improve

- **Exact matching only.** No mismatch-tolerant (approximate) search yet, which real motif finding often needs.
- **Single modulus.** Double hashing or multiple moduli would push collision odds even lower.
- **Pure Python.** It works comfortably on viral and phage genomes, but chromosome-scale sequences would need indexing or a compiled or GPU implementation.
- **The visualizer records the first 1,500 steps.** Search results still cover the whole sequence; only the step-by-step replay is capped.
- **Only the first record of a multi-record FASTA is used.**
- **Comparison is only against naive search.** Adding KMP, Boyer–Moore and Aho–Corasick, and eventually comparing against BLAST-class tools, would make the benchmark much more meaningful.

---

## 👥 Team

Built as a Design & Analysis of Algorithms PBL project at Bharati Vidyapeeth (Deemed to be University) College of Engineering, Pune, under the guidance of **Prof. Shilpa Bhosale**.

- Shrreya Singh
- Shruti Thakur
- Ankit Yadav
- Shreyansh Tripathi

---

## Contributing

Contributions and suggestions are welcome.

- Fork the repository
- Create a feature branch
- Commit your changes
- Push to your branch
- Submit a pull request
