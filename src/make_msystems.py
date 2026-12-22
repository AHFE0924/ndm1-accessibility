"""Build the mSystems submission manuscript from MANUSCRIPT.md.

Converts [@key] citations to ASM-style numbered citations in order of appearance,
renders the reference list in ASM format with ISO journal abbreviations from
PubMed, strips section numbering, renames Methods, and inserts the IMPORTANCE
statement that mSystems requires.

    python src/make_msystems.py
"""
import io, json, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "msystems_submission")


def w(s):
    sys.stdout.write(s.encode("ascii", "replace").decode() + "\n")


# ---------------------------------------------------------------- bib parsing
def parse_bib(path):
    txt = io.open(path, encoding="utf-8").read()
    entries = {}
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,]+),", txt):
        kind, key = m.group(1).lower(), m.group(2).strip()
        # take the body up to the next top-level @ entry
        start = m.end()
        nxt = txt.find("\n@", start)
        body = txt[start: nxt if nxt != -1 else len(txt)]
        fields = {}
        for fm in re.finditer(r"(\w+)\s*=\s*\{", body):
            fname = fm.group(1).lower()
            i, depth = fm.end(), 1
            while i < len(body) and depth:
                if body[i] == "{":
                    depth += 1
                elif body[i] == "}":
                    depth -= 1
                i += 1
            fields[fname] = body[fm.end(): i - 1].strip()
        fields["_type"] = kind
        entries[key] = fields
    return entries


# -------------------------------------------------- PubMed journal abbreviations
def pubmed_abbrevs(paths):
    ab = {}
    for p in paths:
        if not os.path.exists(p):
            continue
        try:
            d = json.load(io.open(p, encoding="utf-8"))
        except ValueError:
            continue
        for a in d.get("articles", []):
            pmid = a.get("identifiers", {}).get("pmid")
            iso = (a.get("journal") or {}).get("iso_abbreviation")
            if pmid and iso:
                ab[pmid] = iso
    return ab


# Returned inline rather than persisted to a file; recorded here so the
# abbreviation table is complete and reproducible.
MANUAL_ABBREV = {
    "28719998": "J Enzyme Inhib Med Chem",
    "36263822": "Nucleic Acids Res",
    "39540428": "Nucleic Acids Res",
    "30357350": "Nucleic Acids Res",
    "36635385": "Commun Biol",
    "40836025": "NPJ Precis Oncol",
}


TEX = {r"$\beta$": "\u03b2", r"$\alpha$": "\u03b1", r"$\rho$": "\u03c1",
       r"\beta": "\u03b2", "--": "\u2013"}


def clean_tex(s):
    for a, b in TEX.items():
        s = s.replace(a, b)
    return s


def strip_braces(s):
    return s.replace("{", "").replace("}", "")


def fmt_authors(raw):
    """'Yong, Dongeun and Toleman, Mark A.' -> 'Yong D, Toleman MA'.

    A collective author is written {{Name}} in the bib, so after field
    extraction it still carries its own braces; keep those verbatim.
    """
    raw = raw.strip()
    if raw.startswith("{") and raw.endswith("}") and "and" not in raw[1:-1]:
        return raw[1:-1].strip()
    out = []
    for person in re.split(r"\s+and\s+", strip_braces(raw)):
        person = person.strip()
        if not person:
            continue
        if "," in person:
            last, first = person.split(",", 1)
        else:
            bits = person.rsplit(" ", 1)
            last, first = (bits[1], bits[0]) if len(bits) == 2 else (person, "")
        inits = "".join(p[0].upper() for p in re.split(r"[\s.-]+", first.strip()) if p)
        out.append((last.strip() + " " + inits).strip())
    return ", ".join(out)


def fmt_reference(n, key, f, abbrev):
    """One ASM-style numbered reference."""
    parts = []
    if f.get("author"):
        parts.append(fmt_authors(f["author"]).rstrip(".") + ".")
    year = f.get("year", "n.d.")
    parts.append(year + ".")
    title = clean_tex(strip_braces(f.get("title", ""))).rstrip(".")
    if title:
        parts.append(title + ".")

    pmid = f.get("pmid", "")
    jrnl = abbrev.get(pmid) or strip_braces(f.get("journal", ""))
    if jrnl:
        vol = f.get("volume", "")
        pages = strip_braces(f.get("pages", "")).replace("--", "\u2013")
        tail = jrnl
        if vol:
            tail += " " + vol
            if pages:
                tail += ":" + pages
        elif pages:
            tail += " " + pages
        parts.append(tail + ".")
    else:
        for alt in ("howpublished", "publisher", "institution", "booktitle"):
            if f.get(alt):
                parts.append(strip_braces(f[alt]).rstrip(".") + ".")
                break

    if f.get("doi"):
        parts.append("https://doi.org/" + f["doi"].strip() + ".")
    elif f.get("url"):
        parts.append(f["url"].strip() + ".")
    return "%d. %s" % (n, " ".join(p for p in parts if p))


# ------------------------------------------------------------------- rewriting
ABSTRACT = """Carbapenem resistance mediated by the New Delhi metallo-beta-lactamase (NDM) is a
leading antimicrobial-resistance threat, with more than one hundred named alleles since 2009.
Which substitution appears next is usually approached by asking which positions tolerate
mutation. That framing is wrong.
Combining a published deep mutational scan of NDM-1 (5,041 missense substitutions) with a
curated catalogue of 100 NDM designations, we find that clinically mutated positions are only
weakly more tolerant than others (AUROC 0.619), whereas the substitutions that occur
clinically are strongly enriched for high fitness (AUROC 0.718). Positions 154 and 88 rank in
the bottom 40% for tolerance, yet M154L and V88L reach the 84th and 78th fitness percentile.
The resolving factor is mutational accessibility: 98% of clinical substitutions are reachable
by a single nucleotide change, against 32% of all possible substitutions. They are also
conservative (BLOSUM62 -0.21 versus -1.41), but conditioning on accessibility retains only 35%
of that gap, so conservatism is largely a consequence of the genetic code.
In a classifier using only sequence and structure features, codon accessibility dominates
every other predictor in permutation importance. We validate the model prospectively: using
isolate collection dates recovered for 79 alleles, a model frozen at a given year ranks
substitutions that emerge subsequently at median AUROC 0.780, and 0.765 when restricted to
positions never previously implicated. The principal findings replicate in TEM-1, CTX-M-14 and
VIM-2. We provide a ranked watchlist of unobserved substitutions; its six- to ninefold
enrichment over chance makes it a surveillance triage tool, not a forecast."""

IMPORTANCE = """Knowing which resistance mutations will appear before they spread would let
surveillance watch for them deliberately instead of cataloguing them afterwards. Attempts to do
this have concentrated on working out which positions in a resistance enzyme can tolerate
change. We show that this is the wrong question to ask. Across four beta-lactamases, the
positions that mutate in clinical isolates are barely more tolerant than average, while the
particular amino-acid changes that occur are strongly non-random: they are overwhelmingly
reachable by a single DNA base change, and chemically conservative mostly in consequence. What
the genetic code can reach, rather than what the protein will tolerate, is the dominant
constraint. A model built on that principle and frozen at a past year ranks the substitutions
that emerged afterwards, including at positions with no previous clinical history. The work
reframes resistance prediction around mutational accessibility and supplies a ranked watchlist
for genomic surveillance."""


def main():
    bib = parse_bib(os.path.join(ROOT, "data", "proc", "references.bib"))
    abbrev = pubmed_abbrevs([os.path.join(ROOT, "pm1.json"), os.path.join(ROOT, "pm2.json")])
    abbrev.update(MANUAL_ABBREV)
    w("bib entries: %d | PubMed abbreviations: %d" % (len(bib), len(abbrev)))

    src = io.open(os.path.join(ROOT, "MANUSCRIPT.md"), encoding="utf-8").read()

    # ASM asks for a short running title (<= ~54 characters)
    RUNNING = "Codon accessibility predicts \u03b2-lactamase variants"
    src = src.replace("**ORCID.**", "**Running title.** " + RUNNING + "\n\n**ORCID.**", 1)

    # the draft-status blockquote is a working note, not part of a submission
    src = re.sub(r"^> \*\*Draft status\.\*\*.*(?:\n>.*)*\n?", "", src, flags=re.M)

    # 1. swap in the shortened abstract
    a0 = src.index("## Abstract")
    a1 = src.index("**Keywords.**")
    src = src[:a0] + "## ABSTRACT\n\n" + ABSTRACT + "\n\n## IMPORTANCE\n\n" + IMPORTANCE + "\n\n" + src[a1:]

    # 2. drop the pointer-style reference section; we emit a real one
    src = src[: src.index("## References")]

    # Stripping the numbering would leave the manuscript's own section
    # cross-references pointing at nothing, so name the sections instead.
    XREF = {
        "1.2": "\u201cMutational accessibility\u201d",
        "2.3": "\u201cSupervision is not limited by principle, only by labels\u201d",
        "2.5": "\u201cChemical conservatism, and its relationship to constraint\u201d",
        "2.6": "\u201cCodon accessibility dominates\u201d",
        "2.7": "\u201cA classifier for clinical emergence, and a leakage control\u201d",
        "2.9": "\u201cReplication in TEM-1, VIM-2 and CTX-M\u201d",
        "3": "the Discussion",
    }

    def _xref(m):
        k = m.group(1)
        if k not in XREF:
            raise SystemExit("unmapped section cross-reference: " + k)
        return XREF[k]

    src = re.sub("\u00a7" + r"(\d+(?:\.\d+)?)", _xref, src)

    # 3. ASM does not number sections, and calls Methods "Materials and Methods"
    src = re.sub(r"^## 4\. Methods\s*$", "## MATERIALS AND METHODS", src, flags=re.M)
    src = re.sub(r"^## (\d+)\. (.+)$", lambda m: "## " + m.group(2).upper(), src, flags=re.M)
    src = re.sub(r"^### \d+\.\d+ (.+)$", r"### \1", src, flags=re.M)

    # 4. number the citations in order of first appearance
    order, seen = [], {}
    missing = []

    def repl(m):
        keys = [k.strip().lstrip("@") for k in m.group(1).split(";")]
        nums = []
        for k in keys:
            if k == "key":          # the template placeholder in the Methods note
                return m.group(0)
            if k not in bib:
                missing.append(k)
                continue
            if k not in seen:
                order.append(k)
                seen[k] = len(order)
            nums.append(seen[k])
        if not nums:
            return m.group(0)
        return "(" + ", ".join(str(n) for n in sorted(nums)) + ")"

    src = re.sub(r"\[@([a-zA-Z0-9_;@ -]+)\]", repl, src)

    if missing:
        w("MISSING from bib: %s" % sorted(set(missing)))
    uncited = sorted(set(bib) - set(order))
    w("cited: %d of %d" % (len(order), len(bib)))
    if uncited:
        w("UNCITED: %s" % uncited)

    # 5. render the reference list
    refs = [fmt_reference(i + 1, k, bib[k], abbrev) for i, k in enumerate(order)]
    src += "## REFERENCES\n\n" + "\n\n".join(refs) + "\n"

    src = re.sub(r"\n---\n\s*\n---\n", "\n---\n", src)

    if not os.path.isdir(OUT):
        os.mkdir(OUT)
    p = os.path.join(OUT, "manuscript_msystems.md")
    io.open(p, "w", encoding="utf-8").write(src)

    nwords = len(ABSTRACT.split())
    w("abstract: %d words | importance: %d words" % (nwords, len(IMPORTANCE.split())))
    w("wrote %s (%d bytes, %d references)" % (p, os.path.getsize(p), len(refs)))
    no_abbrev = [k for k in order if bib[k].get("pmid") and bib[k]["pmid"] not in abbrev]
    if no_abbrev:
        w("no PubMed abbreviation (used full journal name): %s" % no_abbrev)


if __name__ == "__main__":
    main()
