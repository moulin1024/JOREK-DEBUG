#!/usr/bin/env python3
"""Rank PDF pages for human review against every record in jorek_baseline.json.

The score measures textual overlap only. Negation, references to earlier work,
historical versions and actual run settings require reading the source. Missing
terms, especially in equations or scanned pages, cannot establish exclusion.
PDF numbers are one-based, sorted by relative path inside publications/ first,
then elsewhere in the checkout. Page numbers include covers and blank pages.

To reproduce with PyMuPDF installed, run from JOREK-DEBUG:
    python3 scripts/screen_publications.py --jorek-root ../JOREK --out candidates.csv --matrix screen.csv
Compare the latter with reports/publication_screen.csv. The reported
assessments, unlike page rankings, require human interpretation.

Weights per distinct term are 12 for identifiers, 2 for model names, 3 for
bigrams (4 if rare), reduced to 1 for frequent matches. Complete domain
groups add 6 plus the number of matched cues. Eight or more year mentions
halve a page's score to reduce bibliography matches. Keep scores >= 6.
No records are discarded on the basis of severity or publication date.
"""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys
import unicodedata

ROOT = Path(__file__).resolve().parents[1]
# Each tuple requires a match from EVERY group on the same page. A vertical
# bar separates synonyms or related search terms within one group.
FULL = "full mhd|full magnetohydrodynamic|model750|fmhd"
TWO = "two temperature|2t|separate temperature|electron ion temperature"
ONE = "single temperature|one temperature|1t|common temperature|equal temperature"
EXCHANGE = "thermalization|equipartition|energy exchange|temperature equilibration"
IMP = "impurity|neon|argon|tungsten|nitrogen"
NEUTRAL = "neutral|neutral density|fluid neutral"
PAR = "parallel flow|parallel velocity|parallel momentum|parallel advection|parallel convection"
ATOMIC = "ionization|recombination"
ADAS = "adas|openadas|open adas|coronal equilibrium"
KIN = "kinetic|particle|monte carlo|marker"
DRIFT = "drift|electric field|exb"
CUES = {
    "RMHD-001": (TWO + "|electron ion|ion electron", EXCHANGE),
    "RMHD-002": (NEUTRAL, ATOMIC, PAR + "|momentum|drag"),
    "RMHD-003": ("sheath", "transmission|incidence|grazing|sheath angle|minimum angle"),
    "RMHD-005": (ONE, IMP, PAR),
    "RMHD-006": (ONE, IMP, "charge|pressure|gradient"),
    "RMHD-007": (NEUTRAL, "deuterium|hydrogen", IMP, ATOMIC),
    "RMHD-039": (NEUTRAL, "deuterium|hydrogen", IMP, ADAS),
    "RMHD-040": ("reduced mhd|model 600|model600", "fueling|fuelling|particle source|injection", "density", "temperature|pressure|thermal energy"),
    "CORE-001": (ADAS, IMP, "radiation|radiative|cooling|radiated"),
    "CORE-006": ("resistivity", "coulomb logarithm|coulomb log|model750|effective charge|zeff"),
    "FMHD-003": (FULL, IMP, "electron density|radiation|temperature"),
    "FMHD-015": (FULL, EXCHANGE + "|mass matrix|density diffusion|open boundary|" + TWO),
    "FMHD-019": (FULL, "pellet|spi|mgi|particle source|gas injection"),
    "FMHD-022": (FULL, IMP, EXCHANGE + "|" + TWO),
    "STEL-001": ("stellarator|w7 as|w7 x|w7 a|model183", PAR),
    "PART-026": ("runaway electron|relativistic|particle feedback", KIN, "wall|pusher|coupling|coupled"),
    "PART-028": (KIN, "charge exchange|cx|kinetic neutral|kinetic impurity|impurity particle", DRIFT),
    "PART-043": ("charge exchange|cx", IMP, KIN + "|neutral"),
    "PART-044": (KIN, NEUTRAL, "recombination", "deuterium|hydrogen|density floor|particle balance"),
    "PART-045": (KIN, NEUTRAL, IMP, "recombination|continuum radiation|continuum cooling"),
    "PART-046": (KIN, NEUTRAL, TWO + "|ion temperature", "ionization|line radiation|atomic rate"),
    "PART-047": (KIN, NEUTRAL, "ionization|particle balance", "gears|gear scheme|bdf2|time step|gas puff"),
    "PART-048": (KIN, NEUTRAL, IMP, "restart|checkpoint|continuation|restart file"),
    "PART-049": (KIN, NEUTRAL, "pump|pumping|pumped|pumping surface", "wall|divertor|recycling|reflection"),
    "PART-050": (KIN, NEUTRAL, "ionization|ionisation", "line radiation|line emission|excitation|radiative cooling"),
    "PART-051": (KIN, NEUTRAL, "recycling|recombination", "wall|sheath|divertor|boundary condition"),
    "SRC-007": ("shattered pellet|spi|shard|fragment", "argon|neon", "deuterium|mixture|mixed pellet|composition"),
    "SRC-008": ("shattered pellet|spi|shard|fragment", "argon|neon", "deuterium|mixture|mixed pellet|composition", "size|radius|radii|volume|distribution"),
    "SRC-001": ("asdex|aug|dmv", "mgi|massive gas injection|gas valve|valve opening"),
    "SRC-005": ("upper x point|upper divertor|upper single null|double null", "source|heating|private flux"),
    "SOLV-009": (FULL, "parallelization|mpi|rank|toroidal field|f profile|rmp"),
    "CORE-002": ("bootstrap", "sauter|bootstrap source|current source|bootstrap current density"),
    "RMHD-011": ("diamagnetic", "viscosity|viscous|vorticity"),
    "RMHD-012": ("bohm|mach one|mach 1", DRIFT + "|diamagnetic"),
    "RMHD-025": ("electron pressure", IMP, "parallel|diamagnetic"),
    "FMHD-004": (FULL, "diamagnetic|two fluid"),
    "FMHD-005": (FULL, "viscosity|viscous", "rotation|torque|toroidal velocity"),
    "PART-003": ("sputtering|sputtered", "deuterium|tritium|impact energy"),
    "PART-006": ("impurity particle|tungsten|kinetic impurity", "collision operator|coulomb collision"),
    "SRC-002": ("fragment|shard", "shatter angle|direction|inclination|velocity distribution"),
    "SRC-003": ("ablation|ablated|ablate|ablating", "shard|fragment"),
    "VAC-003": ("starwall|resistive wall", "time step|timestep|harmonic|coil current"),
    "DIAG-007": ("target|strike point", "heat flux|heat load", "divertor"),
    "SOLV-001": ("newton|gears|bdf2", "inexact|adaptive time|variable step|time step change"),
    "SOLV-006": ("gmres", "pastix|residual|tolerance"),
    "SOLV-013": ("mumps", "factorization|factorisation|solver"),
    "FEM-003": ("quintic|biquintic", "axis|mach|boundary|continuity"),
    "DIAG-022": ("resonant|resonance", "fourier|poloidal harmonic"),
}

# Match normalized terms on word boundaries. Preserve Fortran identifiers.
ALIASES = {
    "impurities": "impurity", "densities": "density",
    "velocities": "velocity", "boundaries": "boundary", "collisions": "collision",
    "temperatures": "temperature", "electrons": "electron", "ions": "ion",
    "neutrals": "neutral", "flows": "flow", "particles": "particle",
    "shards": "shard", "fragments": "fragment", "harmonics": "harmonic",
    "markers": "marker", "drifts": "drift", "ionisation": "ionization",
    "thermalisation": "thermalization", "parallelisation": "parallelization",
    "restarts": "restart", "splines": "spline", "targets": "target",
}
STOP = set("""and are for the their not but will all was were these there than our its
both near after before larger smaller above below per over any has may did about
what does have can use uses keeps then between get while some either unless inside
outside within how test regression findings proof mathematical impact analysis
other only original run first effect setup present running currently full reduced
common applicable results compare method same studies evidence
with using from this when where under which default without
into files input model models simulation problem errors error trigger conditions
affected jorek implementation bug enabled disable true false source code
requires terms mode data active also across value each
instead wrong missing temperature dependent field plasma magnetic""".split())


def tokens(text):
    text = unicodedata.normalize("NFKC", text).casefold().replace("\xad", "")
    text = re.sub(r"\bmodel[ -]+(\d{3})\b", r"model\1", text)
    text = re.sub(r"\be\s*[×x\x02]\s*b\b", "exb", text)
    return [ALIASES.get(w, w) for w in re.findall(r"[a-z0-9_]+", text)]


def vocabulary(records):
    """Extract code names from whole documents and phrases from salient lines."""
    lexical, cues = {}, {}
    for bug, meta in records.items():
        doc = (ROOT / meta["doc"]).read_text(encoding="utf-8")
        doc = re.sub(r"\]\([^)]*\)", "]", doc)  # discard Markdown URL targets
        ids = set(re.findall(r"\b(?:[a-z][a-z0-9]*_\w+|model\d{3}|jorek2\w+)\b", doc.lower()))
        weights = {s: 2 if re.fullmatch(r"model\d{3}", s) else 12 for s in ids if len(s) >= 6}
        for line in doc.splitlines():
            if not (line.startswith("#") or "Trigger Conditions" in line or "Affected Models" in line):
                continue
            words = tokens(line)
            for a, b in zip(words, words[1:]):
                if min(len(a), len(b)) >= 3 and a.isalpha() and b.isalpha() and not {a, b} & STOP:
                    weights[a + " " + b] = 3
        lexical[bug] = weights
        cues[bug] = [set(group.split("|")) for group in CUES.get(bug, ())]
    return lexical, cues


def pages(root, cache):
    paths = sorted((p for p in root.rglob("*") if p.suffix.lower() == ".pdf" and p.is_file()),
                   key=lambda p: (p.relative_to(root).parts[0] != "publications", p))
    if not paths:
        raise ValueError(f"No PDF files in {root}")
    if cache:
        manifest = json.loads((cache / "manifest.json").read_text(encoding="utf-8"))
        if set(manifest) != {str(i) for i in range(1, len(paths) + 1)}:
            raise ValueError("Cache PDF inventory differs from checkout")
    else:
        import pymupdf
    for number, path in enumerate(paths, 1):
        if cache:
            meta = manifest[str(number)]
            if (meta["path"] != path.relative_to(root).as_posix()
                    or meta["sha256"] != hashlib.sha256(path.read_bytes()).hexdigest()):
                raise ValueError(f"PDF {number} path or SHA-256 mismatch: {path}")
            text = (cache / f"{number}.txt").read_text(encoding="utf-8")
            lines = text.split("\n")
            if len(lines) != meta["pages"] or len(text) != meta.get("textsize", len(text)):
                raise ValueError(f"Cached text length or page count mismatch for PDF {number}")
        else:
            with pymupdf.open(path) as doc:
                lines = [re.sub(r"\s+", " ", page.get_text().replace("-\n", "")).strip() for page in doc]
        for page, line in enumerate(lines, 1):
            yield number, page, line


def screen(records, source):
    lexical, cues = vocabulary(records)
    index = defaultdict(set)
    for bug in records:
        for term in set(lexical[bug]).union(*cues[bug]):
            index[term].add(bug)
    lengths = sorted({len(s.split()) for s in index})
    hits, frequency, references = {}, Counter(), set()
    for pdf, page, line in source:
        words = tokens(line)
        matches = set()
        for n in lengths:
            for group in zip(*(words[i:] for i in range(n))):
                term = " ".join(group)
                if term in index:
                    matches.add(term)
        hits[pdf, page] = matches
        frequency.update(matches)
        if len(re.findall(r"\b(?:19|20)\d\d\b", line)) >= 8:
            references.add((pdf, page))

    ranked = defaultdict(list)
    for (pdf, page), matches in hits.items():
        # This inverted lookup skips only records with zero matching terms.
        for bug in set().union(*(index[term] for term in matches)):
            terms = matches.intersection(lexical[bug])
            # Require support beyond one isolated bigram or model number.
            score = 0
            for term in terms:
                weight = lexical[bug][term]
                if len(index[term]) > 4 or frequency[term] > 80:
                    weight = 1
                elif weight == 3 and frequency[term] <= 12 and len(index[term]) <= 2:
                    weight = 4
                score += weight
            groups = cues[bug]
            if groups and all(g & matches for g in groups):
                domain = matches.intersection(set().union(*groups))
                score += 6 + len(domain)
                terms.update(domain)
            if (pdf, page) in references:
                score //= 2
            if score >= 6:
                ranked[bug, pdf].append((bug, pdf, page, " | ".join(sorted(terms)), score))
    print(f"Screened {len(records)} bug documents against {len(hits)} pages in "
          f"{len({p for p, _ in hits})} PDFs. {len(ranked)} candidate pairs for review.",
          file=sys.stderr)
    return ranked


def make_matrix(path, root, records, ranked):
    """Combine the page search with the independently read, cited assessments."""
    if __package__:
        from .publication_data import RESULTS, read_csv
    else:
        from publication_data import RESULTS, read_csv

    coverage = defaultdict(set)
    sources = read_csv(ROOT, "sources")
    works = [r["Work"] for r in read_csv(ROOT, "bibliography")]
    actual = sorted((p for p in root.rglob("*") if p.is_file() and p.suffix.lower() == ".pdf"),
                    key=lambda p: (p.relative_to(root).parts[0] != "publications", p))
    if len(actual) != len(sources):
        raise ValueError("Update the PDF inventory before rebuilding the evidence matrix")
    for number, (pdf, src) in enumerate(zip(actual, sources), 1):
        if (int(src["PDF"]) != number or pdf.relative_to(root).as_posix() != src["Relative file"]
                or src["SHA-256"] != hashlib.sha256(pdf.read_bytes()).hexdigest()):
            raise ValueError(f"Source mismatch at PDF {number}, reconcile the inventory first")
    for row in read_csv(ROOT, "assessments"):
        if row["Bug"]:
            coverage[row["Bug"], row["Work"]].add(row["Assessment"])
    retrieved = {(bug, sources[num-1]["Work"]) for bug, num in ranked}
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["Bug", *works])
        for bug in records:
            row = [bug]
            for work in works:
                pair = bug, work
                levels = coverage.get(pair, set())
                value = " / ".join(x for x in RESULTS if x in levels)
                row.append(value or ("Text only" if pair in retrieved else ""))
            writer.writerow(row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jorek-root", required=True, type=Path)
    parser.add_argument("--text-cache", type=Path, help="Existing manifest.json and one line per page in N.txt")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--matrix", type=Path, help="Rebuild the work-by-bug table for the documented inventory")
    parser.add_argument("--top", type=int, default=2, help="Maximum pages per bug and PDF (default 2)")
    args = parser.parse_args()
    if args.top < 1:
        parser.error("--top must be positive")
    records = json.loads((ROOT / "jorek_baseline.json").read_text(encoding="utf-8"))["bugs"]
    if set(CUES) - records.keys() or any(v.get("tier") == 0 and k not in CUES for k, v in records.items()):
        parser.error("Update domain cues to match registered findings and cover all T0 records")
    ranked = screen(records, pages(args.jorek_root, args.text_cache))
    if args.matrix:
        make_matrix(args.matrix, args.jorek_root, records, ranked)
    selected = [r for pair in ranked.values() for r in sorted(pair, key=lambda x: (-x[4], x[2]))[:args.top]]
    with args.out.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["bug", "pdf", "page", "terms", "score"])
        writer.writerows(sorted(selected, key=lambda x: (x[0], -x[4], x[1], x[2])))


if __name__ == "__main__":
    main()
