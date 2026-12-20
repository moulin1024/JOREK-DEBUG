"""Check the local literature inventory, page citations and study classifications."""
import csv
import json
import struct
from collections import Counter, defaultdict
from pathlib import Path
import re

FILES = ("bibliography", "sources", "assessments", "screen")
RESULTS = ("Testable", "Conditional", "Excluded", "No specific link")


def read_csv(root, name):
    path = Path(root) / "reports" / f"publication_{name}.csv"
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def figure_highlights(root):
    """Validate original PNG coordinates and classify boxes from the cited studies."""
    reports = Path(root) / "reports"
    specs = json.loads((reports / "publication_highlights.json").read_text(encoding="utf-8"))
    text = (reports / "publication_figures.md").read_text(encoding="utf-8")
    captions = re.findall(r"!\[[^\n]*?\]\(\./figures/([^/)]+)\)\s+\*\*Figure S\d+\.\*\* ([^\n]+)", text)
    require(len(captions) == len(specs) and set(dict(captions)) == set(specs),
            "Each supplementary figure needs a caption and a highlight specification")
    levels = defaultdict(set)
    for row in read_csv(root, "assessments"):
        levels[row["Work"], row["Bug"]].add(row["Assessment"])
    for name, caption in captions:
        spec = specs[name]
        with (reports / "figures" / name).open("rb") as image:
            header = image.read(24)
        require(len(header) == 24 and header[:8] == b"\x89PNG\r\n\x1a\n", f"Invalid PNG {name}")
        w, h = struct.unpack(">II", header[16:])
        require([w, h] == spec["size"], f"Check highlights after resizing {name}")
        # Each box gives left, top, right, bottom in the original PNG.
        for x0, y0, x1, y1 in spec["boxes"]:
            require(0 <= x0 < x1 <= w and 0 <= y0 < y1 <= h, f"Box outside {name}")
        ids = re.findall(r"\[([A-Z]+-\d{3})\]\(", caption)
        require(ids and all(levels[spec["work"], b] for b in ids), f"Unassessed study link in {name}")
        if not spec["boxes"]:
            require(caption.startswith("Context only."), f"Explain why {name} has no box")
            continue
        evidence = [levels[spec["work"], b] for b in ids]
        require(all(level & {"Testable", "Conditional"} for level in evidence),
                f"Excluded mechanism highlighted in {name}")
        spec["conditional"] = any("Testable" not in level for level in evidence)
    return specs


def check_tables(root, bugs, sources, outcomes, rows):
    """Keep the article supplement consistent with the cited calculations."""
    text = (Path(root) / "reports" / "publication_evidence.md").read_text(encoding="utf-8")
    main = {s["Work"] for s in sources if s["Relative file"].startswith("publications/")}
    counts = Counter((work in main, min(levels, key=RESULTS.index)) for work, levels in outcomes.items())
    table = text.split("**Table S1.**", 1)[-1].split("\n## ", 1)[0]
    observed = [tuple(map(int, row)) for row in re.findall(
        r"^\| [^|]+ \| (\d+) \| (\d+) \| (\d+) \|$", table, re.MULTILINE)]
    expected = []
    for level in RESULTS:
        a, b = counts[True, level], counts[False, level]
        expected.append((a, b, a + b))
    require(observed == expected, "Table S1 disagrees with study classifications")
    a, b, total = map(sum, zip(*expected))
    require(f"| **Total** | **{a}** | **{b}** | **{total}** |" in table, "Incorrect work totals")

    table = text.split("**Table S4.**", 1)[-1].split("\n## ", 1)[0]
    matches = re.findall(r"^\| \[.+?\]\(\.\./([^)]*)\) \| (\d+) \| (\d+) \| (\d+) \|$",
                         table, re.MULTILINE)
    counts = Counter((r["Bug"], r["Assessment"]) for r in rows)
    expected = {meta["doc"]: tuple(counts[bug, level] for level in RESULTS[:3])
                for bug, meta in bugs.items() if meta["tier"] == 0}
    observed = {path: tuple(map(int, values)) for path, *values in matches}
    require(observed == expected and len(matches) == len(expected), "Incorrect critical comparisons in Table S4")


def summary(root, bugs):
    """Count works once at their strongest evidence level, keeping all individual cases."""
    works = read_csv(root, "bibliography")
    sources = read_csv(root, "sources")
    rows = read_csv(root, "assessments")
    archive = {row["PDF"]: row for row in sources}
    ids = {w["Work"] for w in works}
    require(all(ids) and all(archive), "Missing work or source key")
    require(len(archive) == len(sources) and len(ids) == len(works), "Repeated source or work key")
    require(len({s["Relative file"] for s in sources}) == len(sources), "Duplicate PDF path")
    require(len({w["Title"] for w in works}) == len(works), "Duplicate publication title")
    dois = [w["DOI"].lower() for w in works if w["DOI"]]
    require(len(dois) == len(set(dois)), "Repeated DOI, group editions under one work")
    copies = {}
    files = defaultdict(list)
    for s in sources:
        name = Path(s["Relative file"])
        h = s["SHA-256"]
        require(not name.is_absolute() and ".." not in name.parts and name.suffix.lower() == ".pdf",
                f"Invalid relative path {name}")
        require(int(s["Pages"]) > 0 and re.fullmatch("[0-9a-f]{64}", h), f"Invalid PDF data for {name}")
        require(copies.setdefault(h, s["Work"]) == s["Work"], f"Duplicate counted twice for {name}")
        if s["Work"]:
            files[s["Work"]].append(s["PDF"])
        else:
            require(s["Role"] and name.parts[0] != "publications", f"Unclassified PDF {name}")
    require(set(files) == ids, "Inventory and bibliography disagree")
    for w in works:
        require(files[w["Work"]] == w["PDFs"].split(", "), f"Edition mismatch for {w['Title']}")
        require(w["Title"] and w["First author"] and w["Year"], f"Incomplete citation {w['Work']}")

    outcomes, comparisons = defaultdict(set), defaultdict(set)
    unique = set()
    for r in rows:
        number, bug, level, work = r["PDF"], r["Bug"], r["Assessment"], r["Work"]
        require(work in ids and archive.get(number, {}).get("Work") == work, f"Unknown edition {number}")
        require(level in RESULTS and ((not bug) if level == RESULTS[-1] else bug in bugs),
                f"Inconsistent assessment {number} {bug} {level}")
        require(all(bool(r[key].strip()) == bool(bug) for key in ("Error", "Mechanism")),
                f"Expected an explanation for every named error, PDF {number} {bug}")
        require(r["Evidence"].strip() and r["Implication"].strip(), f"Missing reasoning for {number}")
        for span in r["Pages"].split(","):
            require(re.fullmatch(r"\d+(-\d+)?", span), f"Invalid citation for PDF {number}")
            ends = list(map(int, span.split("-")))
            require(1 <= ends[0] <= ends[-1] <= int(archive[number]["Pages"]),
                    f"Page outside PDF {number}, {span}")
        key = tuple(r.values())
        require(key not in unique, f"Duplicate assessment {number} {bug}")
        unique.add(key)
        outcomes[work].add(level)
        if bug:
            comparisons[bug, work].add(level)
    require(set(outcomes) == ids, "Each work needs a documented assessment")
    require(all(RESULTS[-1] not in levels or len(levels) == 1 for levels in outcomes.values()),
            "A specific assessment conflicts with the no-link classification")

    screen = read_csv(root, "screen")
    require(len(screen) == len(bugs) and {r["Bug"] for r in screen} == set(bugs), "Incomplete bug screen")
    for r in screen:
        bug = r["Bug"]
        require(set(r) == {"Bug", *ids}, f"Incorrect study columns for {bug}")
        for work in ids:
            levels = comparisons.get((bug, work), set())
            expected = " / ".join(x for x in RESULTS if x in levels)
            require(r[work] == expected if levels else r[work] in ("", "Text only"),
                    f"Inconsistent screening matrix for {bug}, work {work}")

    check_tables(root, bugs, sources, outcomes, rows)
    testable = defaultdict(set)
    for (bug, work), levels in comparisons.items():
        if "Testable" in levels:
            testable[bug].add(work)
    article = (Path(root) / "reports" / "publication_impact_report.md").read_text(encoding="utf-8")
    headings = re.findall(r"^### \[([^]]+)\]\(\.\./([^)]+)\)", article, re.MULTILINE)
    require(len(headings) == len(testable)
            and dict(headings) == {bug: bugs[bug]["doc"] for bug in testable},
            "Each error with a testable comparison must appear once in the main article")
    index = (Path(root) / "reports" / "publication_evidence.md").read_text(encoding="utf-8").split("**Table S5.**")[-1]
    by_work = {w["Work"]: w for w in works}
    entries = re.findall(r"^\| \[([^]]+)\]\(\.\./[^)]+\) [^|]+\| (.+) \|$", index, re.MULTILINE)
    require(len(entries) == len(testable) and set(dict(entries)) == set(testable),
            "Table S5 must cover each error discussed in the main article")
    for bug, references in entries:
        expected = {by_work[k]["URL"] or "PDF " + k for k in testable[bug]}
        actual = re.findall(r"\]\((https?://[^)]+)\)|\((PDF \d+)\)", references)
        require(Counter(a or b for a, b in actual) == Counter(expected), f"Check study citations for {bug}")
    totals = Counter(min(levels, key=RESULTS.index) for levels in outcomes.values())
    return dict(papers=len(ids), full_text=len(ids), studies=len(ids), records=sum(bool(x["Work"]) for x in sources),
                assessments=len(rows), comparisons=len(comparisons), mechanisms=len({b for b, w in comparisons}),
                testable_by_bug={b: len(ids) for b, ids in testable.items()},
                testable=totals[RESULTS[0]], conditional=totals[RESULTS[1]],
                excluded_only=totals[RESULTS[2]], unlinked=totals[RESULTS[3]])
