#!/usr/bin/env python3
"""
Static site generator for the JOREK-DEBUG Interactive Bug Portal (GitHub Pages).

Reads jorek_baseline.json, README.md, CHANGELOG.md, all tracked bug documents,
companion reports under reports/, and runs verification/verify_all_derivations.py
to emit a self-contained static site into _site/ (Python stdlib only).

Usage:
    python3 scripts/build_site.py [--out _site]
"""

import argparse
import csv
import datetime
import json
import os
import re
import shutil
import subprocess
import sys

CATEGORY_META = [
    (
        "rmhd_core",
        "Core Reduced-MHD PDE & BCs",
        "Reduced-MHD",
        "Core tokamak reduced-MHD PDE RHS, open boundaries, neutral/impurity coupling, and Jacobians.",
    ),
    (
        "core_physics",
        "Shared Core Physics & Equilibrium",
        "Core Physics",
        "Shared ADAS/OpenADAS radiation, Sauter bootstrap current, D atomic data, Grad–Shafranov equilibrium, Vloop, and resistivity.",
    ),
    (
        "full_mhd",
        "Full-MHD Tokamak Models",
        "Full-MHD",
        "Full-MHD tokamak models (model710, model711, model712, model750): hyper-resistivity, ionization, tau_IC, viscosity, VMS.",
    ),
    (
        "stellarator",
        "Stellarator JOREK3D",
        "Stellarator",
        "3D stellarator models (model180, model183), semi-analytical code generator, and vacuum-field mod_chi.",
    ),
    (
        "particles_and_rng",
        "Kinetic Particles & RNG",
        "Particles & RNG",
        "PCG32 jump-ahead, VHS/Homma/Takizuka–Abe collisions, Eckstein sputtering, kinetic↔GC conversions, and MHD feedback.",
    ),
    (
        "sources_and_injection",
        "Gas & Pellet Injection Sources",
        "Injection",
        "Massive gas injection (ASDEX DMV), shattered pellet injection (SPI) rotation, and pellet sources.",
    ),
    (
        "fem_vacuum_and_diagnostics",
        "FEM, Vacuum / STARWALL & Diagnostics",
        "FEM / Vacuum",
        "3D FEM interpolation derivatives, STARWALL/CARIDDI resistive-wall & PF coils, and postprocessing diagnostics.",
    ),
    (
        "solvers_and_timestepping",
        "Solvers & Time-Stepping",
        "Solvers & Gears",
        "GMRES, BiCGStab, Newton, STRUMPACK, PaStiX 6, MUMPS, sparse matrix construction/matv, MPI/restarts, and Gears.",
    ),
    (
        "tools_and_numerics",
        "Tools, Grid & Numerical Utilities",
        "Tools & Numerics",
        "Quicksort, SOFT bilinear interpolation, EQDSK Taylor derivatives, and my_fft precision/bounds.",
    ),
    (
        "fixed",
        "Fixed & Archived (Upstream Merged)",
        "Fixed",
        "Bugs whose fixes have been merged into iterorganization/JOREK upstream/develop.",
    ),
]

SEVERITY_ORDER = {
    "critical": (0, "Critical"),
    "severe": (1, "Severe"),
    "high": (2, "High"),
    "medium": (3, "Medium"),
    "low": (4, "Low"),
}

STATUS_LABELS = {
    "open": "Open",
    "fixed_in_pr": "Open PR",
    "branched": "Branched",
    "fixed_in_develop": "Fixed (Merged)",
    "needs_reverify": "Needs Reverify",
    "wontfix": "Won't Fix",
}

REPORT_SPECS = [
    (
        "t1_review",
        "T1 Review",
        "Evidence, severity recommendations and findings from the review of all 104 original T1 records.",
        "reports/t1_review.md",
    ),
    (
        "deep_bug_audit_report",
        "Deep Bug Audit Report",
        "Broad repository-wide scan and initial triage across JOREK physics, particle, vacuum, and utility modules.",
        "reports/deep_bug_audit_report.md",
    ),
    (
        "publication_impact_report",
        "Publication Impact Assessment",
        "How numerical errors could affect published predictions of plasma cooling and wall erosion.",
        "reports/publication_impact_report.md",
    ),
    (
        "math_refactoring_report",
        "Math Wheel-Reinvention Refactoring Report",
        "Physics-agnostic numerical utilities reimplementing standard Fortran intrinsics or linked libraries.",
        "reports/math_refactoring_report.md",
    ),
]


def strip_md_inline(text):
    """Strip light markdown emphasis/code/links for clean plain-text indexing."""
    s = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)
    s = re.sub(r"[`*_~]", "", s)
    return re.sub(r"\s+", " ", s).strip()


def split_md_table_row(line):
    """Split a Markdown table row on unescaped '|' outside backticks and $...$ math."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells = []
    buf = []
    in_code = False
    in_math = False
    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch == "\\" and i + 1 < n and s[i + 1] == "|":
            buf.append("|")
            i += 2
            continue
        if ch == "`":
            in_code = not in_code
            buf.append(ch)
        elif ch == "$" and not in_code:
            in_math = not in_math
            buf.append(ch)
        elif ch == "|" and not in_code and not in_math:
            cells.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
        i += 1
    cells.append("".join(buf).strip())
    return cells


def report_figures(markdown):
    """Use the same report image references for counting and for deployment."""
    names = set(re.findall(r"!\[[^\n]*?\]\(\./figures/([^)]+)\)", markdown))
    for name in names:
        if os.path.basename(name) != name or name in (".", ".."):
            raise ValueError(f"Expected a report figure filename, got {name!r}")
    return names


BIBLIOGRAPHY = "reports/publication_bibliography.csv"


def publication_summary(evidence, bibliography, figure_names, doc_to_bug_id):
    """Count distinct studies and check each comparison against its two sources."""
    by_doi = {r["DOI"].lower() for r in bibliography if r["Classification"] == "Simulation or mixed study"}
    urls = {r["URL"] for r in bibliography}
    if not bibliography or "" in urls or len(urls) != len(bibliography):
        raise ValueError("Missing or repeated bibliography entry")
    decisions = {
        "### Controlled simulation proposed": "rerun",
        "### Unresolved model choices": "check_inputs",
        "### Mechanism excluded for the reported calculation": "excluded",
    }
    counts = dict.fromkeys(decisions.values(), 0)
    pairs = set()
    venues = []
    total = None
    outcome = None
    for line in evidence.splitlines():
        if line.startswith("#"):
            outcome = decisions.get(line)
        if not line.startswith("| "):
            continue
        row = split_md_table_row(line)
        if len(row) == 4 and strip_md_inline(row[1]).isdigit():
            values = tuple(int(strip_md_inline(cell)) for cell in row[1:])
            if strip_md_inline(row[0]) == "Total":
                total = values
            else:
                venues.append(values)
        elif line.startswith("| ["):
            if not outcome or len(row) != 3:
                raise ValueError(f"Unexpected comparison format in {line}")
            doi = re.search(r"https://doi\.org/([^)]+)", row[0])
            source = re.search(r"\(\.\./([^)]+\.md)\)", row[1])
            if not (doi and source and doi[1].lower() in by_doi and source[1] in doc_to_bug_id):
                raise ValueError(f"Invalid publication comparison in {line}")
            pair = (doi[1].lower(), doc_to_bug_id[source[1]])
            if pair in pairs:
                raise ValueError(f"Duplicate publication comparison {pair}")
            pairs.add(pair)
            counts[outcome] += 1

    expected = (
        len(bibliography),
        sum(r["Classification"] != "Full text unavailable" for r in bibliography),
        sum(r["Classification"] == "Simulation or mixed study" for r in bibliography),
    )
    if total != expected or total != tuple(map(sum, zip(*venues))):
        raise ValueError("Publication totals disagree with the bibliography or venue counts")
    if not all(counts.values()):
        raise ValueError("Missing publication comparison section")
    counts.update(
        papers=total[0], full_text=total[1], simulation=total[2],
        records=total[0] + sum(bool(r["Additional version screened"]) for r in bibliography),
        figures=len(figure_names), comparisons=len(pairs),
        studies=len({doi for doi, _ in pairs}),
        mechanisms=len({bug_id for _, bug_id in pairs}),
    )
    return counts


def parse_bug_markdown(filepath):
    """Parse H1 title, top metadata table, and body markdown from a bug doc."""
    with open(filepath, "r", encoding="utf-8") as fh:
        raw = fh.read()

    lines = raw.splitlines()
    title_raw = ""
    if lines and lines[0].startswith("# "):
        title_raw = lines[0][2:].strip()
        # Strip strikethrough on archived docs (preserving trailing tags like [FIXED in PR #87])
        title_raw = re.sub(
            r"^~~(.*?)~~(\s*\[[^\]]+\])?$",
            lambda m: (m.group(1) + (m.group(2) or "")).strip(),
            title_raw,
        ).strip()

    # Locate first horizontal rule after the metadata table
    sep_idx = -1
    for idx, line in enumerate(lines[:35]):
        if line.strip() == "---":
            sep_idx = idx
            break

    meta_rows = []
    meta_map = {}
    if sep_idx > 0:
        for line in lines[1:sep_idx]:
            s = line.strip()
            if not s.startswith("|") or s.startswith("|---") or s.startswith("| Field"):
                continue
            parts = split_md_table_row(s)
            if len(parts) >= 2:
                key_clean = strip_md_inline(parts[0])
                val_raw = " | ".join(parts[1:]).strip()
                meta_rows.append({"key": key_clean, "value_md": val_raw})
                meta_map[key_clean.lower()] = val_raw
    if sep_idx > 0 and meta_rows:
        body_md = "\n".join(lines[sep_idx + 1 :]).lstrip("\n")
    else:
        body_md = "\n".join(lines[1:]).lstrip("\n")

    # Strip leading "BUG-ID: " prefix from display title if present
    short_title = re.sub(r"^[A-Z]+-(?:\d+|TIER\d+)\s*:\s*", "", title_raw).strip()
    return {
        "title_raw": title_raw,
        "title": short_title or title_raw,
        "meta_rows": meta_rows,
        "meta_map": meta_map,
        "body_md": body_md,
    }


def parse_readme(readme_path):
    """Extract Master Bug Registry rows and the Core Reduced-MHD Verification Ledger."""
    with open(readme_path, "r", encoding="utf-8") as fh:
        text = fh.read()

    registry = {}
    id_re = re.compile(r"^(?:\*\*`([^`]+)`\*\*|~~`([^`]+)`~~)$")
    for line in text.splitlines():
        s = line.strip()
        if not s.startswith("|"):
            continue
        cols = split_md_table_row(s)
        if len(cols) < 8:
            continue
        m = id_re.match(cols[0])
        if not m:
            continue
        bug_id = m.group(1) or m.group(2)
        # Columns: 0:Bug ID | 1:Document | 2:Severity | 3:Status | 4:Affected | 5:Key Trigger | 6:Provenance | 7:Quantitative Impact
        registry[bug_id] = {
            "severity_md": cols[2].strip("~"),
            "status_md": cols[3],
            "affected_md": cols[4].strip("~"),
            "trigger_md": cols[5].strip("~"),
            "provenance_md": cols[6].strip("~"),
            "impact_md": cols[7].strip("~"),
        }

    # Extract Core Reduced-MHD Verification Ledger section
    ledger_md = ""
    lm = re.search(
        r"(## Core Reduced-MHD Verification Ledger.*?)(?=\n---\n|\n## Running the Automated Checks)",
        text,
        flags=re.S,
    )
    if lm:
        ledger_md = lm.group(1).strip()

    return registry, ledger_md


def run_math_verification(repo_root):
    """Execute verification/verify_all_derivations.py and capture per-bug proof results."""
    script = os.path.join(repo_root, "verification", "verify_all_derivations.py")
    proc = subprocess.run(
        [sys.executable, script],
        cwd=repo_root,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"verify_all_derivations.py failed (exit {proc.returncode}):\n"
            f"{proc.stdout}\n{proc.stderr}"
        )

    results = {}
    summary = ""
    line_re = re.compile(r"^\[(PASS|FAIL)\]\s+(\S+)\s+\|\s+(.*)$")
    for line in proc.stdout.splitlines():
        m = line_re.match(line.strip())
        if m:
            results[m.group(2)] = {
                "passed": m.group(1) == "PASS",
                "detail": m.group(3).strip(),
            }
        elif line.startswith("Summary:"):
            summary = line.replace("Summary:", "").strip()

    return results, summary


def infer_model_tags(bug_id, category, affected_text, trigger_text):
    """Derive clean, accurate JOREK model/subsystem filter tags."""
    # Remove explicit negative/cross-reference clauses so unaffected models aren't mis-tagged
    neg_kw = re.compile(
        r"\b(?:clean|unaffected|not affected|not in|none(?:\s+present)?\s+in|avoids|distinct from)\b",
        flags=re.I,
    )

    def strip_neg_parens(text):
        out = []
        i = 0
        n = len(text)
        while i < n:
            if text[i] == "(":
                depth = 1
                j = i + 1
                while j < n and depth > 0:
                    if text[j] == "(":
                        depth += 1
                    elif text[j] == ")":
                        depth -= 1
                    j += 1
                inner = text[i + 1 : j - 1]
                kept = [p.strip() for p in inner.split(";") if not neg_kw.search(p)]
                if kept:
                    out.append("(" + "; ".join(kept) + ")")
                i = j
            else:
                out.append(text[i])
                i += 1
        return "".join(out)

    clean_aff = strip_neg_parens(affected_text)
    low = clean_aff.lower()
    trig_low = trigger_text.lower()
    tags = []

    def add(tag):
        if tag not in tags:
            tags.append(tag)

    def has_tok(pattern):
        return bool(re.search(pattern, low))

    all_rmhd = "all rmhd" in low or "13 rmhd" in low
    all_models = "all models" in low or "all jorek models" in low or "all 3d models" in low
    all_tok = "all tokamak" in low or "tokamak models" in low
    all_imp = "all impurity" in low
    all_neut = "all neutral" in low
    all_fmhd = (
        "all full-mhd" in low
        or "full-mhd" in low
        or "model710–750" in low
        or "model710-750" in low
        or "710–750" in low
        or "710-750" in low
    )

    if has_tok(r"\b(?:model)?600\b") or all_rmhd or all_models or all_tok or all_imp or all_neut:
        add("model600")
    if has_tok(r"\b(?:model)?500\b") or all_rmhd or all_models or all_tok or all_imp or all_neut:
        add("model500")
    if (
        has_tok(r"\b(?:model)?50[123]\b")
        or "500–502" in low
        or "500-502" in low
        or (all_rmhd and bug_id != "RMHD-012")
        or all_models
        or all_tok
        or all_imp
    ):
        add("model501 / 502")
    if has_tok(r"\b(?:model)?401\b") or all_rmhd or all_models or all_tok:
        add("model401")
    if has_tok(r"\b(?:model)?303\b") or all_rmhd or all_models or all_tok:
        add("model303")
    if (
        has_tok(r"\b(?:model)?(?:30[4567]|310|333)\b")
        or "305–307" in low
        or "305-307" in low
        or "306–307" in low
        or "306-307" in low
        or all_rmhd
        or all_models
        or all_tok
    ):
        add("model305–307 / 333")
    if (has_tok(r"\b(?:model)?199\b") and "inactive model199" not in low) or all_models:
        add("model199")
    if (has_tok(r"\b(?:model)?750\b") or all_models or all_tok or all_imp or all_neut or all_fmhd) and bug_id != "RMHD-006":
        add("model750")
    if has_tok(r"\b(?:model)?712\b") or all_models or all_fmhd:
        add("model712")
    if has_tok(r"\b(?:model)?71[01]\b") or all_fmhd or all_models:
        add("model710 / 711")
    if (
        has_tok(r"\b(?:model)?180\b")
        or "stellarator_model" in low
        or "stellarator models" in low
        or "all jorek models" in low
        or all_models
    ):
        add("model180")
    if (
        has_tok(r"\b(?:model)?183\b")
        or "stellarator_model" in low
        or "stellarator models" in low
        or "all jorek models" in low
        or all_models
    ):
        add("model183")

    if category == "particles_and_rng":
        add("Particles & RNG")
    if category == "sources_and_injection":
        add("Injection (MGI / SPI)")
    if bug_id.startswith("VAC-") or "starwall" in low or "freeboundary" in trig_low:
        add("Vacuum / STARWALL")
    if category == "solvers_and_timestepping" or "gears" in trig_low:
        add("Solvers & Gears")
    if bug_id.startswith(("FEM-", "DIAG-", "NUM-")) or category in ("tools_and_numerics", "fixed"):
        add("FEM / Diagnostics / Tools")

    if not tags:
        add("Shared Core")
    return tags


def extract_source_paths(affected_files_md):
    """Extract clean JOREK repository file paths referenced in Affected File(s)."""
    paths = []
    for m in re.finditer(
        r"github\.com/(?:iterorganization|moulin1024)/JOREK/blob/[0-9a-f]+/([^#)\s]+)",
        affected_files_md,
    ):
        p = m.group(1)
        if p not in paths:
            paths.append(p)
    return paths


def build_site(repo_root, out_dir):
    baseline_path = os.path.join(repo_root, "jorek_baseline.json")
    manifest = json.load(open(baseline_path, "r", encoding="utf-8"))

    registry_rows, ledger_md = parse_readme(os.path.join(repo_root, "README.md"))
    math_results, math_summary = run_math_verification(repo_root)

    with open(os.path.join(repo_root, "CHANGELOG.md"), "r", encoding="utf-8") as fh:
        changelog_md = fh.read()

    cat_lookup = {c[0]: c for c in CATEGORY_META}
    cat_counts = {c[0]: 0 for c in CATEGORY_META}
    status_counts = {}
    severity_counts = {}
    tier_counts = {0: 0, 1: 0, 2: 0, 3: 0, 4: 0}
    model_counts = {}

    bugs_data = []
    doc_to_bug_id = {}

    for bug_id, info in manifest["bugs"].items():
        doc_rel = info["doc"]
        doc_to_bug_id[doc_rel] = bug_id
        doc_to_bug_id[os.path.basename(doc_rel)] = bug_id

    for bug_id, info in manifest["bugs"].items():
        doc_rel = info["doc"]
        cat_id = doc_rel.split("/")[0]
        cat_info = cat_lookup.get(cat_id, (cat_id, cat_id, cat_id, ""))
        parsed = parse_bug_markdown(os.path.join(repo_root, doc_rel))
        reg = registry_rows.get(bug_id, {})

        sev = info["severity"]
        sev_rank, sev_label = SEVERITY_ORDER.get(sev, (9, sev.title()))
        status = info["status"]
        status_label = STATUS_LABELS.get(status, status)
        tier = int(info.get("tier", 1))

        cat_counts[cat_id] = cat_counts.get(cat_id, 0) + 1
        status_counts[status] = status_counts.get(status, 0) + 1
        severity_counts[sev] = severity_counts.get(sev, 0) + 1
        tier_counts[tier] = tier_counts.get(tier, 0) + 1

        meta_map = parsed["meta_map"]
        affected_models_md = (
            meta_map.get("affected models")
            or meta_map.get("affected subsystem")
            or reg.get("affected_md", "")
        )
        affected_files_md = meta_map.get("affected file(s)", "")
        trigger_md = meta_map.get("trigger conditions", reg.get("trigger_md", ""))
        provenance_md = meta_map.get("git provenance", reg.get("provenance_md", ""))
        severity_detail_md = meta_map.get("severity", reg.get("severity_md", sev_label))

        affected_plain = strip_md_inline(
            affected_models_md + " " + reg.get("affected_md", "")
        )
        trigger_plain = strip_md_inline(trigger_md + " " + reg.get("trigger_md", ""))
        model_tags = infer_model_tags(bug_id, cat_id, affected_plain, trigger_plain)
        for t in model_tags:
            model_counts[t] = model_counts.get(t, 0) + 1

        src_paths = extract_source_paths(affected_files_md) or extract_source_paths(
            parsed["body_md"]
        )
        ver = math_results.get(bug_id)

        bugs_data.append(
            {
                "id": bug_id,
                "title": parsed["title"],
                "title_raw": parsed["title_raw"],
                "doc": doc_rel,
                "github_doc_url": f"https://github.com/moulin1024/JOREK-DEBUG/blob/main/{doc_rel}",
                "category": cat_id,
                "category_label": cat_info[1],
                "category_short": cat_info[2],
                "status": status,
                "status_label": status_label,
                "severity": sev,
                "severity_rank": sev_rank,
                "severity_label": sev_label,
                "severity_detail_md": severity_detail_md,
                "tier": tier,
                "verified_sha": info.get("verified_sha", manifest["baseline_sha"]),
                "branch": info.get("branch"),
                "pr": info.get("pr"),
                "fix_sha": info.get("fix_sha"),
                "merge_sha": info.get("merge_sha"),
                "affected_md": reg.get("affected_md") or affected_models_md,
                "affected_files_md": affected_files_md,
                "source_paths": src_paths,
                "trigger_md": reg.get("trigger_md") or trigger_md,
                "trigger_full_md": trigger_md,
                "provenance_md": reg.get("provenance_md") or provenance_md,
                "provenance_full_md": provenance_md,
                "impact_md": reg.get("impact_md", ""),
                "model_tags": model_tags,
                "meta_rows": parsed["meta_rows"],
                "body_md": parsed["body_md"],
                "verification": ver,
            }
        )

    categories_out = [
        {
            "id": cid,
            "label": label,
            "short": short,
            "description": desc,
            "count": cat_counts.get(cid, 0),
        }
        for cid, label, short, desc in CATEGORY_META
        if cat_counts.get(cid, 0) > 0
    ]

    model_order = [
        "model600",
        "model500",
        "model501 / 502",
        "model401",
        "model303",
        "model305–307 / 333",
        "model199",
        "model750",
        "model712",
        "model710 / 711",
        "model180",
        "model183",
        "Particles & RNG",
        "Vacuum / STARWALL",
        "Solvers & Gears",
        "Injection (MGI / SPI)",
        "FEM / Diagnostics / Tools",
        "Shared Core",
    ]
    models_out = [
        {"name": m, "count": model_counts[m]}
        for m in model_order
        if m in model_counts
    ]

    reports_out = []
    figure_names = set()
    for slug, title, desc, rel_path in REPORT_SPECS:
        abs_path = os.path.join(repo_root, rel_path)
        if os.path.exists(abs_path):
            with open(abs_path, "r", encoding="utf-8") as fh:
                md_body = fh.read()
            figure_names.update(report_figures(md_body))
            report = {
                "slug": slug,
                "title": title,
                "description": desc,
                "doc": rel_path,
                "github_url": f"https://github.com/moulin1024/JOREK-DEBUG/blob/main/{rel_path}",
                # Report-relative figure links must resolve from the site root.
                "body_md": md_body.replace("](./figures/", "](reports/figures/"),
            }
            if slug == "publication_impact_report":
                supplements = {}
                publication_figures = set()
                for section in ("evidence", "figures"):
                    path = f"reports/publication_{section}.md"
                    with open(os.path.join(repo_root, path), encoding="utf-8") as fh:
                        markdown = fh.read()
                    publication_figures.update(report_figures(markdown))
                    supplements[section] = {
                        "doc": path,
                        "body_md": markdown.replace("](./figures/", "](reports/figures/"),
                        "github_url": f"https://github.com/moulin1024/JOREK-DEBUG/blob/main/{path}",
                    }
                figure_names.update(publication_figures)
                report["supplements"] = supplements
                with open(os.path.join(repo_root, BIBLIOGRAPHY), encoding="utf-8", newline="") as fh:
                    bibliography = list(csv.DictReader(fh))
                report["summary"] = publication_summary(
                    supplements["evidence"]["body_md"], bibliography, publication_figures, doc_to_bug_id
                )
            reports_out.append(report)

    math_table = [
        {"id": bid, "passed": res["passed"], "detail": res["detail"]}
        for bid, res in math_results.items()
    ]

    portal_payload = {
        "meta": {
            "repo_url": "https://github.com/moulin1024/JOREK-DEBUG",
            "pages_url": "https://moulin1024.github.io/JOREK-DEBUG/",
            "jorek_upstream_repo": manifest["jorek_upstream_repo"],
            "jorek_branch": manifest["jorek_branch"],
            "baseline_sha": manifest["baseline_sha"],
            "baseline_short": manifest["baseline_sha"][:9],
            "baseline_date": manifest["baseline_date"],
            "generated_at": datetime.datetime.now(datetime.timezone.utc).strftime(
                "%Y-%m-%d %H:%M UTC"
            ),
            "total_bugs": len(bugs_data),
            "math_summary": math_summary,
            "math_passed": sum(1 for r in math_results.values() if r["passed"]),
            "math_total": len(math_results),
            "status_counts": status_counts,
            "severity_counts": severity_counts,
            "tier_counts": {str(k): v for k, v in tier_counts.items()},
        },
        "categories": categories_out,
        "models": models_out,
        "doc_to_bug_id": doc_to_bug_id,
        "bugs": bugs_data,
        "ledger_md": ledger_md,
        "math_checks": math_table,
        "reports": reports_out,
        "changelog_md": changelog_md,
    }

    # Rebuild output directory cleanly
    if os.path.exists(out_dir):
        shutil.rmtree(out_dir)
    os.makedirs(os.path.join(out_dir, "data"), exist_ok=True)

    # Copy static frontend assets from site_src/
    src_dir = os.path.join(repo_root, "site_src")
    if not os.path.isdir(src_dir):
        raise RuntimeError(f"Missing static frontend source directory: {src_dir}")
    for entry in os.listdir(src_dir):
        src_path = os.path.join(src_dir, entry)
        dst_path = os.path.join(out_dir, entry)
        if os.path.isdir(src_path):
            shutil.copytree(src_path, dst_path)
        else:
            shutil.copy2(src_path, dst_path)

    os.makedirs(os.path.join(out_dir, "reports"), exist_ok=True)
    shutil.copy2(os.path.join(repo_root, BIBLIOGRAPHY), os.path.join(out_dir, BIBLIOGRAPHY))

    shutil.copy2(
        os.path.join(repo_root, "output", "pdf", "jorek-publication-impact.pdf"),
        os.path.join(out_dir, "reports"),
    )

    # Unlinked figures must not remain accessible at their old public URLs.
    if figure_names:
        dest = os.path.join(out_dir, "reports", "figures")
        os.makedirs(dest, exist_ok=True)
        for name in sorted(figure_names):
            shutil.copy2(os.path.join(repo_root, "reports", "figures", name), dest)

    # Stamp live bug & proof counts into built index.html meta description
    built_index = os.path.join(out_dir, "index.html")
    if os.path.exists(built_index):
        with open(built_index, "r", encoding="utf-8") as fh:
            idx_html = fh.read()
        idx_html = idx_html.replace(
            "(verified bug records, mathematical derivations, and patch proposals)",
            f"({len(bugs_data)} verified bug records, {len(math_table)} analytical proofs, mathematical derivations, and patch proposals)",
        )
        with open(built_index, "w", encoding="utf-8") as fh:
            fh.write(idx_html)

    # Write portal JSON payload
    json_path = os.path.join(out_dir, "data", "portal.json")
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(portal_payload, fh, ensure_ascii=False, separators=(",", ":"))

    # Emit .nojekyll to bypass GitHub Pages Jekyll processing
    with open(os.path.join(out_dir, ".nojekyll"), "w", encoding="utf-8") as fh:
        fh.write("")

    # Emit clean 404 fallback that preserves bookmarkability
    not_found_html = """<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Redirecting — JOREK-DEBUG Bug Portal</title>
  <meta http-equiv="refresh" content="0; url=/JOREK-DEBUG/">
  <style>
    body { font-family: system-ui, -apple-system, sans-serif; display: grid; place-items: center; min-height: 100vh; margin: 0; background: #0d1117; color: #e6edf3; }
    a { color: #58a6ff; }
  </style>
</head>
<body>
  <p>Redirecting to <a href="/JOREK-DEBUG/">JOREK-DEBUG Bug Portal</a>…</p>
</body>
</html>
"""
    with open(os.path.join(out_dir, "404.html"), "w", encoding="utf-8") as fh:
        fh.write(not_found_html)

    size_kb = os.path.getsize(json_path) / 1024.0
    print(
        f"Built JOREK-DEBUG portal into {out_dir}: "
        f"{len(bugs_data)} bugs, {len(categories_out)} categories, "
        f"{len(reports_out)} reports, {len(math_table)} math proofs "
        f"(portal.json: {size_kb:.1f} KiB)."
    )


def main():
    parser = argparse.ArgumentParser(description="Build the JOREK-DEBUG GitHub Pages portal.")
    parser.add_argument(
        "--out",
        default="_site",
        help="Output directory for the generated static site (default: _site).",
    )
    args = parser.parse_args()
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    out_dir = (
        args.out
        if os.path.isabs(args.out)
        else os.path.join(repo_root, args.out)
    )
    build_site(repo_root, out_dir)


if __name__ == "__main__":
    main()
