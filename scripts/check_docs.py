#!/usr/bin/env python3
"""
Repository integrity and verification checker for JOREK-DEBUG.

Checks:
  1. Every bug document under the category directories is indexed in README.md
     AND registered in jorek_baseline.json (with matching verified_sha on all
     pinned iterorganization/JOREK blob links).
  2. No machine-specific file:// links exist in markdown documents.
  3. Every relative markdown link resolves to an existing file in this repository.
  4. When a local JOREK checkout is available (parent directory or --jorek-root),
     every pinned GitHub JOREK blob link resolves to an existing file with
     in-bounds line numbers.
  5. Both scripts/sync_jorek.py --self-test and verification/verify_all_derivations.py
     pass 100%.

Usage:
    python3 scripts/check_docs.py [--jorek-root /path/to/JOREK]
"""

import argparse
from datetime import date
import glob
import json
import os
import re
import subprocess
import sys

if __package__:
    from . import publication_data
    from .bug_status import NOTED, PROPOSED, STATUS_LABELS
else:
    import publication_data
    from bug_status import NOTED, PROPOSED, STATUS_LABELS

CATEGORIES = (
    "rmhd_core",
    "core_physics",
    "full_mhd",
    "stellarator",
    "particles_and_rng",
    "sources_and_injection",
    "fem_vacuum_and_diagnostics",
    "solvers_and_timestepping",
    "tools_and_numerics",
    "fixed",
)

MD_LINK_RE = re.compile(r"\[[^\]]+\]\(([^)\s]+)\)")
GH_JOREK_RE = re.compile(
    r"^https://github\.com/(iterorganization|moulin1024)/JOREK/blob/([0-9a-f]+)/([^#]+)(?:#L(\d+)(?:-L(\d+))?)?$"
)
LINE_FRAG_RE = re.compile(r"^([^#]+)(?:#L(\d+)(?:-L(\d+))?)?$")
VALID_SEVERITY_TIER = {
    "critical": 0,
    "severe": 1,
    "high": 2,
    "medium": 3,
    "low": 4,
}


def check_upstream(bug_id, meta, readme_text, errors):
    """Distinguish evidence about an open defect from a complete fix."""
    status = meta.get("status")
    if status not in PROPOSED + NOTED:
        return
    prefix = "https://github.com/iterorganization/JOREK/"
    thread = meta.get("pr") or meta.get("issue") or ""
    kind = "pull" if meta.get("pr") else "issues"
    if (not re.fullmatch(re.escape(prefix) + kind + r"/[1-9]\d*", thread)
            or (status in PROPOSED and not meta.get("pr"))):
        errors.append(f"INVALID UPSTREAM THREAD ({bug_id}): {thread}")
        return
    evidence = meta.get("upstream") or {}
    links = evidence.get("links") or {}
    if not evidence.get("summary", "").strip() or not links:
        errors.append(f"MISSING UPSTREAM SCOPE OR EVIDENCE ({bug_id})")
    for title, url in links.items():
        if not title.strip() or not url.startswith(prefix):
            errors.append(f"INVALID UPSTREAM EVIDENCE ({bug_id}): {url}")
    if status in PROPOSED and not any(
        re.fullmatch(re.escape(thread) + r"/commits/[0-9a-f]{40}", url)
        for url in links.values()
    ):
        errors.append(f"MISSING PROPOSED PATCH ({bug_id})")
    if meta.get("merge_sha") or (status != "fixed_in_pr" and meta.get("fix_sha")):
        errors.append(f"UNSUPPORTED FIX OR MERGE ({bug_id}): {status}")
    label = f"[{STATUS_LABELS[status]} #{thread.rsplit('/', 1)[1]}]({thread})"
    if not any(line.startswith(f"| **`{bug_id}`** |") and label in line
               for line in readme_text.splitlines()):
        errors.append(f"README STATUS MISMATCH ({bug_id}): expected {label}")


def detect_jorek_root(repo_root, cli_root):
    if cli_root:
        return os.path.abspath(cli_root)
    parent = os.path.abspath(os.path.join(repo_root, ".."))
    if os.path.isdir(os.path.join(parent, "models", "model600")):
        return parent
    return None


def check_line_bounds(fpath, l1, l2):
    if l1 is None:
        return None
    with open(fpath, "r", encoding="utf-8", errors="ignore") as tf:
        nlines = sum(1 for _ in tf)
    if l1 < 1 or l1 > nlines or (l2 is not None and (l2 < l1 or l2 > nlines)):
        return f"L{l1}-L{l2} out of bounds (file has {nlines} lines)"
    return None


def git_blob_line_count(jorek_root, sha, rel_src, cache):
    key = (sha, rel_src)
    if key in cache:
        return cache[key]
    res = subprocess.run(
        ["git", "-C", jorek_root, "show", f"{sha}:{rel_src}"],
        capture_output=True,
        text=False,
    )
    if res.returncode == 0:
        data = res.stdout
        nlines = data.count(b"\n") + (1 if data and not data.endswith(b"\n") else 0)
        cache[key] = nlines
        return nlines
    cache[key] = None
    return None


def main():
    parser = argparse.ArgumentParser(description="Validate JOREK-DEBUG repository integrity.")
    parser.add_argument(
        "--jorek-root",
        default=None,
        help="Optional path to local JOREK checkout for validating pinned GitHub source line links.",
    )
    args = parser.parse_args()

    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    jorek_root = detect_jorek_root(repo_root, args.jorek_root)

    with open(os.path.join(repo_root, "README.md"), "r", encoding="utf-8") as fh:
        readme_text = fh.read()

    baseline_path = os.path.join(repo_root, "jorek_baseline.json")
    manifest = json.load(open(baseline_path, "r", encoding="utf-8"))

    bug_docs = []
    for cat in CATEGORIES:
        bug_docs.extend(
            p
            for p in sorted(glob.glob(os.path.join(repo_root, cat, "*.md")))
            # *_claude.md files are review companions, not bug records
            if not p.endswith("_claude.md")
        )

    all_md = sorted(
        p
        for p in glob.glob(os.path.join(repo_root, "**", "*.md"), recursive=True)
        if os.sep + ".git" + os.sep not in p
    )

    errors = []
    try:
        date.fromisoformat(manifest["upstream_review_date"])
    except (KeyError, TypeError, ValueError):
        errors.append("INVALID REVIEW DATE in jorek_baseline.json")
    try:
        counts = publication_data.summary(repo_root, manifest["bugs"])
        figures = publication_data.figure_highlights(repo_root)
        print(f"Checked highlight coordinates and study links for {len(figures)} supplementary figures.")
        print(f"Checked {counts['studies']} works, {counts['assessments']} assessments and their PDF page ranges.")
    except (ValueError, KeyError, OSError) as exc:
        errors.append(f"PUBLICATION EVIDENCE: {exc}")
    rel_links = 0
    gh_links = 0
    gh_checked = 0

    # 1. Validate jorek_baseline.json, README indexing & fixed/ archival discipline
    doc_to_meta = {}
    manifest_docs = set()
    for bug_id, meta in manifest.get("bugs", {}).items():
        doc_rel = meta.get("doc", "")
        manifest_docs.add(doc_rel)
        if not os.path.exists(os.path.join(repo_root, doc_rel)):
            errors.append(f"MISSING DOC in jorek_baseline.json ({bug_id}): {doc_rel}")
        status = meta.get("status")
        if status not in STATUS_LABELS:
            errors.append(f"INVALID STATUS in jorek_baseline.json ({bug_id}): {status}")
        check_upstream(bug_id, meta, readme_text, errors)
        brief = meta.get("brief")
        if brief is not None and (
            not isinstance(brief, dict)
            or not all(isinstance(brief.get(k), str) and brief[k].strip()
                       for k in ("title", "impact", "validation"))
        ):
            errors.append(f"INCOMPLETE FINDING BRIEF ({bug_id})")
        sev = meta.get("severity")
        tier = meta.get("tier")
        if sev not in VALID_SEVERITY_TIER:
            errors.append(
                f"INVALID SEVERITY in jorek_baseline.json ({bug_id}): {sev} "
                f"(expected one of {sorted(VALID_SEVERITY_TIER)})"
            )
        elif tier != VALID_SEVERITY_TIER[sev]:
            errors.append(
                f"SEVERITY/TIER MISMATCH in jorek_baseline.json ({bug_id}): "
                f"severity={sev} requires tier={VALID_SEVERITY_TIER[sev]}, got tier={tier}"
            )
        if status == "fixed_in_develop":
            if not doc_rel.startswith("fixed/"):
                errors.append(f"ARCHIVAL ERROR ({bug_id}): status=fixed_in_develop must be in fixed/, got {doc_rel}")
            if f"~~`{bug_id}`~~" not in readme_text and f"~~{bug_id}~~" not in readme_text:
                errors.append(f"STRIKETHROUGH ERROR ({bug_id}): fixed bug must be struck through in README.md")
        elif doc_rel.startswith("fixed/"):
            errors.append(f"ARCHIVAL ERROR ({bug_id}): doc is in fixed/ but status={status}")
        vsha = meta.get("verified_sha", "")
        if not re.fullmatch(r"[0-9a-f]{40}", vsha):
            errors.append(f"INVALID verified_sha in jorek_baseline.json ({bug_id}): {vsha}")
        doc_to_meta[doc_rel] = meta

    for doc in bug_docs:
        base = os.path.basename(doc)
        rel_doc = os.path.relpath(doc, repo_root).replace(os.sep, "/")
        if base not in readme_text:
            errors.append(f"UNINDEXED in README.md: {rel_doc}")
        if rel_doc not in manifest_docs:
            errors.append(f"UNREGISTERED in jorek_baseline.json: {rel_doc}")

    # 2 & 3. Check markdown links across all files
    git_blob_cache = {}
    jorek_has_git = jorek_root is not None and os.path.exists(os.path.join(jorek_root, ".git"))
    for md_path in all_md:
        rel_md = os.path.relpath(md_path, repo_root).replace(os.sep, "/")
        meta = doc_to_meta.get(rel_md)
        expected_sha = meta.get("verified_sha") if meta else None
        is_fixed_doc = bool(meta and meta.get("status") == "fixed_in_develop")
        with open(md_path, "r", encoding="utf-8") as fh:
            text = fh.read()
        for match in MD_LINK_RE.finditer(text):
            url = match.group(1)
            if url.startswith("file://"):
                errors.append(f"PORTABILITY ERROR (file:// link) in {rel_md}: {url}")
                continue
            if url.startswith("#") or url.startswith("mailto:"):
                continue
            gh_m = GH_JOREK_RE.match(url)
            if gh_m:
                gh_links += 1
                org, link_sha, rel_src = gh_m.group(1), gh_m.group(2), gh_m.group(3)
                l1 = int(gh_m.group(4)) if gh_m.group(4) else None
                l2 = int(gh_m.group(5)) if gh_m.group(5) else None
                if org == "iterorganization" and expected_sha and not is_fixed_doc and link_sha != expected_sha:
                    errors.append(
                        f"SHA MISMATCH in {rel_md}: link pins {link_sha[:9]} "
                        f"but jorek_baseline.json verified_sha is {expected_sha[:9]}"
                    )
                if jorek_root is not None and not (is_fixed_doc and link_sha != expected_sha):
                    gh_checked += 1
                    nlines = git_blob_line_count(jorek_root, link_sha, rel_src, git_blob_cache) if jorek_has_git else None
                    if nlines is not None:
                        if l1 is not None and (l1 < 1 or l1 > nlines or (l2 is not None and (l2 < l1 or l2 > nlines))):
                            errors.append(
                                f"SOURCE LINE OOB in {rel_md}: {rel_src}@{link_sha[:9]} (L{l1}-L{l2} out of bounds, file has {nlines} lines)"
                            )
                    else:
                        src_path = os.path.join(jorek_root, rel_src)
                        if not os.path.exists(src_path):
                            errors.append(f"MISSING JOREK SOURCE in {rel_md}: {rel_src}")
                        else:
                            oob = check_line_bounds(src_path, l1, l2)
                            if oob:
                                errors.append(f"SOURCE LINE OOB in {rel_md}: {rel_src} ({oob})")
                continue
            if url.startswith("http://") or url.startswith("https://"):
                continue
            # Relative path link inside JOREK-DEBUG
            rel_links += 1
            fm = LINE_FRAG_RE.match(url)
            if not fm:
                continue
            path_part = fm.group(1)
            l1 = int(fm.group(2)) if fm.group(2) else None
            l2 = int(fm.group(3)) if fm.group(3) else None
            target = os.path.normpath(os.path.join(os.path.dirname(md_path), path_part))
            if not os.path.exists(target):
                errors.append(f"BROKEN RELATIVE LINK in {rel_md}: {url}")
            else:
                oob = check_line_bounds(target, l1, l2)
                if oob:
                    errors.append(f"RELATIVE LINE OOB in {rel_md}: {url} ({oob})")

    # 4. Run sync_jorek.py unit self-test
    sync_script = os.path.join(repo_root, "scripts", "sync_jorek.py")
    sync_proc = subprocess.run(
        [sys.executable, sync_script, "--self-test"],
        cwd=repo_root,
        capture_output=True,
        text=True,
    )
    if sync_proc.returncode != 0:
        errors.append("SYNC SELF-TEST FAILED:\n" + sync_proc.stdout + sync_proc.stderr)

    # 5. Run mathematical & numerical verification suite
    verify_script = os.path.join(repo_root, "verification", "verify_all_derivations.py")
    proc = subprocess.run(
        [sys.executable, verify_script],
        cwd=repo_root,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        errors.append("VERIFICATION SUITE FAILED:\n" + proc.stdout + proc.stderr)

    print(
        f"Checked {len(bug_docs)} bug docs ({len(all_md)} markdown files), "
        f"{len(manifest.get('bugs', {}))} baseline entries, "
        f"{rel_links} relative links, {gh_links} pinned JOREK GitHub links "
        f"({gh_checked} line-verified locally)."
    )
    if sync_proc.returncode == 0:
        print(f"Sync unit tests: {sync_proc.stdout.strip()}")
    if proc.returncode == 0:
        summary_lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("Summary:")]
        if summary_lines:
            print(f"Math suite: {summary_lines[-1]}")

    if errors:
        print(f"\nFAILED with {len(errors)} error(s):")
        for err in errors:
            print("  -", err)
        return 1

    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
