#!/usr/bin/env python3
"""
Repository integrity and verification checker for JOREK-DEBUG.

Checks:
  1. Every bug document under the category directories is indexed in README.md.
  2. No machine-specific file:// links exist in markdown documents.
  3. Every relative markdown link resolves to an existing file in this repository.
  4. When a local JOREK checkout is available (parent directory or --jorek-root),
     every pinned GitHub JOREK blob link resolves to an existing file with
     in-bounds line numbers.
  5. The standalone mathematical verification suite passes 100%.

Usage:
    python3 scripts/check_docs.py [--jorek-root /path/to/JOREK]
"""

import argparse
import glob
import os
import re
import subprocess
import sys

CATEGORIES = (
    "rmhd_core",
    "particles_and_rng",
    "sources_and_injection",
    "fem_vacuum_and_diagnostics",
)

MD_LINK_RE = re.compile(r"\[[^\]]+\]\(([^)\s]+)\)")
GH_JOREK_RE = re.compile(
    r"^https://github\.com/(?:iterorganization|moulin1024)/JOREK/blob/([0-9a-f]+)/([^#]+)(?:#L(\d+)(?:-L(\d+))?)?$"
)
LINE_FRAG_RE = re.compile(r"^([^#]+)(?:#L(\d+)(?:-L(\d+))?)?$")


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

    bug_docs = []
    for cat in CATEGORIES:
        bug_docs.extend(sorted(glob.glob(os.path.join(repo_root, cat, "*.md"))))

    all_md = sorted(
        p
        for p in glob.glob(os.path.join(repo_root, "**", "*.md"), recursive=True)
        if os.sep + ".git" + os.sep not in p
    )

    errors = []
    rel_links = 0
    gh_links = 0
    gh_checked = 0

    # 1. Check README indexing of all category bug docs
    for doc in bug_docs:
        base = os.path.basename(doc)
        if base not in readme_text:
            errors.append(f"UNINDEXED in README.md: {os.path.relpath(doc, repo_root)}")

    # 2 & 3. Check markdown links across all files
    for md_path in all_md:
        rel_md = os.path.relpath(md_path, repo_root)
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
                if jorek_root is not None:
                    gh_checked += 1
                    rel_src = gh_m.group(2)
                    l1 = int(gh_m.group(3)) if gh_m.group(3) else None
                    l2 = int(gh_m.group(4)) if gh_m.group(4) else None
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

    # 4. Run mathematical & numerical verification suite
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
        f"{rel_links} relative links, {gh_links} pinned JOREK GitHub links "
        f"({gh_checked} line-verified locally)."
    )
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
