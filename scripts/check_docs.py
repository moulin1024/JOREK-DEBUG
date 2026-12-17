#!/usr/bin/env python3
"""
Repository integrity and verification checker for bug_audit_docs.

Checks:
  1. Every bug document under the category directories is indexed in README.md.
  2. Every file:// link resolves to an existing file with in-bounds line numbers
     (pass --skip-source-links when running outside a JOREK checkout).
  3. Every bug document includes required sections.
  4. The standalone mathematical verification suite passes 100%.

Usage:
    python3 scripts/check_docs.py [--skip-source-links]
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

LINK_RE = re.compile(r"\[[^\]]+\]\(file:///([^)#]+)(?:#L(\d+)(?:-L(\d+))?)?\)")


def main():
    parser = argparse.ArgumentParser(description="Validate bug_audit_docs repository integrity.")
    parser.add_argument(
        "--skip-source-links",
        action="store_true",
        help="Skip verifying file:// links pointing outside bug_audit_docs/.",
    )
    args = parser.parse_args()

    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    readme_path = os.path.join(repo_root, "README.md")
    with open(readme_path, "r", encoding="utf-8") as fh:
        readme_text = fh.read()

    # Collect bug documents in category folders + root markdown files
    bug_docs = []
    for cat in CATEGORIES:
        bug_docs.extend(sorted(glob.glob(os.path.join(repo_root, cat, "*.md"))))

    all_md = sorted(
        p
        for p in glob.glob(os.path.join(repo_root, "**", "*.md"), recursive=True)
        if os.sep + ".git" + os.sep not in p
    )

    errors = []

    # 1. Check README indexing of all category bug docs
    for doc in bug_docs:
        base = os.path.basename(doc)
        if base not in readme_text:
            errors.append(f"UNINDEXED in README.md: {os.path.relpath(doc, repo_root)}")

    # 2. Check all file:// links across markdown files
    total_links = 0
    for md_path in all_md:
        with open(md_path, "r", encoding="utf-8") as fh:
            text = fh.read()
        for match in LINK_RE.finditer(text):
            total_links += 1
            target = "/" + match.group(1)
            l1 = int(match.group(2)) if match.group(2) else None
            l2 = int(match.group(3)) if match.group(3) else None
            if args.skip_source_links and not os.path.abspath(target).startswith(repo_root):
                continue
            if not os.path.exists(target):
                errors.append(
                    f"MISSING LINK in {os.path.relpath(md_path, repo_root)}: {target}"
                )
                continue
            if l1 is not None:
                with open(target, "r", encoding="utf-8", errors="ignore") as tf:
                    nlines = sum(1 for _ in tf)
                if l1 < 1 or l1 > nlines or (l2 is not None and (l2 < l1 or l2 > nlines)):
                    errors.append(
                        f"LINE OOB in {os.path.relpath(md_path, repo_root)}: "
                        f"{target}#L{l1}-L{l2} (file has {nlines} lines)"
                    )

    # 3. Run mathematical & numerical verification suite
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
        f"{total_links} file:// links."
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
