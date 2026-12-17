#!/usr/bin/env python3
"""
JOREK upstream commit association and hunk-level bug drift detector.

Reads jorek_baseline.json and extracts all pinned source citations
(iterorganization/JOREK/blob/<sha>/<file>#L<start>-L<end>) from each bug
document, then compares each bug's verified_sha against a target JOREK commit
using `git diff --unified=0`.

Classifies every bug into:
  - UP_TO_DATE   : verified_sha == target_sha
  - DIRECT_HIT   : new commits modified lines overlapping a cited buggy range
                   (possible upstream fix or surrounding refactor -> re-verify!)
  - LINE_DRIFT   : new commits shifted line numbers above a cited range (+/-dL)
  - FILE_TOUCHED : same file modified elsewhere with zero overlap and dL == 0
  - UNTOUCHED    : zero commits touched any file referenced by this bug

Also inspects core_watch_files to flag new commits outside tracked bug ranges
that may warrant a fresh audit pass.

Usage:
    python3 scripts/sync_jorek.py [--jorek-root PATH] [--target REF]
                                  [--markdown-report FILE] [--json-report FILE]
                                  [--fail-on-drift] [--self-test]
"""

import argparse
import datetime
import json
import os
import re
import subprocess
import sys

GH_UPSTREAM_RE = re.compile(
    r"https://github\.com/iterorganization/JOREK/blob/([0-9a-f]+)/([^)#\s]+)(?:#L(\d+)(?:-L(\d+))?)?"
)
HUNK_RE = re.compile(r"^@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@")


def run_git(jorek_root, args):
    proc = subprocess.run(
        ["git", "-C", jorek_root] + args,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} failed:\n{proc.stderr.strip()}")
    return proc.stdout


def detect_jorek_root(repo_root, cli_root):
    if cli_root:
        return os.path.abspath(cli_root)
    parent = os.path.abspath(os.path.join(repo_root, ".."))
    if os.path.isdir(os.path.join(parent, ".git")) and os.path.isdir(
        os.path.join(parent, "models", "model600")
    ):
        return parent
    raise RuntimeError(
        "Could not auto-detect JOREK checkout; pass --jorek-root /path/to/JOREK."
    )


def parse_citations(doc_path):
    """Extract deduplicated (file_relpath, l1, l2) citations from a bug markdown doc."""
    text = open(doc_path, "r", encoding="utf-8").read()
    seen = set()
    citations = []
    for match in GH_UPSTREAM_RE.finditer(text):
        rel = match.group(2)
        l1 = int(match.group(3)) if match.group(3) else None
        l2 = int(match.group(4)) if match.group(4) else l1
        key = (rel, l1, l2)
        if key not in seen:
            seen.add(key)
            citations.append(key)
    return citations


def parse_unified0_hunks(diff_text):
    """
    Parse `git diff --unified=0` output for a single file.

    Returns (file_deleted, hunks) where each hunk is
    (old_start, old_count, new_start, new_count).
    """
    file_deleted = False
    hunks = []
    for line in diff_text.splitlines():
        if line.startswith("+++ /dev/null"):
            file_deleted = True
            continue
        m = HUNK_RE.match(line)
        if m:
            old_start = int(m.group(1))
            old_count = int(m.group(2)) if m.group(2) is not None else 1
            new_start = int(m.group(3))
            new_count = int(m.group(4)) if m.group(4) is not None else 1
            hunks.append((old_start, old_count, new_start, new_count))
    return file_deleted, hunks


def classify_citation(l1, l2, file_deleted, hunks):
    """
    Classify one citation (l1, l2) against parsed unified=0 hunks of its file.

    Returns (classification, delta, hit_hunks):
      - classification in {"UNTOUCHED", "FILE_TOUCHED", "LINE_DRIFT", "DIRECT_HIT"}
      - delta: integer line shift above [l1, l2] (0 if whole-file or direct hit)
      - hit_hunks: list of overlapping hunks
    """
    if file_deleted:
        return "DIRECT_HIT", 0, [("DELETED", 0, 0, 0)]
    if not hunks:
        return "UNTOUCHED", 0, []
    if l1 is None:
        # Whole-file citation without line numbers: any modification is a direct hit
        return "DIRECT_HIT", 0, hunks

    hit_hunks = []
    delta = 0
    for old_start, old_count, new_start, new_count in hunks:
        if old_count > 0:
            old_end = old_start + old_count - 1
            if old_start <= l2 and old_end >= l1:
                hit_hunks.append((old_start, old_count, new_start, new_count))
            elif old_end < l1:
                delta += new_count - old_count
        else:
            # Pure insertion immediately after line `old_start` (0 = before line 1)
            if l1 <= old_start < l2:
                hit_hunks.append((old_start, old_count, new_start, new_count))
            elif old_start < l1:
                delta += new_count

    if hit_hunks:
        return "DIRECT_HIT", delta, hit_hunks
    if delta != 0:
        return "LINE_DRIFT", delta, []
    return "FILE_TOUCHED", 0, []


def run_self_test():
    """Unit test hunk-overlap and line-drift classification logic."""
    # Sample diff:
    #   +3 lines inserted after line 10  (old_start=10, old_count=0, new_count=3) -> delta=+3 for L>10
    #   lines 50..52 replaced by 1 line  (old_start=50, old_count=3, new_count=1) -> overlap with [48,55], delta=-2 for L>52
    #   line 100 deleted                 (old_start=100, old_count=1, new_count=0)
    sample_diff = "\n".join(
        [
            "diff --git a/foo.f90 b/foo.f90",
            "--- a/foo.f90",
            "+++ b/foo.f90",
            "@@ -10,0 +11,3 @@",
            "+a",
            "+b",
            "+c",
            "@@ -50,3 +53,1 @@",
            "-x",
            "-y",
            "-z",
            "+w",
            "@@ -100 +101,0 @@",
            "-q",
        ]
    )
    deleted, hunks = parse_unified0_hunks(sample_diff)
    assert not deleted and len(hunks) == 3

    # Above all hunks: line 5 -> FILE_TOUCHED, delta=0
    assert classify_citation(5, 8, deleted, hunks)[:2] == ("FILE_TOUCHED", 0)
    # Insertion directly inside [8, 12] (after line 10) -> DIRECT_HIT
    assert classify_citation(8, 12, deleted, hunks)[0] == "DIRECT_HIT"
    # Between hunk 1 and hunk 2: [20, 30] -> LINE_DRIFT, delta=+3
    assert classify_citation(20, 30, deleted, hunks)[:2] == ("LINE_DRIFT", +3)
    # Overlapping hunk 2: [48, 50] -> DIRECT_HIT
    assert classify_citation(48, 50, deleted, hunks)[0] == "DIRECT_HIT"
    # Below hunk 1 (+3) and hunk 2 (-2), above hunk 3: [60, 70] -> LINE_DRIFT, delta=+1
    assert classify_citation(60, 70, deleted, hunks)[:2] == ("LINE_DRIFT", +1)
    # Single line hit on deleted line 100 -> DIRECT_HIT
    assert classify_citation(100, 100, deleted, hunks)[0] == "DIRECT_HIT"
    # Below all hunks (+3 - 2 - 1 = 0 net shift): [120, 130] -> FILE_TOUCHED, delta=0
    assert classify_citation(120, 130, deleted, hunks)[:2] == ("FILE_TOUCHED", 0)
    # Whole-file citation with hunks -> DIRECT_HIT
    assert classify_citation(None, None, deleted, hunks)[0] == "DIRECT_HIT"
    # Empty diff -> UNTOUCHED
    assert classify_citation(20, 30, False, [])[:2] == ("UNTOUCHED", 0)
    # Deleted file -> DIRECT_HIT
    assert classify_citation(20, 30, True, [])[0] == "DIRECT_HIT"
    return True


def format_range(l1, l2):
    if l1 is None:
        return "(whole file)"
    return f"L{l1}" if l1 == l2 else f"L{l1}-L{l2}"


def analyze(repo_root, jorek_root, target_ref):
    baseline_path = os.path.join(repo_root, "jorek_baseline.json")
    manifest = json.load(open(baseline_path, "r", encoding="utf-8"))

    baseline_sha = manifest["baseline_sha"]
    target_sha = run_git(jorek_root, ["rev-parse", "--verify", target_ref]).strip()
    target_short = target_sha[:9]
    baseline_short = baseline_sha[:9]

    try:
        commits_ahead = int(
            run_git(jorek_root, ["rev-list", "--count", f"{baseline_sha}..{target_sha}"]).strip()
        )
    except RuntimeError:
        commits_ahead = -1

    target_date = run_git(
        jorek_root, ["show", "-s", "--format=%cs", target_sha]
    ).strip()

    diff_cache = {}
    log_cache = {}

    def get_file_hunks(from_sha, to_sha, rel_file):
        key = (from_sha, to_sha, rel_file)
        if key not in diff_cache:
            if from_sha == to_sha:
                diff_cache[key] = (False, [])
            else:
                out = run_git(
                    jorek_root,
                    ["diff", "--unified=0", "--no-renames", from_sha, to_sha, "--", rel_file],
                )
                diff_cache[key] = parse_unified0_hunks(out)
        return diff_cache[key]

    def get_file_commits(from_sha, to_sha, rel_file):
        key = (from_sha, to_sha, rel_file)
        if key not in log_cache:
            if from_sha == to_sha:
                log_cache[key] = []
            else:
                out = run_git(
                    jorek_root,
                    [
                        "log",
                        "--format=%h %cs %an: %s",
                        "--max-count=10",
                        f"{from_sha}..{to_sha}",
                        "--",
                        rel_file,
                    ],
                )
                log_cache[key] = [ln for ln in out.splitlines() if ln.strip()]
        return log_cache[key]

    rank = {
        "ARCHIVED_FIXED": -1,
        "UP_TO_DATE": 0,
        "UNTOUCHED": 1,
        "FILE_TOUCHED": 2,
        "LINE_DRIFT": 3,
        "DIRECT_HIT": 4,
    }

    bug_results = []
    for bug_id, meta in manifest["bugs"].items():
        doc_rel = meta["doc"]
        doc_abs = os.path.join(repo_root, doc_rel)
        from_sha = meta.get("verified_sha", baseline_sha)

        if meta.get("status") == "fixed_in_develop":
            bug_results.append(
                {
                    "bug_id": bug_id,
                    "doc": doc_rel,
                    "status": meta["status"],
                    "severity": meta["severity"],
                    "verified_sha": from_sha,
                    "classification": "ARCHIVED_FIXED",
                    "direct_hits": [],
                    "line_drifts": [],
                    "touched_files": [],
                    "commits": [],
                }
            )
            continue

        citations = parse_citations(doc_abs)

        if from_sha == target_sha:
            bug_results.append(
                {
                    "bug_id": bug_id,
                    "doc": doc_rel,
                    "status": meta["status"],
                    "severity": meta["severity"],
                    "verified_sha": from_sha,
                    "classification": "UP_TO_DATE",
                    "direct_hits": [],
                    "line_drifts": [],
                    "touched_files": [],
                    "commits": [],
                }
            )
            continue

        worst = "UNTOUCHED"
        direct_hits = []
        line_drifts = []
        touched_files = set()
        commits_map = {}

        for rel_file, l1, l2 in citations:
            deleted, hunks = get_file_hunks(from_sha, target_sha, rel_file)
            cls, delta, _ = classify_citation(l1, l2, deleted, hunks)
            if rank[cls] > rank[worst]:
                worst = cls
            if cls != "UNTOUCHED":
                touched_files.add(rel_file)
                for c in get_file_commits(from_sha, target_sha, rel_file):
                    commits_map[c.split()[0]] = c
            if cls == "DIRECT_HIT":
                direct_hits.append(
                    {
                        "file": rel_file,
                        "range": format_range(l1, l2),
                        "deleted": deleted,
                    }
                )
            elif cls == "LINE_DRIFT":
                line_drifts.append(
                    {
                        "file": rel_file,
                        "old_range": format_range(l1, l2),
                        "new_range": format_range(l1 + delta, l2 + delta),
                        "delta": delta,
                    }
                )

        bug_results.append(
            {
                "bug_id": bug_id,
                "doc": doc_rel,
                "status": meta["status"],
                "severity": meta["severity"],
                "verified_sha": from_sha,
                "classification": worst,
                "direct_hits": direct_hits,
                "line_drifts": line_drifts,
                "touched_files": sorted(touched_files),
                "commits": list(commits_map.values()),
            }
        )

    # Check core watch files for commits since global baseline_sha
    core_changes = []
    if baseline_sha != target_sha:
        for cf in manifest.get("core_watch_files", []):
            commits = get_file_commits(baseline_sha, target_sha, cf)
            if commits:
                core_changes.append({"file": cf, "commits": commits})

    summary = {
        "ARCHIVED_FIXED": sum(1 for r in bug_results if r["classification"] == "ARCHIVED_FIXED"),
        "UP_TO_DATE": sum(1 for r in bug_results if r["classification"] == "UP_TO_DATE"),
        "DIRECT_HIT": sum(1 for r in bug_results if r["classification"] == "DIRECT_HIT"),
        "LINE_DRIFT": sum(1 for r in bug_results if r["classification"] == "LINE_DRIFT"),
        "FILE_TOUCHED": sum(1 for r in bug_results if r["classification"] == "FILE_TOUCHED"),
        "UNTOUCHED": sum(1 for r in bug_results if r["classification"] == "UNTOUCHED"),
    }

    needs_attention = (
        summary["DIRECT_HIT"] > 0
        or summary["LINE_DRIFT"] > 0
        or len(core_changes) > 0
    )

    return {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"
        ),
        "jorek_upstream_repo": manifest["jorek_upstream_repo"],
        "jorek_branch": manifest["jorek_branch"],
        "baseline_sha": baseline_sha,
        "baseline_short": baseline_short,
        "target_ref": target_ref,
        "target_sha": target_sha,
        "target_short": target_short,
        "target_date": target_date,
        "commits_ahead": commits_ahead,
        "needs_attention": needs_attention,
        "summary": summary,
        "bugs": bug_results,
        "core_changes": core_changes,
    }


def render_markdown(report):
    repo = report["jorek_upstream_repo"]
    b_sha = report["baseline_sha"]
    t_sha = report["target_sha"]
    b_short = report["baseline_short"]
    t_short = report["target_short"]
    s = report["summary"]

    lines = [
        f"## JOREK Upstream Sync Report (`{b_short}` → `{t_short}`)",
        "",
        f"- **Upstream Repo:** `{repo}` (`{report['jorek_branch']}`)",
        f"- **Audited Baseline:** [`{b_short}`](https://github.com/{repo}/commit/{b_sha})",
        f"- **Target Commit:** [`{t_short}`](https://github.com/{repo}/commit/{t_sha}) (`{report['target_date']}`, `{report['target_ref']}`)",
        f"- **Commits Ahead:** `{report['commits_ahead']}`",
        f"- **Compare Diff:** https://github.com/{repo}/compare/{b_short}...{t_short}",
        f"- **Summary:** **{s['DIRECT_HIT']} Direct Hits** · **{s['LINE_DRIFT']} Line Drifts** · {s['FILE_TOUCHED']} File Touched Elsewhere · {s['UNTOUCHED']} Untouched · {s['UP_TO_DATE']} Up-to-Date · {s['ARCHIVED_FIXED']} Archived Fixed",
        "",
    ]

    direct = [b for b in report["bugs"] if b["classification"] == "DIRECT_HIT"]
    drift = [b for b in report["bugs"] if b["classification"] == "LINE_DRIFT"]
    touched = [b for b in report["bugs"] if b["classification"] == "FILE_TOUCHED"]

    if direct:
        lines.append("### Direct Hits (Re-Verify — Buggy Lines Modified / Possibly Fixed)")
        lines.append("")
        lines.append("| Bug ID | Current Status | Hit Locations | Upstream Commits |")
        lines.append("|---|---|---|---|")
        for b in direct:
            locs = "<br>".join(
                f"`{h['file']}:{h['range']}`" + (" *(DELETED)*" if h["deleted"] else "")
                for h in b["direct_hits"]
            )
            cmts = "<br>".join(f"`{c}`" for c in b["commits"][:5])
            lines.append(f"| [`{b['bug_id']}`]({b['doc']}) | `{b['status']}` | {locs} | {cmts} |")
        lines.append("")

    if drift:
        lines.append("### Line Drift (Buggy Lines Untouched, Line Numbers Shifted)")
        lines.append("")
        lines.append("| Bug ID | File | Old Range | Projected New Range | Shift |")
        lines.append("|---|---|---|---|---|")
        for b in drift:
            for d in b["line_drifts"]:
                sign = "+" if d["delta"] > 0 else ""
                lines.append(
                    f"| [`{b['bug_id']}`]({b['doc']}) | `{d['file']}` | `{d['old_range']}` | `{d['new_range']}` | `{sign}{d['delta']}` |"
                )
        lines.append("")

    if touched:
        lines.append("### Same File Modified Outside Cited Ranges (Zero Line Shift)")
        lines.append("")
        for b in touched:
            files_str = ", ".join(f"`{f}`" for f in b["touched_files"])
            lines.append(f"- [`{b['bug_id']}`]({b['doc']}) (`{b['status']}`): {files_str}")
        lines.append("")

    if report["core_changes"]:
        lines.append("### Core Watched Files Modified Since Baseline (Fresh Audit Cue)")
        lines.append("")
        for cc in report["core_changes"]:
            lines.append(f"- **`{cc['file']}`** ({len(cc['commits'])} commit(s)):")
            for c in cc["commits"][:5]:
                lines.append(f"  - `{c}`")
        lines.append("")

    if not report["needs_attention"] and b_sha == t_sha:
        lines.append("All tracked bugs are synchronized with the target JOREK commit.")
        lines.append("")
    elif not report["needs_attention"]:
        lines.append(
            "No tracked bug ranges or core watched files were modified between baseline and target. "
            "Safe to bump `jorek_baseline.json`."
        )
        lines.append("")

    return "\n".join(lines)


def print_terminal(report):
    s = report["summary"]
    print("=" * 84)
    print(
        f"JOREK Upstream Sync: {report['baseline_short']} -> {report['target_short']} "
        f"({report['commits_ahead']} commits ahead, target={report['target_ref']})"
    )
    print("=" * 84)
    print(
        f"DIRECT_HIT: {s['DIRECT_HIT']} | LINE_DRIFT: {s['LINE_DRIFT']} | "
        f"FILE_TOUCHED: {s['FILE_TOUCHED']} | UNTOUCHED: {s['UNTOUCHED']} | "
        f"UP_TO_DATE: {s['UP_TO_DATE']} | ARCHIVED_FIXED: {s['ARCHIVED_FIXED']}"
    )
    for b in report["bugs"]:
        cls = b["classification"]
        if cls in ("ARCHIVED_FIXED", "UP_TO_DATE", "UNTOUCHED"):
            continue
        print(f"\n[{cls}] {b['bug_id']} (status={b['status']}, doc={b['doc']})")
        for h in b["direct_hits"]:
            extra = " [FILE DELETED]" if h["deleted"] else ""
            print(f"  HIT   : {h['file']}:{h['range']}{extra}")
        for d in b["line_drifts"]:
            sign = "+" if d["delta"] > 0 else ""
            print(f"  DRIFT : {d['file']} {d['old_range']} -> {d['new_range']} ({sign}{d['delta']})")
        for c in b["commits"][:5]:
            print(f"  COMMIT: {c}")

    if report["core_changes"]:
        print("\n[CORE_WATCH] Core watched files modified since baseline:")
        for cc in report["core_changes"]:
            print(f"  - {cc['file']} ({len(cc['commits'])} commit(s)): {cc['commits'][0]}")
    print("=" * 84)


def main():
    parser = argparse.ArgumentParser(description="Check JOREK-DEBUG drift against a JOREK commit.")
    parser.add_argument("--jorek-root", default=None, help="Path to local JOREK git checkout.")
    parser.add_argument(
        "--target",
        default="upstream/develop",
        help="Target JOREK git ref/SHA to compare against (default: upstream/develop).",
    )
    parser.add_argument("--markdown-report", default=None, help="Write Markdown report to path.")
    parser.add_argument("--json-report", default=None, help="Write JSON report to path.")
    parser.add_argument(
        "--fail-on-drift",
        action="store_true",
        help="Exit with code 2 if any DIRECT_HIT, LINE_DRIFT, or core watch change is detected.",
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run built-in unit tests for hunk-overlap & line-drift classification and exit.",
    )
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        print("sync_jorek.py self-test: PASSED.")
        return 0

    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    jorek_root = detect_jorek_root(repo_root, args.jorek_root)
    report = analyze(repo_root, jorek_root, args.target)
    print_terminal(report)

    if args.markdown_report:
        with open(args.markdown_report, "w", encoding="utf-8") as fh:
            fh.write(render_markdown(report))
    if args.json_report:
        with open(args.json_report, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2)

    if args.fail_on_drift and report["needs_attention"]:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
