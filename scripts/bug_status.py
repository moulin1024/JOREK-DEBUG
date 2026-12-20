"""Status labels and membership of the dashboard's overlapping filters."""

PROPOSED = ("fixed_in_pr", "partial_pr", "draft_pr")
NOTED = ("discussed", "documented")
STATUS_GROUPS = {
    "tracked_fix": (*PROPOSED, *NOTED, "branched"),
    "proposed": PROPOSED,
    "noted": NOTED,
}
STATUS_LABELS = {
    "open": "Open",
    "fixed_in_pr": "Open PR",
    "partial_pr": "Partial PR",
    "draft_pr": "Draft PR",
    "discussed": "Discussed",
    "documented": "Documented",
    "branched": "Branched",
    "fixed_in_develop": "Fixed (Merged)",
    "needs_reverify": "Needs Reverify",
    "wontfix": "Won't Fix",
}
