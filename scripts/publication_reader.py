"""Generate an offline reader for the article's study-level evidence.

The HTML contains all citations and assessments, including before JavaScript
runs. Filters hide individual assessments, then count their distinct works.
"""

import csv
import json
from collections import defaultdict
from html import escape
from pathlib import Path
from urllib.parse import quote, urlsplit

REPO = "https://github.com/moulin1024/JOREK-DEBUG/blob/main/"
RESULTS = {
    "Testable": "A reported quantity can test a specific correction.",
    "Conditional": "A required model choice or setting is unknown.",
    "Excluded": "A stated assumption rules out this mechanism.",
    "No specific link": "No specific mechanism could be identified.",
}


def _rows(reports, name):
    with (reports / f"publication_{name}.csv").open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def _source(record):
    doi = record["DOI"].strip()
    if doi:
        return f'<a href="https://doi.org/{quote(doi, safe="/")}">DOI {escape(doi)}</a>'
    url = record["URL"].strip()
    if urlsplit(url).scheme in {"http", "https"}:
        return f'<a href="{escape(url)}">View publication</a>'
    return ""


def _files(sources):
    items = []
    for source in sources:
        name = escape(source["Relative file"])
        items.append(
            f'<li><b>PDF {escape(source["PDF"])}</b> · {escape(source["Role"])} · '
            f'{escape(source["Pages"])} pages<code>{name}</code></li>'
        )
    label = "Source file" if len(items) == 1 else f"Source files ({len(items)})"
    return f'<details><summary>{label}</summary><ul>{"".join(items)}</ul></details>'


def _assessment(row, bugs):
    result, bug = row["Assessment"], row["Bug"]
    tier, reference, mechanism = "", "", ""
    consequence = {
        "Testable": "What to compare",
        "Conditional": "What remains unknown",
        "Excluded": "Why this error does not apply",
        "No specific link": "Limits of the evidence",
    }[result]
    if bug:
        mechanism = (
            f'<div class="mechanism"><h4>{escape(row["Error"])}</h4>'
            f'<p>{escape(row["Mechanism"])}</p></div>'
        )
        item = bugs[bug]
        tier = f'T{item["tier"]}'
        link = REPO + quote(item["doc"])
        reference = (
            f'<div class="reference"><a href="{link}">{escape(bug)}</a>'
            f' <span title="{escape(item["severity"].title())}">{tier}</span></div>'
        )
    plots = ""
    for plot in row["plots"]:
        supplement = f' · {escape(plot["Supplement"])}' if plot["Supplement"] else ""
        plots += (
            f'<p class="plot-reference"><b>Fig. {escape(plot["Figure"])}, '
            f'p. {escape(plot["Page"])}{supplement}</b> · {escape(plot["Quantity"])}</p>'
        )
    pages = row["Pages"].replace("-", "–").replace(",", ", ")
    prefix = "p." if pages.isdigit() else "pp."
    return f"""
    <section class="entry" data-result="{escape(result)}" data-tier="{tier}">
      <div class="context">
        <h3 class="label">{escape(result)}</h3>
        {reference}
        <span class="pages">PDF {escape(row["PDF"])} · {prefix} {escape(pages)}</span>
      </div>
      {mechanism}
      <div><h4>What the study reports</h4><p>{escape(row["Evidence"])}</p>{plots}</div>
      <div><h4>{consequence}</h4><p>{escape(row["Implication"])}</p></div>
    </section>"""


def _study(work, sources, assessments, bugs):
    entries = "".join(_assessment(row, bugs) for row in assessments)
    return f"""
  <article id="work-{escape(work["Work"])}">
    <header>
      <div class="citation">
        <b>{escape(work["First author"])} ({escape(work["Year"])})</b>
        <span>{escape(work["Venue"])}</span>
      </div>
      <h2>{escape(work["Title"])}</h2>
      <div class="references">{_source(work)}{_files(sources)}</div>
    </header>
    {entries}
  </article>"""


def build_reader(repo_root, output_file):
    """Write a single HTML document from the bibliography, sources and audit."""
    root, output = Path(repo_root), Path(output_file)
    reports = root / "reports"
    manifest = json.loads((root / "jorek_baseline.json").read_text(encoding="utf-8"))
    bugs = manifest["bugs"]
    works = {row["Work"]: row for row in _rows(reports, "bibliography")}
    sources, rows = defaultdict(list), defaultdict(list)
    for source in _rows(reports, "sources"):
        if source["Work"]:
            sources[source["Work"]].append(source)
    plots = defaultdict(list)
    for plot in _rows(reports, "plots"):
        plots[plot["PDF"], plot["Bug"], plot["Evidence pages"], plot["Assessment"]].append(plot)
    for row in _rows(reports, "assessments"):
        if row["Assessment"] not in RESULTS or row["Work"] not in works:
            raise ValueError(f'Unrecognized publication record for work {row["Work"]}')
        row["plots"] = plots[row["PDF"], row["Bug"], row["Pages"], row["Assessment"]]
        rows[row["Work"]].append(row)

    articles = "\n".join(
        _study(work, sources[key], rows[key], bugs) for key, work in works.items() if key in rows
    )
    legend = "".join(
        f'<div data-result="{label}"><dt class="label">{label}</dt><dd>{detail}</dd></div>'
        for label, detail in RESULTS.items()
    )
    results = "".join(f"<option>{label}</option>" for label in RESULTS)
    severity = {item["tier"]: item["severity"].title() for item in bugs.values()}
    tiers = "".join(
        f'<option value="T{tier}">T{tier} · {escape(label)}</option>'
        for tier, label in sorted(severity.items())
    )
    total = sum(map(len, rows.values()))
    revision = manifest["baseline_sha"]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Evidence by study</title>
<style>{_STYLE}</style>
</head>
<body id="top">
<a class="skip" href="#studies">Skip to studies</a>
<div class="masthead">
  <div class="brand">
    <svg viewBox="0 0 42 46" width="38" height="42" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.7">
      <path d="M7 23C7 8 10 2 17 2c11 0 22 10 22 21S28 44 17 44C10 44 7 38 7 23Z"/>
      <path d="M12 23C12 12 14 8 19 8c8 0 15 7 15 15s-7 15-15 15c-5 0-7-4-7-15Z"/>
      <ellipse cx="22" cy="23" rx="6" ry="9"/>
      <circle cx="22" cy="23" r="2" fill="currentColor" stroke="none"/>
    </svg>
    JOREK <span>Publication review</span>
  </div>
  <a href="jorek-publication-impact.pdf">Read the article (PDF) <span aria-hidden="true">↗</span></a>
</div>
<main>
  <div class="intro">
    <div>
      <h1>Evidence by study</h1>
      <p>Each entry explains a numerical error in JOREK, identifies the published calculation and shows how to test whether its result could change.</p>
      <p>Each assessment applies only to the calculation described. We did not rerun the simulations. No change to a published conclusion has been demonstrated.</p>
    </div>
    <dl aria-label="How to interpret each result">{legend}</dl>
  </div>
  <div id="filters"></div>
  <div class="toolbar">
    <form role="search" hidden>
      <label class="search">Search studies
        <input id="query" type="search" placeholder="Author, title, DOI, bug ID or phrase" autocomplete="off">
      </label>
      <label>Result<select id="result"><option value="">All results</option>{results}</select></label>
      <label>Bug tier<select id="tier"><option value="">All tiers</option>{tiers}</select></label>
      <button id="clear" type="button">Reset</button>
    </form>
    <div class="line">
      <p id="count" role="status">{len(rows)} works · {total} assessments</p>
      <button type="button" id="print" hidden>Print results</button>
    </div>
    <p id="selection"></p>
  </div>
  <p class="note">Page numbers include PDF covers. Figure numbers refer to the cited edition. S numbers identify the annotated figures in the supplement. Tiers rank code errors from T0 (critical) to T4 (low). One study may have several assessments.</p>
  <div id="studies" tabindex="-1">
    <p id="empty" hidden>No assessments match. Try fewer words or reset the filters.</p>
    {articles}
  </div>
</main>
<footer>
  <span>JOREK source revision
    <a href="https://github.com/iterorganization/JOREK/tree/{quote(revision)}">{escape(revision[:10])}</a>
  </span>
  <a href="#top">Back to top ↑</a>
</footer>
<script>{_SCRIPT}</script>
</body>
</html>
""", encoding="utf-8")


_STYLE = """
:root {
  --ink: #172f39;
  --subtle: #50636b;
  --link: #00665e;
  --line: #cdd9d7;
  --serif: Georgia, "Times New Roman", serif;
  font: 16px/1.53 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
  color: var(--ink);
  background: #fafaf7;
  border-top: 5px solid var(--ink);
}
* {box-sizing: border-box}
[hidden] {display: none !important}
body {max-width: 77rem; margin: auto; padding: 0 clamp(1rem, 4vw, 3rem)}
h1, h2, h3, h4, p, dl, dd {margin: 0}
a, summary, button {color: var(--link); text-underline-offset: .2em; cursor: pointer}
a {text-decoration-thickness: 1px}
a:hover, summary:hover, button:hover {color: #103c47; text-decoration: underline 2px}
:focus-visible {outline: 3px solid #b75a19; outline-offset: 3px}
.skip {position: absolute; top: -8rem; background: white; padding: .5rem; z-index: 3}
.skip:focus {top: 1rem}
.masthead, .brand, .citation, .references, .line, footer {display: flex; align-items: center; flex-wrap: wrap}
.masthead, footer {justify-content: space-between; gap: .75rem; font-size: .9rem}
.masthead {border-bottom: 1px solid var(--line); padding: 1rem 0}
.brand {gap: .6rem; color: var(--link); font-size: 1.06rem; letter-spacing: .12em; font-weight: 750}
.brand span {border-left: 1px solid var(--line); padding-left: .95rem; margin-left: .3rem;
  font-size: .87rem; font-weight: 500; letter-spacing: .025em; color: var(--subtle)}
.intro {display: grid; grid-template-columns: 1.05fr 1fr; gap: 5%; align-items: center; padding: 2rem 0}
h1, h2 {font-family: var(--serif); font-weight: 500; text-wrap: pretty; line-height: 1.2}
h1 {font-size: clamp(2.2rem,4.2vw,3.55rem); letter-spacing: -.04em; margin-bottom: .8rem}
.intro p {max-width: 58ch}
.intro p + p {margin-top: .55rem; color: var(--subtle)}
dl {display: grid; gap: .7rem; font-size: .9rem}
dl div {display: grid; grid-template-columns: 8.4rem 1fr; gap: .6rem; align-items: baseline}
[data-result="Testable"] {--accent: #006452; --tint: #e2f2eb}
[data-result="Conditional"] {--accent: #78440a; --tint: #fff0d6}
[data-result="Excluded"] {--accent: #345487; --tint: #e8effa}
[data-result="No specific link"] {--accent: #4b5360; --tint: #eef0f3}
.label {background: var(--tint); color: var(--accent); border-left: 3px solid currentColor;
  font-size: .85rem; font-weight: 650; padding: .15rem .5rem; width: fit-content}
.toolbar {background: #fafaf7; border-top: 1px solid var(--ink)}
form {display: grid; gap: 1rem; grid-template-columns: 2.4fr 1fr 1fr auto; align-items: end; padding-top: 1rem}
label {min-width: 0; display: grid; gap: .3rem; font-size: .84rem; font-weight: 650}
button, input, select {font: inherit; border-radius: .32rem}
input, select, #clear {background: white; color: inherit; border: 1px solid #95a9ab;
  width: 100%; min-width: 0; padding: 0 .75rem; font-size: 1rem; height: 2.75rem; font-weight: 400}
input::placeholder {color: #62757b}
#clear {background: transparent; padding: 0 1.2rem; color: var(--link); font-weight: 600; font-size: .91rem}
#clear:disabled {color: #66757a; cursor: default; border-color: var(--line); text-decoration: none}
.line {justify-content: space-between; gap: .5rem; padding: .9rem 0 .55rem; font-size: .93rem}
#count {font-weight: 650; font-variant-numeric: tabular-nums}
#print {background: none; border: 0; padding: .25rem 0 .25rem .4rem; font-size: .88rem; font-weight: 600}
.note, #selection {font-size: .86rem; color: var(--subtle); margin-bottom: 1rem}
#selection {display: none}
article, #empty {border: 1px solid var(--line); border-radius: .5rem; background: white;
  padding: 0 clamp(1rem,2.4vw,2rem); margin-bottom: 1.5rem; overflow-wrap: anywhere}
#empty {padding-block: 2rem; text-align: center}
header {padding: 1.4rem 0 1.2rem}
.citation, .references {gap: .4rem 1rem; font-size: .9rem; color: var(--subtle)}
.citation b {color: var(--ink); font-size: 1rem}
h2 {font-size: clamp(1.35rem,2.2vw,1.66rem); letter-spacing: -.012em; max-width: 76ch; margin: .55rem 0 .8rem}
.references {font-size: .84rem; align-items: baseline}
details {min-width: 0}
details[open] {width: 100%}
details ul {margin: .5rem 0 0; padding: .15rem 1rem; background: #f1f5f4; list-style: none}
details li {margin: .6rem 0}
code {display: block; margin-top: .15rem; font-size: .81rem}
.entry {display: grid; grid-template-columns: 11rem 1fr 1fr; gap: 1rem 1.8rem;
  border-top: 1px solid var(--line); padding: 1.25rem 0 1.5rem}
.entry p {font-size: .98rem; line-height: 1.58}
h4 {font-size: .75rem; color: var(--subtle); text-transform: uppercase; letter-spacing: .1em; margin-bottom: .38rem}
.entry .plot-reference {margin-top: .55rem; padding-left: .75rem; border-left: 2px solid var(--accent);
  font-size: .92rem; color: var(--subtle)}
.context {grid-row: span 2}
.mechanism {grid-column: 2/-1}
.mechanism h4 {font-size: 1.09rem; font-weight: 650; color: var(--ink);
  text-transform: none; letter-spacing: normal; line-height: 1.35}
.reference {font: 600 .89rem/1.5 ui-monospace, Consolas, monospace; margin-top: .65rem}
.reference span {font-weight: 500; color: var(--subtle); padding-left: .35rem}
.pages {display: block; margin-top: .45rem; color: var(--subtle); font-size: .84rem}
footer {padding: 1rem 0 2.5rem; color: var(--subtle)}
@media screen and (min-width: 901px) and (min-height: 690px) {
  .toolbar {position: sticky; top: 0; z-index: 1}
  #studies, article, article :focus {scroll-margin-top: 10rem}
  .toolbar {box-shadow: 0 1px 0 var(--line)}
  .note {padding-top: .65rem}
}
@media (max-width: 900px) {
  .intro {grid-template-columns: 1fr; gap: 1.4rem; padding: 1.5rem 0}
  .intro p {max-width: none}
  dl {gap: .45rem}
  form {grid-template-columns: 1fr 1fr auto; gap: .6rem}
  .search {grid-column: 1/-1}
  .entry {grid-template-columns: 1fr 1fr; gap: 1rem 1.5rem}
  .mechanism {grid-column: 1/-1}
  .context {grid-row: auto; grid-column: 1/-1; display: flex; align-items: baseline; flex-wrap: wrap; gap: .5rem 1rem}
  .reference, .pages {margin: 0}
}
@media (max-width: 620px) {
  .masthead, .brand {font-size: .82rem}
  .brand {gap: .35rem}
  .brand span {font-size: .8rem; padding-left: .5rem}
  .entry {grid-template-columns: 1fr}
  .intro p {font-size: .95rem}
  dl {font-size: .85rem}
  dl div {grid-template-columns: 7.6rem 1fr}
  .label {font-size: .78rem}
  form {grid-template-columns: 1fr 1fr}
  #clear {grid-column: 1/-1; height: 2.5rem}
  .intro {padding: 1.15rem 0; gap: .95rem}
  .intro p + p {margin-top: .45rem}
  .line {font-size: .85rem}
  .citation {gap: .25rem .65rem}
  .pages {flex-basis: 100%}
  h4 {margin-bottom: .2rem}
}
@media print {
  @page {margin: 15mm}
  :root {background: white; font-size: 10pt; border: none}
  body {padding: 0}
  .masthead, form, #print, .skip, details, footer a:last-child {display: none}
  #selection:not(:empty) {display: block}
  .intro {display: block; padding: 0 0 1rem}
  h1 {font-size: 21pt}
  .intro p {max-width: none}
  dl {margin-top: .8rem; gap: .15rem}
  dl div {grid-template-columns: 9rem 1fr}
  article {border: none; border-top: 1px solid; margin: 0; padding: 0; border-radius: 0}
  header {break-after: avoid; break-inside: avoid; padding: 1rem 0 .7rem}
  h2 {font-size: 14pt; margin: .4rem 0}
  .entry {display: block; break-inside: avoid; padding: .7rem 0 1rem}
  .context {display: flex; align-items: baseline; flex-wrap: wrap; gap: 1rem}
  .pages {flex-basis: auto}
  .entry h4, .entry p {display: inline; font-size: 10pt; letter-spacing: normal; text-transform: none}
  .entry h4 {margin-right: .5rem}
  .entry > div + div {margin-top: .35rem}
  .label, a {color: black}
}
"""

_SCRIPT = r"""
const form = document.querySelector('form');
const query = document.getElementById('query');
const result = document.getElementById('result');
const tier = document.getElementById('tier');
const reset = document.getElementById('clear');
const printButton = document.getElementById('print');

function fold(text) {
  return text.normalize('NFKD').replace(/\p{M}/gu, '').toLowerCase()
    .replace(/[‐‑‒–—−]/g, '-').replace(/\s+/g, ' ').trim();
}

const works = Array.from(document.querySelectorAll('article'), article => {
  const title = fold(article.querySelector('header').textContent);
  const rows = Array.from(article.querySelectorAll('.entry'), node => ({
    node, text: title + ' ' + fold(node.textContent)
  }));
  return {article, rows};
});

function filter() {
  const words = Array.from(fold(query.value).matchAll(/"([^"]+)"|[^"\s]+/g), m => m[1] || m[0]);
  let papers = 0, entries = 0;
  for (const {article, rows} of works) {
    let count = 0;
    for (const {node, text} of rows) {
      const match = (!result.value || result.value === node.dataset.result)
        && (!tier.value || tier.value === node.dataset.tier)
        && words.every(word => text.includes(word));
      node.hidden = !match;
      if (match) count++;
    }
    article.hidden = !count;
    entries += count;
    if (count) papers++;
  }
  reset.disabled = !query.value && !result.value && !tier.value;
  printButton.disabled = !papers;
  document.getElementById('empty').hidden = !!papers;
  document.getElementById('count').textContent =
    papers + (papers === 1 ? ' work' : ' works') + ' · ' +
    entries + (entries === 1 ? ' assessment' : ' assessments');
  document.getElementById('selection').textContent =
    [query.value.trim(), result.value, tier.value].filter(Boolean).join(' · ');
}

function refresh() {
  const start = document.getElementById('filters');
  const scrolled = start.getBoundingClientRect().top < 0;
  filter();
  if (scrolled) start.scrollIntoView();
}
form.addEventListener('submit', event => {event.preventDefault(); refresh();});
query.addEventListener('input', refresh);
result.addEventListener('change', refresh);
tier.addEventListener('change', refresh);
reset.addEventListener('click', () => {form.reset(); refresh(); query.focus();});
printButton.addEventListener('click', () => window.print());
// Article links select the specific comparisons discussed in the text.
const initial = new URLSearchParams(location.search);
if (initial.has('bug')) {
  query.value = initial.get('bug');
  result.value = 'Testable';
}
form.hidden = printButton.hidden = false;
filter();
"""
