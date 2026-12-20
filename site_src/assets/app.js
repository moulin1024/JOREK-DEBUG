/* ==========================================================================
   JOREK-DEBUG Interactive Bug Portal — Frontend Application
   ========================================================================== */

(function () {
  "use strict";

  const state = {
    portal: null,
    bugsById: new Map(),
    filters: {
      q: "",
      category: "all",
      severity: "all",
      status: "all",
      model: "all",
    },
    sort: { col: "default", dir: "asc" },
    sidebarQuery: "",
    cmdSelectedIndex: 0,
  };

  /* ---------- Utilities ---------- */
  function escapeHtml(str) {
    return String(str || "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function renderKatexSafe(tex, displayMode) {
    if (window.katex && typeof window.katex.renderToString === "function") {
      try {
        return window.katex.renderToString(tex, {
          displayMode: Boolean(displayMode),
          throwOnError: false,
          strict: false,
          trust: false,
        });
      } catch (_) {}
    }
    const cls = displayMode ? "math-fallback block" : "math-fallback";
    return `<code class="${cls}">${escapeHtml(tex)}</code>`;
  }

  /**
   * Render full Markdown safely with KaTeX math protection.
   * Extracts code blocks first so `$` inside code is untouched, then extracts
   * `$$...$$` and `$...$` math before passing to marked.parse(), then restores
   * math via KaTeX.
   */
  function renderMarkdown(mdText) {
    if (!mdText) return "";
    const codeTokens = [];
    const mathTokens = [];

    // 1. Protect fenced code blocks and inline code spans
    let text = mdText.replace(/```[\s\S]*?```/g, (m) => {
      const idx = codeTokens.length;
      codeTokens.push(m);
      return `@@JOREK_CODE_${idx}@@`;
    });

    text = text.replace(/`[^`\n]+`/g, (m) => {
      const idx = codeTokens.length;
      codeTokens.push(m);
      return `@@JOREK_CODE_${idx}@@`;
    });

    // 2. Protect display math $$...$$ and \[...\]
    text = text.replace(/\$\$([\s\S]+?)\$\$/g, (_, tex) => {
      const idx = mathTokens.length;
      mathTokens.push({ tex: tex.trim(), display: true });
      return `\n\n@@JOREK_MATH_${idx}@@\n\n`;
    });

    text = text.replace(/\\\[([\s\S]+?)\\\]/g, (_, tex) => {
      const idx = mathTokens.length;
      mathTokens.push({ tex: tex.trim(), display: true });
      return `\n\n@@JOREK_MATH_${idx}@@\n\n`;
    });

    // 3. Protect inline math $...$ (single line, non-empty)
    text = text.replace(/\$([^\n$]+?)\$/g, (_, tex) => {
      const idx = mathTokens.length;
      mathTokens.push({ tex: tex.trim(), display: false });
      return `@@JOREK_MATH_${idx}@@`;
    });

    // 4. Restore code tokens so marked parses them properly
    text = text.replace(/@@JOREK_CODE_(\d+)@@/g, (_, idx) => codeTokens[Number(idx)]);

    // 5. Parse Markdown
    let htmlStr;
    if (window.marked && typeof window.marked.parse === "function") {
      htmlStr = window.marked.parse(text, { gfm: true, breaks: false });
    } else {
      htmlStr = `<pre>${escapeHtml(text)}</pre>`;
    }

    // 6. Restore KaTeX-rendered math tokens
    htmlStr = htmlStr.replace(/<p>\s*@@JOREK_MATH_(\d+)@@\s*<\/p>/g, (_, idx) => {
      const item = mathTokens[Number(idx)];
      return renderKatexSafe(item.tex, item.display);
    });
    htmlStr = htmlStr.replace(/@@JOREK_MATH_(\d+)@@/g, (_, idx) => {
      const item = mathTokens[Number(idx)];
      return renderKatexSafe(item.tex, item.display);
    });

    return htmlStr;
  }

  /**
   * Fast inline Markdown + KaTeX renderer for table cells, metadata values, & titles.
   */
  function renderInline(mdText) {
    if (!mdText) return "";
    const codeTokens = [];
    const mathTokens = [];
    let text = String(mdText);

    text = text.replace(/`([^`\n]+)`/g, (_, c) => {
      const idx = codeTokens.length;
      codeTokens.push(`<code>${escapeHtml(c)}</code>`);
      return `@@IC_${idx}@@`;
    });

    text = text.replace(/\$([^\n$]+?)\$/g, (_, tex) => {
      const idx = mathTokens.length;
      mathTokens.push(renderKatexSafe(tex.trim(), false));
      return `@@IM_${idx}@@`;
    });

    text = escapeHtml(text);
    // Links [label](url)
    text = text.replace(/\[([^\]]+)\]\(([^)\s]+)\)/g, (_, label, rawUrl) => {
      const url = rewriteHref(rawUrl);
      const ext = /^https?:\/\//.test(url) ? ' target="_blank" rel="noopener"' : "";
      return `<a href="${url}"${ext}>${label}</a>`;
    });
    // Strikethrough ~~text~~
    text = text.replace(/~~([^~]+)~~/g, "<del>$1</del>");
    // Bold **text**
    text = text.replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>");
    // Italic *text*
    text = text.replace(/\*([^*]+)\*/g, "<em>$1</em>");

    text = text.replace(/@@IM_(\d+)@@/g, (_, idx) => mathTokens[Number(idx)]);
    text = text.replace(/@@IC_(\d+)@@/g, (_, idx) => codeTokens[Number(idx)]);
    return text;
  }

  function rewriteHref(href) {
    if (!href) return "#/";
    if (/^https?:\/\//.test(href) || href.startsWith("mailto:") || href.startsWith("#")) {
      return href;
    }
    const clean = href.split("#")[0].replace(/^(\.\.\/)+/, "").replace(/^\.\//, "");
    const base = clean.split("/").pop();
    const map = state.portal ? state.portal.doc_to_bug_id : {};
    if (map[clean]) return `#/bug/${map[clean]}`;
    if (map[base]) return `#/bug/${map[base]}`;
    if (/^publication_(bibliography|assessments|sources|screen|plots)\.csv$/.test(base)) return `reports/${base}`;
    if (clean.endsWith(".md")) {
      const slug = base.replace(/\.md$/, "");
      if (slug === "publication_impact_report") {
        return "#/publication-impact";
      }
      if (slug === "publication_evidence") return "#/publication-impact/evidence";
      if (slug === "publication_figures") return "#/publication-impact/figures";
      const reports = (state.portal && state.portal.reports) || [];
      if (clean.startsWith("reports/") || reports.some((r) => r.slug === slug)) {
        return `#/reports/${slug}`;
      }
    }
    if (base === "CHANGELOG.md") return "#/changelog";
    if (clean === "README.md") return "#/";
    return `${state.portal.meta.repo_url}/blob/main/${clean}`;
  }

  function enhanceMarkdownContainer(container) {
    // 1. Rewrite internal links & set external links to open in new tab
    container.querySelectorAll("a[href]").forEach((a) => {
      const raw = a.getAttribute("href");
      const rewritten = rewriteHref(raw);
      a.setAttribute("href", rewritten);
      if (/^https?:\/\//.test(rewritten)) {
        a.setAttribute("target", "_blank");
        a.setAttribute("rel", "noopener");
      }
    });

    // 2. Add IDs to headings for TOC anchoring
    const usedIds = new Set();
    container.querySelectorAll("h2, h3").forEach((h) => {
      let slug = h.textContent
        .toLowerCase()
        .replace(/[^a-z0-9]+/g, "-")
        .replace(/^-|-$/g, "");
      if (!slug) slug = "section";
      let candidate = slug;
      let n = 2;
      while (usedIds.has(candidate)) {
        candidate = `${slug}-${n++}`;
      }
      usedIds.add(candidate);
      h.id = candidate;
    });

    // 3. Syntax highlight & wrap code blocks with language header + Copy button
    container.querySelectorAll("pre > code").forEach((codeEl) => {
      const pre = codeEl.parentElement;
      if (pre.parentElement && pre.parentElement.classList.contains("code-block-wrap")) return;
      const langClass = Array.from(codeEl.classList).find((c) => c.startsWith("language-"));
      const lang = langClass ? langClass.replace("language-", "") : "text";
      if (window.hljs && typeof window.hljs.highlightElement === "function" && lang !== "text") {
        try {
          window.hljs.highlightElement(codeEl);
        } catch (_) {}
      }

      const wrap = document.createElement("div");
      wrap.className = "code-block-wrap";
      const header = document.createElement("div");
      header.className = "code-block-header";
      header.innerHTML = `<span>${escapeHtml(lang.toUpperCase())}</span><button type="button" class="copy-code-btn">Copy</button>`;

      const copyBtn = header.querySelector(".copy-code-btn");
      copyBtn.addEventListener("click", () => {
        navigator.clipboard.writeText(codeEl.textContent || "").then(() => {
          copyBtn.textContent = "Copied ✓";
          setTimeout(() => (copyBtn.textContent = "Copy"), 1500);
        });
      });

      pre.parentNode.insertBefore(wrap, pre);
      wrap.appendChild(header);
      wrap.appendChild(pre);
    });
  }

  /* ---------- Filtering & Sorting ---------- */
  const groupLabels = {
    all: "All statuses",
    unresolved: "All unresolved",
    tracked_fix: "PR / Branched Fixes",
    proposed: "All proposed patches",
    noted: "Discussion / docs only",
  };

  function filterLabel(key) {
    return groupLabels[key] || state.portal.meta.status_labels[key];
  }

  function matchesStatus(bug, filter) {
    if (filter === "unresolved") return bug.status !== "fixed_in_develop";
    const group = state.portal.meta.status_groups[filter];
    return filter === "all" || (group ? group.includes(bug.status) : bug.status === filter);
  }

  // A single record can cite multiple PRs or issues, including in review links.
  function threadRefs(bug) {
    const urls = [bug.pr, bug.issue, ...Object.values(bug.upstream?.links || {})];
    const refs = new Set();
    for (const url of urls) {
      const match = url?.match(/\/(pull|issues)\/(\d+)\b/);
      if (match) refs.add(`${match[1] === "pull" ? "PR" : "Issue"} #${match[2]}`);
    }
    return [...refs];
  }

  function searchTerms(query) {
    // Treat "PR #44" and "issue #70" as single terms in both search boxes.
    return query.trim().toLowerCase().replace(/\b(pr|issue)\s+(?=#\d+)/g, "$1").split(/\s+/).filter(Boolean);
  }

  function matchesQuery(bug, terms) {
    return terms.every((term) => {
      const match = term.match(/^(pr|issue)?(#\d+)$/);
      if (!match) return bug.search_blob.includes(term);
      const [, type, number] = match;
      return bug.refs.some((ref) => type
        ? ref.toLowerCase() === `${type} ${number}`
        : ref.endsWith(number));
    });
  }

  function getFilteredBugs() {
    const f = state.filters;
    const qTerms = searchTerms(f.q);

    const list = state.portal.bugs.filter((b) => {
      if (f.category !== "all" && b.category !== f.category) return false;
      if (f.severity !== "all" && b.severity !== f.severity) return false;
      if (!matchesStatus(b, f.status)) return false;
      if (f.model !== "all" && !b.model_tags.includes(f.model)) return false;
      return matchesQuery(b, qTerms);
    });

    const { col, dir } = state.sort;
    if (col === "default") {
      list.sort((a, b) => a.tier - b.tier);
    } else {
      const mul = dir === "asc" ? 1 : -1;
      list.sort((a, b) => {
        if (col === "id") return a.id.localeCompare(b.id) * mul;
        if (col === "severity") {
          return ((a.severity_rank - b.severity_rank) || (a.tier - b.tier)) * mul;
        }
        if (col === "status") return a.status_label.localeCompare(b.status_label) * mul;
        if (col === "category") return a.category_short.localeCompare(b.category_short) * mul;
        return 0;
      });
    }
    return list;
  }

  function hasActiveFilters() {
    const f = state.filters;
    return (
      f.q.trim() !== "" ||
      f.category !== "all" ||
      f.severity !== "all" ||
      f.status !== "all" ||
      f.model !== "all"
    );
  }

  function resetFilters() {
    state.filters = { q: "", category: "all", severity: "all", status: "all", model: "all" };
    state.sort = { col: "default", dir: "asc" };
  }

  function exportFilteredCsv() {
    const rows = getFilteredBugs();
    const header = ["ID", "Title", "Severity", "Tier", "Status", "Category", "Models", "GitHub URL",
      "Upstream thread", "Coverage", "Evidence", "Branch", "Baseline", "Trigger conditions", "Potential impact", "Verification",
      "Affected scope", "Source paths", "Merge commit", "Verified revision",
      "Summary", "Impact summary", "Recommended validation"];
    const csvCell = (v) => `"${String(v ?? "").replace(/"/g, '""')}"`;
    const lines = [
      header.map(csvCell).join(","),
      ...rows.map((b) =>
        [b.id, b.title, b.severity_label, `T${b.tier}`, b.status_label, b.category_label, b.model_tags.join("; "), b.github_doc_url,
         b.pr || b.issue, b.upstream?.summary, Object.values(b.upstream?.links || {}).join(" "), b.branch,
         state.portal.meta.baseline_sha, b.trigger_full_md || b.trigger_md, b.impact_md,
         b.verification ? (b.verification.passed ? "Check passed" : "Check failed") : "No standalone check",
         b.affected_md, b.source_paths.join("; "), b.merge_sha, b.verified_sha,
         b.brief?.title, b.brief?.impact, b.brief?.validation]
          .map(csvCell)
          .join(",")
      ),
    ];
    const blob = new Blob([lines.join("\n")], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `jorek-findings-${state.portal.meta.baseline_short}.csv`;
    a.click();
    URL.revokeObjectURL(url);
  }

  /* ---------- Views ---------- */
  function setActiveNav(navId) {
    document.querySelectorAll(".nav-link[data-nav]").forEach((el) => {
      const active = el.dataset.nav === navId;
      el.classList.toggle("active", active);
      if (active) {
        el.setAttribute("aria-current", "page");
        document.title = `${el.textContent} · JOREK software risk assessment`;
        el.scrollIntoView({ block: "nearest", inline: "nearest" });
      } else {
        el.removeAttribute("aria-current");
      }
    });
  }

  function publicationReport() {
    return (state.portal.reports || []).find((r) => r.slug === "publication_impact_report");
  }

  /* ---------- Assessment overview ---------- */
  const levels = [
    ["critical", "Critical", "Silent corruption in a production workflow, including standard configurations that require optional physics."],
    ["severe", "Severe", "A production failure or a major error in a specialized model, diagnostic or optional configuration."],
    ["high", "High", "Substantial effects limited to specific physics, grids, solver options or postprocessors."],
    ["medium", "Medium", "Bounded numerical errors, convergence effects, diagnostic errors or rare combinations."],
    ["low", "Low", "Latent defects, portability concerns and minor numerical or diagnostic errors."],
  ];

  const icons = {
    print: "M6 9V3h12v6M6 17H3V9h18v8h-3M6 14h12v7H6zM17 11.5h1",
    download: "M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5",
    search: "M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0Zm-2 5 6 6",
    matrix: "M3 3h7v7H3zM14 3h7v7h-7zM3 14h7v7H3zM14 14h7v7h-7z",
    list: "M8 5h13M8 12h13M8 19h13M3 5h1M3 12h1M3 19h1",
    down: "m6 9 6 6 6-6",
    right: "M4 12h16m-6-6 6 6-6 6",
    book: "M12 6C9 4 5 4 2 5v14c3-1 7-1 10 1 3-2 7-2 10-1V5c-3-1-7-1-10 1Zm0 0v14",
  };

  function icon(name, size = 16) {
    return `<svg aria-hidden="true" width="${size}" height="${size}" viewBox="0 0 24 24" fill="none" stroke="currentColor"
      stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="${icons[name]}"/></svg>`;
  }

  function reportDate(iso) {
    return new Date(iso).toLocaleDateString("en-GB", { day: "numeric", month: "short", year: "numeric", timeZone: "UTC" });
  }

  function reportHeader(focused) {
    const m = state.portal.meta;
    const commit = `https://github.com/${m.jorek_upstream_repo}/commit/${m.baseline_sha}`;
    return `<div class="report-heading">
      <div>
        <h1>${focused ? "Findings register" : "Software risk assessment"}</h1>
        <div class="report-reference">
          <a href="${commit}" target="_blank" rel="noopener">JOREK / ${escapeHtml(m.jorek_branch)} <code>${m.baseline_short}</code> ↗</a>
          <span>Baseline ${reportDate(m.baseline_date)}</span>
          ${m.upstream_review_date ? `<span>Upstream review ${reportDate(m.upstream_review_date)}</span>` : ""}
        </div>
      </div>
      <div class="report-tools">
        <button type="button" class="btn" aria-expanded="false" aria-controls="method" id="method-toggle">${icon("book")} Scope and method ${icon("down", 14)}</button>
        <button type="button" class="btn" id="print-report">${icon("print")} Print ${focused ? "register" : "brief"}</button>
      </div>
    </div>`;
  }

  function renderMethod() {
    const { meta, bugs } = state.portal;
    const active = bugs.filter((b) => matchesStatus(b, "unresolved"));
    const untested = active.filter((b) => !b.verification);
    return `<section class="method" id="method" aria-label="Scope and method" hidden>
      <div>
        <h2>Assessment scope</h2>
        <p>Each finding records a defect or a group of related defects at a specific source revision. The original review covered more than 915 source, build and script files. Model tags aid discovery and can include controls. Check the trigger before attributing an effect to a run.</p>
        <h3>Evidence and limitations</h3>
        <p>Source review, derivations and targeted reproductions support the findings. <a href="#/ledger">${meta.math_passed} of ${meta.math_total} standalone checks passed</a>. ${active.length - untested.length} of ${active.length} unresolved findings have an associated check. A passing check can reproduce an error. It cannot certify a discharge simulation.</p>
        <p>Report structure draws on <a href="https://csrc.nist.gov/pubs/sp/800/115/final" target="_blank" rel="noopener">NIST SP 800-115, section 8</a> and the <a href="https://docs.oasis-open.org/csaf/csaf/v2.0/os/csaf-v2.0-os.html" target="_blank" rel="noopener">OASIS advisory framework</a>. This assessment covers scientific software reliability. It assigns no CVSS scores or exploitation likelihood.</p>
      </div>
      <div>
        <h2>Severity criteria</h2>
        <p>JOREK grades describe the consequence when the trigger occurs. Counts do not measure frequency.</p>
        <dl>${levels.map(([key, label, definition], tier) => `<div><dt class="tone-${key}">T${tier} ${label}</dt><dd>${definition}</dd></div>`).join("")}</dl>
      </div>
      <div>
        <h2>Remediation and validation</h2>
        <ol>
          <li>Match the source revision, model, input switches and restart state to the affected path.</li>
          <li>Reproduce the failure on the baseline. Compare the proposed change against an unaffected control, then repeat the affected run.</li>
          <li>Check each reported mechanism and verify the merge in the upstream branch before closing a finding.</li>
        </ol>
        <p>“Open” means no upstream response was identified. The PR / Branched Fixes group also includes comments and partial documentation. Only “Fixed (Merged)” counts as resolved.</p>
        <p>For example, <a href="#/bug/FMHD-022">FMHD-022</a> overestimated electron–ion heating by 35.7% in a model750 test with 50% argon by mass, even though total heat was conserved.</p>
      </div>
    </section>`;
  }

  function renderOverview() {
    const { meta, bugs } = state.portal;
    const count = (status) => bugs.filter((b) => matchesStatus(b, status)).length;
    const critical = bugs.filter((b) => b.tier === 0 && matchesStatus(b, "unresolved"));
    const pending = critical.filter((b) => matchesStatus(b, "proposed"));
    const sample = pending[0];
    const statusRow = (key, label, sub = false) => `
      <button type="button" class="metric-row ${sub ? "sub-row" : ""}" data-kpi="${key}" aria-pressed="${state.filters.status === key}">
        <span>${label}</span><strong>${count(key)}</strong>
      </button>`;
    const share = (value) => 100 * value / meta.total_bugs;
    return `<section class="overview" aria-label="Executive summary">
      <div class="brief-panel lead-panel">
        <h2>Executive summary</h2>
        <button type="button" class="headline-metric" data-kpi="unresolved" aria-pressed="${state.filters.status === "unresolved"}">
          <strong>${count("unresolved")}</strong> unresolved findings ${icon("right")}
        </button>
        <p><b>${critical.length} critical findings</b> can silently alter production results.
        ${sample ? `<a class="bug-id-link" href="#/bug/${sample.id}">${sample.id}</a> ${pending.length === 1 ? "is the only one with" : "has"} a proposed patch (<a href="${escapeHtml(sample.pr)}" target="_blank" rel="noopener">PR #${sample.pr.split("/").pop()}</a>).` : ""}</p>
        <p>Check production inputs against the critical triggers first. Rerun matching cases with each correction isolated.</p>
        <button type="button" class="action-link" data-kpi="critical">Review critical findings ${icon("right")}</button>
      </div>
      <div class="brief-panel distribution">
        <div class="panel-heading"><h2>Severity distribution</h2>
          <button type="button" data-kpi="all">${meta.total_bugs} total</button>
        </div>
        <div class="distribution-bar" aria-hidden="true">${levels.map(([key]) =>
          `<span class="tone-${key}" style="flex:${meta.severity_counts[key] || 0}"></span>`).join("")}</div>
        ${levels.map(([key,label],tier) => {
          const n = meta.severity_counts[key] || 0;
          return `<button type="button" class="metric-row" data-kpi="${key}" aria-pressed="${state.filters.severity === key}">
            <span class="level-dot tone-${key}"></span><span class="tier-code">T${tier}</span>
            <span>${label}</span><strong>${n}</strong><span class="ratio">${share(n).toFixed(1)}%</span>
          </button>`;
        }).join("")}
      </div>
      <div class="brief-panel remediation">
        <div class="panel-heading"><h2>Remediation status</h2></div>
        ${statusRow("open", "Open · no tracked response")}
        ${statusRow("tracked_fix", "PR / Branched Fixes")}
        ${statusRow("proposed", "Proposed patches", true)}
        ${statusRow("noted", "Discussion or documentation only", true)}
        ${statusRow("branched", "Branch fixes", true)}
        ${statusRow("fixed_in_develop", "Merged upstream")}
      </div>
    </section>`;
  }

  function componentMatrix(list) {
    const columns = levels.map(([key, label], tier) =>
      `<th scope="col" class="tone-${key}">T${tier}<span> ${label}</span></th>`).join("");
    const row = (id, name, records) => {
      const cells = levels.map(([key,label]) => {
        const n = records.filter((b) => b.severity === key).length;
        if (!n) return '<td>–</td>';
        return `<td><button type="button" class="tone-${key}" data-area="${id}" data-level="${key}"
          aria-label="${escapeHtml(name)}, ${n} ${label} findings">${n}</button></td>`;
      }).join("");
      return `<tr><th scope="row">${escapeHtml(name)}</th>${cells}<td><button type="button" data-area="${id}" aria-label="All ${records.length} findings in ${escapeHtml(name)}">${records.length}</button></td></tr>`;
    };
    return `<table class="component-matrix">
      <caption>Findings by component and severity</caption>
      <thead><tr><th scope="col">Component</th>${columns}<th scope="col">Total</th></tr></thead>
      <tbody>${state.portal.categories.map((cat) => {
        const records = list.filter((b) => b.category === cat.id);
        return records.length ? row(cat.id, cat.id === "fixed" ? "Archive" : cat.short, records) : "";
      }).join("")}</tbody>
      <tfoot>${row("", "Total", list)}</tfoot>
    </table>`;
  }

  function threadLink(bug) {
    const url = bug.pr || bug.issue;
    if (!url) return "";
    const label = `${bug.pr ? "PR" : "Issue"} #${url.split("/").pop()}`;
    return `<a class="thread-link" href="${escapeHtml(url)}" target="_blank" rel="noopener">${escapeHtml(label)} ↗</a>`;
  }

  function upstreamNote(bug) {
    if (!bug.upstream) return "";
    const links = Object.entries(bug.upstream.links).map(([label, url]) =>
      `<a href="${escapeHtml(url)}" target="_blank" rel="noopener">${escapeHtml(label)} ↗</a>`
    );
    return `<section class="upstream-note" aria-label="Upstream coverage">
      <strong>Upstream coverage</strong>
      <p>${escapeHtml(bug.upstream.summary)}</p>
      <div class="upstream-links">${links.join("")}</div>
    </section>`;
  }

  /* ---------- Findings register ---------- */
  function renderExplorerView(focused = false) {
    setActiveNav(focused ? "findings" : "explorer");
    const root = document.getElementById("app-root");
    const { meta, categories, models } = state.portal;
    const f = state.filters;
    const statuses = [
      "unresolved", "open", "tracked_fix", "proposed", ...meta.status_groups.proposed,
      "noted", ...meta.status_groups.noted, "branched", "fixed_in_develop",
      ...["needs_reverify", "wontfix"].filter((key) => meta.status_counts[key] || f.status === key),
    ];
    const select = (key, label, options) => `
      <select class="filter-select" id="filter-${key}" data-filter="${key}" aria-label="${label}">
        <option value="all">${label}</option>
        ${options.map(([value, name]) =>
          `<option value="${escapeHtml(value)}">${escapeHtml(name)}</option>`
        ).join("")}
      </select>`;
    root.innerHTML = `<div class="assessment ${focused ? "focused" : "overview-page"}">
      ${reportHeader(focused)}
      ${focused ? "" : renderOverview()}
      ${renderMethod()}
      <section id="register" class="register" aria-labelledby="register-title">
        <div class="register-heading">
          <h2 id="register-title">${focused ? "Findings" : "Findings register"} <span class="result-count" role="status"></span></h2>
          <div class="register-tools">
            <div class="view-toggle" role="group" aria-label="Register view">
              <button type="button" data-view="list">${icon("list")} List</button>
              <button type="button" data-view="matrix">${icon("matrix")} By component</button>
            </div>
            <button type="button" class="btn" id="export-csv-btn">${icon("download")} Export CSV</button>
          </div>
        </div>
        <div class="filter-row">
          <label class="search-box">
            ${icon("search")}<input id="filter-search" type="search" value="${escapeHtml(f.q)}"
              aria-label="Search findings" placeholder="Search finding, PR, issue or file…" autocomplete="off">
          </label>
          ${select("severity", "All severities", levels.map(([key,label],i) => [key,`T${i} · ${label}`]))}
          ${select("category", "All components", categories.map((c) => [c.id, c.id === "fixed" ? "Archive" : c.short]))}
          ${select("model", "All model tags", models.map((m) => [m.name, `${m.name} (${m.count})`]))}
          ${select("status", "All statuses", statuses.map((key) => [key, filterLabel(key)]))}
          <button type="button" id="reset-filters-btn">Reset</button>
        </div>
        <div id="active-filter-chips"></div>
        <div class="table-scroll"></div>
      </section>
      ${focused ? "" : `<div class="print-only">${componentMatrix(state.portal.bugs)}</div>`}
    </div>`;
    bindExplorerEvents(root, focused);
  }

  function renderBugTableHtml(list) {
    if (!list.length) return `<div class="empty-state"><p>No findings match these filters.</p>
      <button type="button" class="btn" id="empty-reset-btn">Clear filters</button></div>`;
    if (state.registerView === "matrix") return componentMatrix(list);

    const column = (key, title) => {
      const current = state.sort.col === key || (state.sort.col === "default" && key === "severity");
      const asc = state.sort.dir === "asc";
      return `<th scope="col" aria-sort="${current ? (asc ? "ascending" : "descending") : "none"}">
        <button type="button" data-sort="${key}">${title} <span aria-hidden="true">${current ? (asc ? "↑" : "↓") : "↕"}</span></button></th>`;
    };
    return `<table class="bug-table">
      <caption class="sr-only">Findings, impact and remediation status</caption>
      <thead><tr>${column("severity","Severity")}${column("id","ID")}${column("category","Component / finding")}
        <th scope="col">Potential impact</th>${column("status","Remediation")}<th scope="col"><span class="sr-only">Details</span></th>
      </tr></thead>
      <tbody>${list.map((b) => {
        const id = escapeHtml(b.id);
        return `<tr data-bug-id="${id}">
          <td class="severity-cell"><span class="badge sev-${escapeHtml(b.severity)}">T${b.tier} ${escapeHtml(b.severity_label)}</span></td>
          <td class="id-cell"><a class="bug-id-link" href="#/bug/${encodeURIComponent(b.id)}">${id}</a></td>
          <td class="summary-cell">
            <div class="component">${escapeHtml(b.category_short)}</div>
            <div class="finding-title">${renderInline(b.brief?.title || b.title)}</div>
          </td>
          <td class="impact-cell"><div>${renderInline(b.brief?.impact || b.impact_md) || "See technical evidence"}</div></td>
          <td class="status-cell"><span class="badge st-${escapeHtml(b.status)}">${escapeHtml(b.status_label)}</span>${threadLink(b)}</td>
          <td class="expand-cell"><button type="button" aria-expanded="false" aria-label="Show conditions and evidence for ${id}" aria-controls="more-${id}" data-expand="${id}">${icon("down")}</button></td>
        </tr>
        <tr id="more-${id}" class="expanded-row" hidden></tr>`;
      }).join("")}</tbody>
    </table>`;
  }

  // Defer equation layout and long trigger descriptions until a row opens.
  function expandedFinding(b) {
    const id = escapeHtml(b.id);
    const evidence = b.verification ? (b.verification.passed ? "Passed" : "Failed") : "No check";
    return `<td colspan="6">
      <div class="row-facts">
        <div><h3>Trigger conditions</h3>${renderInline(b.trigger_full_md || b.trigger_md) || "See technical evidence"}</div>
        <div><h3>Affected scope</h3>${renderInline(b.affected_md) || escapeHtml(b.category_label)}</div>
        <div><h3>Remediation evidence</h3>${remediationEvidence(b)}
          ${b.brief ? `<h3>Recommended validation</h3>${escapeHtml(b.brief.validation)}` : ""}
        </div>
      </div>
      <div class="row-actions"><a href="#/bug/${encodeURIComponent(b.id)}">Read finding ${id} →</a>
        <a href="#/ledger?finding=${encodeURIComponent(b.id)}">Standalone check · ${evidence}</a>
        <a href="${escapeHtml(b.github_doc_url)}" target="_blank" rel="noopener">Source record ↗</a></div>
    </td>`;
  }

  function branchReference(b) {
    const name = `<code>${escapeHtml(b.branch)}</code>`;
    return b.fix_sha
      ? `<a href="https://github.com/moulin1024/JOREK/commit/${escapeHtml(b.fix_sha)}" target="_blank" rel="noopener">${name} ↗</a>`
      : name;
  }

  function remediationEvidence(b) {
    if (b.upstream) return escapeHtml(b.upstream.summary);
    if (b.merge_sha) return `<a href="https://github.com/${state.portal.meta.jorek_upstream_repo}/commit/${b.merge_sha}">Merged in ${b.merge_sha.slice(0,9)} ↗</a>`;
    if (b.branch) return `Fix on ${branchReference(b)} pending upstream integration.`;
    return "No matching upstream response was identified. Check the source revision and reproduce the trigger before applying a correction.";
  }

  function bindExplorerEvents(root, focused) {
    const register = root.querySelector("#register");
    const search = register.querySelector("#filter-search");
    const table = register.querySelector(".table-scroll");
    const method = root.querySelector("#method");
    const toggle = root.querySelector("#method-toggle");
    toggle.onclick = () => {
      method.hidden = !method.hidden;
      if (!method.hidden) method.scrollIntoView({ block: "nearest" });
      toggle.setAttribute("aria-expanded", String(!method.hidden));
    };
    root.querySelector("#print-report").onclick = () => window.print();

    let timer;
    function refresh() {
      clearTimeout(timer);
      const list = getFilteredBugs();
      const f = state.filters;
      register.querySelector(".result-count").textContent = `${list.length} of ${state.portal.meta.total_bugs}`;
      register.querySelector("#export-csv-btn").disabled = !list.length;
      register.querySelector("#reset-filters-btn").disabled = !hasActiveFilters() && state.sort.col === "default";
      register.querySelectorAll("select").forEach((el) => { el.value = f[el.dataset.filter]; });
      if (search.value !== f.q) search.value = f.q;
      register.querySelectorAll("[data-view]").forEach((el) => el.setAttribute("aria-pressed", String(state.registerView === el.dataset.view)));
      root.querySelectorAll("[data-kpi]").forEach((el) => {
        const key = el.dataset.kpi;
        el.setAttribute("aria-pressed", String(key === "all" ? !hasActiveFilters() : key === f.status || key === f.severity));
      });
      const chips = [];
      for (const [key, value] of Object.entries(f)) {
        if (key === "q" ? !value : value === "all") continue;
        const name = key === "q" ? value : register.querySelector(`#filter-${key}`).selectedOptions[0].textContent;
        chips.push(`<button type="button" class="filter-chip" data-clear-chip="${key}" aria-label="Remove filter ${escapeHtml(name)}">${escapeHtml(name)} ×</button>`);
      }
      register.querySelector("#active-filter-chips").innerHTML = chips.join("");
      table.innerHTML = renderBugTableHtml(list);
      if (root.contains(register)) history.replaceState(null, "", registerUrl(focused));
    }

    root.querySelectorAll("[data-kpi]").forEach((btn) => {
      btn.onclick = () => {
        const key = btn.dataset.kpi;
        resetFilters();
        if (levels.some(([value]) => value === key)) state.filters.severity = key;
        else state.filters.status = key;
        state.registerView = "list";
        refresh();
        register.scrollIntoView({ block: "start" });
      };
    });
    search.oninput = () => {
      state.filters.q = search.value;
      clearTimeout(timer);
      timer = setTimeout(() => { if (root.contains(register)) refresh(); }, 120);
    };
    register.onchange = (event) => {
      const key = event.target.dataset.filter;
      if (key) { state.filters[key] = event.target.value; refresh(); }
    };
    register.onclick = (event) => {
      if (event.target.closest("a")) return;
      const btn = event.target.closest("button");
      if (!btn) {
        const tr = event.target.closest("tr[data-bug-id]");
        if (tr && !window.getSelection().toString()) window.location.hash = `#/bug/${encodeURIComponent(tr.dataset.bugId)}`;
        return;
      }
      const { sort, area, level, view, clearChip, expand } = btn.dataset;
      if (btn.id === "export-csv-btn") return exportFilteredCsv();
      if (expand) {
        const detail = document.getElementById(`more-${expand}`);
        if (!detail.firstElementChild) detail.innerHTML = expandedFinding(state.bugsById.get(expand));
        detail.hidden = !detail.hidden;
        btn.closest("tr").classList.toggle("expanded", !detail.hidden);
        btn.setAttribute("aria-expanded", String(!detail.hidden));
        btn.setAttribute("aria-label", `${detail.hidden ? "Show" : "Hide"} conditions and evidence for ${expand}`);
        return;
      }
      if (sort) {
        state.sort = { col: sort, dir: (state.sort.col === sort || (sort === "severity" && state.sort.col === "default")) && state.sort.dir === "asc" ? "desc" : "asc" };
      } else if (view) {
        state.registerView = view;
      } else if (area !== undefined) {
        if (area) state.filters.category = area;
        if (level) state.filters.severity = level;
        state.registerView = "list";
      } else if (clearChip) {
        state.filters[clearChip] = clearChip === "q" ? "" : "all";
      } else if (btn.id === "reset-filters-btn" || btn.id === "empty-reset-btn") {
        resetFilters();
      }
      refresh();
      if (sort) table.querySelector(`[data-sort="${sort}"]`)?.focus({ preventScroll: true });
      if (area !== undefined) register.scrollIntoView({ block: "start" });
    };
    refresh();
  }

  function registerUrl(focused = true) {
    const params = new URLSearchParams();
    for (const [key, value] of Object.entries(state.filters)) {
      if (key === "q" ? value : value !== "all") params.set(key, value);
    }
    if (state.registerView === "matrix") params.set("view", "matrix");
    if (state.sort.col !== "default") params.set("sort", `${state.sort.col}-${state.sort.dir}`);
    return `#/${focused ? "findings" : ""}${params.size ? "?" + params : ""}`;
  }

  function restoreRegister(query) {
    resetFilters();
    const params = new URLSearchParams(query);
    const { meta, categories, models } = state.portal;
    const valid = {
      status: ["unresolved", ...Object.keys(meta.status_labels), ...Object.keys(meta.status_groups)],
      severity: levels.map(([key]) => key),
      category: categories.map((c) => c.id),
      model: models.map((m) => m.name),
    };
    for (const [key, allowed] of Object.entries(valid)) {
      if (allowed.includes(params.get(key))) state.filters[key] = params.get(key);
    }
    state.filters.q = params.get("q") || "";
    state.registerView = params.get("view") === "matrix" ? "matrix" : "list";
    const sort = params.get("sort") || "";
    if (/^(severity|id|category|status)-(asc|desc)$/.test(sort)) {
      const [col, dir] = sort.split("-");
      state.sort = { col, dir };
    }
  }

  /* ---------- Finding advisory ---------- */
  function renderBugDetailView(bugId) {
    setActiveNav("findings");
    const bug = state.bugsById.get(bugId);
    const root = document.getElementById("app-root");
    if (!bug) {
      root.innerHTML = `<div class="single-page-card">
        <h2>Finding <code>${escapeHtml(bugId)}</code> unavailable</h2>
        <a href="#/findings">Return to all findings</a>
      </div>`;
      return;
    }

    const meta = state.portal.meta;
    let list = getFilteredBugs();
    if (!list.some((item) => item.id === bug.id)) list = state.portal.bugs;
    const index = list.findIndex((item) => item.id === bug.id);
    const adjacent = (item, dir) => item ? `
      <a class="btn" rel="${dir}" href="#/bug/${encodeURIComponent(item.id)}"
         title="${escapeHtml(item.title)}" aria-label="${dir === "prev" ? "Previous" : "Next"} finding ${escapeHtml(item.id)}">
        ${dir === "prev" ? "← " : ""}${escapeHtml(item.id)}${dir === "next" ? " →" : ""}
      </a>` : "";
    const fixed = bug.status === "fixed_in_develop";
    const baselineState = fixed ? "Fixed" : bug.status === "needs_reverify" ? "Recheck needed" : "Open";
    const commit = (sha) => `<a href="https://github.com/${escapeHtml(meta.jorek_upstream_repo)}/commit/${escapeHtml(sha)}"
        target="_blank" rel="noopener" title="${escapeHtml(sha)}"><code>${escapeHtml(sha.slice(0, 9))}</code> ↗</a>`;
    const fact = (label, value) => value ? `<dt>${escapeHtml(label)}</dt><dd>${value}</dd>` : "";
    const check = bug.verification;
    const checkSummary = check
      ? `<span class="check-result ${check.passed ? "passed" : ""}">${check.passed ? "Passed" : "Failed"}</span>
         <code>${escapeHtml(check.detail)}</code>
         <div class="check-scope">This <a href="${escapeHtml(meta.repo_url)}/blob/main/verification/verify_all_derivations.py" target="_blank" rel="noopener">standalone calculation ↗</a> checks the stated result. A full JOREK run or patch requires separate validation.</div>`
      : `No standalone check for this ID in the <a href="#/ledger">verification ledger</a>.`;
    const rows = bug.meta_rows.filter((row) => row.key.toLowerCase() !== "bug id");
    const technicalMetadata = rows.map((row) => fact(row.key, renderInline(row.value_md))).join("");
    const sources = bug.source_paths || [];
    const sourceLinks = sources.map((path) =>
      `<a target="_blank" rel="noopener" href="https://github.com/${escapeHtml(meta.jorek_upstream_repo)}/blob/${escapeHtml(bug.verified_sha)}/${escapeHtml(path)}"><code>${escapeHtml(path)}</code></a>`
    ).join(", ");
    const trigger = bug.trigger_full_md || bug.trigger_md;
    // Keep the entire trigger accessible when the registry entry is shorter.
    const shortTrigger = trigger.length > 420 && bug.trigger_md && trigger !== bug.trigger_md;
    const conditions = shortTrigger
      ? `<details class="trigger-detail"><summary>${renderInline(bug.trigger_md)} <span>Full conditions</span></summary>${renderInline(trigger)}</details>`
      : renderInline(trigger);
    const path = `#/bug/${encodeURIComponent(bug.id)}`;
    const sourceLabel = sources.length ? ` · ${sources.length} source file${sources.length === 1 ? "" : "s"}` : "";
    root.innerHTML = `
      <div class="reader-layout">
        <aside class="reader-sidebar" aria-label="Finding navigation">
          <button class="sidebar-toggle" type="button" aria-expanded="false" aria-controls="sidebar-content">Browse findings</button>
          <div id="sidebar-content">
            <input id="sidebar-filter" class="sidebar-search" type="search" aria-label="Filter findings by ID or title"
                value="${escapeHtml(state.sidebarQuery)}" placeholder="Find by ID or title">
            <nav id="sidebar-groups" aria-label="Findings by category">${buildSidebarHtml(bug.id)}</nav>
          </div>
        </aside>

        <article class="reader-article" aria-labelledby="finding-title">
          <div class="breadcrumb-bar">
            <nav class="breadcrumb-links" aria-label="Breadcrumb">
              <a href="${escapeHtml(registerUrl())}">Findings</a><span aria-hidden="true">/</span>
              <a href="#/findings?category=${encodeURIComponent(bug.category)}">${escapeHtml(bug.category_short)}</a>
            </nav>
            <div class="reader-nav-btns">
              ${adjacent(list[index - 1], "prev")}
              ${adjacent(list[index + 1], "next")}
              <button type="button" class="btn" id="copy-link-btn" aria-live="polite">Copy link</button>
            </div>
          </div>
          <header class="finding-header">
            <div class="badge-strip">
              <strong class="bug-id-prefix">${escapeHtml(bug.id)}</strong>
              <span class="badge sev-${escapeHtml(bug.severity)}">T${bug.tier} · ${escapeHtml(bug.severity_label)}</span>
              <span class="finding-pin">${baselineState} on ${escapeHtml(meta.jorek_branch)} ${commit(meta.baseline_sha)}</span>
              ${bug.status !== "open" && !fixed && bug.status !== "needs_reverify"
                ? `<span class="badge st-${escapeHtml(bug.status)}">${escapeHtml(bug.status_label)}</span>` : ""}
              ${threadLink(bug)}
            </div>
            <h1 class="bug-hero-title" id="finding-title">${renderInline(bug.brief?.title || bug.title)}</h1>
          </header>

          <dl class="finding-facts">
            ${fact(fixed ? "Impact before fix" : "Impact", renderInline(bug.brief?.impact || bug.impact_md))}
            ${fact("Affected", renderInline(bug.affected_md))}
            ${fact("Conditions", conditions)}
            ${fact("Standalone check", checkSummary)}
            ${fact("Recommended validation", escapeHtml(bug.brief?.validation))}
            ${fact("Branch", bug.branch ? branchReference(bug) : "")}
            ${fact("Merged", bug.merge_sha ? commit(bug.merge_sha) : "")}
          </dl>
          ${upstreamNote(bug)}
          <details class="finding-sources">
            <summary>Source and audit details${sourceLabel}</summary>
            <dl class="finding-facts">
              ${fact("Audit revision", commit(bug.verified_sha) + (bug.verified_sha === meta.baseline_sha ? " · " + escapeHtml(meta.baseline_date) : ""))}
              ${bug.brief ? fact("Original title", renderInline(bug.title)) + fact("Detailed impact", renderInline(bug.impact_md)) : ""}
              ${technicalMetadata}
              ${!bug.affected_files_md ? fact("Source files", sourceLinks) : ""}
              ${!rows.length ? fact("Git provenance", renderInline(bug.provenance_md)) : ""}
              ${fact("Index terms", bug.model_tags.map(escapeHtml).join(" · "))}
            </dl>
          </details>
          <nav class="finding-jumps" aria-label="Technical sections">
            <a href="${path}?section=analysis">Technical detail ↓</a>
            <a class="finding-original" href="${escapeHtml(bug.github_doc_url)}" target="_blank" rel="noopener">Original Markdown ↗</a>
          </nav>
          <div id="bug-md-body" class="md-body">${renderMarkdown(bug.body_md)}</div>
        </article>
        <aside class="reader-toc" aria-label="On this page">
          <div class="toc-heading">On this page</div>
          <nav id="toc-list"></nav>
        </aside>
      </div>`;

    const body = root.querySelector("#bug-md-body");
    enhanceMarkdownContainer(body);
    const headings = buildToc(body, root.querySelector("#toc-list"), path);
    const jumps = root.querySelector(".finding-jumps");
    const fix = headings.find((heading) =>
      /\b(fix(?:es)?|repairs?|remedy|patch proposals?|corrections?)\b/i.test(heading.textContent) &&
      !/species temperature correction/i.test(heading.textContent));
    if (fix) {
      const link = document.createElement("a");
      link.href = `${path}?section=${fix.id}`;
      link.textContent = fixed ? "Applied fix ↓" : "Proposed correction ↓";
      jumps.insertBefore(link, jumps.lastElementChild);
    }
    const section = new URLSearchParams(location.hash.split("?")[1]).get("section");
    const target = section === "analysis" ? body : headings.find((h) => h.id === section);
    if (target) {
      root.querySelector(`#toc-list [data-toc-id="${target.id}"]`)?.setAttribute("aria-current", "location");
      target.tabIndex = -1;
      target.focus({ preventScroll: true });
      target.scrollIntoView({ block: "start" });
    }

    // A second click on the current fragment does not emit a hashchange.
    if (target) {
      root.querySelectorAll(".toc-link, .finding-jumps a").forEach((a) => {
        if (a.hash === location.hash) a.addEventListener("click", () => target.scrollIntoView({ block: "start" }));
      });
    }
    const sidebar = root.querySelector("#sidebar-groups");
    const search = root.querySelector("#sidebar-filter");
    const toggle = root.querySelector(".sidebar-toggle");
    const revealActive = () => {
      const active = sidebar.querySelector(".active");
      if (active) sidebar.scrollTop = active.offsetTop - sidebar.clientHeight / 2;
    };
    revealActive();
    toggle.addEventListener("click", () => {
      const open = toggle.getAttribute("aria-expanded") !== "true";
      toggle.setAttribute("aria-expanded", String(open));
      if (open) {
        revealActive();
        search.focus();
      }
    });
    search.addEventListener("input", () => {
      state.sidebarQuery = search.value;
      sidebar.innerHTML = buildSidebarHtml(bug.id);
      sidebar.scrollTop = 0;
    });
    const copyLink = root.querySelector("#copy-link-btn");
    copyLink.addEventListener("click", async () => {
      try {
        await navigator.clipboard.writeText(window.location.href);
        copyLink.textContent = "Copied";
        setTimeout(() => (copyLink.textContent = "Copy link"), 1600);
      } catch {
        window.prompt("Copy this link", window.location.href);
      }
    });
  }

  function buildSidebarHtml(activeId) {
    const q = state.sidebarQuery.trim().toLowerCase();
    const groups = state.portal.categories.map((cat) => {
      const items = state.portal.bugs.filter((b) => b.category === cat.id &&
        (!q || b.id.toLowerCase().includes(q) || b.title.toLowerCase().includes(q) || b.brief?.title.toLowerCase().includes(q)));
      if (!items.length) return "";
      return `<div class="sidebar-group-title">${escapeHtml(cat.short)}<span>${items.length}</span></div>
        ${items.map((b) => `
          <a class="sidebar-item${b.id === activeId ? " active" : ""}" href="#/bug/${encodeURIComponent(b.id)}"
             ${b.id === activeId ? 'aria-current="page"' : ""} title="${escapeHtml(b.brief?.title || b.title)}">
            <span>${escapeHtml(b.id)}</span>
            <span class="sid-tier sev-${escapeHtml(b.severity)}" title="${escapeHtml(b.severity_label)}">T${b.tier}</span>
          </a>`).join("")}`;
    }).join("");
    return groups || '<p class="sidebar-empty">No matching findings</p>';
  }

  // Publication pages share this outline. Only findings have section routes.
  function buildToc(mdBody, tocEl, path) {
    const headings = Array.from(mdBody.querySelectorAll("h2, h3"));
    if (!tocEl) return headings;
    tocEl.innerHTML = headings.map((h) => {
      const label = h.cloneNode(true);
      label.querySelectorAll(".katex-mathml").forEach((el) => el.remove());
      const href = path ? `${path}?section=${h.id}` : `#${h.id}`;
      return `<a class="toc-link${h.tagName === "H3" ? " toc-h3" : ""}" href="${escapeHtml(href)}"
        data-toc-id="${escapeHtml(h.id)}">${escapeHtml(label.textContent)}</a>`;
    }).join("");
    if (!headings.length) {
      const rail = tocEl.closest(".reader-toc, .evidence-contents");
      if (rail) rail.hidden = true;
    }
    if (!path) {
      tocEl.querySelectorAll("a[data-toc-id]").forEach((a) => {
        a.addEventListener("click", (e) => {
          e.preventDefault();
          document.getElementById(a.dataset.tocId)?.scrollIntoView({ block: "start" });
        });
      });
    }
    return headings;
  }

  /* ---------- Verification evidence ---------- */
  function evidenceHeading(title, description, actions = "") {
    return `<header class="evidence-heading">
      <div>
        <h1>${title}</h1>
        <p>${description}</p>
      </div>
      ${actions ? `<div class="evidence-actions">${actions}</div>` : ""}
    </header>`;
  }

  function evidenceSource(url, label = "View Markdown") {
    return `<a href="${escapeHtml(url)}" target="_blank" rel="noopener">${label} <span aria-hidden="true">↗</span></a>`;
  }

  function evidenceContents(id, label = "On this page") {
    return `<aside class="evidence-contents" aria-label="${label}">
      <details open>
        <summary>${label}</summary>
        <nav id="${id}" aria-label="${label}"></nav>
      </details>
    </aside>`;
  }

  function prepareEvidenceArticle(body, toc) {
    enhanceMarkdownContainer(body);
    // Keep the source heading and the section levels in the article outline.
    const title = body.querySelector(":scope > h1");
    if (title) {
      title.setAttribute("role", "heading");
      title.setAttribute("aria-level", "2");
    }
    const contents = toc.closest("details");
    if (!body.querySelector("h2, h3")) {
      contents.hidden = true;
      return;
    }
    buildToc(body, toc);
    if (window.matchMedia("(max-width: 960px)").matches) contents.open = false;
    toc.addEventListener("click", (event) => {
      if (!event.target.closest("[data-toc-id]")) return;
      if (window.matchMedia("(max-width: 960px)").matches) contents.open = false;
    }, true);
  }

  function renderLedgerView() {
    setActiveNav("ledger");
    const root = document.getElementById("app-root");
    const { meta, math_checks: checks, ledger_md: ledger } = state.portal;
    const passed = checks.filter(c => c.passed).length;

    root.innerHTML = `
      <div class="evidence-page">
        ${evidenceHeading("Verification",
          "The site build runs numerical checks against the expected values in the audit. A passing check reproduces the stated calculation. It cannot establish that a JOREK run used the affected code or that a fix has merged.",
          `<button type="button" id="review-equations">Equation review ↓</button>
           ${evidenceSource(meta.repo_url + "/blob/main/verification/verify_all_derivations.py", "Verification script")}`)}
        <section class="check-panel" aria-labelledby="check-heading">
          <div class="check-toolbar">
            <h2 id="check-heading">Numerical checks</h2>
            <span class="check-summary">${passed} of ${checks.length} passed</span>
            <input id="check-query" type="search" aria-label="Search checks by finding or output" placeholder="Search finding ID or output">
            <select id="check-result" aria-label="Filter by result">
              <option value="">All results</option>
              <option value="pass">Passed</option>
              <option value="fail">Failed</option>
            </select>
          </div>
          <div class="check-scroll" role="region" aria-label="Numerical check results" tabindex="0">
            <table class="check-table" aria-labelledby="check-heading">
              <thead><tr>
                <th scope="col">Finding</th>
                <th scope="col">Result</th>
                <th scope="col">Calculation and output</th>
              </tr></thead>
              <tbody>${checks.map(c => `
                <tr>
                  <th scope="row"><a class="bug-id-link" href="#/bug/${encodeURIComponent(c.id)}">${escapeHtml(c.id)}</a></th>
                  <td><span class="check-state ${c.passed ? "passed" : "failed"}">${c.passed ? "Passed" : "Failed"}</span></td>
                  <td>${escapeHtml(c.detail)}</td>
                </tr>`).join("")}</tbody>
            </table>
          </div>
          <div class="check-footer">
            <span id="check-count" role="status">Showing all ${checks.length} checks</span>
            <button type="button" id="clear-checks" hidden>Clear filters</button>
          </div>
        </section>
        <article class="evidence-paper">
          <div id="ledger-md" class="md-body" tabindex="-1">${renderMarkdown(ledger)}</div>
        </article>
      </div>`;

    const ledgerBody = root.querySelector("#ledger-md");
    enhanceMarkdownContainer(ledgerBody);
    root.querySelector("#review-equations").addEventListener("click", () => {
      ledgerBody.focus({ preventScroll: true });
      ledgerBody.scrollIntoView({ block: "start" });
    });
    const query = root.querySelector("#check-query");
    const result = root.querySelector("#check-result");
    const clear = root.querySelector("#clear-checks");
    const rows = root.querySelectorAll(".check-table tbody tr");
    function filterChecks() {
      const term = query.value.trim().toLowerCase();
      let visible = 0;
      rows.forEach((row, i) => {
        const c = checks[i];
        const match = !result.value || (result.value === "pass") === c.passed;
        row.hidden = !match || !`${c.id} ${c.detail}`.toLowerCase().includes(term);
        if (!row.hidden) visible++;
      });
      root.querySelector(".check-scroll").scrollTop = 0;
      root.querySelector("#check-count").textContent = visible
        ? `Showing ${visible} of ${checks.length} checks`
        : "No checks match these filters.";
      clear.hidden = !term && !result.value;
      if (finding && query.value !== finding) history.replaceState(null, "", "#/ledger");
    }
    const finding = new URLSearchParams(location.hash.split("?")[1]).get("finding");
    if (finding && state.bugsById.has(finding)) {
      query.value = finding;
      filterChecks();
    }
    query.addEventListener("input", filterChecks);
    result.addEventListener("change", filterChecks);
    clear.addEventListener("click", () => {
      query.value = result.value = "";
      filterChecks();
      query.focus();
    });
  }

  /* ---------- Publication Impact View ---------- */
  function showFigureHighlights(article, highlights) {
    const controls = document.createElement("div");
    controls.className = "figure-controls";
    controls.innerHTML = `
      <label><input type="checkbox" checked> Show highlights</label>
      <span class="figure-key">Quantity to retest</span>
      <span class="figure-key conditional">Conditional comparison</span>
      <select aria-label="Jump to figure"><option value="">Jump to figure…</option></select>
    `;
    article.querySelector("p")?.after(controls);

    const jump = controls.querySelector("select");
    const plots = article.querySelectorAll('img[src^="reports/figures/"]');
    jump.addEventListener("change", () => {
      if (!jump.value) return;
      const link = plots[Number(jump.value)].closest("a");
      link.focus({ preventScroll: true });
      link.scrollIntoView({ block: "start" });
      jump.value = "";
    });
    plots.forEach((img, i) => {
      const spec = highlights?.[img.getAttribute("src").split("/").pop()];
      const link = document.createElement("a");
      link.className = "figure-plot";
      link.href = img.src;
      link.target = "_blank";
      link.rel = "noopener";
      link.title = "Open original figure at full resolution";
      link.setAttribute("aria-label", link.title + ". " + img.alt);
      img.replaceWith(link);
      link.appendChild(img);
      if (!spec) return;
      const label = spec.boxes.length ? spec.bugs.join(", ") : "Context only";
      jump.add(new Option(`S${i + 1} · ${img.alt.split(",")[0]} · ${label}`, String(i)));
      img.loading = "lazy";
      const [width, height] = spec.size;
      img.width = width;
      img.height = height;
      for (const [left, top, right, bottom] of spec.boxes) {
        const box = document.createElement("span");
        box.className = spec.conditional ? "figure-box conditional" : "figure-box";
        box.setAttribute("aria-hidden", "true");
        box.style.left = left / width * 100 + "%";
        box.style.top = top / height * 100 + "%";
        box.style.width = (right - left) / width * 100 + "%";
        box.style.height = (bottom - top) / height * 100 + "%";
        link.appendChild(box);
      }
    });
  }

  function renderPublicationImpactView(section = "") {
    setActiveNav("publication-impact");
    const root = document.getElementById("app-root");
    const report = publicationReport();
    if (!report) {
      root.innerHTML = `<div class="single-page-card">
        <h1>Publication impact</h1>
        <p>The report is unavailable in this build. <a href="#/findings">Return to the findings</a>.</p>
      </div>`;
      return;
    }
    const sections = [
      ["", "Article"],
      ["evidence", "Methods and data"],
      ["figures", "Figures"],
    ];
    if (!sections.some(([key]) => key === section)) section = "";
    const active = section ? report.supplements[section] : report;
    const { studies, testable_by_bug: testable } = report.summary;
    const comparisons = Object.values(testable).reduce((total, count) => total + count, 0);
    root.innerHTML = `
      <div class="evidence-page">
        ${evidenceHeading("Publication impact",
          `The review of ${studies} works identifies ${comparisons} testable comparisons across ${Object.keys(testable).length} findings. Each comparison proposes a rerun. The effect on the published result remains unknown.`,
          evidenceSource("reports/publication_assessments.html", "Evidence by study"))}
        <nav class="publication-nav" aria-label="Article and supplementary material">
          <div class="evidence-sections">
            ${sections.map(([key, title]) => `<a href="#/publication-impact${key ? "/" + key : ""}"
              ${key === section ? 'aria-current="page"' : ""}>${title}</a>`).join("")}
          </div>
          <div class="evidence-files">
            ${evidenceSource("reports/jorek-publication-impact.pdf", "Article (PDF)")}
            <a href="reports/publication_bibliography.csv" download>Bibliography (CSV)</a>
            ${evidenceSource(active.github_url, "Markdown")}
          </div>
        </nav>
        <div class="impact-layout evidence-layout">
          <article class="reader-article evidence-paper">
            <div id="impact-md" class="md-body">${renderMarkdown(active.body_md)}</div>
          </article>
          ${evidenceContents("impact-toc-list")}
        </div>
      </div>`;

    const mdEl = root.querySelector("#impact-md");
    prepareEvidenceArticle(mdEl, root.querySelector("#impact-toc-list"));
    if (section === "figures") showFigureHighlights(mdEl, active.highlights);
    if (!section) {
      mdEl.querySelectorAll('h3 a[href^="#/bug/"]').forEach((a) => {
        const bug = a.getAttribute("href").slice("#/bug/".length);
        const count = testable[bug];
        if (!count) return;
        const link = document.createElement("a");
        link.href = `reports/publication_assessments.html?bug=${encodeURIComponent(bug)}`;
        link.textContent = count === 1 ? "View study evidence" : `View evidence for ${count} studies`;
        link.className = "study-link";
        link.setAttribute("aria-label", `${link.textContent} for ${bug}`);
        link.target = "_blank";
        link.rel = "noopener";
        a.closest("h3").appendChild(link);
      });
    }
  }

  /* ---------- Companion Reports View ---------- */
  function renderReportsView(slug) {
    if (slug === "publication_impact_report") {
      renderPublicationImpactView();
      return;
    }
    setActiveNav("reports");
    const root = document.getElementById("app-root");
    const reports = (state.portal.reports || []).filter(r => r.slug !== "publication_impact_report");
    const active = reports.find(r => r.slug === slug) || reports[0];
    const titles = {
      t1_review: "T1 review",
      deep_bug_audit_report: "Repository audit",
      math_refactoring_report: "Numerical refactoring",
    };
    root.innerHTML = `
      <div class="evidence-page">
        ${evidenceHeading("Assessments",
          `These reports document the evidence and recommendations at each review date. For current priorities and upstream status, consult the <a href="#/findings">findings</a>.`,
          `<a href="#/publication-impact">Publication impact →</a>`)}
        <nav class="report-cards-grid" aria-label="Select assessment">
          ${reports.map((r, i) => `
            <a class="report-card ${r === active ? "active" : ""}" href="#/reports/${encodeURIComponent(r.slug)}"
              ${r === active ? 'aria-current="page"' : ""}>
              <span class="report-number">${String(i + 1).padStart(2, "0")}</span>
              <strong>${escapeHtml(titles[r.slug] || r.title)}</strong>
              <span class="report-description">${escapeHtml(r.description)}</span>
            </a>`).join("")}
        </nav>
        ${active ? `<div class="evidence-layout">
          <article class="evidence-paper">
            <div class="evidence-source">
              <code>${escapeHtml(active.doc)}</code>
              ${evidenceSource(active.github_url)}
            </div>
            <div id="report-md" class="md-body">${renderMarkdown(active.body_md)}</div>
          </article>
          ${evidenceContents("report-toc-list")}
        </div>` : `<p>No assessments are available in this build.</p>`}
      </div>`;

    if (active) prepareEvidenceArticle(root.querySelector("#report-md"), root.querySelector("#report-toc-list"));
  }

  /* ---------- Changelog View ---------- */
  function renderChangelogView() {
    setActiveNav("changelog");
    const root = document.getElementById("app-root");
    root.innerHTML = `
      <div class="evidence-page">
        ${evidenceHeading("Revision history",
          "Follow changes to the audit, including new findings, revised priorities and verification updates. Version numbers refer to this repository. Upstream JOREK changes have their own commit references.",
          evidenceSource(state.portal.meta.repo_url + "/blob/main/CHANGELOG.md", "CHANGELOG.md"))}
        <div class="evidence-layout">
          <article class="evidence-paper">
            <div id="changelog-md" class="md-body">${renderMarkdown(state.portal.changelog_md)}</div>
          </article>
          ${evidenceContents("revision-toc-list", "Jump to version")}
        </div>
      </div>`;
    const toc = root.querySelector("#revision-toc-list");
    prepareEvidenceArticle(root.querySelector("#changelog-md"), toc);
    // Keep the full summary in the article. The index needs just version and date.
    toc.querySelectorAll("[data-toc-id]").forEach((link) => {
      const heading = document.getElementById(link.getAttribute("data-toc-id"));
      if (heading?.tagName !== "H2") {
        link.remove();
        return;
      }
      const match = link.textContent.match(/^\[([^\]]+)\](?:\s*[-–—]\s*(\d{4}-\d{2}-\d{2}))?/);
      if (!match) return;
      link.title = link.textContent;
      link.textContent = match[1];
      if (match[2]) {
        const stamp = document.createElement("time");
        stamp.dateTime = stamp.textContent = match[2];
        link.appendChild(stamp);
      }
    });
  }

  /* ---------- Quick Command Palette ---------- */
  function openCmdModal() {
    const modal = document.getElementById("cmd-modal");
    if (!state.portal) return;
    const input = document.getElementById("cmd-input");
    modal.classList.remove("hidden");
    document.querySelectorAll(".topbar, .app-root, .site-footer").forEach((el) => { el.inert = true; });
    input.value = "";
    state.cmdSelectedIndex = 0;
    renderCmdResults("");
    setTimeout(() => input.focus(), 10);
  }

  function closeCmdModal() {
    document.getElementById("cmd-modal").classList.add("hidden");
    document.querySelectorAll(".topbar, .app-root, .site-footer").forEach((el) => { el.inert = false; });
    document.getElementById("quick-search-btn").focus({ preventScroll: true });
  }

  function renderCmdResults(query) {
    const terms = searchTerms(query);
    const matches = state.portal.bugs
      .filter((b) => matchesQuery(b, terms))
      .slice(0, 14);

    const wrap = document.getElementById("cmd-results");
    if (matches.length === 0) {
      wrap.innerHTML = `<div style="padding:20px;text-align:center;color:var(--text-muted)">No matching findings</div>`;
      return;
    }

    if (state.cmdSelectedIndex >= matches.length) state.cmdSelectedIndex = 0;

    wrap.innerHTML = matches
      .map(
        (b, i) => `
        <a class="cmd-item ${i === state.cmdSelectedIndex ? "selected" : ""}" href="#/bug/${encodeURIComponent(b.id)}" data-cmd-idx="${i}">
          <div class="cmd-item-main">
            <div class="cmd-item-title"><strong>${escapeHtml(b.id)}</strong> — ${escapeHtml(b.brief?.title || b.title)}</div>
            <div class="cmd-item-sub">${escapeHtml(b.category_short)} · ${escapeHtml(b.model_tags.slice(0, 3).join(", "))}</div>
          </div>
            <span class="badge sev-${escapeHtml(b.severity)}">T${b.tier} ${escapeHtml(b.severity_label)}</span>
        </a>`
      )
      .join("");

    wrap.querySelector(".selected")?.scrollIntoView({ block: "nearest" });
    wrap.querySelectorAll(".cmd-item").forEach((el) => {
      el.addEventListener("click", closeCmdModal);
    });
  }

  /* ---------- Routing ---------- */
  function route() {
    if (!state.portal) return;
    const raw = window.location.hash || "#/";
    const path = raw.replace(/^#\/?/, "");
    window.scrollTo(0, 0);

    if (path.startsWith("bug/")) {
      const id = decodeURIComponent(path.slice(4).split("?")[0]);
      renderBugDetailView(id);
      document.title = `${id} · JOREK findings`;
    } else if (path === "publication-impact" || path.startsWith("publication-impact/")) {
      renderPublicationImpactView(path.split("/")[1]);
    } else if (path === "ledger" || path.startsWith("ledger?")) {
      renderLedgerView();
    } else if (path === "reports" || path.startsWith("reports/")) {
      const slug = path.includes("/") ? decodeURIComponent(path.split("/")[1]) : "";
      renderReportsView(slug);
    } else if (path === "changelog") {
      renderChangelogView();
    } else {
      const [page, query] = path.split("?");
      restoreRegister(query);
      renderExplorerView(page === "findings");
    }
  }

  /* ---------- Bootstrap ---------- */
  function initGlobalEvents() {
    // Theme toggle
    document.getElementById("theme-toggle").addEventListener("click", () => {
      const cur = document.documentElement.getAttribute("data-theme") || "light";
      const next = cur === "dark" ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", next);
      try {
        localStorage.setItem("jorek-debug-theme", next);
      } catch (_) {}
    });

    // Quick search trigger + keyboard shortcuts
    document.getElementById("quick-search-btn").addEventListener("click", openCmdModal);
    document.querySelector("[data-close-cmd]").addEventListener("click", closeCmdModal);

    const cmdInput = document.getElementById("cmd-input");
    cmdInput.addEventListener("input", (e) => {
      state.cmdSelectedIndex = 0;
      renderCmdResults(e.target.value);
    });

    cmdInput.addEventListener("keydown", (e) => {
      const items = document.querySelectorAll("#cmd-results .cmd-item");
      if (e.key === "ArrowDown" && items.length) {
        e.preventDefault();
        state.cmdSelectedIndex = (state.cmdSelectedIndex + 1) % items.length;
        renderCmdResults(cmdInput.value);
      } else if (e.key === "ArrowUp" && items.length) {
        e.preventDefault();
        state.cmdSelectedIndex = (state.cmdSelectedIndex - 1 + items.length) % items.length;
        renderCmdResults(cmdInput.value);
      } else if (e.key === "Enter" && items.length) {
        e.preventDefault();
        const active = items[state.cmdSelectedIndex];
        if (active) {
          closeCmdModal();
          window.location.hash = active.getAttribute("href");
        }
      }
    });

    window.addEventListener("keydown", (e) => {
      const modalOpen = !document.getElementById("cmd-modal").classList.contains("hidden");
      if (e.key === "Escape" && modalOpen) {
        closeCmdModal();
        return;
      }
      if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "k") {
        e.preventDefault();
        modalOpen ? closeCmdModal() : openCmdModal();
        return;
      }
      if (
        e.key === "/" &&
        !modalOpen &&
        !["INPUT", "TEXTAREA", "SELECT"].includes(document.activeElement.tagName)
      ) {
        e.preventDefault();
        openCmdModal();
      }
    });

    window.addEventListener("hashchange", route);
  }

  async function main() {
    const dataUrl = document.currentScript?.dataset.portal || "data/portal.json";
    let stage = "load the assessment data";
    try {
      const resp = await fetch(dataUrl, { cache: "no-cache" });
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      const portal = await resp.json();
      if (!portal?.meta?.status_groups || !Array.isArray(portal.bugs)) {
        throw new Error("The assessment data is incompatible with this dashboard version.");
      }
      stage = "display the assessment";
      state.portal = portal;
      initGlobalEvents();
      state.portal.bugs.forEach((b) => {
        b.refs = threadRefs(b);
        b.search_blob = [
          ...b.refs,
          b.upstream?.summary,
          ...Object.keys(b.upstream?.links || {}),
          b.branch,
          b.id,
          b.title,
          b.category_label,
          `t${b.tier}`,
          b.severity_label,
          b.status_label,
          (b.model_tags || []).join(" "),
          (b.source_paths || []).join(" "),
          b.affected_md,
          b.impact_md,
          b.trigger_md,
          b.trigger_full_md,
          ...Object.values(b.brief || {}),
          b.body_md,
        ]
          .join(" ")
          .toLowerCase();
        state.bugsById.set(b.id, b);
      });

      const meta = state.portal.meta;
      document.getElementById("footer-meta").textContent =
        `${meta.baseline_short} · ${meta.total_bugs} findings · ${meta.math_passed}/${meta.math_total} standalone checks passed · Built ${meta.generated_at}`;

      route();
    } catch (err) {
      document.getElementById("app-root").innerHTML = `
        <div class="single-page-card">
          <h2>Unable to ${stage}</h2>
          <p><code>${escapeHtml(err.message)}</code></p>
          ${location.protocol === "file:"
            ? "<p>Serve <code>_site/</code> over HTTP to preview the dashboard locally.</p>"
            : '<button type="button" class="btn" id="retry-dashboard">Reload dashboard</button>'}
        </div>`;
      document.getElementById("retry-dashboard")?.addEventListener("click", () => {
        const url = new URL(location.href);
        url.searchParams.set("refresh", Date.now());
        location.replace(url);
      });
    }
  }

  main();
})();
