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
      tier: "all",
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
    all: "All Statuses",
    tracked_fix: "PR / Branched Fixes",
    proposed: "All proposed patches",
    noted: "Discussion / docs only",
  };

  function filterLabel(key) {
    return groupLabels[key] || state.portal.meta.status_labels[key];
  }

  function matchesStatus(bug, filter) {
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

    let list = state.portal.bugs.filter((b) => {
      if (f.category !== "all" && b.category !== f.category) return false;
      if (f.severity !== "all" && b.severity !== f.severity) return false;
      if (!matchesStatus(b, f.status)) return false;
      if (f.tier !== "all" && String(b.tier) !== f.tier) return false;
      if (f.model !== "all" && !b.model_tags.includes(f.model)) return false;
      return matchesQuery(b, qTerms);
    });

    const { col, dir } = state.sort;
    if (col !== "default") {
      const mul = dir === "asc" ? 1 : -1;
      list = list.slice().sort((a, b) => {
        if (col === "id") return a.id.localeCompare(b.id) * mul;
        if (col === "severity") {
          return ((a.severity_rank - b.severity_rank) || (a.tier - b.tier) || a.id.localeCompare(b.id)) * mul;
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
      f.tier !== "all" ||
      f.model !== "all"
    );
  }

  function resetFilters() {
    state.filters = { q: "", category: "all", severity: "all", status: "all", tier: "all", model: "all" };
    state.sort = { col: "default", dir: "asc" };
  }

  function exportFilteredCsv() {
    const rows = getFilteredBugs();
    const header = ["ID", "Title", "Severity", "Tier", "Status", "Category", "Models", "GitHub URL",
      "Upstream thread", "Coverage", "Evidence", "Branch"];
    const csvCell = (v) => `"${String(v ?? "").replace(/"/g, '""')}"`;
    const lines = [
      header.map(csvCell).join(","),
      ...rows.map((b) =>
        [b.id, b.title, b.severity_label, `T${b.tier}`, b.status_label, b.category_label, b.model_tags.join("; "), b.github_doc_url,
         b.pr || b.issue, b.upstream?.summary, Object.values(b.upstream?.links || {}).join(" "), b.branch]
          .map(csvCell)
          .join(",")
      ),
    ];
    const blob = new Blob([lines.join("\n")], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `jorek-debug-bugs-${state.portal.meta.baseline_short}.csv`;
    a.click();
    URL.revokeObjectURL(url);
  }

  /* ---------- Views ---------- */
  function setActiveNav(navId) {
    document.querySelectorAll(".nav-link[data-nav]").forEach((el) => {
      el.classList.toggle("active", el.getAttribute("data-nav") === navId);
    });
  }

  function publicationReport() {
    return (state.portal.reports || []).find((r) => r.slug === "publication_impact_report");
  }

  function renderExplorerView() {
    setActiveNav("explorer");
    const root = document.getElementById("app-root");
    const meta = state.portal.meta;
    const filtered = getFilteredBugs();
    const critCount = meta.severity_counts.critical || 0;
    const sevCount = meta.severity_counts.severe || 0;
    const highCount = meta.severity_counts.high || 0;
    const openCount = meta.status_counts.open || 0;
    const countStatus = (key) => state.portal.bugs.filter((b) => matchesStatus(b, key)).length;
    const prBranchCount = countStatus("tracked_fix");
    const fixedCount = meta.status_counts.fixed_in_develop || 0;
    const statusOptions = [
      "all", "open", "tracked_fix", "proposed", ...meta.status_groups.proposed,
      "noted", ...meta.status_groups.noted, "branched", "fixed_in_develop",
    ];
    const mergedPrNums = state.portal.bugs
      .filter((b) => b.status === "fixed_in_develop" && b.pr)
      .map((b) => `#${b.pr.split("/").pop()}`);
    const fixedSub = `Archived in fixed/${mergedPrNums.length ? ` (PR ${mergedPrNums.join(", ")})` : ""}`;
    const mathSub =
      meta.math_passed === meta.math_total
        ? "All checks passing ✓"
        : `${meta.math_passed} of ${meta.math_total} checks passing`;

    const f = state.filters;

    root.innerHTML = `
      <section class="hero-header">
        <div>
          <h1>JOREK numerical bug reports</h1>
          <p class="hero-subtitle">
            Equations, test cases and proposed corrections for
            <code>${escapeHtml(meta.jorek_upstream_repo)}</code> <code>${escapeHtml(meta.jorek_branch)}</code>
            (<code>${escapeHtml(meta.baseline_short)}</code>). T0 marks errors that silently change simulated physics in production runs.
          </p>
        </div>
        <div class="hero-actions">
          <button type="button" class="btn" id="export-csv-btn">Export CSV (${filtered.length})</button>
          <a href="#/publication-impact" class="btn">Publication Impact</a>
          <a href="#/ledger" class="btn">Verification Ledger (${meta.math_passed}/${meta.math_total})</a>
        </div>
      </section>

      <section class="kpi-grid" aria-label="Audit summary metrics">
        <button type="button" class="kpi-card ${!hasActiveFilters() ? "active-kpi" : ""}" data-kpi="all">
          <div class="kpi-label">Total Tracked</div>
          <div class="kpi-value">${meta.total_bugs}</div>
          <div class="kpi-sub">${openCount} Open · ${prBranchCount} PR/Branched · ${fixedCount} Merged</div>
        </button>
        <button type="button" class="kpi-card kpi-critical ${f.severity === "critical" ? "active-kpi" : ""}" data-kpi="critical">
          <div class="kpi-label">T0 Critical</div>
          <div class="kpi-value">${critCount}</div>
          <div class="kpi-sub">Silent changes to simulated physics</div>
        </button>
        <button type="button" class="kpi-card kpi-severe ${f.severity === "severe" ? "active-kpi" : ""}" data-kpi="severe">
          <div class="kpi-label">T1 Severe</div>
          <div class="kpi-value">${sevCount}</div>
          <div class="kpi-sub">Run failures and major model errors</div>
        </button>
        <button type="button" class="kpi-card kpi-high ${f.severity === "high" ? "active-kpi" : ""}" data-kpi="high">
          <div class="kpi-label">T2 High</div>
          <div class="kpi-value">${highCount}</div>
          <div class="kpi-sub">Scoped physics, grids &amp; solvers</div>
        </button>
        <button type="button" class="kpi-card kpi-pr ${f.status === "tracked_fix" ? "active-kpi" : ""}" data-kpi="tracked_fix">
          <div class="kpi-label">${groupLabels.tracked_fix}</div>
          <div class="kpi-value">${prBranchCount}</div>
          <div class="kpi-sub">
            ${countStatus("proposed")} proposed · ${countStatus("branched")} branched<br>
            ${countStatus("noted")} mentioned only
          </div>
        </button>
        <button type="button" class="kpi-card kpi-fixed ${f.status === "fixed_in_develop" ? "active-kpi" : ""}" data-kpi="fixed">
          <div class="kpi-label">Merged Upstream</div>
          <div class="kpi-value">${fixedCount}</div>
          <div class="kpi-sub">${escapeHtml(fixedSub)}</div>
        </button>
        <a href="#/ledger" class="kpi-card kpi-math" style="text-decoration:none">
          <div class="kpi-label">Numerical checks</div>
          <div class="kpi-value">${meta.math_passed}/${meta.math_total}</div>
          <div class="kpi-sub">${escapeHtml(mathSub)}</div>
        </a>
      </section>

      <section class="cat-pills" aria-label="Filter by category">
        <button type="button" class="cat-pill ${f.category === "all" ? "active" : ""}" data-cat="all">
          All Categories <span class="pill-count">${meta.total_bugs}</span>
        </button>
        ${state.portal.categories
          .map(
            (c) => `
          <button type="button" class="cat-pill ${f.category === c.id ? "active" : ""}" data-cat="${escapeHtml(c.id)}" title="${escapeHtml(c.description)}">
            ${escapeHtml(c.short)} <span class="pill-count">${c.count}</span>
          </button>`
          )
          .join("")}
      </section>

      <section class="filter-panel">
        <div class="filter-row">
          <div class="search-box">
            <svg viewBox="0 0 24 24" width="15" height="15" fill="none" stroke="currentColor" stroke-width="2">
              <circle cx="11" cy="11" r="7"></circle>
              <path d="M20 20l-3.5-3.5"></path>
            </svg>
            <input id="filter-search" type="search" value="${escapeHtml(f.q)}" placeholder="Search by bug ID, PR or issue #, file, model…" autocomplete="off">
          </div>

          <select id="filter-severity" class="filter-select" aria-label="Filter by severity">
            <option value="all" ${f.severity === "all" ? "selected" : ""}>All Priorities</option>
            <option value="critical" ${f.severity === "critical" ? "selected" : ""}>T0 Critical (${meta.severity_counts.critical || 0})</option>
            <option value="severe" ${f.severity === "severe" ? "selected" : ""}>T1 Severe (${meta.severity_counts.severe || 0})</option>
            <option value="high" ${f.severity === "high" ? "selected" : ""}>T2 High (${meta.severity_counts.high || 0})</option>
            <option value="medium" ${f.severity === "medium" ? "selected" : ""}>T3 Medium (${meta.severity_counts.medium || 0})</option>
            <option value="low" ${f.severity === "low" ? "selected" : ""}>T4 Low (${meta.severity_counts.low || 0})</option>
          </select>

          <select id="filter-status" class="filter-select" aria-label="Filter by status">
            ${statusOptions.map((key) => `
              <option value="${key}" ${f.status === key ? "selected" : ""}>${escapeHtml(filterLabel(key))}</option>`
            ).join("")}
          </select>

          <select id="filter-model" class="filter-select" aria-label="Filter by JOREK model or subsystem">
            <option value="all" ${f.model === "all" ? "selected" : ""}>All Models / Subsystems</option>
            ${state.portal.models
              .map(
                (m) =>
                  `<option value="${escapeHtml(m.name)}" ${f.model === m.name ? "selected" : ""}>${escapeHtml(m.name)} (${m.count})</option>`
              )
              .join("")}
          </select>

          <select id="filter-tier" class="filter-select" aria-label="Filter by tier">
            <option value="all" ${f.tier === "all" ? "selected" : ""}>All Tiers (T0–T4)</option>
            <option value="0" ${f.tier === "0" ? "selected" : ""}>T0 — Critical (${meta.tier_counts["0"] || 0})</option>
            <option value="1" ${f.tier === "1" ? "selected" : ""}>T1 — Severe (${meta.tier_counts["1"] || 0})</option>
            <option value="2" ${f.tier === "2" ? "selected" : ""}>T2 — High (${meta.tier_counts["2"] || 0})</option>
            <option value="3" ${f.tier === "3" ? "selected" : ""}>T3 — Medium (${meta.tier_counts["3"] || 0})</option>
            <option value="4" ${f.tier === "4" ? "selected" : ""}>T4 — Low (${meta.tier_counts["4"] || 0})</option>
          </select>

          <button type="button" class="btn" id="reset-filters-btn" ${hasActiveFilters() ? "" : "disabled"}>Reset</button>
        </div>

        <div class="filter-meta">
          <div>Showing <strong>${filtered.length}</strong> of <strong>${meta.total_bugs}</strong> bug records</div>
          <div class="active-filters-wrap" id="active-filter-chips"></div>
        </div>
      </section>

      <section class="table-card">
        <div class="table-scroll">
          ${renderBugTableHtml(filtered)}
        </div>
      </section>
    `;

    bindExplorerEvents(root);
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

  function renderBugTableHtml(list) {
    if (list.length === 0) {
      return `
        <div class="empty-state">
          <p><strong>No bug records match the current filters.</strong></p>
          <button type="button" class="btn" id="empty-reset-btn">Clear all filters</button>
        </div>`;
    }

    const sortArrow = (col) => {
      if (state.sort.col !== col) return '<span class="sort-ind">⇅</span>';
      return `<span class="sort-ind">${state.sort.dir === "asc" ? "↑" : "↓"}</span>`;
    };

    const rowsHtml = list
      .map((b) => {
        const isFixed = b.status === "fixed_in_develop";
        const struck = isFixed ? "struck" : "";
        const modelTagsHtml = b.model_tags
          .slice(0, 4)
          .map((t) => `<span class="model-tag">${escapeHtml(t)}</span>`)
          .join("");
        const extraModels =
          b.model_tags.length > 4
            ? `<span class="model-tag">+${b.model_tags.length - 4}</span>`
            : "";

        return `
          <tr class="${isFixed ? "is-fixed" : ""}" data-bug-id="${escapeHtml(b.id)}">
            <td>
              <a class="bug-id-link ${struck}" href="#/bug/${encodeURIComponent(b.id)}">${escapeHtml(b.id)}</a>
              ${b.verification ? `<div class="proof-dot" title="Verified by verify_all_derivations.py">✓ Check</div>` : ""}
            </td>
            <td class="bug-title-cell">
              <div class="bug-title-main ${struck}">${renderInline(b.title)}</div>
              <div class="bug-cat-sub">
                <span>${escapeHtml(b.category_short)}</span>
                ${modelTagsHtml}${extraModels}
              </div>
            </td>
            <td>
              <span class="badge sev-${escapeHtml(b.severity)}">T${b.tier} ${escapeHtml(b.severity_label)}</span>
            </td>
            <td>
              <span class="badge st-${escapeHtml(b.status)}">${escapeHtml(b.status_label)}</span>
              ${threadLink(b)}
            </td>
            <td class="trigger-cell">${renderInline(b.trigger_md)}</td>
            <td class="impact-cell">${renderInline(b.impact_md)}</td>
          </tr>`;
      })
      .join("");

    return `
      <table class="bug-table">
        <thead>
          <tr>
            <th class="sortable ${state.sort.col === "id" ? "sort-active" : ""}" data-sort="id">Bug ID ${sortArrow("id")}</th>
            <th class="sortable ${state.sort.col === "category" ? "sort-active" : ""}" data-sort="category">Summary &amp; Models ${sortArrow("category")}</th>
            <th class="sortable ${state.sort.col === "severity" ? "sort-active" : ""}" data-sort="severity">Severity ${sortArrow("severity")}</th>
            <th class="sortable ${state.sort.col === "status" ? "sort-active" : ""}" data-sort="status">Status ${sortArrow("status")}</th>
            <th>Key Trigger</th>
            <th>Quantitative Impact</th>
          </tr>
        </thead>
        <tbody>${rowsHtml}</tbody>
      </table>`;
  }

  function bindExplorerEvents(root) {
    // KPI click shortcuts
    root.querySelectorAll(".kpi-card[data-kpi]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const mode = btn.getAttribute("data-kpi");
        resetFilters();
        if (mode === "critical") state.filters.severity = "critical";
        else if (mode === "severe") state.filters.severity = "severe";
        else if (mode === "high") state.filters.severity = "high";
        else if (mode === "tracked_fix") state.filters.status = "tracked_fix";
        else if (mode === "fixed") state.filters.status = "fixed_in_develop";
        renderExplorerView();
      });
    });

    // Category pills
    root.querySelectorAll(".cat-pill[data-cat]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.filters.category = btn.getAttribute("data-cat");
        renderExplorerView();
      });
    });

    // Search input (debounced slight delay while keeping cursor focus)
    const searchEl = root.querySelector("#filter-search");
    if (searchEl) {
      let timer = null;
      searchEl.addEventListener("input", (e) => {
        state.filters.q = e.target.value;
        clearTimeout(timer);
        timer = setTimeout(() => {
          const tableWrap = root.querySelector(".table-scroll");
          const filtered = getFilteredBugs();
          if (tableWrap) {
            tableWrap.innerHTML = renderBugTableHtml(filtered);
            bindTableRowEvents(root);
          }
          const countEl = root.querySelector(".filter-meta strong");
          if (countEl) countEl.textContent = String(filtered.length);
          const csvBtn = root.querySelector("#export-csv-btn");
          if (csvBtn) csvBtn.textContent = `Export CSV (${filtered.length})`;
          const resetBtn = root.querySelector("#reset-filters-btn");
          if (resetBtn) resetBtn.disabled = !hasActiveFilters();
          renderActiveChips(root);
        }, 80);
      });
    }

    // Dropdown selects
    const bindSelect = (id, key) => {
      const el = root.querySelector(id);
      if (el) {
        el.addEventListener("change", (e) => {
          state.filters[key] = e.target.value;
          renderExplorerView();
        });
      }
    };
    bindSelect("#filter-severity", "severity");
    bindSelect("#filter-status", "status");
    bindSelect("#filter-model", "model");
    bindSelect("#filter-tier", "tier");

    const resetBtn = root.querySelector("#reset-filters-btn");
    if (resetBtn) {
      resetBtn.addEventListener("click", () => {
        resetFilters();
        renderExplorerView();
      });
    }

    const csvBtn = root.querySelector("#export-csv-btn");
    if (csvBtn) csvBtn.addEventListener("click", exportFilteredCsv);

    renderActiveChips(root);
    bindTableRowEvents(root);
  }

  function renderActiveChips(root) {
    const wrap = root.querySelector("#active-filter-chips");
    if (!wrap) return;
    const chips = [];
    const f = state.filters;
    if (f.category !== "all") {
      const cat = state.portal.categories.find((c) => c.id === f.category);
      chips.push({ key: "category", label: `Category: ${cat ? cat.short : f.category}` });
    }
    if (f.severity !== "all") chips.push({ key: "severity", label: `Severity: ${f.severity}` });
    if (f.status !== "all") chips.push({ key: "status", label: `Status: ${filterLabel(f.status)}` });
    if (f.model !== "all") chips.push({ key: "model", label: `Model: ${f.model}` });
    if (f.tier !== "all") chips.push({ key: "tier", label: `Tier ${f.tier}` });
    if (f.q.trim()) chips.push({ key: "q", label: `Search: "${f.q.trim()}"` });

    wrap.innerHTML = chips
      .map(
        (c) =>
          `<span class="filter-chip">${escapeHtml(c.label)} <button type="button" data-clear-chip="${c.key}" aria-label="Clear filter">&times;</button></span>`
      )
      .join("");

    wrap.querySelectorAll("button[data-clear-chip]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const k = btn.getAttribute("data-clear-chip");
        state.filters[k] = k === "q" ? "" : "all";
        renderExplorerView();
      });
    });
  }

  function bindTableRowEvents(root) {
    root.querySelectorAll("tbody tr[data-bug-id]").forEach((tr) => {
      tr.addEventListener("click", (e) => {
        if (e.target.closest("a")) return;
        const id = tr.getAttribute("data-bug-id");
        window.location.hash = `#/bug/${encodeURIComponent(id)}`;
      });
    });

    root.querySelectorAll("th.sortable[data-sort]").forEach((th) => {
      th.addEventListener("click", () => {
        const col = th.getAttribute("data-sort");
        if (state.sort.col === col) {
          state.sort.dir = state.sort.dir === "asc" ? "desc" : "asc";
        } else {
          state.sort.col = col;
          state.sort.dir = "asc";
        }
        renderExplorerView();
      });
    });

    const emptyReset = root.querySelector("#empty-reset-btn");
    if (emptyReset) {
      emptyReset.addEventListener("click", () => {
        resetFilters();
        renderExplorerView();
      });
    }
  }

  /* ---------- Bug Detail View ---------- */
  function renderBugDetailView(bugId) {
    setActiveNav("explorer");
    const bug = state.bugsById.get(bugId);
    const root = document.getElementById("app-root");

    if (!bug) {
      root.innerHTML = `
        <div class="single-page-card">
          <h2>Bug record not found: <code>${escapeHtml(bugId)}</code></h2>
          <p>Return to the <a href="#/">Bug Explorer</a> to browse all ${state.portal.meta.total_bugs} verified records.</p>
        </div>`;
      return;
    }

    // Prev / Next navigation within current filtered list (or full list)
    let navList = getFilteredBugs();
    if (!navList.some((b) => b.id === bug.id)) navList = state.portal.bugs;
    const idx = navList.findIndex((b) => b.id === bug.id);
    const prevBug = idx > 0 ? navList[idx - 1] : null;
    const nextBug = idx >= 0 && idx < navList.length - 1 ? navList[idx + 1] : null;

    // Build sidebar HTML grouped by category
    const sidebarHtml = buildSidebarHtml(bug.id);

    const extraBadges = [threadLink(bug)];
    if (bug.branch) {
      extraBadges.push(
        `<span class="badge st-branched" style="font-family:var(--font-mono)">branch: ${escapeHtml(bug.branch)}</span>`
      );
    }
    if (bug.merge_sha) {
      extraBadges.push(
        `<a class="badge st-fixed_in_develop" href="https://github.com/iterorganization/JOREK/commit/${escapeHtml(bug.merge_sha)}" target="_blank" rel="noopener">merged ${escapeHtml(bug.merge_sha.slice(0, 9))} ↗</a>`
      );
    }

    // Verification banner
    const proofBannerHtml = bug.verification
      ? `
        <div class="proof-banner">
          <div class="proof-banner-icon" aria-hidden="true">
            <svg viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="currentColor" stroke-width="2.4">
              <path d="M20 6L9 17l-5-5"></path>
            </svg>
          </div>
          <div>
            <div class="proof-banner-title">Standalone check passed (<code>verify_all_derivations.py</code>)</div>
            <div class="proof-banner-detail">${escapeHtml(bug.verification.detail)}</div>
          </div>
        </div>`
      : "";

    // Structured metadata grid from the bug's header table
    const skipKeys = new Set(["bug id", "status", "severity"]);
    const displayRows = bug.meta_rows.filter((r) => !skipKeys.has(r.key.toLowerCase()));
    const metaGridHtml = displayRows
      .map((r) => {
        const isWide =
          r.key.toLowerCase().includes("file") ||
          r.key.toLowerCase().includes("trigger");
        return `
          <div class="${isWide ? "meta-item-full" : ""}">
            <div class="meta-item-label">${escapeHtml(r.key)}</div>
            <div class="meta-item-val">${renderInline(r.value_md)}</div>
          </div>`;
      })
      .join("");

    root.innerHTML = `
      <div class="reader-layout">
        <aside class="reader-sidebar" aria-label="Bug list navigation">
          <input id="sidebar-filter" class="sidebar-search" type="search" value="${escapeHtml(state.sidebarQuery)}" placeholder="Filter sidebar bugs…">
          <div id="sidebar-groups">${sidebarHtml}</div>
        </aside>

        <article class="reader-article">
          <div class="breadcrumb-bar">
            <div class="breadcrumb-links">
              <a href="#/">Bug Explorer</a>
              <span>/</span>
              <a href="#/" data-jump-cat="${escapeHtml(bug.category)}">${escapeHtml(bug.category_short)}</a>
              <span>/</span>
              <strong>${escapeHtml(bug.id)}</strong>
            </div>
            <div class="reader-nav-btns">
              ${prevBug ? `<a class="btn" href="#/bug/${encodeURIComponent(prevBug.id)}" title="${escapeHtml(prevBug.title)}">← ${escapeHtml(prevBug.id)}</a>` : ""}
              ${nextBug ? `<a class="btn" href="#/bug/${encodeURIComponent(nextBug.id)}" title="${escapeHtml(nextBug.title)}">${escapeHtml(nextBug.id)} →</a>` : ""}
              <button type="button" class="btn" id="copy-link-btn" title="Copy permanent link">Copy Link</button>
              <a class="btn" href="${escapeHtml(bug.github_doc_url)}" target="_blank" rel="noopener">Markdown ↗</a>
            </div>
          </div>

          <h1 class="bug-hero-title">
            <span class="bug-id-prefix">${escapeHtml(bug.id)}</span>${renderInline(bug.title)}
          </h1>

          <div class="badge-strip">
            <span class="badge sev-${escapeHtml(bug.severity)}">T${bug.tier} · ${escapeHtml(bug.severity_label)}</span>
            <span class="badge st-${escapeHtml(bug.status)}">${escapeHtml(bug.status_label)}</span>
            ${bug.model_tags.map((t) => `<span class="model-tag">${escapeHtml(t)}</span>`).join("")}
            ${extraBadges.join("")}
          </div>

          ${upstreamNote(bug)}
          ${displayRows.length ? `<div class="meta-grid">${metaGridHtml}</div>` : ""}

          ${proofBannerHtml}

          <div id="bug-md-body" class="md-body">${renderMarkdown(bug.body_md)}</div>
        </article>

        <aside class="reader-toc" aria-label="On this page">
          <div class="toc-heading">On This Page</div>
          <nav id="toc-list"></nav>
        </aside>
      </div>
    `;

    const mdBody = root.querySelector("#bug-md-body");
    enhanceMarkdownContainer(mdBody);
    buildToc(mdBody, root.querySelector("#toc-list"));

    // Wire sidebar filter
    const sbInput = root.querySelector("#sidebar-filter");
    if (sbInput) {
      sbInput.addEventListener("input", (e) => {
        state.sidebarQuery = e.target.value;
        root.querySelector("#sidebar-groups").innerHTML = buildSidebarHtml(bug.id);
      });
    }

    // Wire category breadcrumb click
    const catLink = root.querySelector("[data-jump-cat]");
    if (catLink) {
      catLink.addEventListener("click", (e) => {
        e.preventDefault();
        resetFilters();
        state.filters.category = catLink.getAttribute("data-jump-cat");
        window.location.hash = "#/";
      });
    }

    // Wire copy link button
    const copyLink = root.querySelector("#copy-link-btn");
    if (copyLink) {
      copyLink.addEventListener("click", () => {
        navigator.clipboard.writeText(window.location.href).then(() => {
          copyLink.textContent = "Copied ✓";
          setTimeout(() => (copyLink.textContent = "Copy Link"), 1500);
        });
      });
    }

    // Scroll active sidebar item smoothly into view inside sidebar
    const activeSb = root.querySelector(".sidebar-item.active");
    if (activeSb) activeSb.scrollIntoView({ block: "nearest" });
  }

  function buildSidebarHtml(activeId) {
    const q = state.sidebarQuery.trim().toLowerCase();
    return state.portal.categories
      .map((cat) => {
        const items = state.portal.bugs.filter(
          (b) =>
            b.category === cat.id &&
            (!q || b.id.toLowerCase().includes(q) || b.title.toLowerCase().includes(q))
        );
        if (items.length === 0) return "";
        return `
          <div class="sidebar-group-title">${escapeHtml(cat.short)} (${items.length})</div>
          ${items
            .map(
              (b) => `
            <a class="sidebar-item ${b.id === activeId ? "active" : ""}" href="#/bug/${encodeURIComponent(b.id)}" title="${escapeHtml(b.title)}">
              <span>${escapeHtml(b.id)}</span>
              <span class="sid-dot sev-${escapeHtml(b.severity)}" title="${escapeHtml(b.severity_label)}"></span>
            </a>`
            )
            .join("")}
        `;
      })
      .join("");
  }

  function buildToc(mdBody, tocEl) {
    if (!tocEl) return;
    const headings = Array.from(mdBody.querySelectorAll("h2, h3"));
    if (headings.length === 0) {
      tocEl.innerHTML = `<div style="color:var(--text-muted)">No sections</div>`;
      return;
    }
    tocEl.innerHTML = headings
      .map(
        (h) =>
          `<a class="toc-link ${h.tagName === "H3" ? "toc-h3" : ""}" href="#${escapeHtml(h.id)}" data-toc-id="${escapeHtml(h.id)}">${escapeHtml(h.textContent)}</a>`
      )
      .join("");

    tocEl.querySelectorAll("a[data-toc-id]").forEach((a) => {
      a.addEventListener("click", (e) => {
        e.preventDefault();
        const target = document.getElementById(a.getAttribute("data-toc-id"));
        if (target) target.scrollIntoView({ behavior: "smooth", block: "start" });
      });
    });
  }

  /* ---------- Verification Ledger View ---------- */
  function renderLedgerView() {
    setActiveNav("ledger");
    const root = document.getElementById("app-root");
    const meta = state.portal.meta;
    const checksHtml = state.portal.math_checks
      .map(
        (c) => `
        <tr>
          <td><a class="bug-id-link" href="#/bug/${encodeURIComponent(c.id)}">${escapeHtml(c.id)}</a></td>
          <td><span class="badge st-fixed_in_develop">${c.passed ? "PASS ✓" : "FAIL"}</span></td>
          <td style="font-family:var(--font-mono);font-size:12.5px">${escapeHtml(c.detail)}</td>
        </tr>`
      )
      .join("");

    root.innerHTML = `
      <div class="single-page-card">
        <div class="breadcrumb-bar">
          <div class="breadcrumb-links"><a href="#/">Bug Explorer</a> <span>/</span> <strong>Verification Ledger</strong></div>
          <a class="btn" href="${escapeHtml(meta.repo_url)}/blob/main/verification/verify_all_derivations.py" target="_blank" rel="noopener">verify_all_derivations.py ↗</a>
        </div>
        <div id="ledger-md" class="md-body">${renderMarkdown(state.portal.ledger_md)}</div>
        <hr style="border:none;border-top:1px solid var(--border);margin:28px 0">
        <h2 style="margin:0 0 8px;font-size:20px">Analytical and numerical checks (${meta.math_passed}/${meta.math_total} Passing)</h2>
        <p style="color:var(--text-secondary);margin:0 0 16px;font-size:14px">
          The site build runs each check using <code>python3 verification/verify_all_derivations.py</code> (stdlib-only). Click any Bug ID to read its full derivation.
        </p>
        <div class="table-card">
          <div class="table-scroll">
            <table class="bug-table">
              <thead>
                <tr>
                  <th>Bug ID</th>
                  <th>Result</th>
                  <th>Verified Quantitative Check</th>
                </tr>
              </thead>
              <tbody>${checksHtml}</tbody>
            </table>
          </div>
        </div>
      </div>
    `;
    enhanceMarkdownContainer(root.querySelector("#ledger-md"));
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
      root.innerHTML = `
        <div class="single-page-card">
          <h2>Publication Impact report not available</h2>
          <p>Return to the <a href="#/">Bug Explorer</a>.</p>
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
    root.innerHTML = `
      <div class="impact-layout">
        <article class="reader-article">
          <div class="breadcrumb-bar">
            <nav class="publication-nav" aria-label="Article and supplementary material">
              ${sections.map(([key, title]) => `
                <a href="#/publication-impact${key ? "/" + key : ""}"
                  ${key === section ? 'aria-current="page"' : ""}>${title}</a>
              `).join("")}
              <a href="reports/publication_assessments.html" target="_blank" rel="noopener">Evidence by study</a>
              <a href="reports/jorek-publication-impact.pdf" target="_blank" rel="noopener">Article (PDF)</a>
              <a href="reports/publication_bibliography.csv" download>Bibliography (CSV)</a>
            </nav>
            <a href="${escapeHtml(active.github_url)}" target="_blank" rel="noopener">Markdown ↗</a>
          </div>
          <div id="impact-md" class="md-body">${renderMarkdown(active.body_md)}</div>
        </article>

        <aside class="reader-toc" aria-label="On this page">
          <div class="toc-heading">On This Page</div>
          <nav id="impact-toc-list"></nav>
        </aside>
      </div>
    `;

    const mdEl = root.querySelector("#impact-md");
    if (!mdEl) return;
    enhanceMarkdownContainer(mdEl);
    if (section === "figures") showFigureHighlights(mdEl, active.highlights);
    buildToc(mdEl, root.querySelector("#impact-toc-list"));
    if (!section) {
      // Link each mechanism to the papers that could test this correction.
      mdEl.querySelectorAll('h3 a[href^="#/bug/"]').forEach((a) => {
        const bug = a.getAttribute("href").slice("#/bug/".length);
        const count = report.summary.testable_by_bug[bug];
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
    const reports = (state.portal.reports || []).filter(
      (r) => r.slug !== "publication_impact_report"
    );
    const active = reports.find((r) => r.slug === slug) || reports[0];

    root.innerHTML = `
      <section class="hero-header">
        <div>
          <h1>Companion Audit Reports</h1>
          <p class="hero-subtitle">Read the code reviews and numerical refactoring notes. The <a href="#/publication-impact">Publication Impact</a> article examines how numerical errors could affect predictions in fusion plasma research.</p>
        </div>
      </section>

      <section class="report-cards-grid">
        ${reports
          .map(
            (r) => `
          <a class="report-card ${active && r.slug === active.slug ? "active" : ""}" href="#/reports/${encodeURIComponent(r.slug)}">
            <h3>${escapeHtml(r.title)}</h3>
            <p>${escapeHtml(r.description)}</p>
          </a>`
          )
          .join("")}
      </section>

      ${
        active
          ? `
        <article class="single-page-card" style="max-width:1160px">
          <div class="breadcrumb-bar">
            <div class="breadcrumb-links"><a href="#/reports">Audit Reports</a> <span>/</span> <strong>${escapeHtml(active.title)}</strong></div>
            <a class="btn" href="${escapeHtml(active.github_url)}" target="_blank" rel="noopener">Markdown ↗</a>
          </div>
          <div id="report-md" class="md-body">${renderMarkdown(active.body_md)}</div>
        </article>`
          : ""
      }
    `;

    const mdEl = root.querySelector("#report-md");
    if (mdEl) enhanceMarkdownContainer(mdEl);
  }

  /* ---------- Changelog View ---------- */
  function renderChangelogView() {
    setActiveNav("changelog");
    const root = document.getElementById("app-root");
    root.innerHTML = `
      <article class="single-page-card">
        <div class="breadcrumb-bar">
          <div class="breadcrumb-links"><a href="#/">Bug Explorer</a> <span>/</span> <strong>Changelog</strong></div>
          <a class="btn" href="${escapeHtml(state.portal.meta.repo_url)}/blob/main/CHANGELOG.md" target="_blank" rel="noopener">CHANGELOG.md ↗</a>
        </div>
        <div id="changelog-md" class="md-body">${renderMarkdown(state.portal.changelog_md)}</div>
      </article>
    `;
    enhanceMarkdownContainer(root.querySelector("#changelog-md"));
  }

  /* ---------- Quick Command Palette ---------- */
  function openCmdModal() {
    const modal = document.getElementById("cmd-modal");
    const input = document.getElementById("cmd-input");
    modal.classList.remove("hidden");
    input.value = "";
    state.cmdSelectedIndex = 0;
    renderCmdResults("");
    setTimeout(() => input.focus(), 10);
  }

  function closeCmdModal() {
    document.getElementById("cmd-modal").classList.add("hidden");
  }

  function renderCmdResults(query) {
    const terms = searchTerms(query);
    const matches = state.portal.bugs
      .filter((b) => matchesQuery(b, terms))
      .slice(0, 14);

    const wrap = document.getElementById("cmd-results");
    if (matches.length === 0) {
      wrap.innerHTML = `<div style="padding:20px;text-align:center;color:var(--text-muted)">No matching bugs</div>`;
      return;
    }

    if (state.cmdSelectedIndex >= matches.length) state.cmdSelectedIndex = 0;

    wrap.innerHTML = matches
      .map(
        (b, i) => `
        <a class="cmd-item ${i === state.cmdSelectedIndex ? "selected" : ""}" href="#/bug/${encodeURIComponent(b.id)}" data-cmd-idx="${i}">
          <div class="cmd-item-main">
            <div class="cmd-item-title"><strong>${escapeHtml(b.id)}</strong> — ${escapeHtml(b.title)}</div>
            <div class="cmd-item-sub">${escapeHtml(b.category_short)} · ${escapeHtml(b.model_tags.slice(0, 3).join(", "))}</div>
          </div>
            <span class="badge sev-${escapeHtml(b.severity)}">T${b.tier} ${escapeHtml(b.severity_label)}</span>
        </a>`
      )
      .join("");

    wrap.querySelectorAll(".cmd-item").forEach((el) => {
      el.addEventListener("click", closeCmdModal);
    });
  }

  /* ---------- Routing ---------- */
  function restoreFilters(query) {
    resetFilters();
    const params = new URLSearchParams(query);
    const { meta, categories, models } = state.portal;
    const valid = {
      status: [...Object.keys(meta.status_labels), ...Object.keys(meta.status_groups)],
      severity: Object.keys(meta.severity_counts),
      tier: Object.keys(meta.tier_counts),
      category: categories.map((c) => c.id),
      model: models.map((m) => m.name),
    };
    for (const [key, allowed] of Object.entries(valid)) {
      if (allowed.includes(params.get(key))) state.filters[key] = params.get(key);
    }
    state.filters.q = params.get("q") || "";
    const sort = params.get("sort") || "";
    if (/^(severity|id|category|status)-(asc|desc)$/.test(sort)) {
      const [col, dir] = sort.split("-");
      state.sort = { col, dir };
    }
  }

  function route() {
    if (!state.portal) return;
    const raw = window.location.hash || "#/";
    const [path, query] = raw.replace(/^#\/?/, "").split("?");
    if (path === "findings" || (!path && query)) restoreFilters(query);
    window.scrollTo(0, 0);

    if (path.startsWith("bug/")) {
      const id = decodeURIComponent(path.slice(4).split("?")[0]);
      renderBugDetailView(id);
    } else if (path === "publication-impact" || path.startsWith("publication-impact/")) {
      renderPublicationImpactView(path.split("/")[1]);
    } else if (path === "ledger") {
      renderLedgerView();
    } else if (path === "reports" || path.startsWith("reports/")) {
      const slug = path.includes("/") ? decodeURIComponent(path.split("/")[1]) : "";
      renderReportsView(slug);
    } else if (path === "changelog") {
      renderChangelogView();
    } else {
      renderExplorerView();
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
    let stage = "load the bug reports";
    try {
      const resp = await fetch(dataUrl, { cache: "no-cache" });
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      const portal = await resp.json();
      if (!portal?.meta?.status_groups || !Array.isArray(portal.bugs)) {
        throw new Error("The bug data is incompatible with this dashboard version.");
      }
      stage = "display the bug reports";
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

      // Populate topbar baseline chip & footer
      const meta = state.portal.meta;
      const chip = document.getElementById("baseline-chip");
      chip.href = `https://github.com/${meta.jorek_upstream_repo}/commit/${meta.baseline_sha}`;
      document.getElementById("baseline-text").textContent = `JOREK @ ${meta.baseline_short}`;
      document.getElementById("footer-meta").textContent =
        `Baseline ${meta.baseline_short} (${meta.baseline_date}) · ${meta.total_bugs} bugs · ${meta.math_passed}/${meta.math_total} checks · Built ${meta.generated_at}`;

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
