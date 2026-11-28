/* Branch and node-pair comparison view with stay-in-tab inline mutation inspector */
(function (root) {
  "use strict";

  const Analysis = root.AncseqViewer.Analysis;
  const GeneticCode = root.AncseqViewer.GeneticCode;

  function esc(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function createCompareView(els) {
    const state = {
      dataset: null,
      ancId: null,
      descId: null,
      comparePickStep: 0,
      selectedNodeId: null,
      selectedSite: null,
      refSeqId: "",
      refMap: null,
      mapSiteOnTree: false,
      hasStructure: false,
      minProb: 0.20,
      minGapProb: 0.50,
      alphabet: "AA",
      filterType: "all",
      highConfOnly: false,
      sortCol: "site",
      sortAsc: true,
      lastComparison: null,
      lastFilteredRows: [],
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function populateSelectors() {
      if (!state.dataset || !els.ancSelect || !els.descSelect) return;
      const ds = state.dataset;
      const tipIds = Array.from(ds.extantSeqs.keys());

      const buildOptions = (selectedVal, placeholder) => {
        const ph = !selectedVal ? `<option value="" selected disabled>${esc(placeholder)}</option>` : "";
        const internalOpts = ds.nodeNames
          .map((id) => `<option value="${esc(id)}" ${id === selectedVal ? "selected" : ""}>${esc(id)} (Ancestor)</option>`)
          .join("");
        const tipOpts = tipIds.length
          ? `<optgroup label="Extant Tips (from input FASTA)">` +
            tipIds
              .map((id) => `<option value="${esc(id)}" ${id === selectedVal ? "selected" : ""}>${esc(id)}</option>`)
              .join("") +
            `</optgroup>`
          : "";
        return `${ph}<optgroup label="Ancestral Nodes">${internalOpts}</optgroup>${tipOpts}`;
      };

      els.ancSelect.innerHTML = buildOptions(state.ancId, "Click 1st node on tree…");
      els.descSelect.innerHTML = buildOptions(state.descId, state.ancId ? "Click 2nd node or tip…" : "Waiting for 1st node…");
    }

    function update({ dataset, ancId, descId, comparePickStep, selectedNodeId, selectedSite, refSeqId, refMap, mapSiteOnTree, hasStructure, minProb, minGapProb, alphabet }) {
      state.dataset = dataset;
      state.ancId = ancId;
      state.descId = descId;
      state.comparePickStep = comparePickStep !== undefined ? comparePickStep : 0;
      state.selectedNodeId = selectedNodeId;
      if (selectedSite !== undefined) state.selectedSite = selectedSite;
      state.refSeqId = refSeqId || "";
      state.refMap = refMap || null;
      if (mapSiteOnTree !== undefined) state.mapSiteOnTree = !!mapSiteOnTree;
      if (hasStructure !== undefined) state.hasStructure = !!hasStructure;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      state.alphabet = alphabet;
      populateSelectors();
      render();
    }

    function setSelectedSite(site) {
      state.selectedSite = site;
      highlightTableRow();
      renderSiteInspector();
    }

    function getFilteredMutations(cmp) {
      if (!cmp) return [];
      return cmp.mutations
        .filter((m) => {
          if (state.highConfOnly && m.minPP < 0.80) return false;
          if (state.filterType === "substitution" && m.type !== "substitution") return false;
          if (state.filterType === "nonsynonymous" && m.synStatus !== "nonsynonymous") return false;
          if (state.filterType === "synonymous" && m.synStatus !== "synonymous") return false;
          if (state.filterType === "indel" && m.type === "substitution") return false;
          return true;
        })
        .sort((a, b) => {
          let va, vb;
          switch (state.sortCol) {
            case "ancPos": va = a.ancPos ?? 999999; vb = b.ancPos ?? 999999; break;
            case "descPos": va = a.descPos ?? 999999; vb = b.descPos ?? 999999; break;
            case "refPos":
              va = (state.refMap && state.refMap[a.site - 1]?.refPos) ?? 999999;
              vb = (state.refMap && state.refMap[b.site - 1]?.refPos) ?? 999999;
              break;
            case "change": va = `${a.ancState}->${a.descState}`; vb = `${b.ancState}->${b.descState}`; break;
            case "aaChange": va = `${a.ancAA || ""}->${a.descAA || ""}`; vb = `${b.ancAA || ""}->${b.descAA || ""}`; break;
            case "type": va = a.type; vb = b.type; break;
            case "ancPP": va = a.ancPP; vb = b.ancPP; break;
            case "descPP": va = a.descPP; vb = b.descPP; break;
            case "minPP": va = a.minPP; vb = b.minPP; break;
            default: va = a.site; vb = b.site;
          }
          const cmpVal = typeof va === "number" ? va - vb : String(va).localeCompare(String(vb));
          return state.sortAsc ? cmpVal : -cmpVal;
        });
    }

    function renderEntitySiteDist(entityId, isExtant, extantState, site) {
      if (isExtant) {
        const col = extantState === "-" || extantState === "---"
          ? "#94a3b8"
          : GeneticCode.getResidueColor(extantState, state.alphabet);
        return `
          <h5>Descendant: ${esc(entityId)} <span class="badge-neutral">Extant tip</span></h5>
          <div class="dist-row">
            <div class="dist-state mono">${esc(extantState)}</div>
            <div class="dist-track"><div class="dist-fill" style="width:100%;background:${col}"></div></div>
            <div class="dist-prob mono">1.0000 <span class="muted">(observed)</span></div>
          </div>
        `;
      }
      const analysis = Analysis.analyzeNode(state.dataset, entityId, {
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: state.alphabet,
      });
      if (!analysis) return `<div class="muted">No probability data for ${esc(entityId)}.</div>`;
      const siteObj = analysis.sites[site - 1];
      const dist = Analysis.getSiteDistribution(analysis, site);
      const gapItem = dist.find((d) => d.isGap);
      const charItems = dist.filter((d) => !d.isGap);

      const renderRow = (item, threshVal) => {
        const pct = (item.prob * 100).toFixed(1);
        const col = item.isGap ? "#64748b" : GeneticCode.getResidueColor(item.state, state.alphabet);
        const lbl = item.isGap ? `Gap (${item.state})` : item.state;
        return `
          <div class="dist-row">
            <div class="dist-state mono">${esc(lbl)}</div>
            <div class="dist-track">
              <div class="dist-fill" style="width:${Math.max(0.5, item.prob * 100).toFixed(2)}%;background:${col}"></div>
              <div class="dist-thresh" style="left:${(threshVal * 100).toFixed(1)}%"></div>
            </div>
            <div class="dist-prob mono">${item.prob.toFixed(3)} <span class="muted">(${pct}%)</span></div>
          </div>
        `;
      };

      if (siteObj && siteObj.isGap) {
        const gapBar = gapItem ? `<div class="dist-gap-box">${renderRow(gapItem, state.minGapProb)}</div>` : "";
        const condRows = charItems.slice(0, 5).map((it) => renderRow(it, state.minProb)).join("");
        return `
          <h5>${esc(entityId)} <span class="tag-gap">Inferred Gap</span></h5>
          ${gapBar}
          <div class="dist-section-label">Conditional (if non-gap)</div>
          <div class="dist-list is-conditional">${condRows}</div>
        `;
      }
      const charRows = charItems.slice(0, 6).map((it) => renderRow(it, state.minProb)).join("");
      const gapRow = gapItem && gapItem.prob >= 0.001 ? renderRow(gapItem, state.minGapProb) : "";
      return `<h5>${esc(entityId)} <span class="badge-neutral">Ancestor</span></h5><div class="dist-list">${charRows}${gapRow}</div>`;
    }

    function renderSiteInspector() {
      const host = els.siteInspectorHost;
      if (!host) return;
      const cmp = state.lastComparison;
      const rows = state.lastFilteredRows;
      if (!cmp || !rows.length) {
        host.hidden = true;
        return;
      }

      let mut = rows.find((m) => m.site === state.selectedSite);
      if (!mut) mut = rows[0];
      host.hidden = false;

      const idx = rows.findIndex((m) => m.site === mut.site);
      const mapBtnLbl = state.mapSiteOnTree ? "Mapped on Tree ×" : `Map Site #${mut.site} on Tree`;

      host.innerHTML = `
        <div class="subpanel-bar">
          <div class="pane-controls">
            <span class="subpanel-title">Inline Mutation Inspector · Aln site ${mut.site}</span>
            <span class="badge-neutral mono">${esc(mut.ancState)} → ${esc(mut.descState)}</span>
            <span class="muted small-note">(${idx + 1} of ${rows.length} shown changes)</span>
          </div>
          <div class="pane-controls">
            <button type="button" class="btn btn-subtle btn-xs" id="cmp-prev-mut">← Prev Change</button>
            <button type="button" class="btn btn-subtle btn-xs" id="cmp-next-mut">Next Change →</button>
            <button type="button" class="btn ${state.mapSiteOnTree ? "btn-primary" : "btn-accent-outline"} btn-xs" id="cmp-map-site">${mapBtnLbl}</button>
            <button type="button" class="btn btn-subtle btn-xs" id="cmp-open-site-tab" title="Switch to Site Probabilities tab">Open in Site Probabilities ↗</button>
          </div>
        </div>
        <div class="inline-inspector-body">
          <div class="cmp-dual-dist">
            <div class="cmp-dist-col">${renderEntitySiteDist(cmp.ancId, cmp.ancIsExtant, mut.ancState, mut.site)}</div>
            <div class="cmp-dist-col">${renderEntitySiteDist(cmp.descId, cmp.descIsExtant, mut.descState, mut.site)}</div>
          </div>
        </div>
      `;

      host.querySelector("#cmp-prev-mut")?.addEventListener("click", () => {
        const prev = rows[(idx - 1 + rows.length) % rows.length];
        if (prev && state.callbacks.onSelectSite) state.callbacks.onSelectSite(prev.site);
      });
      host.querySelector("#cmp-next-mut")?.addEventListener("click", () => {
        const next = rows[(idx + 1) % rows.length];
        if (next && state.callbacks.onSelectSite) state.callbacks.onSelectSite(next.site);
      });
      host.querySelector("#cmp-map-site")?.addEventListener("click", () => {
        if (state.callbacks.onSelectSite) state.callbacks.onSelectSite(mut.site);
        if (state.callbacks.onToggleMapSite) state.callbacks.onToggleMapSite();
      });
      host.querySelector("#cmp-open-site-tab")?.addEventListener("click", () => {
        if (state.callbacks.onOpenSiteTab) state.callbacks.onOpenSiteTab(mut.site);
      });
    }

    function highlightTableRow() {
      if (!els.tableHost) return;
      els.tableHost.querySelectorAll("tbody tr[data-site]").forEach((tr) => {
        tr.classList.toggle("is-selected", parseInt(tr.dataset.site, 10) === state.selectedSite);
      });
    }

    function updateGuideBanner() {
      const s1 = document.getElementById("cmp-step-1");
      const s2 = document.getElementById("cmp-step-2");
      const note = document.getElementById("cmp-guide-note");
      const startBtn = document.getElementById("cmp-start-pick");
      const cancelBtn = document.getElementById("cmp-cancel-pick");
      if (!s1 || !s2) return;

      s1.classList.remove("is-active", "is-done");
      s2.classList.remove("is-active", "is-done");

      if (state.comparePickStep === 2 && state.ancId) {
        s1.textContent = `1. From ${state.ancId}`;
        s1.classList.add("is-done");
        s2.textContent = "2. Click 2nd node or tip";
        s2.classList.add("is-active");
        if (note) note.textContent = "Click a 2nd node/tip or any branch on the tree";
        if (startBtn) startBtn.hidden = true;
        if (cancelBtn) cancelBtn.hidden = false;
      } else if (state.comparePickStep === 1 || !state.ancId) {
        s1.textContent = "1. Click 1st node or tip";
        s1.classList.add("is-active");
        s2.textContent = "2. Click 2nd node or tip";
        if (note) note.textContent = "Or click any branch line directly";
        if (startBtn) startBtn.hidden = true;
        if (cancelBtn) cancelBtn.hidden = false;
      } else if (state.ancId && state.descId) {
        s1.textContent = `1. From ${state.ancId}`;
        s1.classList.add("is-done");
        s2.textContent = `2. To ${state.descId}`;
        s2.classList.add("is-done");
        if (note) note.textContent = "Click any node/branch on tree to compare another pair";
        if (startBtn) startBtn.hidden = false;
        if (cancelBtn) cancelBtn.hidden = true;
      } else {
        s1.textContent = `1. From ${state.ancId}`;
        s1.classList.add("is-done");
        s2.textContent = "2. Click 2nd node or tip";
        s2.classList.add("is-active");
        if (note) note.textContent = "Click a 2nd node or tip on the tree";
        if (startBtn) startBtn.hidden = true;
        if (cancelBtn) cancelBtn.hidden = false;
      }
    }

    function render() {
      if (!state.dataset) return;
      updateGuideBanner();
      if (!state.ancId) {
        els.summaryHost.innerHTML = `<div class="empty-note"><strong>Step 1 of 2:</strong> Click a 1st ancestral node or extant tip on the tree (or click any branch line directly).</div>`;
        els.tableHost.innerHTML = "";
        if (els.siteInspectorHost) els.siteInspectorHost.hidden = true;
        return;
      }
      if (!state.descId) {
        els.summaryHost.innerHTML = `<div class="empty-note"><strong>Step 2 of 2:</strong> Starting from <span class="mono">${esc(state.ancId)}</span> — now click a 2nd node or extant tip on the tree to view differences.</div>`;
        els.tableHost.innerHTML = "";
        if (els.siteInspectorHost) els.siteInspectorHost.hidden = true;
        return;
      }

      const cmp = Analysis.compareNodes(state.dataset, state.ancId, state.descId, {
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: state.alphabet,
      });
      state.lastComparison = cmp;

      if (!cmp) {
        els.summaryHost.innerHTML = `<div class="empty-note">Could not compare ${esc(state.ancId)} and ${esc(state.descId)} (tip FASTA may be missing).</div>`;
        els.tableHost.innerHTML = "";
        if (els.siteInspectorHost) els.siteInspectorHost.hidden = true;
        return;
      }

      if (els.codonFilters) {
        els.codonFilters.hidden = state.alphabet !== "CODON";
      }

      const pathStr = cmp.path
        ? `${cmp.path.nodes.map((n) => n.id).join(" → ")} (${cmp.path.steps} branch${cmp.path.steps === 1 ? "" : "es"}, length ${cmp.path.totalLength.toFixed(4)})`
        : "Direct comparison";

      const synPart = state.alphabet === "CODON"
        ? `<span class="cmp-pill">Nonsyn: <strong>${cmp.counts.nonsynonymous}</strong></span>
           <span class="cmp-pill">Syn: <strong>${cmp.counts.synonymous}</strong></span>`
        : "";

      const inspectBtns =
        (!cmp.ancIsExtant ? `<button type="button" class="btn btn-subtle btn-xs" id="cmp-inspect-anc">Inspect ${esc(cmp.ancId)}</button>` : "") +
        (!cmp.descIsExtant ? `<button type="button" class="btn btn-subtle btn-xs" id="cmp-inspect-desc">Inspect ${esc(cmp.descId)}</button>` : "") +
        (state.hasStructure ? `<button type="button" class="btn btn-accent-outline btn-xs" id="cmp-view-3d">View on 3D ↗</button>` : "");

      const indelPills = cmp.isDirected
        ? `<span class="cmp-pill">Insertions: <strong>${cmp.counts.insertions}</strong></span>
           <span class="cmp-pill">Deletions: <strong>${cmp.counts.deletions}</strong></span>`
        : `<span class="cmp-pill" title="Pair is not ancestor→descendant, so indel polarity is undirected">INDELs (undirected): <strong>${cmp.counts.indels}</strong></span>`;

      els.summaryHost.innerHTML = `
        <div class="cmp-path-line" style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
          <span><strong>Path:</strong> <span class="mono">${esc(pathStr)}</span></span>
          <span class="pane-controls">${inspectBtns}</span>
        </div>
        <div class="cmp-pills">
          <span class="cmp-pill">Total changes: <strong>${cmp.counts.total}</strong></span>
          <span class="cmp-pill">Substitutions: <strong>${cmp.counts.substitutions}</strong></span>
          ${synPart}
          ${indelPills}
          <span class="cmp-pill">High conf (Prob. ≥ 0.80): <strong>${cmp.counts.highConf}</strong></span>
        </div>
      `;

      els.summaryHost.querySelector("#cmp-inspect-anc")?.addEventListener("click", () => {
        if (state.callbacks.onInspectNode) state.callbacks.onInspectNode(cmp.ancId);
      });
      els.summaryHost.querySelector("#cmp-inspect-desc")?.addEventListener("click", () => {
        if (state.callbacks.onInspectNode) state.callbacks.onInspectNode(cmp.descId);
      });
      els.summaryHost.querySelector("#cmp-view-3d")?.addEventListener("click", () => {
        if (state.callbacks.onViewMutations3D) state.callbacks.onViewMutations3D();
      });

      const rows = getFilteredMutations(cmp);
      state.lastFilteredRows = rows;
      if (rows.length && !rows.some((r) => r.site === state.selectedSite)) {
        state.selectedSite = rows[0].site;
      }

      const hasRef = !!state.refMap;
      const isCodon = state.alphabet === "CODON";
      const cols = [
        { key: "site", label: "Aln site", num: true },
        { key: "ancPos", label: `${state.ancId} Seq pos`, num: true },
        { key: "descPos", label: `${state.descId} Seq pos`, num: true },
        ...(hasRef ? [{ key: "refPos", label: "Ref pos", tip: `1-based position in ${state.refSeqId}`, num: true }] : []),
        { key: "change", label: "Change", num: false },
        ...(isCodon ? [{ key: "aaChange", label: "AA Change", num: false }] : []),
        { key: "type", label: "Type", num: false },
        { key: "ancPP", label: cmp.isDirected ? "Anc Prob." : "From Prob.", num: true },
        { key: "descPP", label: cmp.isDirected ? "Desc Prob." : "To Prob.", num: true },
        {
          key: "minPP",
          label: cmp.isDirected ? "Lower of anc/desc" : "Lower of pair",
          tip: "Lower posterior probability between the two compared nodes",
          num: true,
        },
      ];

      const ths = cols
        .map((c) => {
          const arrow = state.sortCol === c.key ? (state.sortAsc ? " ▲" : " ▼") : "";
          const tipAttr = c.tip ? ` title="${esc(c.tip)}"` : "";
          return `<th class="${c.num ? "num" : ""}" data-col="${c.key}"${tipAttr}>${esc(c.label)}${arrow}</th>`;
        })
        .join("");

      const body =
        rows.length === 0
          ? `<tr class="tbl-empty"><td colspan="${cols.length}">No differences match the current filter.</td></tr>`
          : rows
              .map((m) => {
                const sel = m.site === state.selectedSite ? "is-selected" : "";
                const refEntry = hasRef ? state.refMap[m.site - 1] : null;
                const refCell = hasRef
                  ? `<td class="num">${refEntry && refEntry.refPos ? `${refEntry.refPos} (${esc(refEntry.refState)})` : "—"}</td>`
                  : "";
                const badgeClass =
                  m.type === "insertion"
                    ? "tag-ins"
                    : m.type === "deletion"
                      ? "tag-del"
                      : m.type === "indel"
                        ? "tag-indel"
                        : m.synStatus === "nonsynonymous"
                          ? "tag-nonsyn"
                          : m.synStatus === "synonymous"
                            ? "tag-syn"
                            : "tag-sub";
                const typeLbl = m.synStatus ? `${m.type} (${m.synStatus})` : m.type;
                const aaCell = isCodon
                  ? `<td class="mono">${m.ancAA && m.descAA ? `${esc(m.ancAA)} → ${esc(m.descAA)}` : "—"}</td>`
                  : "";
                return `
                  <tr class="${sel}" data-site="${m.site}">
                    <td class="num">${m.site}</td>
                    <td class="num">${m.ancPos ?? "—"}</td>
                    <td class="num">${m.descPos ?? "—"}</td>
                    ${refCell}
                    <td class="mono"><strong>${esc(m.ancState)}</strong> → <strong>${esc(m.descState)}</strong></td>
                    ${aaCell}
                    <td><span class="${badgeClass}">${esc(typeLbl)}</span></td>
                    <td class="num">${cmp.ancIsExtant ? "1.0000" : m.ancPP.toFixed(4)}</td>
                    <td class="num">${cmp.descIsExtant ? "1.0000" : m.descPP.toFixed(4)}</td>
                    <td class="num" style="color:${GeneticCode.confidenceBandColor(m.minPP)};font-weight:600">${m.minPP.toFixed(4)}</td>
                  </tr>
                `;
              })
              .join("");

      els.tableHost.innerHTML = `<table class="data-table"><thead><tr>${ths}</tr></thead><tbody>${body}</tbody></table>`;

      els.tableHost.querySelectorAll("th[data-col]").forEach((th) => {
        th.addEventListener("click", () => {
          const col = th.dataset.col;
          if (state.sortCol === col) state.sortAsc = !state.sortAsc;
          else {
            state.sortCol = col;
            state.sortAsc = col === "site";
          }
          render();
        });
      });

      els.tableHost.querySelectorAll("tbody tr[data-site]").forEach((tr) => {
        tr.addEventListener("click", () => {
          const site = parseInt(tr.dataset.site, 10);
          if (state.callbacks.onSelectSite) state.callbacks.onSelectSite(site);
        });
      });

      renderSiteInspector();
    }

    function exportTsv() {
      if (!state.lastComparison) return "";
      const cmp = state.lastComparison;
      const rows = getFilteredMutations(cmp);
      const isCodon = state.alphabet === "CODON";
      const hasRef = !!state.refMap;
      const header = [
        "Ancestor",
        "Descendant",
        "Aln_Site",
        "Anc_Seq_Pos",
        "Desc_Seq_Pos",
        ...(hasRef ? [`Ref_Pos_${state.refSeqId}`] : []),
        "Anc_State",
        "Desc_State",
        ...(isCodon ? ["Anc_AA", "Desc_AA", "Synonymous_Status"] : []),
        "Type",
        "Anc_Prob",
        "Desc_Prob",
        "Lower_of_Anc_Desc",
      ].join("\t");

      const lines = rows.map((m) => {
        const refPos = hasRef ? (state.refMap[m.site - 1]?.refPos ?? "") : null;
        return [
          cmp.ancId,
          cmp.descId,
          m.site,
          m.ancPos ?? "",
          m.descPos ?? "",
          ...(hasRef ? [refPos] : []),
          m.ancState,
          m.descState,
          ...(isCodon ? [m.ancAA || "", m.descAA || "", m.synStatus || ""] : []),
          m.type,
          m.ancPP.toFixed(5),
          m.descPP.toFixed(5),
          m.minPP.toFixed(5),
        ].join("\t");
      });
      return [header].concat(lines).join("\n") + "\n";
    }

    return {
      setCallbacks,
      update,
      setSelectedSite,
      setFilterType: (t) => { state.filterType = t; render(); },
      setHighConfOnly: (v) => { state.highConfOnly = !!v; render(); },
      exportTsv,
    };
  }

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.CompareView = { createCompareView };
})(typeof window !== "undefined" ? window : globalThis);
