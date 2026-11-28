/* ML and Alternative (AltAll) ancestral sequence designer with inline residue inspector */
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

  function wrapFasta(seq, width = 80) {
    const lines = [];
    for (let i = 0; i < seq.length; i += width) {
      lines.push(seq.slice(i, i + width));
    }
    return lines.join("\n");
  }

  function createSequenceView(els) {
    const state = {
      dataset: null,
      selectedNodeId: null,
      selectedSite: 1,
      refSeqId: "",
      refMap: null,
      mapSiteOnTree: false,
      minProb: 0.05,
      minGapProb: 0.50,
      altAllThreshold: 0.20,
      includeGaps: false,
      alphabet: "AA",
      lastAnalysis: null,
      lastResult: null,
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function update({ dataset, selectedNodeId, selectedSite, refSeqId, refMap, mapSiteOnTree, minProb, minGapProb, altAllThreshold, includeGaps, alphabet }) {
      state.dataset = dataset;
      state.selectedNodeId = selectedNodeId;
      if (selectedSite !== undefined) state.selectedSite = selectedSite;
      state.refSeqId = refSeqId || "";
      state.refMap = refMap || null;
      if (mapSiteOnTree !== undefined) state.mapSiteOnTree = !!mapSiteOnTree;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      if (altAllThreshold !== undefined) state.altAllThreshold = altAllThreshold;
      if (includeGaps !== undefined) state.includeGaps = includeGaps;
      state.alphabet = alphabet;
      render();
    }

    function setSelectedSite(site) {
      state.selectedSite = site;
      highlightActiveSite();
      renderSiteInspector();
    }

    function highlightActiveSite() {
      if (els.seqHost) {
        els.seqHost.querySelectorAll(".seq-tok[data-site]").forEach((tok) => {
          tok.classList.toggle("is-active-site", parseInt(tok.dataset.site, 10) === state.selectedSite);
        });
      }
      if (els.swapsHost) {
        els.swapsHost.querySelectorAll(".swap-chip[data-site]").forEach((btn) => {
          btn.classList.toggle("is-active-site", parseInt(btn.dataset.site, 10) === state.selectedSite);
        });
      }
    }

    function renderSiteInspector() {
      const host = els.siteInspectorHost;
      if (!host || !state.lastAnalysis) return;
      const sites = state.lastAnalysis.sites;
      const site = Math.max(1, Math.min(sites.length, state.selectedSite || 1));
      const siteObj = sites[site - 1];
      if (!siteObj) return;

      const dist = Analysis.getSiteDistribution(state.lastAnalysis, site);
      const gapItem = dist.find((d) => d.isGap);
      const charItems = dist.filter((d) => !d.isGap);
      const heroCol = siteObj.isGap ? "#64748b" : GeneticCode.getResidueColor(siteObj.mlState, state.alphabet);
      const statusBadge = siteObj.isGap
        ? `<span class="tag-gap">Inferred Gap</span>`
        : `<span class="badge-neutral">Seq pos #${siteObj.ungappedPos}</span>`;
      const refEntry = state.refMap ? state.refMap[site - 1] : null;
      const refBadge = refEntry
        ? ` <span class="badge-ref">Ref ${refEntry.refPos ? `#${refEntry.refPos}` : "gap"} (${esc(refEntry.refState)})</span>`
        : "";
      const mapBtnLbl = state.mapSiteOnTree ? "Mapped on Tree ×" : `Map Aln site #${site} on Tree`;

      const renderBarRow = (item, threshVal, threshTitle) => {
        const pct = (item.prob * 100).toFixed(1);
        const col = item.isGap ? "#64748b" : GeneticCode.getResidueColor(item.state, state.alphabet);
        const lbl = item.isGap ? `Gap (${item.state})` : item.state;
        return `
          <div class="dist-row">
            <div class="dist-state mono">${esc(lbl)}</div>
            <div class="dist-track">
              <div class="dist-fill" style="width:${Math.max(0.5, item.prob * 100).toFixed(2)}%;background:${col}"></div>
              <div class="dist-thresh" style="left:${(threshVal * 100).toFixed(1)}%" title="${esc(threshTitle)}"></div>
            </div>
            <div class="dist-prob mono">${item.prob.toFixed(4)} <span class="muted">(${pct}%)</span></div>
          </div>
        `;
      };

      let barsContent = "";
      if (siteObj.isGap) {
        const gapBar = gapItem
          ? `<div class="dist-gap-box">${renderBarRow(gapItem, state.minGapProb, `min-gap-prob threshold (${state.minGapProb})`)}</div>`
          : "";
        const condBars = charItems.slice(0, 6).map((it) => renderBarRow(it, state.altAllThreshold, `AltAll threshold (${state.altAllThreshold})`)).join("");
        barsContent = `
          ${gapBar}
          <div class="dist-section-label">Conditional state probabilities (if non-gap · IQ-TREE treats gaps as missing)</div>
          <div class="dist-list is-conditional">${condBars}</div>
        `;
      } else {
        const charBars = charItems.slice(0, 8).map((it) => renderBarRow(it, state.altAllThreshold, `AltAll threshold (${state.altAllThreshold})`)).join("");
        const gapFooter = gapItem && gapItem.prob >= 0.001
          ? renderBarRow(gapItem, state.minGapProb, `min-gap-prob threshold (${state.minGapProb})`)
          : "";
        barsContent = `<div class="dist-list">${charBars}${gapFooter}</div>`;
      }

      host.innerHTML = `
        <div class="subpanel-bar">
          <div class="detail-hero">
            <span class="hero-state-tile" style="background:${heroCol}">${esc(siteObj.mlState)}</span>
            <div>
              <span class="subpanel-title">Inline Residue Inspector · ${esc(state.selectedNodeId)} · Aln site ${site} ${statusBadge}${refBadge}</span>
              <div class="detail-meta">
                ${siteObj.isGap ? `Gap Prob.=${siteObj.gapPP.toFixed(4)} (binary JC2 model)` : `ML Prob.=${siteObj.mlPP.toFixed(4)}`}
                ${!siteObj.isGap && siteObj.secondState ? ` · 2nd: <strong>${esc(siteObj.secondState)}</strong> (${siteObj.secondPP.toFixed(4)})` : ""}
              </div>
            </div>
          </div>
          <div class="pane-controls">
            <button type="button" class="btn btn-subtle btn-xs" id="seq-prev-site">← Prev</button>
            <button type="button" class="btn btn-subtle btn-xs" id="seq-next-site">Next →</button>
            <button type="button" class="btn ${state.mapSiteOnTree ? "btn-primary" : "btn-accent-outline"} btn-xs" id="seq-map-site">${mapBtnLbl}</button>
            <button type="button" class="btn btn-subtle btn-xs" id="seq-open-site-tab">Open in Site Probabilities ↗</button>
          </div>
        </div>
        <div class="inline-inspector-body">${barsContent}</div>
      `;

      host.querySelector("#seq-prev-site")?.addEventListener("click", () => {
        if (site > 1 && state.callbacks.onSelectSite) state.callbacks.onSelectSite(site - 1);
      });
      host.querySelector("#seq-next-site")?.addEventListener("click", () => {
        if (site < sites.length && state.callbacks.onSelectSite) state.callbacks.onSelectSite(site + 1);
      });
      host.querySelector("#seq-map-site")?.addEventListener("click", () => {
        if (state.callbacks.onToggleMapSite) state.callbacks.onToggleMapSite();
      });
      host.querySelector("#seq-open-site-tab")?.addEventListener("click", () => {
        if (state.callbacks.onOpenSiteTab) state.callbacks.onOpenSiteTab(site);
      });
    }

    function renderFormattedSeq(analysis, altResult) {
      const sites = state.includeGaps
        ? analysis.sites
        : analysis.sites.filter((s) => !s.isGap);

      const swapMap = new Map(altResult.swaps.map((sw) => [sw.site, sw]));
      const perLine = state.alphabet === "CODON" ? 18 : 60;
      const lines = [];

      for (let i = 0; i < sites.length; i += perLine) {
        const chunk = sites.slice(i, i + perLine);
        const startPos = i + 1;
        const endPos = i + chunk.length;
        const mlSpans = [];
        const altSpans = [];

        for (const s of chunk) {
          const sw = swapMap.get(s.site);
          const lowConf = !s.isGap && s.mlPP < 0.80;
          const activeCls = s.site === state.selectedSite ? "is-active-site" : "";
          const tip = s.isGap
            ? `Site ${s.site} (Gap, Prob.=${s.gapPP.toFixed(3)})`
            : `Site ${s.site}${s.ungappedPos ? ` / Pos ${s.ungappedPos}` : ""}: ${s.mlState} (${s.mlPP.toFixed(3)})${sw ? ` -> Alt ${sw.altState} (${sw.altPP.toFixed(3)})` : ""}`;

          const mlCls = ["seq-tok", s.isGap ? "is-gap" : "", lowConf ? "is-low" : "", sw ? "is-swap-src" : "", activeCls]
            .filter(Boolean)
            .join(" ");
          const altCls = ["seq-tok", s.isGap ? "is-gap" : "", sw ? "is-swap" : "", activeCls]
            .filter(Boolean)
            .join(" ");

          const mlVal = s.mlState;
          const altVal = sw ? sw.altState : s.mlState;
          mlSpans.push(`<span class="${mlCls}" data-site="${s.site}" title="${esc(tip)}">${esc(mlVal)}</span>`);
          altSpans.push(`<span class="${altCls}" data-site="${s.site}" title="${esc(tip)}">${esc(altVal)}</span>`);
        }

        const joiner = state.alphabet === "CODON" ? " " : "";
        lines.push(`
          <div class="seq-block">
            <div class="seq-line">
              <span class="seq-tag">ML</span>
              <span class="seq-idx">${startPos}</span>
              <span class="seq-body mono">${mlSpans.join(joiner)}</span>
              <span class="seq-idx-end">${endPos}</span>
            </div>
            <div class="seq-line">
              <span class="seq-tag alt">AltAll</span>
              <span class="seq-idx">${startPos}</span>
              <span class="seq-body mono">${altSpans.join(joiner)}</span>
              <span class="seq-idx-end">${endPos}</span>
            </div>
          </div>
        `);
      }

      return lines.join("");
    }

    function render() {
      if (!state.dataset || !state.selectedNodeId) return;
      const analysis = Analysis.analyzeNode(state.dataset, state.selectedNodeId, {
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: state.alphabet,
      });
      const altResult = Analysis.buildAltAll(state.dataset, state.selectedNodeId, {
        altAllThreshold: state.altAllThreshold,
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: state.alphabet,
        includeGaps: state.includeGaps,
      });
      state.lastAnalysis = analysis;
      state.lastResult = altResult;
      if (!analysis || !altResult) return;

      if (els.nodeBanner) {
        const treeNode = state.dataset.tree.byId.get(state.selectedNodeId);
        const nodeOpts = state.dataset.nodeNames
          .map((id) => `<option value="${esc(id)}" ${id === state.selectedNodeId ? "selected" : ""}>${esc(id)}</option>`)
          .join("");
        const mlHdr = `>${altResult.nodeId}_ML alphabet=${altResult.alphabet} meanPP=${altResult.mlMeanPP.toFixed(4)} minGapProb=${state.minGapProb.toFixed(2)}`;
        const stopWarn = altResult.stopCodonSites && altResult.stopCodonSites.length > 0
          ? `<span class="badge-warn" title="Stop codons (*) at alignment site(s): ${altResult.stopCodonSites.join(", ")}">⚠ ${altResult.stopCodonSites.length} stop codon${altResult.stopCodonSites.length === 1 ? "" : "s"} in ML (skipped in AltAll)</span>`
          : "";
        els.nodeBanner.innerHTML = `
          <div class="seq-banner-left">
            <span class="seq-banner-node-lbl">Order Sequence:</span>
            <select id="seq-node-select" class="select-compact kpi-node-select" style="width:auto" aria-label="Select ancestral node">${nodeOpts}</select>
            <span class="meta-badge">${treeNode ? `${treeNode.leafCount} tips` : ""} · ${altResult.ungappedLength} residues</span>
            <span class="seq-banner-bridge">${analysis.summary.ambiguousCount} ambiguous (&gt; ${state.minProb.toFixed(2)}) → <strong>${altResult.swaps.length}</strong> swapped in AltAll (≥ ${state.altAllThreshold.toFixed(2)})</span>
            ${stopWarn}
          </div>
          <div class="seq-fasta-preview" title="ML FASTA header preview">${esc(mlHdr)}</div>
        `;
        els.nodeBanner.querySelector("#seq-node-select")?.addEventListener("change", (e) => {
          if (state.callbacks.onSelectNode) state.callbacks.onSelectNode(e.target.value);
        });
      }

      if (els.kpiHost) {
        els.kpiHost.innerHTML = `
          <div class="kpi-card">
            <span class="kpi-lbl">ML Mean Posterior Prob.</span>
            <strong class="kpi-val mono">${altResult.mlMeanPP.toFixed(4)}</strong>
            <span class="kpi-sub">${altResult.ungappedLength} non-gap positions</span>
          </div>
          <div class="kpi-card">
            <span class="kpi-lbl">AltAll Mean Posterior Prob.</span>
            <strong class="kpi-val mono">${altResult.altMeanPP.toFixed(4)}</strong>
            <span class="kpi-sub">2nd-best state ≥ ${state.altAllThreshold.toFixed(2)}</span>
          </div>
          <div class="kpi-card">
            <span class="kpi-lbl">AltAll Substitutions</span>
            <strong class="kpi-val mono">${altResult.swaps.length}</strong>
            <span class="kpi-sub">${altResult.swaps.length === 0 ? "No sites ≥ threshold" : "Highlighted below"}</span>
          </div>
        `;
      }

      if (els.swapsHost) {
        if (altResult.swaps.length === 0) {
          els.swapsHost.innerHTML = `<div class="muted small-note">No ambiguous positions have a 2nd-best state ≥ ${state.altAllThreshold.toFixed(2)}. Lower the threshold to include more alternative states.</div>`;
        } else {
          els.swapsHost.innerHTML = altResult.swaps
            .map((sw) => {
              const refEntry = state.refMap ? state.refMap[sw.site - 1] : null;
              const refTxt = refEntry && refEntry.refPos ? ` · Ref #${refEntry.refPos}` : "";
              return (
                `<button type="button" class="swap-chip ${sw.site === state.selectedSite ? "is-active-site" : ""}" data-site="${sw.site}" title="Inspect Aln site ${sw.site}">` +
                `<span class="mono">${sw.ungappedPos ? `Seq pos ${sw.ungappedPos}` : `Aln site ${sw.site}`}${refTxt}</span>: ` +
                `<strong>${esc(sw.mlState)}</strong> (${sw.mlPP.toFixed(2)}) → <strong>${esc(sw.altState)}</strong> (${sw.altPP.toFixed(2)})` +
                `</button>`
              );
            })
            .join("");
          els.swapsHost.querySelectorAll(".swap-chip").forEach((btn) => {
            btn.addEventListener("click", () => {
              const s = parseInt(btn.dataset.site, 10);
              if (state.callbacks.onSelectSite) state.callbacks.onSelectSite(s);
            });
          });
        }
      }

      if (els.seqHost) {
        els.seqHost.innerHTML = renderFormattedSeq(analysis, altResult);
        els.seqHost.querySelectorAll(".seq-tok[data-site]").forEach((tok) => {
          tok.addEventListener("click", () => {
            const s = parseInt(tok.dataset.site, 10);
            if (state.callbacks.onSelectSite) state.callbacks.onSelectSite(s);
          });
        });
      }

      renderSiteInspector();
    }

    function getMlFasta() {
      if (!state.lastResult) return "";
      const r = state.lastResult;
      const header = `>${r.nodeId}_ML alphabet=${r.alphabet} meanPP=${r.mlMeanPP.toFixed(4)} minGapProb=${state.minGapProb.toFixed(2)}`;
      return `${header}\n${wrapFasta(r.mlSeq)}\n`;
    }

    function getAltAllFasta() {
      if (!state.lastResult) return "";
      const r = state.lastResult;
      const header = `>${r.nodeId}_AltAll alphabet=${r.alphabet} altThresh=${r.altAllThreshold.toFixed(2)} swaps=${r.swaps.length} meanPP=${r.altMeanPP.toFixed(4)}`;
      return `${header}\n${wrapFasta(r.altSeq)}\n`;
    }

    function getAllNodesFasta() {
      if (!state.dataset) return "";
      const parts = [];
      for (const nodeId of state.dataset.nodeNames) {
        const res = Analysis.buildAltAll(state.dataset, nodeId, {
          altAllThreshold: state.altAllThreshold,
          minProb: state.minProb,
          minGapProb: state.minGapProb,
          alphabet: state.alphabet,
          includeGaps: state.includeGaps,
        });
        if (!res) continue;
        parts.push(`>${nodeId} alphabet=${res.alphabet} meanPP=${res.mlMeanPP.toFixed(4)}\n${wrapFasta(res.mlSeq)}`);
      }
      return parts.join("\n") + "\n";
    }

    return {
      setCallbacks,
      update,
      setSelectedSite,
      setAltAllThreshold: (v) => { state.altAllThreshold = v; render(); },
      setIncludeGaps: (v) => { state.includeGaps = !!v; render(); },
      getMlFasta,
      getAltAllFasta,
      getAllNodesFasta,
      getLastResult: () => state.lastResult,
    };
  }

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.SequenceView = { createSequenceView };
})(typeof window !== "undefined" ? window : globalThis);
