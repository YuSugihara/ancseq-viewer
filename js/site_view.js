/* Theme-aware site-wise posterior probability plot, site detail bar chart, and ambiguous site table */
(function (root) {
  "use strict";

  const SVG_NS = "http://www.w3.org/2000/svg";
  const GeneticCode = root.AncseqViewer.GeneticCode;
  const Analysis = root.AncseqViewer.Analysis;

  function el(tag, attrs, text) {
    const node = document.createElementNS(SVG_NS, tag);
    if (attrs) {
      for (const [k, v] of Object.entries(attrs)) {
        if (v !== undefined && v !== null) node.setAttribute(k, String(v));
      }
    }
    if (text !== undefined) node.textContent = text;
    return node;
  }

  function esc(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function getPlotTheme() {
    const isDark = typeof document !== "undefined" && document.documentElement.dataset.theme === "dark";
    return isDark
      ? {
          axis: "#334155",
          grid: "#1f2937",
          axisText: "#94a3b8",
          gapFill: "#1e293b",
          gapTick: "#64748b",
          cursor: "#14b8a6",
          ambigDot: "#818cf8",
        }
      : {
          axis: "#cbd5e1",
          grid: "#e2e8f0",
          axisText: "#64748b",
          gapFill: "#f1f5f9",
          gapTick: "#94a3b8",
          cursor: "#0f766e",
          ambigDot: "#4f46e5",
        };
  }

  function createSiteView(els) {
    const state = {
      dataset: null,
      analysis: null,
      selectedNodeId: null,
      selectedSite: 1,
      refSeqId: "",
      refMap: null,
      minProb: 0.20,
      minGapProb: 0.50,
      alphabet: "AA",
      mapSiteOnTree: false,
      xAxisMode: "alignment",
      zoom: 1.0,
      tableFilter: "ambiguous",
      tableSearch: "",
      sortCol: "site",
      sortAsc: true,
      lastPlotSvg: null,
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function update({ dataset, analysis, selectedNodeId, selectedSite, refSeqId, refMap, minProb, minGapProb, alphabet, mapSiteOnTree }) {
      state.dataset = dataset;
      state.analysis = analysis;
      state.selectedNodeId = selectedNodeId;
      state.selectedSite = selectedSite || 1;
      state.refSeqId = refSeqId || "";
      state.refMap = refMap || null;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      state.alphabet = alphabet;
      if (mapSiteOnTree !== undefined) state.mapSiteOnTree = !!mapSiteOnTree;
      renderAll();
    }

    function setSelectedSite(site) {
      if (!state.analysis) return;
      const n = state.analysis.sites.length;
      state.selectedSite = Math.max(1, Math.min(n, site));
      renderPlot();
      renderDetail();
      highlightTableRow();
    }

    function renderKpis() {
      const host = els.kpiHost;
      if (!host || !state.analysis) return;
      const s = state.analysis.summary;
      const node = state.dataset.tree.byId.get(state.selectedNodeId);
      const bootTxt = node && node.bootstrap ? ` · Support: ${node.bootstrap}` : "";
      const sparseBadge = state.dataset.isSparseFromSort
        ? `<span class="badge-warn" title="Loaded from sort.tsv only; full distribution unavailable">Sparse (.sort.tsv)</span>`
        : "";
      const nodeOptions = state.dataset.nodeNames
        .map((id) => `<option value="${esc(id)}" ${id === s.nodeId ? "selected" : ""}>${esc(id)}</option>`)
        .join("");

      host.innerHTML = `
        <div class="kpi-card">
          <span class="kpi-lbl">Selected Node</span>
          <select id="site-node-select" class="select-compact kpi-node-select" aria-label="Select ancestral node">${nodeOptions}</select>
          <span class="kpi-sub">${node ? `${node.leafCount} descendant tips` : ""}${esc(bootTxt)} ${sparseBadge}</span>
        </div>
        <div class="kpi-card">
          <span class="kpi-lbl">Mean Posterior Prob.</span>
          <strong class="kpi-val mono" style="color:${GeneticCode.confidenceColor(s.meanPP)}">${s.meanPP.toFixed(4)}</strong>
          <span class="kpi-sub">non-gap sites · ${(s.fracGe80 * 100).toFixed(1)}% ≥ 0.80</span>
        </div>
        <div class="kpi-card">
          <span class="kpi-lbl">Ambiguous Sites</span>
          <strong class="kpi-val mono">${s.ambiguousCount}</strong>
          <span class="kpi-sub">2nd state ≥ ${state.minProb.toFixed(2)}</span>
        </div>
        <div class="kpi-card">
          <span class="kpi-lbl">Ungapped Length</span>
          <strong class="kpi-val mono">${s.ungappedLength} / ${s.nSites}</strong>
          <span class="kpi-sub">${s.gapCount} inferred gaps (p_gap &gt; ${state.minGapProb.toFixed(2)})</span>
        </div>
      `;
      host.querySelector("#site-node-select")?.addEventListener("change", (e) => {
        if (state.callbacks.onSelectNode) state.callbacks.onSelectNode(e.target.value);
      });
    }

    function renderPlot() {
      const host = els.plotHost;
      if (!host || !state.analysis) return;

      const sites = state.xAxisMode === "ungapped"
        ? state.analysis.sites.filter((s) => !s.isGap)
        : state.analysis.sites;

      if (!sites.length) {
        host.innerHTML = `<div class="empty-note">No non-gap sites at current gap threshold.</div>`;
        return;
      }

      const pal = getPlotTheme();
      const padL = 42;
      const padR = 16;
      const padT = 18;
      const padB = 28;
      const plotH = 150;
      const H = padT + plotH + padB;
      const hostW = Math.max(540, host.clientWidth || 720);
      const minPlotW = Math.max(hostW - padL - padR, sites.length * 3.2);
      const plotW = Math.round(Math.max(hostW - padL - padR, minPlotW * state.zoom));
      const W = padL + plotW + padR;
      const barW = plotW / sites.length;

      const svg = el("svg", {
        viewBox: `0 0 ${W} ${H}`,
        width: W,
        height: H,
        class: "site-plot-svg",
        role: "img",
        "aria-label": "Site-wise posterior probability profile",
      });

      svg.appendChild(
        el("style", {}, `
          .axis-line { stroke: ${pal.axis}; stroke-width: 1; }
          .grid-line { stroke: ${pal.grid}; stroke-width: 1; stroke-dasharray: 3,3; }
          .axis-lbl { font-family: Menlo, Consolas, monospace; font-size: 10px; fill: ${pal.axisText}; }
        `)
      );

      for (const tick of [0, 0.5, 0.8, 1.0]) {
        const y = padT + (1 - tick) * plotH;
        svg.appendChild(
          el("line", {
            x1: padL,
            y1: y.toFixed(1),
            x2: padL + plotW,
            y2: y.toFixed(1),
            class: tick === 0 ? "axis-line" : "grid-line",
          })
        );
        svg.appendChild(
          el("text", { x: padL - 6, y: (y + 3.5).toFixed(1), "text-anchor": "end", class: "axis-lbl" }, tick.toFixed(1))
        );
      }

      const barsG = el("g");
      const gapOverlayG = el("g");
      const ambigG = el("g");

      sites.forEach((s, idx) => {
        const x = padL + idx * barW;
        const w = Math.max(1, barW - (barW > 4 ? 1.0 : 0));
        if (s.isGap) {
          const gH = Math.max(1, s.gapPP * plotH);
          const gY = padT + plotH - gH;
          gapOverlayG.appendChild(
            el("rect", {
              x: x.toFixed(2),
              y: gY.toFixed(2),
              width: w.toFixed(2),
              height: gH.toFixed(2),
              fill: pal.gapTick,
              rx: barW >= 4 ? 1.5 : 0,
            })
          );
        } else {
          const h = Math.max(1, s.mlPP * plotH);
          const y = padT + plotH - h;
          barsG.appendChild(
            el("rect", {
              x: x.toFixed(2),
              y: y.toFixed(2),
              width: w.toFixed(2),
              height: h.toFixed(2),
              fill: GeneticCode.confidenceBandColor(s.mlPP),
              rx: barW >= 4 ? 1.5 : 0,
            })
          );
          if (s.gapPP >= 0.05) {
            const tickY = padT + (1 - s.gapPP) * plotH;
            gapOverlayG.appendChild(
              el("line", {
                x1: x.toFixed(2),
                y1: tickY.toFixed(2),
                x2: (x + w).toFixed(2),
                y2: tickY.toFixed(2),
                stroke: pal.gapTick,
                "stroke-width": 1.6,
              })
            );
          }
          if (s.isAmbiguous) {
            const cx = x + w / 2;
            const cy = Math.max(padT + 4, y - 5);
            ambigG.appendChild(
              el("circle", {
                cx: cx.toFixed(2),
                cy: cy.toFixed(2),
                r: barW >= 4 ? 2.4 : 1.7,
                fill: pal.ambigDot,
              })
            );
          }
        }
      });

      svg.appendChild(gapOverlayG);
      svg.appendChild(barsG);
      svg.appendChild(ambigG);

      const selIdx = sites.findIndex((s) => s.site === state.selectedSite);
      if (selIdx >= 0) {
        const sx = padL + (selIdx + 0.5) * barW;
        svg.appendChild(
          el("line", {
            x1: sx.toFixed(1),
            y1: padT - 4,
            x2: sx.toFixed(1),
            y2: padT + plotH + 2,
            stroke: pal.cursor,
            "stroke-width": 2,
          })
        );
      }

      const step = sites.length <= 40 ? 5 : sites.length <= 150 ? 20 : sites.length <= 500 ? 50 : 100;
      for (let i = 0; i < sites.length; i++) {
        const num = state.xAxisMode === "ungapped" ? sites[i].ungappedPos : sites[i].site;
        if (i === 0 || num % step === 0) {
          const tx = padL + (i + 0.5) * barW;
          svg.appendChild(
            el("line", { x1: tx.toFixed(1), y1: padT + plotH, x2: tx.toFixed(1), y2: padT + plotH + 4, class: "axis-line" })
          );
          svg.appendChild(
            el("text", { x: tx.toFixed(1), y: padT + plotH + 16, "text-anchor": "middle", class: "axis-lbl" }, String(num))
          );
        }
      }

      const hitRect = el("rect", {
        x: padL,
        y: padT,
        width: plotW,
        height: plotH,
        fill: "transparent",
        style: "cursor:crosshair",
      });

      function siteFromMouse(evt) {
        const rect = svg.getBoundingClientRect();
        const scaleX = W / rect.width;
        const svgX = (evt.clientX - rect.left) * scaleX;
        const idx = Math.max(0, Math.min(sites.length - 1, Math.floor((svgX - padL) / barW)));
        return sites[idx];
      }

      hitRect.addEventListener("mousemove", (evt) => {
        const s = siteFromMouse(evt);
        if (!s || !els.plotTooltip) return;
        const uTxt = s.ungappedPos ? `Ungapped #${s.ungappedPos}` : "Inferred gap";
        const refEntry = state.refMap ? state.refMap[s.site - 1] : null;
        const refTxt = refEntry ? `<br>Ref (${esc(state.refSeqId)}): <code>${esc(refEntry.refState)}</code> ${refEntry.refPos ? `#${refEntry.refPos}` : "(gap)"}` : "";
        const altTxt = !s.isGap && s.secondState ? `<br>2nd: <code>${esc(s.secondState)}</code> (${s.secondPP.toFixed(3)})` : "";
        const gapTxt = `<br>Gap Prob.: ${s.gapPP.toFixed(3)}`;
        els.plotTooltip.innerHTML =
          `<strong>Alignment site ${s.site}</strong> (${uTxt})<br>` +
          `ML: <code>${esc(s.mlState)}</code> (${s.isGap ? `gap ${s.gapPP.toFixed(3)}` : s.mlPP.toFixed(3)})${altTxt}${s.isGap ? "" : gapTxt}${refTxt}`;
        els.plotTooltip.hidden = false;
        const hostRect = host.getBoundingClientRect();
        const relX = evt.clientX - hostRect.left;
        const lx = relX > hostRect.width - 210 ? relX - 195 : relX + 12;
        const ly = evt.clientY - hostRect.top - 10;
        els.plotTooltip.style.left = `${Math.max(8, lx)}px`;
        els.plotTooltip.style.top = `${Math.max(8, ly)}px`;
      });
      hitRect.addEventListener("mouseleave", () => {
        if (els.plotTooltip) els.plotTooltip.hidden = true;
      });
      hitRect.addEventListener("click", (evt) => {
        const s = siteFromMouse(evt);
        if (s && state.callbacks.onSelectSite) {
          state.callbacks.onSelectSite(s.site);
        }
      });
      svg.appendChild(hitRect);

      if (state.zoom === 1.0 && sites.length * 3.2 <= hostW - padL - padR) {
        svg.style.width = "100%";
        svg.style.height = "auto";
      }

      host.innerHTML = "";
      host.appendChild(svg);
      state.lastPlotSvg = svg;
    }

    function renderDetail() {
      const host = els.detailHost;
      if (!host || !state.analysis) return;
      const siteObj = state.analysis.sites[state.selectedSite - 1];
      if (!siteObj) return;

      const dist = Analysis.getSiteDistribution(state.analysis, state.selectedSite);
      const gapItem = dist.find((d) => d.isGap);
      const charItems = dist.filter((d) => !d.isGap);

      const statusBadge = siteObj.isGap
        ? `<span class="tag-gap">Inferred Gap</span>`
        : `<span class="badge-neutral">Seq pos #${siteObj.ungappedPos}</span>`;
      const refEntry = state.refMap ? state.refMap[siteObj.site - 1] : null;
      const refBadge = refEntry
        ? `<span class="badge-ref">Ref ${refEntry.refPos ? `#${refEntry.refPos}` : "gap"} (${esc(refEntry.refState)})</span>`
        : "";
      const ambBadge = siteObj.isAmbiguous ? `<span class="tag-ambig">Ambiguous</span>` : "";
      const heroColor = siteObj.isGap
        ? "#64748b"
        : GeneticCode.getResidueColor(siteObj.mlState, state.alphabet);

      const renderBarRow = (item, threshVal, threshTitle) => {
        const pct = (item.prob * 100).toFixed(1);
        const wPct = Math.max(0.5, item.prob * 100).toFixed(2);
        const col = item.isGap ? "#64748b" : GeneticCode.getResidueColor(item.state, state.alphabet);
        const aaHint = state.alphabet === "CODON" && !item.isGap
          ? ` <span class="muted">(${GeneticCode.translateCodon(item.state)})</span>`
          : "";
        const label = item.isGap ? `Gap (${item.state})` : item.state;
        return `
          <div class="dist-row">
            <div class="dist-state mono">${esc(label)}${aaHint}</div>
            <div class="dist-track">
              <div class="dist-fill" style="width:${wPct}%;background:${col}"></div>
              <div class="dist-thresh" style="left:${(threshVal * 100).toFixed(1)}%" title="${esc(threshTitle)}"></div>
            </div>
            <div class="dist-prob mono">${item.prob.toFixed(4)} <span class="muted">(${pct}%)</span></div>
          </div>
        `;
      };

      const displayFloor = Math.min(0.05, state.minProb);
      const primaryChars = charItems
        .filter((it, idx) => idx === 0 || it.prob >= displayFloor)
        .slice(0, 5);
      const minorChars = charItems.slice(primaryChars.length, 10);

      const renderMinorCollapse = (minorRowsHtml) => {
        if (!minorRowsHtml.length) return "";
        return `
          <details class="dist-minor-details">
            <summary>Show ${minorRowsHtml.length} minor state${minorRowsHtml.length === 1 ? "" : "s"} (&lt; ${displayFloor.toFixed(2)})</summary>
            <div class="dist-list dist-minor-list">${minorRowsHtml.join("")}</div>
          </details>
        `;
      };

      let barsSectionHtml = "";
      if (siteObj.isGap) {
        const gapBox = gapItem
          ? `<div class="dist-gap-box">${renderBarRow(gapItem, state.minGapProb, `min-gap-prob threshold (${state.minGapProb})`)}</div>`
          : "";
        const condBars = primaryChars
          .map((it) => renderBarRow(it, state.minProb, `ambiguity threshold (${state.minProb.toFixed(2)})`))
          .join("");
        const minorCondRows = minorChars
          .map((it) => renderBarRow(it, state.minProb, `ambiguity threshold (${state.minProb.toFixed(2)})`));
        barsSectionHtml = `
          ${gapBox}
          <div class="dist-section-label">Conditional state probabilities (if non-gap · IQ-TREE treats gaps as missing)</div>
          <div class="dist-list is-conditional">${condBars}</div>
          ${renderMinorCollapse(minorCondRows)}
        `;
      } else {
        const primaryRows = primaryChars
          .map((it) => renderBarRow(it, state.minProb, `ambiguity threshold (${state.minProb.toFixed(2)})`));
        const minorRows = minorChars
          .map((it) => renderBarRow(it, state.minProb, `ambiguity threshold (${state.minProb.toFixed(2)})`));

        if (gapItem && gapItem.prob >= displayFloor) {
          primaryRows.push(renderBarRow(gapItem, state.minGapProb, `min-gap-prob threshold (${state.minGapProb})`));
        } else if (gapItem && gapItem.prob >= 0.001) {
          minorRows.push(renderBarRow(gapItem, state.minGapProb, `min-gap-prob threshold (${state.minGapProb})`));
        }

        barsSectionHtml = `
          <div class="dist-list">${primaryRows.join("")}</div>
          ${renderMinorCollapse(minorRows)}
        `;
      }

      const ambigSites = state.analysis.sites.filter((s) => s.isAmbiguous).map((s) => s.site);
      const ambigIdx = ambigSites.indexOf(siteObj.site);
      const ambigCounter = ambigSites.length
        ? ` <span class="stepper-count mono">${ambigIdx >= 0 ? `${ambigIdx + 1}/` : ""}${ambigSites.length}</span>`
        : "";
      const mapBtnLabel = state.mapSiteOnTree
        ? `Mapped on tree ×`
        : `Map site #${siteObj.site} on tree`;

      host.innerHTML = `
        <div class="detail-head">
          <div class="detail-hero">
            <span class="hero-state-tile" style="background:${heroColor}">${esc(siteObj.mlState)}</span>
            <div>
              <h4>Alignment site ${siteObj.site} ${statusBadge} ${refBadge} ${ambBadge}</h4>
              <div class="detail-meta">
                ${siteObj.isGap
                  ? `Gap Prob.=${siteObj.gapPP.toFixed(4)} (binary JC2 model) · Conditional H: <span class="mono">${siteObj.entropy.toFixed(2)}</span> bits`
                  : `Posterior Prob.=${siteObj.mlPP.toFixed(4)} · Gap: <span class="mono">${siteObj.gapPP.toFixed(3)}</span> · H: <span class="mono">${siteObj.entropy.toFixed(2)}</span> bits`
                }
              </div>
            </div>
          </div>
          <div class="detail-steppers">
            <div class="stepper-group">
              <span class="stepper-lbl">Site</span>
              <div class="stepper-btns" role="group" aria-label="Step alignment site">
                <button type="button" class="stepper-btn" id="btn-prev-site" title="Previous site (← key)" aria-label="Previous site">‹</button>
                <button type="button" class="stepper-btn" id="btn-next-site" title="Next site (→ key)" aria-label="Next site">›</button>
              </div>
            </div>
            <div class="stepper-group">
              <span class="stepper-lbl">Ambiguous${ambigCounter}</span>
              <div class="stepper-btns" role="group" aria-label="Step ambiguous site">
                <button type="button" class="stepper-btn" id="btn-prev-ambig" title="Previous ambiguous site" aria-label="Previous ambiguous site"${ambigSites.length ? "" : " disabled"}>‹</button>
                <button type="button" class="stepper-btn" id="btn-next-ambig" title="Next ambiguous site" aria-label="Next ambiguous site"${ambigSites.length ? "" : " disabled"}>›</button>
              </div>
            </div>
          </div>
          <div class="detail-map-row">
            <button type="button" class="btn ${state.mapSiteOnTree ? "btn-primary" : "btn-accent-outline"} btn-xs detail-map-btn" id="btn-map-site-tree" title="Color the phylogenetic tree by ancestral and extant states at this site and highlight evolutionary transitions">${mapBtnLabel}</button>
          </div>
        </div>
        ${barsSectionHtml}
      `;

      host.querySelector("#btn-map-site-tree")?.addEventListener("click", () => {
        if (state.callbacks.onToggleMapSite) state.callbacks.onToggleMapSite();
      });

      host.querySelector("#btn-prev-site")?.addEventListener("click", () => {
        if (state.callbacks.onSelectSite && state.selectedSite > 1) {
          state.callbacks.onSelectSite(state.selectedSite - 1);
        }
      });
      host.querySelector("#btn-next-site")?.addEventListener("click", () => {
        if (state.callbacks.onSelectSite && state.selectedSite < state.analysis.sites.length) {
          state.callbacks.onSelectSite(state.selectedSite + 1);
        }
      });
      host.querySelector("#btn-prev-ambig")?.addEventListener("click", () => jumpAmbiguous(-1));
      host.querySelector("#btn-next-ambig")?.addEventListener("click", () => jumpAmbiguous(1));
    }

    function jumpAmbiguous(dir) {
      if (!state.analysis || !state.callbacks.onSelectSite) return;
      const ambigSites = state.analysis.sites.filter((s) => s.isAmbiguous).map((s) => s.site);
      if (!ambigSites.length) return;
      if (dir > 0) {
        const next = ambigSites.find((s) => s > state.selectedSite) ?? ambigSites[0];
        state.callbacks.onSelectSite(next);
      } else {
        const rev = ambigSites.slice().reverse();
        const prev = rev.find((s) => s < state.selectedSite) ?? ambigSites[ambigSites.length - 1];
        state.callbacks.onSelectSite(prev);
      }
    }

    function getFilteredTableRows() {
      if (!state.analysis) return [];
      const q = (state.tableSearch || "").trim().toLowerCase();
      const rows = state.analysis.sites.filter((s) => {
        if (state.tableFilter === "ambiguous" && !s.isAmbiguous) return false;
        if (state.tableFilter === "low" && (s.isGap || s.mlPP >= 0.80)) return false;
        if (state.tableFilter === "gaps" && !s.isGap) return false;
        if (q) {
          const hit =
            String(s.site) === q ||
            String(s.ungappedPos || "") === q ||
            s.mlState.toLowerCase().includes(q) ||
            (s.secondState || "").toLowerCase().includes(q);
          if (!hit) return false;
        }
        return true;
      });

      rows.sort((a, b) => {
        let va, vb;
        switch (state.sortCol) {
          case "ungapped": va = a.ungappedPos ?? 999999; vb = b.ungappedPos ?? 999999; break;
          case "refPos": va = (state.refMap && state.refMap[a.site - 1]?.refPos) ?? 999999; vb = (state.refMap && state.refMap[b.site - 1]?.refPos) ?? 999999; break;
          case "mlState": va = a.mlState; vb = b.mlState; break;
          case "mlPP": va = a.isGap ? -1 : a.mlPP; vb = b.isGap ? -1 : b.mlPP; break;
          case "secondState": va = a.secondState; vb = b.secondState; break;
          case "secondPP": va = a.secondPP; vb = b.secondPP; break;
          case "gapPP": va = a.gapPP; vb = b.gapPP; break;
          case "entropy": va = a.entropy; vb = b.entropy; break;
          default: va = a.site; vb = b.site;
        }
        const cmp = typeof va === "number" ? va - vb : String(va).localeCompare(String(vb));
        return state.sortAsc ? cmp : -cmp;
      });
      return rows;
    }

    function renderTable() {
      const host = els.tableHost;
      if (!host || !state.analysis) return;

      const rows = getFilteredTableRows();
      const hasRef = !!state.refMap;
      const cols = [
        { key: "site", label: "Align pos", tip: "1-based column position in the multiple sequence alignment (including gaps)", num: true },
        { key: "ungapped", label: "Seq pos", tip: "1-based ungapped residue position in this sequence", num: true },
        ...(hasRef ? [{ key: "refPos", label: "Ref pos", tip: `1-based position in ${state.refSeqId}`, num: true }] : []),
        { key: "mlState", label: "ML", num: false },
        { key: "mlPP", label: "ML Prob.", num: true },
        { key: "secondState", label: "2nd", num: false },
        { key: "secondPP", label: "2nd Prob.", num: true },
        { key: "gapPP", label: "Gap Prob.", num: true },
        { key: "entropy", label: "H (bits)", tip: "Shannon entropy in bits (0 = certain single state; higher = greater ambiguity)", num: true },
      ];

      const ths = cols
        .map((c) => {
          const arrow = state.sortCol === c.key ? (state.sortAsc ? " ▲" : " ▼") : "";
          const tipAttr = c.tip ? ` title="${esc(c.tip)}"` : "";
          return `<th class="${c.num ? "num" : ""}" data-col="${c.key}"${tipAttr}>${c.label}${arrow}</th>`;
        })
        .join("");

      const body =
        rows.length === 0
          ? `<tr class="tbl-empty"><td colspan="${cols.length}">No sites match the current filter.</td></tr>`
          : rows
              .slice(0, 600)
              .map((s) => {
                const sel = s.site === state.selectedSite ? "is-selected" : "";
                const uTxt = s.ungappedPos ? String(s.ungappedPos) : "—";
                const refEntry = hasRef ? state.refMap[s.site - 1] : null;
                const refCell = hasRef
                  ? `<td class="num">${refEntry && refEntry.refPos ? `${refEntry.refPos} (${esc(refEntry.refState)})` : "—"}</td>`
                  : "";
                const ppCol = GeneticCode.confidenceBandColor(s.mlPP);
                const mlProbCell = s.isGap
                  ? `<td class="num muted" title="Inferred gap — see Gap Prob.">—</td>`
                  : `<td class="num" style="color:${ppCol};font-weight:600">${s.mlPP.toFixed(3)}</td>`;
                return `
                  <tr class="${sel}" data-site="${s.site}">
                    <td class="num">${s.site}</td>
                    <td class="num">${uTxt}</td>
                    ${refCell}
                    <td class="mono"><strong>${esc(s.mlState)}</strong></td>
                    ${mlProbCell}
                    <td class="mono">${esc(s.secondState || "—")}</td>
                    <td class="num">${s.secondState ? s.secondPP.toFixed(3) : "—"}</td>
                    <td class="num">${s.gapPP.toFixed(3)}</td>
                    <td class="num">${s.entropy.toFixed(2)}</td>
                  </tr>
                `;
              })
              .join("");

      const truncNote = rows.length > 600 ? `<div class="tbl-trunc-note">Showing first 600 of ${rows.length} rows (use Export TSV for full table).</div>` : "";

      host.innerHTML = `
        <table class="data-table">
          <thead><tr>${ths}</tr></thead>
          <tbody>${body}</tbody>
        </table>
        ${truncNote}
      `;

      host.querySelectorAll("th[data-col]").forEach((th) => {
        th.addEventListener("click", () => {
          const col = th.dataset.col;
          if (state.sortCol === col) state.sortAsc = !state.sortAsc;
          else {
            state.sortCol = col;
            state.sortAsc = col === "site" || col === "ungapped";
          }
          renderTable();
        });
      });

      host.querySelectorAll("tbody tr[data-site]").forEach((tr) => {
        tr.addEventListener("click", () => {
          const site = parseInt(tr.dataset.site, 10);
          if (state.callbacks.onSelectSite) state.callbacks.onSelectSite(site);
        });
      });
    }

    function highlightTableRow() {
      if (!els.tableHost) return;
      els.tableHost.querySelectorAll("tbody tr[data-site]").forEach((tr) => {
        tr.classList.toggle("is-selected", parseInt(tr.dataset.site, 10) === state.selectedSite);
      });
    }

    function exportTableTsv() {
      const rows = getFilteredTableRows();
      const hasRef = !!state.refMap;
      const header = [
        "Node", "Aln_Site", "Seq_Pos",
        ...(hasRef ? [`Ref_Pos_${state.refSeqId}`] : []),
        "ML_State", "ML_Prob", "Second_State", "Second_Prob", "Gap_Prob", "Entropy_bits", "Ambiguous", "Gap",
      ].join("\t");
      const lines = rows.map((s) => {
        const refPos = hasRef ? (state.refMap[s.site - 1]?.refPos ?? "") : null;
        return [
          state.selectedNodeId,
          s.site,
          s.ungappedPos ?? "",
          ...(hasRef ? [refPos] : []),
          s.mlState,
          s.isGap ? "" : s.mlPP.toFixed(5),
          s.secondState || "",
          s.secondState ? s.secondPP.toFixed(5) : "",
          s.gapPP.toFixed(5),
          s.entropy.toFixed(4),
          s.isAmbiguous ? "TRUE" : "FALSE",
          s.isGap ? "TRUE" : "FALSE",
        ].join("\t");
      });
      return [header].concat(lines).join("\n") + "\n";
    }

    function renderAll() {
      renderKpis();
      renderPlot();
      renderDetail();
      renderTable();
    }

    return {
      setCallbacks,
      update,
      render: renderAll,
      setSelectedSite,
      setXAxisMode: (m) => { state.xAxisMode = m; renderPlot(); },
      setZoom: (z) => { state.zoom = Math.max(1, Math.min(8, z)); renderPlot(); },
      setTableFilter: (f) => { state.tableFilter = f; renderTable(); },
      setTableSearch: (q) => { state.tableSearch = q; renderTable(); },
      exportTableTsv,
      getPlotSvg: () => state.lastPlotSvg,
    };
  }

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.SiteView = { createSiteView };
})(typeof window !== "undefined" ? window : globalThis);
