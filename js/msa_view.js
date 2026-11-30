/* High-performance Canvas MSA viewer with compact PP histogram & inline top-N candidate readout */
(function (root) {
  "use strict";

  const GeneticCode = root.AncseqViewer.GeneticCode;
  const Analysis = root.AncseqViewer.Analysis;
  const Newick = root.AncseqViewer.Newick;
  const TreeView = root.AncseqViewer.TreeView;

  const RULER_H = 22;
  const HIST_H = 34;

  function esc(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function createMsaView(els) {
    const state = {
      dataset: null,
      summaries: new Map(),
      selectedNodeId: null,
      selectedSite: 1,
      minProb: 0.20,
      minGapProb: 0.50,
      alphabet: "AA",
      colorMode: "diff", // 'diff' | 'chemistry' | 'pp'
      zoomLevel: "normal", // 'compact' | 'normal' | 'large'
      layoutMode: "aligned", // 'aligned' | 'list'
      showAncestors: true,
      showExtant: true,
      siteMap: null,
      treeMode: "phylogram",
      treeLadderize: "up",
      treeLabelMode: "smart",
      treeBootMode: "all",
      treeColorByPP: true,
      refRow: null,
      refAnalysis: null,
      nodeAnalyses: new Map(),
      listRows: [],
      alignedRows: [],
      nSites: 0,
      alignedTreeView: null,
      callbacks: {},
    };

    const ZOOM_CELL = {
      compact: { cw: 9, ch: 18, font: 9.5 },
      normal: { cw: 14, ch: 22, font: 11 },
      large: { cw: 20, ch: 26, font: 12.5 },
    };

    function getPal() {
      const isDark = typeof document !== "undefined" && document.documentElement.dataset.theme === "dark";
      return isDark
        ? {
            rulerBg: "#172033",
            rulerBorder: "#1f2937",
            rulerText: "#94a3b8",
            histGuide: "rgba(148, 163, 184, 0.22)",
            histGap: "#64748b",
            histDot: "#818cf8",
            refRowBg: "rgba(20, 184, 166, 0.16)",
            refLine: "#14b8a6",
            gapBg: "#1e293b",
            gapText: "#64748b",
            sameDot: "#475569",
            selBorder: "#14b8a6",
            rowStripe: "rgba(255, 255, 255, 0.02)",
          }
        : {
            rulerBg: "#f8fafc",
            rulerBorder: "#e5eaf0",
            rulerText: "#475569",
            histGuide: "rgba(100, 116, 139, 0.22)",
            histGap: "#94a3b8",
            histDot: "#4f46e5",
            refRowBg: "#f0fdfa",
            refLine: "#0f766e",
            gapBg: "#f1f5f9",
            gapText: "#64748b",
            sameDot: "#94a3b8",
            selBorder: "#0f766e",
            rowStripe: "rgba(15, 23, 42, 0.015)",
          };
    }

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function ensureAlignedTreeView() {
      if (!state.alignedTreeView && els.alignedTreeHost) {
        state.alignedTreeView = TreeView.createTreeView(els.alignedTreeHost, null, null);
        state.alignedTreeView.setCallbacks({
          onSelectNode: (nodeId) => state.callbacks.onSelectNode && state.callbacks.onSelectNode(nodeId),
          onSelectBranch: (ancId, descId) => state.callbacks.onSelectBranch && state.callbacks.onSelectBranch(ancId, descId),
          onSelectTip: (tipId) => state.callbacks.onCompareTip && state.callbacks.onCompareTip(tipId),
        });
      }
    }

    function buildRows() {
      if (!state.dataset) return;
      const ds = state.dataset;

      // Ensure tree ladderize order matches before reading leaf display order
      Newick.ladderize(ds.tree, state.treeLadderize);

      const refAnalysis = Analysis.analyzeNode(ds, state.selectedNodeId, {
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: state.alphabet,
      });
      if (!refAnalysis) return;
      state.refAnalysis = refAnalysis;
      state.nodeAnalyses = new Map([[state.selectedNodeId, refAnalysis]]);
      state.nSites = refAnalysis.sites.length;

      const refRow = {
        id: state.selectedNodeId,
        label: `${state.selectedNodeId} (selected)`,
        isExtant: false,
        isRef: true,
        tokens: refAnalysis.sites.map((s) => s.mlState),
        pps: refAnalysis.sites.map((s) => (s.isGap ? s.gapPP : s.mlPP)),
      };
      state.refRow = refRow;

      const order = Newick.getDisplayOrder(ds.tree);
      const listRows = [refRow];

      if (state.showAncestors) {
        for (const node of order.internals) {
          if (node.id === state.selectedNodeId || !ds.probs[node.id]) continue;
          const a = Analysis.analyzeNode(ds, node.id, {
            minProb: state.minProb,
            minGapProb: state.minGapProb,
            alphabet: state.alphabet,
          });
          if (!a) continue;
          state.nodeAnalyses.set(node.id, a);
          listRows.push({
            id: node.id,
            label: node.id,
            isExtant: false,
            isRef: false,
            tokens: a.sites.map((s) => s.mlState),
            pps: a.sites.map((s) => (s.isGap ? s.gapPP : s.mlPP)),
          });
        }
      }

      const alignedRows = [];
      if (ds.extantSeqs.size > 0) {
        const gapTok = state.alphabet === "CODON" ? "---" : "-";
        for (const leaf of order.leaves) {
          const toks = Analysis.getExtantAlignedStates(ds, leaf.id, state.alphabet);
          const rowObj = toks
            ? {
                id: leaf.id,
                label: leaf.id,
                isExtant: true,
                isRef: false,
                isMissingSeq: false,
                tokens: toks,
                pps: null,
              }
            : {
                id: leaf.id,
                label: `${leaf.id} (missing seq)`,
                isExtant: true,
                isRef: false,
                isMissingSeq: true,
                tokens: new Array(state.nSites).fill(gapTok),
                pps: null,
              };
          alignedRows.push(rowObj);
          if (state.showExtant) listRows.push(rowObj);
        }
      }

      state.listRows = listRows;
      state.alignedRows = alignedRows;
    }

    function update({
      dataset,
      summaries,
      selectedNodeId,
      selectedSite,
      minProb,
      minGapProb,
      alphabet,
      siteMap,
      treeMode,
      treeLadderize,
      treeLabelMode,
      treeBootMode,
      treeColorByPP,
    }) {
      state.dataset = dataset;
      if (summaries) state.summaries = summaries;
      state.selectedNodeId = selectedNodeId;
      state.selectedSite = selectedSite || 1;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      state.alphabet = alphabet;
      if (siteMap !== undefined) state.siteMap = siteMap;
      if (treeMode !== undefined) state.treeMode = treeMode;
      if (treeLadderize !== undefined) state.treeLadderize = treeLadderize;
      if (treeLabelMode !== undefined) state.treeLabelMode = treeLabelMode;
      if (treeBootMode !== undefined) state.treeBootMode = treeBootMode;
      if (treeColorByPP !== undefined) state.treeColorByPP = treeColorByPP;

      buildRows();
      render();
    }

    function setSelectedSite(site) {
      state.selectedSite = site;
      render();
    }

    function renderCandidateReadout(site, row, isIdleSelected = false) {
      if (!els.readout || !state.refAnalysis) return;
      if (!site || site < 1 || site > state.nSites) {
        els.readout.innerHTML = `<span class="muted">Hover any alignment column or histogram bar to see candidate probabilities · Click to select site</span>`;
        return;
      }

      const useRowNode = row && !row.isExtant && state.nodeAnalyses.has(row.id);
      const targetNodeId = useRowNode ? row.id : state.selectedNodeId;
      const targetAnalysis = useRowNode ? state.nodeAnalyses.get(row.id) : state.refAnalysis;
      const siteObj = targetAnalysis?.sites?.[site - 1];
      if (!targetAnalysis || !siteObj) return;

      const dist = Analysis.getSiteDistribution(targetAnalysis, site);
      const gapItem = dist.find((d) => d.isGap);
      const charItems = dist.filter((d) => !d.isGap);
      const displayFloor = Math.min(0.05, state.minProb);
      const topCands = charItems
        .filter((it, idx) => idx === 0 || it.prob >= displayFloor)
        .slice(0, 5);

      const uTxt = siteObj.ungappedPos ? ` <span class="muted">(Seq #${siteObj.ungappedPos})</span>` : ` <span class="muted">(gap)</span>`;
      const selTag = isIdleSelected ? ` <span class="msa-ro-tag is-sel">Selected</span>` : "";

      let contextHtml = "";
      if (row && row.isExtant) {
        const tok = row.tokens[site - 1] || "-";
        contextHtml =
          `<span class="msa-ro-context">` +
          `<strong>${esc(row.id)}</strong> <span class="msa-ro-tag">extant</span> ` +
          `<code class="msa-ro-tok">${esc(tok)}</code> · Align pos <strong>${site}</strong>` +
          `<span class="msa-ro-sep">|</span><span class="muted">${esc(targetNodeId)}:</span>` +
          `</span>`;
      } else {
        contextHtml =
          `<span class="msa-ro-context">` +
          `<strong>${esc(targetNodeId)}</strong> · Align pos <strong>${site}</strong>${uTxt}${selTag}` +
          `</span>`;
      }

      const candChips = topCands
        .map((it, idx) => {
          const col = GeneticCode.getResidueColor(it.state, state.alphabet);
          const isTop = idx === 0 && !siteObj.isGap;
          const isAlt = idx >= 1 && !siteObj.isGap && it.prob >= state.minProb;
          const cls = isTop ? "msa-cand-chip is-top" : isAlt ? "msa-cand-chip is-alt" : "msa-cand-chip";
          const pctW = Math.max(3, Math.min(100, it.prob * 100)).toFixed(1);
          return (
            `<span class="${cls}" title="${esc(it.state)}: ${(it.prob * 100).toFixed(1)}%">` +
            `<span class="msa-cand-res" style="background:${col}">${esc(it.state)}</span>` +
            `<span class="msa-cand-prob mono">${it.prob.toFixed(3)}</span>` +
            `<span class="msa-cand-bar"><i style="width:${pctW}%;background:${col}"></i></span>` +
            `</span>`
          );
        })
        .join("");

      const gapProb = gapItem ? gapItem.prob : siteObj.gapPP;
      const gapChip =
        `<span class="msa-cand-chip is-gap${siteObj.isGap ? " is-gap-called" : ""}" title="Inferred gap probability">` +
        `<span class="msa-cand-gap-lbl">Gap</span>` +
        `<span class="msa-cand-prob mono">${gapProb.toFixed(3)}</span>` +
        `</span>`;

      els.readout.innerHTML =
        `${contextHtml}` +
        `<span class="msa-cand-list">${siteObj.isGap ? `${gapChip}${candChips}` : `${candChips}${gapChip}`}</span>`;
    }

    const MAX_CANVAS_PHYS_W = 8192;
    const virtualWindows = new WeakMap();

    function ensureCanvasStage(canvasEl, totalW, totalH) {
      let stage = canvasEl.parentElement;
      if (!stage || !stage.classList.contains("msa-canvas-stage")) {
        stage = document.createElement("div");
        stage.className = "msa-canvas-stage";
        canvasEl.parentNode.insertBefore(stage, canvasEl);
        stage.appendChild(canvasEl);
      }
      stage.style.position = "relative";
      stage.style.width = `${totalW}px`;
      stage.style.height = `${totalH}px`;
      return stage;
    }

    function drawCells(ctx, rows, refRow, startY, cw, ch, baseFont, pal, totalH, cStart = 0, cEnd = state.nSites) {
      const nSites = state.nSites;
      const showLetters = cw >= 11;
      const sliceX = cStart * cw;
      const sliceW = Math.max(0, (cEnd - cStart) * cw);
      ctx.font = `${baseFont}px Menlo, Consolas, monospace`;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";

      for (let rIdx = 0; rIdx < rows.length; rIdx++) {
        const row = rows[rIdx];
        const y = startY + rIdx * ch;

        if (row.isRef) {
          ctx.fillStyle = pal.refRowBg;
          ctx.fillRect(sliceX, y, sliceW, ch);
        } else if (rIdx % 2 === 1) {
          ctx.fillStyle = pal.rowStripe;
          ctx.fillRect(sliceX, y, sliceW, ch);
        }

        for (let cIdx = cStart; cIdx < cEnd; cIdx++) {
          const tok = row.tokens[cIdx] || "-";
          const refTok = refRow.tokens[cIdx] || "-";
          const x = cIdx * cw;
          const isGap = tok === "-" || tok === "---";
          const isSameAsRef = !row.isRef && tok === refTok;

          let bg = null;
          let fg = "#0f172a";

          if (state.colorMode === "pp" && row.pps) {
            if (isGap) {
              bg = pal.gapBg;
              fg = pal.gapText;
            } else {
              bg = GeneticCode.confidenceColor(row.pps[cIdx]);
              fg = "#ffffff";
            }
          } else if (state.colorMode === "diff") {
            if (row.isRef) {
              bg = isGap ? pal.gapBg : GeneticCode.getResidueColor(tok, state.alphabet);
              fg = isGap ? pal.gapText : "#ffffff";
            } else if (isSameAsRef) {
              bg = null;
              fg = pal.sameDot;
            } else {
              bg = isGap ? pal.gapBg : GeneticCode.getResidueColor(tok, state.alphabet);
              fg = isGap ? pal.gapText : "#ffffff";
            }
          } else {
            bg = isGap ? pal.gapBg : GeneticCode.getResidueColor(tok, state.alphabet);
            fg = isGap ? pal.gapText : "#ffffff";
          }

          if (bg) {
            ctx.fillStyle = bg;
            ctx.fillRect(x + 0.5, y + 0.5, cw - 1, ch - 1);
          }

          if (showLetters) {
            ctx.fillStyle = fg;
            const chText = state.colorMode === "diff" && !row.isRef && isSameAsRef ? "·" : tok;
            ctx.fillText(chText, x + cw / 2, y + ch / 2 + 0.5);
          }
        }

        if (row.isRef) {
          ctx.strokeStyle = pal.refLine;
          ctx.lineWidth = 1.5;
          ctx.beginPath();
          ctx.moveTo(sliceX, y + ch - 0.5);
          ctx.lineTo(sliceX + sliceW, y + ch - 0.5);
          ctx.stroke();
        }
      }

      const selIdx = state.selectedSite - 1;
      if (state.selectedSite >= 1 && state.selectedSite <= nSites && selIdx >= cStart && selIdx < cEnd) {
        const sx = selIdx * cw;
        ctx.strokeStyle = pal.selBorder;
        ctx.lineWidth = 1.6;
        ctx.strokeRect(sx + 0.5, 0.5, cw - 1, totalH - 1);
      }
    }

    function drawRuler(ctx, rulerH, cw, pal, cStart = 0, cEnd = state.nSites) {
      const sliceX = cStart * cw;
      const sliceW = Math.max(0, (cEnd - cStart) * cw);
      ctx.fillStyle = pal.rulerBg;
      ctx.fillRect(sliceX, 0, sliceW, rulerH);
      ctx.strokeStyle = pal.rulerBorder;
      ctx.beginPath();
      ctx.moveTo(sliceX, rulerH - 0.5);
      ctx.lineTo(sliceX + sliceW, rulerH - 0.5);
      ctx.stroke();

      ctx.fillStyle = pal.rulerText;
      ctx.font = "10px Menlo, Consolas, monospace";
      ctx.textBaseline = "middle";
      ctx.textAlign = "center";
      const tickStep = cw < 10 ? 20 : 10;
      for (let s = cStart + 1; s <= cEnd; s++) {
        if (s === 1 || s % tickStep === 0) {
          ctx.fillText(String(s), (s - 0.5) * cw, rulerH / 2);
        }
      }
    }

    function drawPpHistogram(ctx, startY, histH, cw, pal, cStart = 0, cEnd = state.nSites) {
      if (!state.refAnalysis) return;
      const sites = state.refAnalysis.sites;
      const sliceX = cStart * cw;
      const sliceW = Math.max(0, (cEnd - cStart) * cw);

      ctx.fillStyle = pal.rulerBg;
      ctx.fillRect(sliceX, startY, sliceW, histH);

      const topPad = 5;
      const bottomPad = 2;
      const plotH = Math.max(10, histH - topPad - bottomPad);
      const baseLineY = startY + topPad + plotH;

      // Subtle p = 0.5 and p = 0.8 guides
      ctx.save();
      ctx.strokeStyle = pal.histGuide;
      ctx.lineWidth = 1;
      ctx.setLineDash([2, 3]);
      for (const lv of [0.5, 0.8]) {
        const gy = Math.round(startY + topPad + (1 - lv) * plotH) + 0.5;
        ctx.beginPath();
        ctx.moveTo(sliceX, gy);
        ctx.lineTo(sliceX + sliceW, gy);
        ctx.stroke();
      }
      ctx.restore();

      const gap = cw >= 12 ? 2 : 1;
      const barW = Math.max(1.5, cw - gap);
      const padX = (cw - barW) / 2;

      for (let cIdx = cStart; cIdx < cEnd; cIdx++) {
        const s = sites[cIdx];
        if (!s) continue;
        const bx = cIdx * cw + padX;
        if (s.isGap) {
          const bh = Math.max(1.5, s.gapPP * plotH);
          ctx.fillStyle = pal.histGap;
          ctx.fillRect(bx, baseLineY - bh, barW, bh);
        } else {
          const bh = Math.max(1.5, s.mlPP * plotH);
          const by = baseLineY - bh;
          ctx.fillStyle = GeneticCode.confidenceBandColor(s.mlPP);
          ctx.fillRect(bx, by, barW, bh);
          if (s.isAmbiguous) {
            ctx.fillStyle = pal.histDot;
            ctx.beginPath();
            ctx.arc(cIdx * cw + cw / 2, Math.max(startY + 2.5, by - 2.3), cw >= 12 ? 1.8 : 1.2, 0, Math.PI * 2);
            ctx.fill();
          }
        }
      }

      ctx.strokeStyle = pal.rulerBorder;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(sliceX, startY + histH - 0.5);
      ctx.lineTo(sliceX + sliceW, startY + histH - 0.5);
      ctx.stroke();
    }

    function renderWindowedCanvas(canvasEl, scrollContainer, totalW, totalH, dpr, cw, renderSliceFn, forceDraw) {
      if (!canvasEl) return;
      ensureCanvasStage(canvasEl, totalW, totalH);
      const nSites = state.nSites;
      const useVirtual = totalW * dpr > MAX_CANVAS_PHYS_W;
      let cStart = 0;
      let cEnd = nSites;
      if (useVirtual && scrollContainer) {
        const sLeft = scrollContainer.scrollLeft || 0;
        const viewW = Math.max(500, scrollContainer.clientWidth || 800);
        const prev = virtualWindows.get(canvasEl);
        if (!forceDraw && prev && prev.totalW === totalW && prev.cw === cw) {
          const leftMarginOk = prev.cStart === 0 || sLeft >= (prev.cStart + 4) * cw;
          const rightMarginOk = prev.cEnd === nSites || sLeft + viewW <= (prev.cEnd - 4) * cw;
          if (leftMarginOk && rightMarginOk) return;
        }
        const padCols = Math.max(20, Math.ceil((viewW * 0.5) / cw));
        cStart = Math.max(0, Math.floor(sLeft / cw) - padCols);
        cEnd = Math.min(nSites, Math.ceil((sLeft + viewW) / cw) + padCols);
      }

      const sliceLeft = cStart * cw;
      const sliceW = useVirtual ? Math.max(cw, Math.ceil((cEnd - cStart) * cw)) : totalW;
      canvasEl.width = Math.round(sliceW * dpr);
      canvasEl.height = Math.round(totalH * dpr);
      canvasEl.style.width = `${sliceW}px`;
      canvasEl.style.height = `${totalH}px`;
      canvasEl.style.position = "absolute";
      canvasEl.style.left = `${sliceLeft}px`;
      canvasEl.style.top = "0px";

      const ctx = canvasEl.getContext("2d");
      ctx.setTransform(dpr, 0, 0, dpr, -sliceLeft * dpr, 0);
      ctx.clearRect(sliceLeft, 0, sliceW, totalH);
      renderSliceFn(ctx, cStart, cEnd);

      virtualWindows.set(canvasEl, {
        totalW,
        cw,
        cStart,
        cEnd,
        redraw: () => renderWindowedCanvas(canvasEl, scrollContainer, totalW, totalH, dpr, cw, renderSliceFn, false),
      });
    }

    function renderAlignedMode(cw, ch, baseFont, pal) {
      const ds = state.dataset;
      if (!state.refRow || !state.alignedRows.length) return;

      ensureAlignedTreeView();

      const nSites = state.nSites;
      const W = Math.max(200, Math.ceil(nSites * cw));
      const dpr = Math.min(2, window.devicePixelRatio || 1);

      // Header canvas: Ruler (22px) + PP Histogram (34px) + Pinned Selected Ancestral Node Row (ch px)
      const cellsY = RULER_H + HIST_H;
      const hdrH = cellsY + ch;
      if (els.alignedHeaderCanvas) {
        renderWindowedCanvas(
          els.alignedHeaderCanvas,
          els.alignedScroll || els.alignedHeaderScroll,
          W,
          hdrH,
          dpr,
          cw,
          (ctx, cStart, cEnd) => {
            drawRuler(ctx, RULER_H, cw, pal, cStart, cEnd);
            drawPpHistogram(ctx, RULER_H, HIST_H, cw, pal, cStart, cEnd);
            drawCells(ctx, [state.refRow], state.refRow, cellsY, cw, ch, baseFont, pal, hdrH, cStart, cEnd);
          },
          true
        );
      }

      if (els.alignedRefLabel) {
        els.alignedRefLabel.style.height = `${ch}px`;
        els.alignedRefLabel.style.lineHeight = `${ch}px`;
        els.alignedRefLabel.textContent = `${state.selectedNodeId} (selected reference)`;
      }

      // Synchronized Tree SVG (exact height = alignedRows.length * ch)
      if (state.alignedTreeView) {
        state.alignedTreeView.setOptions({
          mode: state.treeMode,
          ladderize: state.treeLadderize,
          labelMode: state.treeLabelMode,
          bootMode: state.treeBootMode,
          colorByPP: state.treeColorByPP,
          siteMap: state.siteMap,
          alignMode: true,
          fixedRowH: ch,
          showTipLabels: false,
        });
        state.alignedTreeView.updateData(ds, state.summaries, {
          selectedNodeId: state.selectedNodeId,
          siteMap: state.siteMap,
          alignMode: true,
          fixedRowH: ch,
          showTipLabels: false,
        });
      }

      // Tip labels column
      if (els.alignedLabels) {
        els.alignedLabels.innerHTML = state.alignedRows
          .map(
            (r) =>
              `<div class="msa-row-label is-extant${r.isMissingSeq ? " muted" : ""}" style="height:${ch}px;line-height:${ch}px" data-id="${esc(r.id)}" title="${esc(r.label)}">${esc(r.label)}</div>`
          )
          .join("");
        els.alignedLabels.querySelectorAll(".msa-row-label").forEach((div) => {
          div.addEventListener("click", () => {
            if (state.callbacks.onCompareTip) state.callbacks.onCompareTip(div.dataset.id);
          });
        });
      }

      // Body canvas (extant rows only, exact height = alignedRows.length * ch)
      const bodyH = state.alignedRows.length * ch;
      if (els.alignedCanvas) {
        renderWindowedCanvas(
          els.alignedCanvas,
          els.alignedScroll,
          W,
          bodyH,
          dpr,
          cw,
          (ctx, cStart, cEnd) => {
            drawCells(ctx, state.alignedRows, state.refRow, 0, cw, ch, baseFont, pal, bodyH, cStart, cEnd);
          },
          true
        );
      }

      if (els.alignedHeaderScroll && els.alignedScroll) {
        els.alignedHeaderScroll.scrollLeft = els.alignedScroll.scrollLeft;
      }
    }

    function renderListMode(cw, ch, baseFont, pal) {
      if (!els.canvas || !els.labelList || !state.listRows.length) return;
      const cellsY = RULER_H + HIST_H;
      const nSites = state.nSites;
      const W = Math.max(200, Math.ceil(nSites * cw));
      const H = cellsY + state.listRows.length * ch;

      els.labelList.innerHTML =
        `<div class="msa-label-ruler" style="height:${RULER_H}px">Sequence (${state.listRows.length})</div>` +
        `<div class="msa-pp-axis-row" style="height:${HIST_H}px"><span class="msa-pp-axis-title">Posterior Prob.</span><span class="msa-pp-axis-ticks mono"><span>1.0</span><span>0.0</span></span></div>` +
        state.listRows
          .map((r) => {
            const cls = [
              "msa-row-label",
              r.isRef ? "is-ref" : "",
              r.isExtant ? "is-extant" : "is-anc",
              r.isMissingSeq ? "muted" : "",
            ].filter(Boolean).join(" ");
            return `<div class="${cls}" style="height:${ch}px;line-height:${ch}px" data-id="${esc(r.id)}" data-extant="${r.isExtant ? "1" : "0"}" title="${esc(r.label)}">${esc(r.label)}</div>`;
          })
          .join("");

      els.labelList.querySelectorAll(".msa-row-label").forEach((div) => {
        div.addEventListener("click", () => {
          const id = div.dataset.id;
          const isExt = div.dataset.extant === "1";
          if (!isExt && state.callbacks.onSelectNode) {
            state.callbacks.onSelectNode(id);
          } else if (isExt && state.callbacks.onCompareTip) {
            state.callbacks.onCompareTip(id);
          }
        });
      });

      const dpr = Math.min(2, window.devicePixelRatio || 1);
      renderWindowedCanvas(
        els.canvas,
        els.scrollWrap,
        W,
        H,
        dpr,
        cw,
        (ctx, cStart, cEnd) => {
          drawRuler(ctx, RULER_H, cw, pal, cStart, cEnd);
          drawPpHistogram(ctx, RULER_H, HIST_H, cw, pal, cStart, cEnd);
          drawCells(ctx, state.listRows, state.refRow, cellsY, cw, ch, baseFont, pal, H, cStart, cEnd);
        },
        true
      );
    }

    function render() {
      if (!state.dataset || !state.refRow) return;
      const hasExtant = state.dataset.extantSeqs.size > 0;
      if (els.extantNotice) els.extantNotice.hidden = hasExtant;

      const useAligned = state.layoutMode === "aligned" && hasExtant;
      if (els.alignedShell) els.alignedShell.hidden = !useAligned;
      if (els.listShell) els.listShell.hidden = useAligned;
      if (els.listOnlyToggles) els.listOnlyToggles.hidden = useAligned;

      const baseCell = ZOOM_CELL[state.zoomLevel] || ZOOM_CELL.normal;
      const cw = state.alphabet === "CODON" ? baseCell.cw * 2.2 : baseCell.cw;
      const ch = baseCell.ch;
      const pal = getPal();

      if (useAligned) {
        renderAlignedMode(cw, ch, baseCell.font, pal);
      } else {
        renderListMode(cw, ch, baseCell.font, pal);
      }
      renderCandidateReadout(state.selectedSite, state.refRow, true);
    }

    function attachCanvasEvents(canvasEl, rowsGetter, headerTopOffset) {
      if (!canvasEl) return;
      const getCell = (evt) => {
        const rect = canvasEl.getBoundingClientRect();
        const offsetLeft = parseFloat(canvasEl.style.left) || 0;
        const x = evt.clientX - rect.left + offsetLeft;
        const y = evt.clientY - rect.top;
        const baseCell = ZOOM_CELL[state.zoomLevel] || ZOOM_CELL.normal;
        const cw = state.alphabet === "CODON" ? baseCell.cw * 2.2 : baseCell.cw;
        const ch = baseCell.ch;
        const site = Math.floor(x / cw) + 1;
        const inHeaderBands = headerTopOffset > 0 && y >= 0 && y < headerTopOffset;
        const rowIdx = inHeaderBands ? 0 : Math.floor((y - headerTopOffset) / ch);
        return { site, rowIdx };
      };

      canvasEl.addEventListener("mousemove", (evt) => {
        const rows = rowsGetter();
        if (!els.readout || !rows.length) return;
        const { site, rowIdx } = getCell(evt);
        if (site < 1 || site > state.nSites || rowIdx < 0 || rowIdx >= rows.length) {
          renderCandidateReadout(state.selectedSite, state.refRow, true);
          return;
        }
        renderCandidateReadout(site, rows[rowIdx], false);
      });

      canvasEl.addEventListener("mouseleave", () => {
        renderCandidateReadout(state.selectedSite, state.refRow, true);
      });

      canvasEl.addEventListener("click", (evt) => {
        const { site } = getCell(evt);
        if (site >= 1 && site <= state.nSites && state.callbacks.onSelectSite) {
          state.callbacks.onSelectSite(site);
        }
      });
    }

    function attachEvents() {
      const headerTopOffset = RULER_H + HIST_H;
      attachCanvasEvents(els.canvas, () => state.listRows, headerTopOffset);
      attachCanvasEvents(els.alignedCanvas, () => state.alignedRows, 0);
      attachCanvasEvents(els.alignedHeaderCanvas, () => (state.refRow ? [state.refRow] : []), headerTopOffset);

      if (els.scrollWrap && els.labelList) {
        els.scrollWrap.addEventListener("scroll", () => {
          els.labelList.scrollTop = els.scrollWrap.scrollTop;
          virtualWindows.get(els.canvas)?.redraw?.();
        });
      }

      if (els.alignedScroll && els.alignedHeaderScroll) {
        els.alignedScroll.addEventListener("scroll", () => {
          els.alignedHeaderScroll.scrollLeft = els.alignedScroll.scrollLeft;
          virtualWindows.get(els.alignedHeaderCanvas)?.redraw?.();
          virtualWindows.get(els.alignedCanvas)?.redraw?.();
        });
      }
    }

    attachEvents();

    return {
      setCallbacks,
      update,
      render,
      setSelectedSite,
      getLayoutMode: () => state.layoutMode,
      setLayoutMode: (m) => { state.layoutMode = m; render(); },
      setColorMode: (m) => { state.colorMode = m; render(); },
      setZoomLevel: (z) => { state.zoomLevel = z; render(); },
      setShowAncestors: (v) => { state.showAncestors = !!v; buildRows(); render(); },
      setShowExtant: (v) => { state.showExtant = !!v; buildRows(); render(); },
      scrollToSite: (site) => {
        const baseCell = ZOOM_CELL[state.zoomLevel] || ZOOM_CELL.normal;
        const cw = state.alphabet === "CODON" ? baseCell.cw * 2.2 : baseCell.cw;
        const left = Math.max(0, (site - 10) * cw);
        if (els.scrollWrap) els.scrollWrap.scrollLeft = left;
        if (els.alignedScroll) {
          els.alignedScroll.scrollLeft = left;
          if (els.alignedHeaderScroll) els.alignedHeaderScroll.scrollLeft = left;
        }
      },
    };
  }

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.MsaView = { createMsaView };
})(typeof window !== "undefined" ? window : globalThis);
