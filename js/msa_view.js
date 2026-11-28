/* High-performance Canvas MSA viewer with pixel-locked side-by-side Phylogenetic Tree mode */
(function (root) {
  "use strict";

  const GeneticCode = root.AncseqViewer.GeneticCode;
  const Analysis = root.AncseqViewer.Analysis;
  const Newick = root.AncseqViewer.Newick;
  const TreeView = root.AncseqViewer.TreeView;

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
      minProb: 0.05,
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
            rulerBorder: "#e2e8f0",
            rulerText: "#475569",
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
        state.alignedTreeView = TreeView.createTreeView(els.alignedTreeHost, null, els.readout);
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

      const rulerH = 24;
      const nSites = state.nSites;
      const W = Math.max(200, Math.ceil(nSites * cw));
      const dpr = Math.min(2, window.devicePixelRatio || 1);

      // Header canvas: Ruler (24px) + Pinned Selected Ancestral Node Row (ch px)
      const hdrH = rulerH + ch;
      if (els.alignedHeaderCanvas) {
        renderWindowedCanvas(
          els.alignedHeaderCanvas,
          els.alignedScroll || els.alignedHeaderScroll,
          W,
          hdrH,
          dpr,
          cw,
          (ctx, cStart, cEnd) => {
            drawRuler(ctx, rulerH, cw, pal, cStart, cEnd);
            drawCells(ctx, [state.refRow], state.refRow, rulerH, cw, ch, baseFont, pal, hdrH, cStart, cEnd);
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
      const rulerH = 24;
      const nSites = state.nSites;
      const W = Math.max(200, Math.ceil(nSites * cw));
      const H = rulerH + state.listRows.length * ch;

      els.labelList.innerHTML =
        `<div class="msa-label-ruler" style="height:${rulerH}px">Sequence (${state.listRows.length})</div>` +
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
          drawRuler(ctx, rulerH, cw, pal, cStart, cEnd);
          drawCells(ctx, state.listRows, state.refRow, rulerH, cw, ch, baseFont, pal, H, cStart, cEnd);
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
    }

    function attachCanvasEvents(canvasEl, rowsGetter, hasRuler) {
      if (!canvasEl) return;
      const getCell = (evt) => {
        const rect = canvasEl.getBoundingClientRect();
        const offsetLeft = parseFloat(canvasEl.style.left) || 0;
        const x = evt.clientX - rect.left + offsetLeft;
        const y = evt.clientY - rect.top;
        const baseCell = ZOOM_CELL[state.zoomLevel] || ZOOM_CELL.normal;
        const cw = state.alphabet === "CODON" ? baseCell.cw * 2.2 : baseCell.cw;
        const ch = baseCell.ch;
        const rulerH = hasRuler ? 24 : 0;
        const site = Math.floor(x / cw) + 1;
        const rowIdx = Math.floor((y - rulerH) / ch);
        return { site, rowIdx };
      };

      canvasEl.addEventListener("mousemove", (evt) => {
        const rows = rowsGetter();
        if (!els.readout || !rows.length) return;
        const { site, rowIdx } = getCell(evt);
        if (site < 1 || site > state.nSites || rowIdx < 0 || rowIdx >= rows.length) {
          els.readout.textContent = "Hover alignment cell for site and posterior probability · Click column to select site";
          return;
        }
        const row = rows[rowIdx];
        const tok = row.tokens[site - 1] || "-";
        const ppTxt = row.pps ? `Posterior Prob.: ${row.pps[site - 1].toFixed(4)}` : "Extant sequence";
        els.readout.innerHTML = `<strong>${esc(row.id)}</strong> · Site ${site} · <code>${esc(tok)}</code> · ${ppTxt}`;
      });

      canvasEl.addEventListener("click", (evt) => {
        const { site } = getCell(evt);
        if (site >= 1 && site <= state.nSites && state.callbacks.onSelectSite) {
          state.callbacks.onSelectSite(site);
        }
      });
    }

    function attachEvents() {
      attachCanvasEvents(els.canvas, () => state.listRows, true);
      attachCanvasEvents(els.alignedCanvas, () => state.alignedRows, false);
      attachCanvasEvents(els.alignedHeaderCanvas, () => (state.refRow ? [state.refRow] : []), true);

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
