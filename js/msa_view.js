/* High-performance Canvas Multiple Sequence Alignment viewer (extant + ancestral sequences) */
(function (root) {
  "use strict";

  const GeneticCode = root.AncseqViewer.GeneticCode;
  const Analysis = root.AncseqViewer.Analysis;
  const Newick = root.AncseqViewer.Newick;

  function createMsaView(els) {
    const state = {
      dataset: null,
      selectedNodeId: null,
      selectedSite: 1,
      minProb: 0.05,
      minGapProb: 0.50,
      alphabet: "AA",
      colorMode: "diff", // 'diff' | 'chemistry' | 'pp'
      zoomLevel: "normal", // 'compact' | 'normal' | 'large'
      showAncestors: true,
      showExtant: true,
      rows: [], // { id, label, isExtant, isRef, tokens, pps }
      nSites: 0,
      callbacks: {},
    };

    const ZOOM_CELL = {
      compact: { cw: 8, ch: 16, font: 9 },
      normal: { cw: 14, ch: 20, font: 11 },
      large: { cw: 20, ch: 24, font: 12.5 },
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function buildRows() {
      if (!state.dataset) return;
      const ds = state.dataset;
      const rows = [];

      // Reference row pinned at top: currently selected ancestral node
      const refAnalysis = Analysis.analyzeNode(ds, state.selectedNodeId, {
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: state.alphabet,
      });
      if (!refAnalysis) return;
      state.nSites = refAnalysis.sites.length;

      rows.push({
        id: state.selectedNodeId,
        label: `${state.selectedNodeId} (selected)`,
        isExtant: false,
        isRef: true,
        tokens: refAnalysis.sites.map((s) => s.mlState),
        pps: refAnalysis.sites.map((s) => (s.isGap ? s.gapPP : s.mlPP)),
      });

      const order = Newick.getDisplayOrder(ds.tree);

      if (state.showAncestors) {
        for (const node of order.internals) {
          if (node.id === state.selectedNodeId || !ds.probs[node.id]) continue;
          const a = Analysis.analyzeNode(ds, node.id, {
            minProb: state.minProb,
            minGapProb: state.minGapProb,
            alphabet: state.alphabet,
          });
          if (!a) continue;
          rows.push({
            id: node.id,
            label: node.id,
            isExtant: false,
            isRef: false,
            tokens: a.sites.map((s) => s.mlState),
            pps: a.sites.map((s) => (s.isGap ? s.gapPP : s.mlPP)),
          });
        }
      }

      if (state.showExtant && ds.extantSeqs.size > 0) {
        for (const leaf of order.leaves) {
          const toks = Analysis.getExtantAlignedStates(ds, leaf.id, state.alphabet);
          if (!toks) continue;
          rows.push({
            id: leaf.id,
            label: leaf.id,
            isExtant: true,
            isRef: false,
            tokens: toks,
            pps: null,
          });
        }
      }

      state.rows = rows;
    }

    function update({ dataset, selectedNodeId, selectedSite, minProb, minGapProb, alphabet }) {
      state.dataset = dataset;
      state.selectedNodeId = selectedNodeId;
      state.selectedSite = selectedSite || 1;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      state.alphabet = alphabet;
      buildRows();
      render();
    }

    function setSelectedSite(site) {
      state.selectedSite = site;
      render();
    }

    function render() {
      if (!els.canvas || !els.labelList || !state.rows.length) return;
      const ds = state.dataset;

      if (els.extantNotice) {
        els.extantNotice.hidden = ds.extantSeqs.size > 0;
      }

      const baseCell = ZOOM_CELL[state.zoomLevel] || ZOOM_CELL.normal;
      const cw = state.alphabet === "CODON" ? baseCell.cw * 2.2 : baseCell.cw;
      const ch = baseCell.ch;
      const rulerH = 24;
      const nSites = state.nSites;
      const W = Math.max(200, Math.ceil(nSites * cw));
      const H = rulerH + state.rows.length * ch;

      // Render left sticky row labels
      els.labelList.innerHTML =
        `<div class="msa-label-ruler" style="height:${rulerH}px">Sequence (${state.rows.length})</div>` +
        state.rows
          .map((r) => {
            const cls = [
              "msa-row-label",
              r.isRef ? "is-ref" : "",
              r.isExtant ? "is-extant" : "is-anc",
            ].filter(Boolean).join(" ");
            return `<div class="${cls}" style="height:${ch}px;line-height:${ch}px" data-id="${r.id}" data-extant="${r.isExtant ? "1" : "0"}" title="${r.label}">${r.label}</div>`;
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
      const canvas = els.canvas;
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
      canvas.style.width = `${W}px`;
      canvas.style.height = `${H}px`;

      const isDark = typeof document !== "undefined" && document.documentElement.dataset.theme === "dark";
      const pal = isDark
        ? {
            rulerBg: "#172033",
            rulerBorder: "#1f2937",
            rulerText: "#94a3b8",
            refRowBg: "rgba(20, 184, 166, 0.14)",
            refLine: "#14b8a6",
            gapBg: "#1e293b",
            gapText: "#64748b",
            sameDot: "#475569",
            selBorder: "#14b8a6",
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
          };

      const ctx = canvas.getContext("2d");
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);

      // Ruler background
      ctx.fillStyle = pal.rulerBg;
      ctx.fillRect(0, 0, W, rulerH);
      ctx.strokeStyle = pal.rulerBorder;
      ctx.beginPath();
      ctx.moveTo(0, rulerH - 0.5);
      ctx.lineTo(W, rulerH - 0.5);
      ctx.stroke();

      // Ruler ticks
      ctx.fillStyle = pal.rulerText;
      ctx.font = '10px Menlo, Consolas, monospace';
      ctx.textBaseline = "middle";
      ctx.textAlign = "center";
      const tickStep = cw < 10 ? 20 : 10;
      for (let s = 1; s <= nSites; s++) {
        if (s === 1 || s % tickStep === 0) {
          const cx = (s - 0.5) * cw;
          ctx.fillText(String(s), cx, rulerH / 2);
        }
      }

      const refRow = state.rows[0];
      const showLetters = cw >= 11;
      ctx.font = `${baseCell.font}px Menlo, Consolas, monospace`;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";

      for (let rIdx = 0; rIdx < state.rows.length; rIdx++) {
        const row = state.rows[rIdx];
        const y = rulerH + rIdx * ch;

        if (row.isRef) {
          ctx.fillStyle = pal.refRowBg;
          ctx.fillRect(0, y, W, ch);
        }

        for (let cIdx = 0; cIdx < nSites; cIdx++) {
          const tok = row.tokens[cIdx] || "-";
          const refTok = refRow.tokens[cIdx] || "-";
          const x = cIdx * cw;
          const isGap = tok === "-" || tok === "---";
          const isSameAsRef = !row.isRef && tok === refTok;

          let bg = null;
          let fg = "#111827";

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

        // Divider below pinned reference row
        if (row.isRef) {
          ctx.strokeStyle = pal.refLine;
          ctx.lineWidth = 1.5;
          ctx.beginPath();
          ctx.moveTo(0, y + ch - 0.5);
          ctx.lineTo(W, y + ch - 0.5);
          ctx.stroke();
        }
      }

      // Highlight selected site column
      if (state.selectedSite >= 1 && state.selectedSite <= nSites) {
        const sx = (state.selectedSite - 1) * cw;
        ctx.strokeStyle = pal.selBorder;
        ctx.lineWidth = 1.6;
        ctx.strokeRect(sx + 0.5, 0.5, cw - 1, H - 1);
      }
    }

    function attachEvents() {
      if (!els.canvas) return;
      const getCell = (evt) => {
        const rect = els.canvas.getBoundingClientRect();
        const x = evt.clientX - rect.left;
        const y = evt.clientY - rect.top;
        const baseCell = ZOOM_CELL[state.zoomLevel] || ZOOM_CELL.normal;
        const cw = state.alphabet === "CODON" ? baseCell.cw * 2.2 : baseCell.cw;
        const ch = baseCell.ch;
        const rulerH = 24;
        const site = Math.floor(x / cw) + 1;
        const rowIdx = Math.floor((y - rulerH) / ch);
        return { site, rowIdx };
      };

      els.canvas.addEventListener("mousemove", (evt) => {
        if (!els.readout || !state.rows.length) return;
        const { site, rowIdx } = getCell(evt);
        if (site < 1 || site > state.nSites || rowIdx < 0 || rowIdx >= state.rows.length) {
          els.readout.textContent = "Hover alignment cell for site and posterior probability";
          return;
        }
        const row = state.rows[rowIdx];
        const tok = row.tokens[site - 1] || "-";
        const ppTxt = row.pps ? `PP: ${row.pps[site - 1].toFixed(4)}` : "Extant sequence";
        els.readout.innerHTML = `<strong>${row.id}</strong> · Site ${site} · <code>${tok}</code> · ${ppTxt}`;
      });

      els.canvas.addEventListener("click", (evt) => {
        const { site } = getCell(evt);
        if (site >= 1 && site <= state.nSites && state.callbacks.onSelectSite) {
          state.callbacks.onSelectSite(site);
        }
      });

      if (els.scrollWrap && els.labelList) {
        els.scrollWrap.addEventListener("scroll", () => {
          els.labelList.scrollTop = els.scrollWrap.scrollTop;
        });
      }
    }

    attachEvents();

    return {
      setCallbacks,
      update,
      render,
      setSelectedSite,
      setColorMode: (m) => { state.colorMode = m; render(); },
      setZoomLevel: (z) => { state.zoomLevel = z; render(); },
      setShowAncestors: (v) => { state.showAncestors = !!v; buildRows(); render(); },
      setShowExtant: (v) => { state.showExtant = !!v; buildRows(); render(); },
      scrollToSite: (site) => {
        if (!els.scrollWrap) return;
        const baseCell = ZOOM_CELL[state.zoomLevel] || ZOOM_CELL.normal;
        const cw = state.alphabet === "CODON" ? baseCell.cw * 2.2 : baseCell.cw;
        els.scrollWrap.scrollLeft = Math.max(0, (site - 10) * cw);
      },
    };
  }

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.MsaView = { createMsaView };
})(typeof window !== "undefined" ? window : globalThis);
