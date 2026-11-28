/* ML and AltAll ancestral sequence generator view */
(function (root) {
  "use strict";

  const Analysis = root.AncseqViewer.Analysis;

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
      minProb: 0.05,
      minGapProb: 0.50,
      altAllThreshold: 0.20,
      includeGaps: false,
      alphabet: "AA",
      lastResult: null,
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function update({ dataset, selectedNodeId, minProb, minGapProb, altAllThreshold, includeGaps, alphabet }) {
      state.dataset = dataset;
      state.selectedNodeId = selectedNodeId;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      if (altAllThreshold !== undefined) state.altAllThreshold = altAllThreshold;
      if (includeGaps !== undefined) state.includeGaps = includeGaps;
      state.alphabet = alphabet;
      render();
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
          const tip = s.isGap
            ? `Site ${s.site} (Gap, p=${s.gapPP.toFixed(3)})`
            : `Site ${s.site}${s.ungappedPos ? ` / Pos ${s.ungappedPos}` : ""}: ${s.mlState} (${s.mlPP.toFixed(3)})${sw ? ` -> Alt ${sw.altState} (${sw.altPP.toFixed(3)})` : ""}`;

          const mlCls = ["seq-tok", s.isGap ? "is-gap" : "", lowConf ? "is-low" : "", sw ? "is-swap-src" : ""]
            .filter(Boolean)
            .join(" ");
          const altCls = ["seq-tok", s.isGap ? "is-gap" : "", sw ? "is-swap" : ""]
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
      state.lastResult = altResult;
      if (!analysis || !altResult) return;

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
          els.swapsHost.innerHTML = `<div class="muted small-note">No ambiguous positions have a 2nd-best state ≥ ${state.altAllThreshold.toFixed(2)}. Lower the AltAll threshold to include more alternative states.</div>`;
        } else {
          els.swapsHost.innerHTML = altResult.swaps
            .map(
              (sw) =>
                `<button type="button" class="swap-chip" data-site="${sw.site}" title="Jump to Site ${sw.site}">` +
                `<span class="mono">${sw.ungappedPos ? `Pos ${sw.ungappedPos}` : `Site ${sw.site}`}</span>: ` +
                `<strong>${esc(sw.mlState)}</strong> (${sw.mlPP.toFixed(2)}) → <strong>${esc(sw.altState)}</strong> (${sw.altPP.toFixed(2)})` +
                `</button>`
            )
            .join("");
          els.swapsHost.querySelectorAll(".swap-chip").forEach((btn) => {
            btn.addEventListener("click", () => {
              const s = parseInt(btn.dataset.site, 10);
              if (state.callbacks.onJumpToSite) state.callbacks.onJumpToSite(s);
            });
          });
        }
      }

      if (els.seqHost) {
        els.seqHost.innerHTML = renderFormattedSeq(analysis, altResult);
        els.seqHost.querySelectorAll(".seq-tok[data-site]").forEach((tok) => {
          tok.addEventListener("click", () => {
            const s = parseInt(tok.dataset.site, 10);
            if (state.callbacks.onJumpToSite) state.callbacks.onJumpToSite(s);
          });
        });
      }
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
