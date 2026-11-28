/* Branch and node-pair comparison view (substitutions, nonsyn/syn, and INDELs) */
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
      selectedNodeId: null,
      minProb: 0.05,
      minGapProb: 0.50,
      alphabet: "AA",
      filterType: "all", // 'all' | 'substitution' | 'nonsynonymous' | 'synonymous' | 'indel'
      highConfOnly: false,
      sortCol: "site",
      sortAsc: true,
      lastComparison: null,
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function populateSelectors() {
      if (!state.dataset || !els.ancSelect || !els.descSelect) return;
      const ds = state.dataset;
      const tipIds = Array.from(ds.extantSeqs.keys());

      const buildOptions = (selectedVal) => {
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
        return `<optgroup label="Ancestral Nodes">${internalOpts}</optgroup>${tipOpts}`;
      };

      els.ancSelect.innerHTML = buildOptions(state.ancId);
      els.descSelect.innerHTML = buildOptions(state.descId);
    }

    function update({ dataset, ancId, descId, selectedNodeId, minProb, minGapProb, alphabet }) {
      state.dataset = dataset;
      state.ancId = ancId;
      state.descId = descId;
      state.selectedNodeId = selectedNodeId;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      state.alphabet = alphabet;
      populateSelectors();
      render();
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

    function render() {
      if (!state.dataset) return;
      if (!state.ancId || !state.descId) {
        els.summaryHost.innerHTML = `<div class="empty-note">Select two nodes or click a branch in the tree to compare.</div>`;
        els.tableHost.innerHTML = "";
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
        return;
      }

      // Update CODON-specific filter visibility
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

      els.summaryHost.innerHTML = `
        <div class="cmp-path-line"><strong>Path:</strong> <span class="mono">${esc(pathStr)}</span></div>
        <div class="cmp-pills">
          <span class="cmp-pill">Total changes: <strong>${cmp.counts.total}</strong></span>
          <span class="cmp-pill">Substitutions: <strong>${cmp.counts.substitutions}</strong></span>
          ${synPart}
          <span class="cmp-pill">Insertions: <strong>${cmp.counts.insertions}</strong></span>
          <span class="cmp-pill">Deletions: <strong>${cmp.counts.deletions}</strong></span>
          <span class="cmp-pill">High conf (Prob. ≥ 0.80): <strong>${cmp.counts.highConf}</strong></span>
        </div>
      `;

      const rows = getFilteredMutations(cmp);
      const isCodon = state.alphabet === "CODON";
      const cols = [
        { key: "site", label: "Site", num: true },
        { key: "ancPos", label: `${state.ancId} Pos`, num: true },
        { key: "descPos", label: `${state.descId} Pos`, num: true },
        { key: "change", label: "Change", num: false },
        ...(isCodon ? [{ key: "aaChange", label: "AA Change", num: false }] : []),
        { key: "type", label: "Type", num: false },
        { key: "ancPP", label: "Anc Prob.", num: true },
        { key: "descPP", label: "Desc Prob.", num: true },
        { key: "minPP", label: "Min Prob.", num: true },
      ];

      const ths = cols
        .map((c) => {
          const arrow = state.sortCol === c.key ? (state.sortAsc ? " ▲" : " ▼") : "";
          return `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${esc(c.label)}${arrow}</th>`;
        })
        .join("");

      const body =
        rows.length === 0
          ? `<tr class="tbl-empty"><td colspan="${cols.length}">No differences match the current filter.</td></tr>`
          : rows
              .map((m) => {
                const badgeClass =
                  m.type === "insertion"
                    ? "tag-ins"
                    : m.type === "deletion"
                      ? "tag-del"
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
                  <tr data-site="${m.site}">
                    <td class="num">${m.site}</td>
                    <td class="num">${m.ancPos ?? "—"}</td>
                    <td class="num">${m.descPos ?? "—"}</td>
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
          if (state.callbacks.onJumpToSite) state.callbacks.onJumpToSite(site);
        });
      });
    }

    function exportTsv() {
      if (!state.lastComparison) return "";
      const cmp = state.lastComparison;
      const rows = getFilteredMutations(cmp);
      const isCodon = state.alphabet === "CODON";
      const header = [
        "Ancestor",
        "Descendant",
        "Alignment_Site",
        "Anc_Ungapped_Pos",
        "Desc_Ungapped_Pos",
        "Anc_State",
        "Desc_State",
        ...(isCodon ? ["Anc_AA", "Desc_AA", "Synonymous_Status"] : []),
        "Type",
        "Anc_PP",
        "Desc_PP",
        "Min_PP",
      ].join("\t");

      const lines = rows.map((m) =>
        [
          cmp.ancId,
          cmp.descId,
          m.site,
          m.ancPos ?? "",
          m.descPos ?? "",
          m.ancState,
          m.descState,
          ...(isCodon ? [m.ancAA || "", m.descAA || "", m.synStatus || ""] : []),
          m.type,
          m.ancPP.toFixed(5),
          m.descPP.toFixed(5),
          m.minPP.toFixed(5),
        ].join("\t")
      );
      return [header].concat(lines).join("\n") + "\n";
    }

    return {
      setCallbacks,
      update,
      setFilterType: (t) => { state.filterType = t; render(); },
      setHighConfOnly: (v) => { state.highConfOnly = !!v; render(); },
      exportTsv,
    };
  }

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.CompareView = { createCompareView };
})(typeof window !== "undefined" ? window : globalThis);
