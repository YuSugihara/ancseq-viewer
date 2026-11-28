/* Interactive 3D protein structure mapping using 3Dmol.js + semi-global alignment */
(function (root) {
  "use strict";

  const isNode = typeof module !== "undefined" && module.exports;
  const GeneticCode = isNode
    ? require("./genetic_code.js")
    : root.AncseqViewer.GeneticCode;
  const Analysis = isNode
    ? require("./analysis.js")
    : root.AncseqViewer.Analysis;

  const AA3_TO_1 = {
    ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C",
    GLN: "Q", GLU: "E", GLY: "G", HIS: "H", ILE: "I",
    LEU: "L", LYS: "K", MET: "M", PHE: "F", PRO: "P",
    SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V",
    MSE: "M", SEC: "C",
  };

  function esc(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function parseCifLineTokens(line) {
    const tokens = [];
    let i = 0;
    while (i < line.length) {
      while (i < line.length && /\s/.test(line[i])) i++;
      if (i >= line.length) break;
      const q = line[i];
      if (q === "'" || q === '"') {
        i++;
        let val = "";
        while (i < line.length && line[i] !== q) {
          val += line[i++];
        }
        i++;
        tokens.push(val);
      } else {
        let val = "";
        while (i < line.length && !/\s/.test(line[i])) {
          val += line[i++];
        }
        tokens.push(val);
      }
    }
    return tokens;
  }

  function normChain(c) {
    return String(c ?? "").trim() || "A";
  }

  function atomResKey(atom) {
    const ic = String(atom?.icode ?? "").trim();
    return `${atom.resi}${ic}`;
  }

  function parseStructureResidues(text, formatHint) {
    const isCif =
      formatHint === "cif" ||
      formatHint === "mmcif" ||
      (!formatHint && text.includes("_atom_site."));

    const chains = new Map();
    const seen = new Set();

    function addResidue(chain, resi, iCode, aa1, resn, bfactor) {
      const ch = normChain(chain);
      const ic = String(iCode || "").trim();
      const resKey = `${resi}${ic}`;
      const seenKey = `${ch}:${resKey}`;
      if (seen.has(seenKey)) return;
      seen.add(seenKey);
      if (!chains.has(ch)) chains.set(ch, []);
      chains.get(ch).push({ chain: ch, resi, iCode: ic, resKey, aa1, resn, bfactor });
    }

    if (isCif) {
      const lines = text.split(/\r?\n/);
      let inAtomLoop = false;
      const cols = [];
      let idxGroup = -1, idxAtom = -1, idxAlt = -1, idxComp = -1, idxAsym = -1, idxSeq = -1, idxIns = -1, idxB = -1;

      for (let i = 0; i < lines.length; i++) {
        const line = lines[i].trim();
        if (!line || line.startsWith("#")) {
          if (inAtomLoop && cols.length > 0 && idxAtom >= 0) break;
          continue;
        }
        if (line === "loop_") {
          inAtomLoop = false;
          cols.length = 0;
          continue;
        }
        if (line.startsWith("_atom_site.")) {
          inAtomLoop = true;
          cols.push(line);
          const idx = cols.length - 1;
          if (line === "_atom_site.group_PDB") idxGroup = idx;
          else if (line === "_atom_site.auth_atom_id" || (line === "_atom_site.label_atom_id" && idxAtom < 0)) idxAtom = idx;
          else if (line === "_atom_site.label_alt_id") idxAlt = idx;
          else if (line === "_atom_site.auth_comp_id" || (line === "_atom_site.label_comp_id" && idxComp < 0)) idxComp = idx;
          else if (line === "_atom_site.auth_asym_id" || (line === "_atom_site.label_asym_id" && idxAsym < 0)) idxAsym = idx;
          else if (line === "_atom_site.auth_seq_id" || (line === "_atom_site.label_seq_id" && idxSeq < 0)) idxSeq = idx;
          else if (line === "_atom_site.pdbx_PDB_ins_code") idxIns = idx;
          else if (line === "_atom_site.B_iso_or_equiv") idxB = idx;
          continue;
        }
        if (inAtomLoop && line.startsWith("_")) {
          inAtomLoop = false;
          continue;
        }
        if (inAtomLoop && idxAtom >= 0 && idxSeq >= 0 && idxComp >= 0) {
          const tok = parseCifLineTokens(line);
          if (tok.length < cols.length) continue;
          const resn = tok[idxComp].toUpperCase();
          if (idxGroup >= 0) {
            const grp = tok[idxGroup];
            if (grp !== "ATOM" && !(grp === "HETATM" && (resn === "MSE" || resn === "SEC"))) continue;
          }
          if (tok[idxAtom] !== "CA") continue;
          if (idxAlt >= 0 && tok[idxAlt] !== "." && tok[idxAlt] !== "?" && tok[idxAlt] !== "A") continue;
          const resi = parseInt(tok[idxSeq], 10);
          if (!Number.isFinite(resi)) continue;
          const aa1 = AA3_TO_1[resn];
          if (!aa1) continue;
          const chain = idxAsym >= 0 ? tok[idxAsym] : "A";
          const iCode = idxIns >= 0 && tok[idxIns] !== "." && tok[idxIns] !== "?" ? tok[idxIns] : "";
          const bf = idxB >= 0 ? parseFloat(tok[idxB]) : 0;
          addResidue(chain, resi, iCode, aa1, resn, Number.isFinite(bf) ? bf : 0);
        }
      }
    } else {
      const lines = text.split(/\r?\n/);
      for (const line of lines) {
        const isAtom = line.startsWith("ATOM  ");
        const isHet = line.startsWith("HETATM");
        if (!isAtom && !isHet) continue;
        const resn = line.slice(17, 20).trim().toUpperCase();
        if (isHet && resn !== "MSE" && resn !== "SEC") continue;
        const atomName = line.slice(12, 16).trim();
        if (atomName !== "CA") continue;
        const altLoc = line[16];
        if (altLoc && altLoc !== " " && altLoc !== "A") continue;
        const aa1 = AA3_TO_1[resn];
        if (!aa1) continue;
        const chain = normChain(line[21]);
        const resi = parseInt(line.slice(22, 26).trim(), 10);
        if (!Number.isFinite(resi)) continue;
        const iCode = (line[26] || "").trim();
        const bf = parseFloat(line.slice(60, 66).trim());
        addResidue(chain, resi, iCode, aa1, resn, Number.isFinite(bf) ? bf : 0);
      }
    }

    for (const arr of chains.values()) {
      arr.sort((a, b) => a.resi - b.resi || a.iCode.localeCompare(b.iCode));
    }
    return { format: isCif ? "cif" : "pdb", chains };
  }

  // Semi-global Needleman-Wunsch (free leading/trailing gaps so mature domains align cleanly to full-length MSA)
  function alignSemiGlobal(seqA, seqB) {
    const m = seqA.length;
    const n = seqB.length;
    if (!m || !n) return { pairs: [], matches: 0 };

    const MATCH = 3;
    const MISMATCH = -2;
    const GAP = -4;

    const dp = new Int32Array((m + 1) * (n + 1));
    const trace = new Uint8Array((m + 1) * (n + 1)); // 1=diag, 2=up(gap B), 3=left(gap A)
    const stride = n + 1;

    // Free leading gaps in both row 0 and col 0
    for (let i = 1; i <= m; i++) {
      for (let j = 1; j <= n; j++) {
        const sDiag = dp[(i - 1) * stride + (j - 1)] + (seqA[i - 1] === seqB[j - 1] ? MATCH : MISMATCH);
        const sUp = dp[(i - 1) * stride + j] + GAP;
        const sLeft = dp[i * stride + (j - 1)] + GAP;
        let best = sDiag;
        let dir = 1;
        if (sUp > best) { best = sUp; dir = 2; }
        if (sLeft > best) { best = sLeft; dir = 3; }
        dp[i * stride + j] = best;
        trace[i * stride + j] = dir;
      }
    }

    // Best end along bottom row (i = m) or right col (j = n) for free trailing gaps
    let bestScore = -1e9;
    let endI = m;
    let endJ = n;
    for (let j = 0; j <= n; j++) {
      const sc = dp[m * stride + j];
      if (sc > bestScore) { bestScore = sc; endI = m; endJ = j; }
    }
    for (let i = 0; i <= m; i++) {
      const sc = dp[i * stride + n];
      if (sc > bestScore) { bestScore = sc; endI = i; endJ = n; }
    }

    const pairs = [];
    let matches = 0;
    let i = endI;
    let j = endJ;
    while (i > 0 && j > 0) {
      const dir = trace[i * stride + j];
      if (dir === 1) {
        pairs.push([i - 1, j - 1]);
        if (seqA[i - 1] === seqB[j - 1]) matches++;
        i--;
        j--;
      } else if (dir === 2) {
        i--;
      } else {
        j--;
      }
    }
    pairs.reverse();
    return { pairs, matches, score: bestScore };
  }

  function getUngappedCandidateSeq(dataset, entityId, alphabet) {
    const viewAlpha = alphabet === "DNA" ? "AA" : "AA";
    let states = null;
    if (dataset.extantSeqs.has(entityId)) {
      if (dataset.mode === "DNA") {
        // Translate DNA to AA even when viewer is currently in DNA mode
        states = Analysis.getExtantAlignedStates(dataset, entityId, "AA");
      } else {
        states = Analysis.getExtantAlignedStates(dataset, entityId, viewAlpha);
      }
    } else if (dataset.probs[entityId]) {
      const a = Analysis.analyzeNode(dataset, entityId, { alphabet: "AA" });
      if (a) states = a.sites.map((s) => s.mlState);
    }
    if (!states) return null;

    const residues = [];
    const alnSites = [];
    for (let i = 0; i < states.length; i++) {
      const st = states[i];
      if (!st || st === "-" || st === "---") continue;
      residues.push(st);
      alnSites.push(i + 1);
    }
    return { seq: residues.join(""), alnSites };
  }

  function alignStructureToDataset(chainResidues, dataset, anchorId, alphabet) {
    if (!chainResidues || !chainResidues.length || !dataset) return null;
    const pdbSeq = chainResidues.map((r) => r.aa1).join("");

    const candidates = [];
    if (anchorId && anchorId !== "auto") {
      candidates.push(anchorId);
    } else {
      for (const id of dataset.extantSeqs.keys()) candidates.push(id);
      if (candidates.length === 0) {
        for (const id of dataset.nodeNames) candidates.push(id);
      }
    }

    let best = null;
    for (const cid of candidates) {
      const target = getUngappedCandidateSeq(dataset, cid, alphabet);
      if (!target || !target.seq) continue;
      const aln = alignSemiGlobal(pdbSeq, target.seq);
      if (!best || aln.matches > best.matches || (aln.matches === best.matches && aln.score > best.score)) {
        best = { anchorId: cid, target, ...aln };
      }
    }
    if (!best) return null;

    const pdbToAln = new Map();
    const alnToPdb = new Map();
    const pdbToAaSite = new Map();
    const aaSiteToPdb = new Map();
    const resiInfo = new Map();
    for (const r of chainResidues) resiInfo.set(r.resKey, r);

    for (const [pdbIdx, tgtIdx] of best.pairs) {
      const res = chainResidues[pdbIdx];
      const aaSite = best.target.alnSites[tgtIdx];
      const alnSite = alphabet === "DNA" ? (aaSite - 1) * 3 + 1 : aaSite;
      pdbToAaSite.set(res.resKey, aaSite);
      aaSiteToPdb.set(aaSite, res.resKey);
      pdbToAln.set(res.resKey, alnSite);
      alnToPdb.set(alnSite, res.resKey);
    }

    const identity = chainResidues.length > 0 ? best.matches / chainResidues.length : 0;
    return {
      anchorId: best.anchorId,
      matches: best.matches,
      matchedCount: pdbToAln.size,
      totalPdbResidues: chainResidues.length,
      identity,
      pdbToAln,
      alnToPdb,
      pdbToAaSite,
      aaSiteToPdb,
      resiInfo,
    };
  }

  function plddtColor(b) {
    if (b >= 90) return "#0053D6";
    if (b >= 70) return "#65CBF3";
    if (b >= 50) return "#FFDB13";
    return "#FF7D45";
  }

  function createStructureView(els) {
    const state = {
      dataset: null,
      selectedNodeId: null,
      selectedSite: 1,
      compareAncId: null,
      compareDescId: null,
      refSeqId: "",
      refMap: null,
      mapSiteOnTree: false,
      minProb: 0.05,
      minGapProb: 0.50,
      altAllThreshold: 0.20,
      alphabet: "AA",
      rawText: null,
      structureName: null,
      parsed: null,
      chainId: "A",
      anchorId: "auto",
      mapping: null,
      colorMode: "pp", // 'pp' | 'mutations' | 'altall' | 'plddt'
      styleMode: "cartoon", // 'cartoon' | 'surface'
      highlightSelected: true,
      showLabels: true,
      spinning: false,
      needsModelLoad: false,
      needsZoom: false,
      hoveredResi: null,
      lastHoveredKey: null,
      cachedNodeAnalysis: null,
      cachedAaRefMap: null,
      cachedCmp: null,
      cachedMutByResi: new Map(),
      cachedSwapByResi: new Map(),
      viewer: null,
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function toAaSite(globalSite) {
      const s = globalSite || 1;
      return state.alphabet === "DNA" ? Math.max(1, Math.ceil(s / 3)) : s;
    }

    function toGlobalSite(aaSite) {
      return state.alphabet === "DNA" ? (aaSite - 1) * 3 + 1 : aaSite;
    }

    function ensureViewer() {
      if (state.viewer || !els.canvas || !root.$3Dmol) return state.viewer;
      const isDark = document.documentElement.dataset.theme === "dark";
      state.viewer = root.$3Dmol.createViewer(els.canvas, {
        backgroundColor: isDark ? "#0f172a" : "#f8fafc",
      });
      return state.viewer;
    }

    function clearStructure() {
      state.rawText = null;
      state.structureName = null;
      state.parsed = null;
      state.chainId = "A";
      state.anchorId = "auto";
      state.mapping = null;
      state.hoveredResi = null;
      state.lastHoveredKey = null;
      state.needsModelLoad = false;
      state.needsZoom = false;
      state.cachedNodeAnalysis = null;
      state.cachedAaRefMap = null;
      state.cachedCmp = null;
      state.cachedMutByResi = new Map();
      state.cachedSwapByResi = new Map();
      if (state.viewer) {
        try {
          state.viewer.clear();
          state.viewer.render();
        } catch (_e) {}
      }
      if (els.emptyCard) els.emptyCard.hidden = false;
      if (els.stageWrap) els.stageWrap.hidden = true;
      if (els.summaryBadge) els.summaryBadge.textContent = "";
      if (els.readout) els.readout.textContent = "Hover or click any residue in 3D to inspect probabilities & sync";
      if (els.inspectorCard) els.inspectorCard.innerHTML = "";
      if (els.hotspotList) els.hotspotList.innerHTML = "";
    }

    function loadStructureText(text, name, formatHint) {
      const parsed = parseStructureResidues(text, formatHint);
      if (parsed.chains.size === 0) {
        throw new Error(`No protein CA atoms found in ${name || "structure file"}.`);
      }
      state.rawText = text;
      state.structureName = name || "structure";
      state.parsed = parsed;
      state.chainId = Array.from(parsed.chains.keys())[0];
      state.anchorId = "auto";
      state.hoveredResi = null;
      state.lastHoveredKey = null;
      state.needsModelLoad = true;
      state.needsZoom = true;
      recomputeMapping();
      populateSelectors();
      render(true);
    }

    function recomputeMapping() {
      if (!state.parsed || !state.dataset) {
        state.mapping = null;
        return;
      }
      const chainRes = state.parsed.chains.get(state.chainId);
      state.mapping = alignStructureToDataset(chainRes, state.dataset, state.anchorId, state.alphabet);
    }

    function populateBranchSelectors() {
      if (!state.dataset || !els.cmpAncSelect || !els.cmpDescSelect) return;
      const ds = state.dataset;
      const tipIds = Array.from(ds.extantSeqs.keys());
      const buildOptions = (selectedVal, placeholder) => {
        const ph = !selectedVal ? `<option value="" selected disabled>${esc(placeholder)}</option>` : "";
        const internalOpts = ds.nodeNames
          .map((id) => `<option value="${esc(id)}" ${id === selectedVal ? "selected" : ""}>${esc(id)} (Ancestor)</option>`)
          .join("");
        const tipOpts = tipIds.length
          ? `<optgroup label="Extant Tips">${tipIds
              .map((id) => `<option value="${esc(id)}" ${id === selectedVal ? "selected" : ""}>${esc(id)}</option>`)
              .join("")}</optgroup>`
          : "";
        return `${ph}<optgroup label="Ancestral Nodes">${internalOpts}</optgroup>${tipOpts}`;
      };
      els.cmpAncSelect.innerHTML = buildOptions(state.compareAncId, "Select ancestor…");
      els.cmpDescSelect.innerHTML = buildOptions(state.compareDescId, "Select descendant…");
    }

    function populateSelectors() {
      if (els.chainSelect && state.parsed) {
        const chains = Array.from(state.parsed.chains.keys());
        els.chainSelect.innerHTML = chains
          .map((c) => `<option value="${esc(c)}" ${c === state.chainId ? "selected" : ""}>Chain ${esc(c)} (${state.parsed.chains.get(c).length} aa)</option>`)
          .join("");
      }
      if (els.anchorSelect && state.dataset) {
        const tips = Array.from(state.dataset.extantSeqs.keys());
        const nodes = state.dataset.nodeNames;
        els.anchorSelect.innerHTML =
          `<option value="auto" ${state.anchorId === "auto" ? "selected" : ""}>Auto best match${state.mapping ? ` (${state.mapping.anchorId})` : ""}</option>` +
          (tips.length
            ? `<optgroup label="Extant Tips">${tips.map((id) => `<option value="${esc(id)}" ${id === state.anchorId ? "selected" : ""}>${esc(id)}</option>`).join("")}</optgroup>`
            : "") +
          `<optgroup label="Ancestral Nodes">${nodes.map((id) => `<option value="${esc(id)}" ${id === state.anchorId ? "selected" : ""}>${esc(id)}</option>`).join("")}</optgroup>`;
      }
      populateBranchSelectors();
    }

    function update({ dataset, selectedNodeId, selectedSite, compareAncId, compareDescId, refSeqId, refMap, mapSiteOnTree, minProb, minGapProb, altAllThreshold, alphabet }) {
      const dsChanged = state.dataset !== dataset;
      state.dataset = dataset;
      state.selectedNodeId = selectedNodeId;
      state.selectedSite = selectedSite || 1;
      state.compareAncId = compareAncId;
      state.compareDescId = compareDescId;
      state.refSeqId = refSeqId || "";
      state.refMap = refMap || null;
      if (mapSiteOnTree !== undefined) state.mapSiteOnTree = !!mapSiteOnTree;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      state.altAllThreshold = altAllThreshold;
      state.alphabet = alphabet;
      if (dsChanged || state.parsed) {
        recomputeMapping();
        populateSelectors();
      } else {
        populateBranchSelectors();
      }
      render(false);
    }

    function setSelectedSite(site) {
      state.selectedSite = site;
      render(false);
    }

    function renderLegend(mutCount, swapCount) {
      if (!els.legend) return;
      if (state.colorMode === "pp") {
        els.legend.innerHTML = `
          <span class="leg-item"><i class="sw" style="background:#0f766e"></i>≥ 0.90</span>
          <span class="leg-item"><i class="sw" style="background:#0284c7"></i>0.80–0.90</span>
          <span class="leg-item"><i class="sw" style="background:#d97706"></i>0.50–0.80</span>
          <span class="leg-item"><i class="sw" style="background:#dc2626"></i>&lt; 0.50</span>
          <span class="leg-item"><i class="sw" style="background:#94a3b8"></i>Gap / Unmapped</span>
        `;
      } else if (state.colorMode === "mutations") {
        const pairTxt = state.compareAncId && state.compareDescId
          ? `${esc(state.compareAncId)} → ${esc(state.compareDescId)}`
          : "select endpoints above";
        els.legend.innerHTML = `
          <span class="leg-item"><i class="sw" style="background:#4f46e5"></i>Substitutions (${mutCount}) on ${pairTxt}</span>
          <span class="leg-item"><i class="sw" style="background:#cbd5e1"></i>Conserved / Unmapped</span>
        `;
      } else if (state.colorMode === "altall") {
        els.legend.innerHTML = `
          <span class="leg-item"><i class="sw" style="background:#d97706"></i>AltAll swapped sites (${swapCount} at ≥ ${state.altAllThreshold.toFixed(2)})</span>
          <span class="leg-item"><i class="sw" style="background:#cbd5e1"></i>Unchanged ML positions</span>
        `;
      } else {
        els.legend.innerHTML = `
          <span class="leg-item"><i class="sw" style="background:#0053D6"></i>pLDDT ≥ 90</span>
          <span class="leg-item"><i class="sw" style="background:#65CBF3"></i>70–90</span>
          <span class="leg-item"><i class="sw" style="background:#FFDB13"></i>50–70</span>
          <span class="leg-item"><i class="sw" style="background:#FF7D45"></i>&lt; 50</span>
        `;
      }
    }

    function renderDistListHtml(analysisObj, aaSite, limit = 6) {
      const siteObj = analysisObj?.sites[aaSite - 1];
      if (!siteObj) return `<div class="muted small-note">No site data at column ${aaSite}.</div>`;
      const dist = Analysis.getSiteDistribution(analysisObj, aaSite);
      const gapItem = dist.find((d) => d.isGap);
      const charItems = dist.filter((d) => !d.isGap);
      const renderRow = (item, threshVal) => {
        const pct = (item.prob * 100).toFixed(1);
        const col = item.isGap ? "#64748b" : GeneticCode.getResidueColor(item.state, "AA");
        const lbl = item.isGap ? "Gap (-)" : item.state;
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
      if (siteObj.isGap) {
        const gapBar = gapItem ? `<div class="dist-gap-box">${renderRow(gapItem, state.minGapProb)}</div>` : "";
        const condRows = charItems.slice(0, Math.max(3, limit - 2)).map((it) => renderRow(it, state.minProb)).join("");
        return `
          ${gapBar}
          <div class="dist-section-label">Conditional AA probabilities (if non-gap)</div>
          <div class="dist-list is-conditional">${condRows}</div>
        `;
      }
      const rows = charItems.slice(0, limit).map((it) => renderRow(it, state.minProb)).join("");
      const gapRow = gapItem && gapItem.prob >= 0.001 ? renderRow(gapItem, state.minGapProb) : "";
      return `<div class="dist-list">${rows}${gapRow}</div>`;
    }

    function renderEntityDistHtml(entityId, aaSite, limit = 5) {
      if (!state.dataset || !entityId) return "";
      if (state.dataset.extantSeqs.has(entityId)) {
        const states = Analysis.getExtantAlignedStates(state.dataset, entityId, "AA");
        const st = states ? states[aaSite - 1] || "-" : "-";
        const col = st === "-" ? "#94a3b8" : GeneticCode.getResidueColor(st, "AA");
        return `
          <div class="str-insp-col">
            <h5>${esc(entityId)} <span class="badge-neutral">Extant</span></h5>
            <div class="dist-row">
              <div class="dist-state mono">${esc(st)}</div>
              <div class="dist-track"><div class="dist-fill" style="width:100%;background:${col}"></div></div>
              <div class="dist-prob mono">1.000</div>
            </div>
          </div>
        `;
      }
      const an = Analysis.analyzeNode(state.dataset, entityId, {
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: "AA",
      });
      if (!an) return "";
      const siteObj = an.sites[aaSite - 1];
      const tag = siteObj && siteObj.isGap ? `<span class="tag-gap">Gap</span>` : `<span class="badge-neutral">Anc</span>`;
      return `
        <div class="str-insp-col">
          <h5>${esc(entityId)} ${tag}</h5>
          ${renderDistListHtml(an, aaSite, limit)}
        </div>
      `;
    }

    function formatReadout(resi, chain, resn, bfactor) {
      const mapping = state.mapping;
      const aaSite = mapping && chain === state.chainId ? mapping.pdbToAaSite.get(resi) : null;
      const nodeAnalysis = state.cachedNodeAnalysis;
      const siteObj = aaSite && nodeAnalysis ? nodeAnalysis.sites[aaSite - 1] : null;
      const mut = aaSite ? state.cachedMutByResi.get(resi) : null;
      const aaRefMap = state.cachedAaRefMap || state.refMap;
      const refEntry = aaSite && aaRefMap ? aaRefMap[aaSite - 1] : null;
      let extra = "";
      if (state.colorMode === "mutations" && state.compareAncId && state.compareDescId && aaSite) {
        extra = mut
          ? ` · Aln <strong>${aaSite}</strong> · Mutation <code>${esc(mut.ancState)}→${esc(mut.descState)}</code>`
          : ` · Aln <strong>${aaSite}</strong> · Conserved on ${esc(state.compareAncId)}→${esc(state.compareDescId)}`;
      } else if (siteObj) {
        extra = ` · Aln <strong>${aaSite}</strong> · ${esc(state.selectedNodeId)}: <code>${esc(siteObj.mlState)}</code> (Prob. ${siteObj.isGap ? siteObj.gapPP.toFixed(3) : siteObj.mlPP.toFixed(3)})`;
      }
      const refTxt = refEntry && refEntry.refPos ? ` · Ref #${refEntry.refPos}` : "";
      return `<strong>${esc(resn)} ${resi}</strong> (Chain ${esc(chain)}, pLDDT ${(bfactor || 0).toFixed(1)})${extra}${refTxt}`;
    }

    function restorePinnedReadout() {
      if (!els.readout) return;
      const mapping = state.mapping;
      const aaSite = toAaSite(state.selectedSite);
      const resi = mapping ? mapping.aaSiteToPdb.get(aaSite) : undefined;
      if (resi !== undefined && mapping.resiInfo.has(resi)) {
        const info = mapping.resiInfo.get(resi);
        els.readout.innerHTML = `Pinned: ${formatReadout(resi, info.chain, info.resn, info.bfactor)}`;
      } else {
        els.readout.textContent = "Hover or click any residue in 3D to inspect probabilities & sync";
      }
    }

    function resSelForKey(chain, resKey) {
      const info = state.mapping?.resiInfo?.get(resKey);
      if (info) {
        return info.iCode ? { chain, resi: info.resi, icode: info.iCode } : { chain, resi: info.resi };
      }
      const num = parseInt(resKey, 10);
      return Number.isFinite(num) ? { chain, resi: num } : { chain };
    }

    function focusResidue(resKey) {
      if (!state.viewer || resKey === undefined || resKey === null) return;
      try {
        state.viewer.zoomTo(resSelForKey(state.chainId, resKey), 350);
        state.viewer.render();
      } catch (_e) {}
    }

    function renderInspector(hoverResi, isHover, atomMeta) {
      const card = els.inspectorCard;
      if (!card) return;
      if (!state.parsed) {
        card.innerHTML = "";
        return;
      }

      const mapping = state.mapping;
      const nodeAnalysis = state.cachedNodeAnalysis;
      const pinnedAaSite = toAaSite(state.selectedSite);
      const resi = isHover ? hoverResi : (mapping ? mapping.aaSiteToPdb.get(pinnedAaSite) : undefined);

      if (isHover && hoverResi === null && atomMeta) {
        card.innerHTML = `
          <span class="str-insp-status is-hover">Hovering Chain ${esc(atomMeta.chain || "?")}</span>
          <div class="muted small-note">Residue <strong>${esc(atomMeta.resn)} ${atomMeta.resi}</strong> is outside the selected chain (${esc(state.chainId)}). Switch chains above to inspect it.</div>
        `;
        return;
      }

      const aaSite = resi !== undefined && mapping ? mapping.pdbToAaSite.get(resi) : (!isHover ? pinnedAaSite : undefined);
      const resInfo = resi !== undefined && mapping ? mapping.resiInfo.get(resi) : null;
      const siteObj = aaSite && nodeAnalysis ? nodeAnalysis.sites[aaSite - 1] : null;

      if (!aaSite || !siteObj) {
        const pdbTxt = resInfo ? `${esc(resInfo.resn)} ${esc(resInfo.resKey || resInfo.resi)}` : resi !== undefined ? `PDB #${esc(resi)}` : `Aln site #${pinnedAaSite}`;
        card.innerHTML = `
          <span class="str-insp-status ${isHover ? "is-hover" : "is-pinned"}">${isHover ? "Hovering 3D" : "Pinned site"}</span>
          <div class="muted small-note"><strong>${pdbTxt}</strong> is unmapped in the alignment (${esc(state.structureName || "")}). Click a mapped residue or chip below to inspect ASR probabilities.</div>
        `;
        return;
      }

      const globalSite = toGlobalSite(aaSite);
      const aaRefMap = state.cachedAaRefMap || state.refMap;
      const refEntry = aaRefMap ? aaRefMap[aaSite - 1] : null;
      const col = siteObj.isGap ? "#64748b" : GeneticCode.getResidueColor(siteObj.mlState, "AA");
      const seqPosTxt = siteObj.ungappedPos ? ` · ${esc(state.selectedNodeId)} #${siteObj.ungappedPos}` : " · Gap";
      const refTxt = refEntry && refEntry.refPos ? ` · Ref #${refEntry.refPos}` : "";
      const plddtVal = resInfo ? resInfo.bfactor.toFixed(1) : atomMeta ? (atomMeta.b || 0).toFixed(1) : null;
      const pdbLabel = resInfo ? `${esc(resInfo.resn)} ${esc(resInfo.resKey || resInfo.resi)}` : resi !== undefined ? `PDB #${esc(resi)}` : "Unmapped to 3D";

      const mut = resi !== undefined ? state.cachedMutByResi.get(resi) : null;
      const sw = resi !== undefined ? state.cachedSwapByResi.get(resi) : null;
      let callout = "";
      if (mut) {
        callout += `<div class="str-insp-callout is-mut">Branch mutation (${esc(state.compareAncId)} → ${esc(state.compareDescId)}): <strong>${esc(mut.ancState)} → ${esc(mut.descState)}</strong> (min Prob. ${mut.minPP.toFixed(3)})</div>`;
      }
      if (sw) {
        callout += `<div class="str-insp-callout is-swap">AltAll swap (≥ ${state.altAllThreshold.toFixed(2)}): <strong>${esc(sw.mlState)} → ${esc(sw.altState)}</strong> (2nd Prob. ${sw.altPP.toFixed(3)})</div>`;
      }

      let bodyHtml = "";
      if (state.colorMode === "mutations" && state.compareAncId && state.compareDescId) {
        bodyHtml = `
          <div class="str-insp-dual">
            ${renderEntityDistHtml(state.compareAncId, aaSite, 4)}
            ${renderEntityDistHtml(state.compareDescId, aaSite, 4)}
          </div>
        `;
      } else {
        bodyHtml = `
          <div class="muted small-note" style="margin-bottom:5px;">
            <strong>${esc(state.selectedNodeId)}</strong> AA probabilities · Entropy <span class="mono">${siteObj.entropy.toFixed(2)}</span> bits
          </div>
          ${renderDistListHtml(nodeAnalysis, aaSite, 6)}
        `;
      }

      const mapLbl = state.mapSiteOnTree ? "Mapped on Tree ×" : "Map on Tree";
      const focusBtn = resi !== undefined ? `<button type="button" class="btn btn-subtle btn-xs" id="str-insp-focus">Focus 3D</button>` : "";

      card.innerHTML = `
        <span class="str-insp-status ${isHover ? "is-hover" : "is-pinned"}">${isHover ? `Hovering ${pdbLabel}` : `Pinned · Aln site #${aaSite}`}</span>
        <div class="str-insp-head">
          <div class="str-insp-badge" style="background:${col}">${esc(siteObj.mlState)}</div>
          <div class="str-insp-meta">
            <div><strong>${pdbLabel}</strong>${plddtVal ? ` <span class="muted">· pLDDT ${plddtVal}</span>` : ""}</div>
            <div class="muted mono">Aln #${aaSite}${seqPosTxt}${refTxt}</div>
          </div>
        </div>
        ${callout}
        ${bodyHtml}
        <div class="str-insp-actions">
          <button type="button" class="btn ${state.mapSiteOnTree ? "btn-primary" : "btn-accent-outline"} btn-xs" id="str-insp-map">${mapLbl}</button>
          <button type="button" class="btn btn-subtle btn-xs" id="str-insp-open">Site Prob. ↗</button>
          ${focusBtn}
        </div>
      `;

      card.querySelector("#str-insp-map")?.addEventListener("click", () => {
        if (state.callbacks.onToggleMapSite) state.callbacks.onToggleMapSite(globalSite);
      });
      card.querySelector("#str-insp-open")?.addEventListener("click", () => {
        if (state.callbacks.onOpenSiteTab) state.callbacks.onOpenSiteTab(globalSite);
      });
      card.querySelector("#str-insp-focus")?.addEventListener("click", () => focusResidue(resi));
    }

    function renderHotspotList() {
      const host = els.hotspotList;
      if (!host) return;
      if (!state.parsed || !state.mapping) {
        host.innerHTML = "";
        return;
      }

      const pinnedAaSite = toAaSite(state.selectedSite);
      let title = "";
      let emptyMsg = "";
      let items = [];

      if (state.colorMode === "mutations") {
        title = `Substitutions on 3D (${state.cachedMutByResi.size})`;
        emptyMsg = state.compareAncId && state.compareDescId
          ? `No mapped amino acid substitutions between ${esc(state.compareAncId)} and ${esc(state.compareDescId)}.`
          : "Choose From & To above to list branch substitutions.";
        items = Array.from(state.cachedMutByResi.entries())
          .sort((a, b) => a[0] - b[0])
          .map(([resi, m]) => ({
            resi,
            aaSite: m.site,
            cls: "is-mut",
            label: `${m.ancState}${resi}${m.descState}`,
            title: `Aln #${m.site} (PDB ${resi}): ${m.ancState} (${m.ancPP.toFixed(2)}) → ${m.descState} (${m.descPP.toFixed(2)})`,
          }));
      } else if (state.colorMode === "altall") {
        title = `AltAll Swaps on 3D (${state.cachedSwapByResi.size})`;
        emptyMsg = `No AltAll swaps (2nd state ≥ ${state.altAllThreshold.toFixed(2)}) mapped onto this 3D chain.`;
        items = Array.from(state.cachedSwapByResi.entries())
          .sort((a, b) => a[0] - b[0])
          .map(([resi, sw]) => ({
            resi,
            aaSite: sw.site,
            cls: "is-swap",
            label: `${sw.mlState}${resi}${sw.altState}`,
            title: `Aln #${sw.site} (PDB ${resi}): ML ${sw.mlState} (${sw.mlPP.toFixed(2)}) → Alt ${sw.altState} (${sw.altPP.toFixed(2)})`,
          }));
      } else {
        const na = state.cachedNodeAnalysis;
        const uncertain = [];
        if (na) {
          for (const [resi, aaSite] of state.mapping.pdbToAaSite.entries()) {
            const s = na.sites[aaSite - 1];
            if (!s || s.isGap) continue;
            if (s.mlPP < 0.80 || s.isAmbiguous) {
              uncertain.push({ resi, s });
            }
          }
          uncertain.sort((a, b) => a.s.mlPP - b.s.mlPP || a.resi - b.resi);
        }
        title = `Uncertain / Ambiguous (${uncertain.length})`;
        emptyMsg = `${esc(state.selectedNodeId || "Selected node")} has no ambiguous or low-confidence (< 0.80) residues mapped on 3D.`;
        items = uncertain.slice(0, 48).map(({ resi: rKey, s }) => ({
          resi: rKey,
          aaSite: s.site,
          cls: s.mlPP < 0.50 ? "is-low" : "",
          label: `#${rKey} ${s.mlState} (${s.mlPP.toFixed(2)})`,
          title: `PDB ${rKey} · Aln #${s.site}: ML ${s.mlState} (${s.mlPP.toFixed(3)}), 2nd ${s.secondState} (${s.secondPP.toFixed(3)})`,
        }));
      }

      const chipsHtml = items.length
        ? `<div class="str-hotspot-chips">${items
            .map(
              (it) =>
                `<button type="button" class="str-hotspot-chip ${it.cls} ${it.aaSite === pinnedAaSite ? "is-active" : ""}" data-reskey="${esc(it.resi)}" data-aasite="${it.aaSite}" title="${esc(it.title)}">${esc(it.label)}</button>`
            )
            .join("")}</div>`
        : `<div class="muted small-note">${emptyMsg}</div>`;

      host.innerHTML = `
        <div class="str-hotspot-title"><span>${esc(title)}</span></div>
        ${chipsHtml}
      `;

      host.querySelectorAll(".str-hotspot-chip").forEach((btn) => {
        btn.addEventListener("click", () => {
          const rKey = btn.dataset.reskey;
          const aaSite = parseInt(btn.dataset.aasite, 10);
          if (state.callbacks.onSelectSite && Number.isFinite(aaSite)) {
            state.callbacks.onSelectSite(toGlobalSite(aaSite));
          }
          if (rKey) {
            focusResidue(rKey);
          }
        });
      });
    }

    function render(reloadModel) {
      if (!els.emptyCard || !els.stageWrap) return;
      const has3DLib = !!root.$3Dmol;
      if (els.offlineNotice) els.offlineNotice.hidden = has3DLib;

      if (!state.parsed || !has3DLib) {
        els.emptyCard.hidden = false;
        els.stageWrap.hidden = true;
        return;
      }

      els.emptyCard.hidden = true;
      els.stageWrap.hidden = false;
      if (els.branchBar) els.branchBar.hidden = state.colorMode !== "mutations";

      const mapping = state.mapping;
      const nodeAnalysis = state.dataset && state.selectedNodeId
        ? Analysis.analyzeNode(state.dataset, state.selectedNodeId, {
            minProb: state.minProb,
            minGapProb: state.minGapProb,
            alphabet: "AA",
          })
        : null;
      state.cachedNodeAnalysis = nodeAnalysis;
      state.cachedAaRefMap =
        state.refSeqId && state.dataset
          ? Analysis.buildRefNumbering(state.dataset, state.refSeqId, "AA")
          : null;

      const mutByResi = new Map();
      let cmp = null;
      if (state.dataset && state.compareAncId && state.compareDescId && mapping) {
        cmp = Analysis.compareNodes(state.dataset, state.compareAncId, state.compareDescId, {
          minProb: state.minProb,
          minGapProb: state.minGapProb,
          alphabet: "AA",
        });
        if (cmp) {
          for (const m of cmp.mutations) {
            if (m.type !== "substitution") continue;
            const resi = mapping.aaSiteToPdb.get(m.site);
            if (resi !== undefined) {
              mutByResi.set(resi, m);
            }
          }
        }
      }
      state.cachedCmp = cmp;
      state.cachedMutByResi = mutByResi;

      const swapByResi = new Map();
      if (state.dataset && state.selectedNodeId && mapping) {
        const alt = Analysis.buildAltAll(state.dataset, state.selectedNodeId, {
          altAllThreshold: state.altAllThreshold,
          minProb: state.minProb,
          minGapProb: state.minGapProb,
          alphabet: "AA",
        });
        if (alt) {
          for (const sw of alt.swaps) {
            const resi = mapping.aaSiteToPdb.get(sw.site);
            if (resi !== undefined) swapByResi.set(resi, sw);
          }
        }
      }
      state.cachedSwapByResi = swapByResi;

      if (els.summaryBadge && mapping) {
        const pct = (mapping.identity * 100).toFixed(1);
        els.summaryBadge.textContent = `${state.structureName} · Mapped ${mapping.matchedCount}/${mapping.totalPdbResidues} aa (${pct}% id to ${mapping.anchorId})`;
      }
      renderLegend(mutByResi.size, swapByResi.size);
      renderInspector(state.hoveredResi, state.hoveredResi !== null, null);
      renderHotspotList();
      if (state.hoveredResi === null) restorePinnedReadout();

      if (reloadModel) {
        state.needsModelLoad = true;
        state.needsZoom = true;
      }
      if (!els.canvas || els.canvas.clientWidth === 0 || els.canvas.clientHeight === 0) {
        return;
      }

      const viewer = ensureViewer();
      if (!viewer) return;

      const isDark = document.documentElement.dataset.theme === "dark";
      viewer.setBackgroundColor(isDark ? "#0f172a" : "#f8fafc");

      const doReload = state.needsModelLoad;
      if (doReload) {
        viewer.clear();
        viewer.addModel(state.rawText, state.parsed.format);
        const modelAtoms = viewer.selectedAtoms({});
        for (let i = 0; i < modelAtoms.length; i++) {
          if (!String(modelAtoms[i].chain || "").trim()) modelAtoms[i].chain = "A";
        }
        state.needsModelLoad = false;
      }

      viewer.resize();
      viewer.removeAllLabels();
      viewer.removeAllShapes();
      if (typeof viewer.removeAllSurfaces === "function") viewer.removeAllSurfaces();

      const neutralCol = isDark ? "#475569" : "#cbd5e1";
      const mutCol = isDark ? "#818cf8" : "#4f46e5";
      const swapCol = "#d97706";
      const targetChain = state.chainId;

      const colorFunc = (atom) => {
        if (normChain(atom.chain) !== targetChain) return neutralCol;
        if (state.colorMode === "plddt") return plddtColor(atom.b || 0);
        if (!mapping) return neutralCol;
        const rKey = atomResKey(atom);
        const aaSite = mapping.pdbToAaSite.get(rKey);
        if (!aaSite) return neutralCol;

        if (state.colorMode === "mutations") {
          return mutByResi.has(rKey) ? mutCol : neutralCol;
        }
        if (state.colorMode === "altall") {
          return swapByResi.has(rKey) ? swapCol : neutralCol;
        }
        if (nodeAnalysis) {
          const siteObj = nodeAnalysis.sites[aaSite - 1];
          if (!siteObj) return neutralCol;
          if (siteObj.isGap) return "#94a3b8";
          return GeneticCode.confidenceBandColor(siteObj.mlPP);
        }
        return neutralCol;
      };

      const styleSpec = state.styleMode === "surface"
        ? { cartoon: { colorfunc: colorFunc, opacity: 0.78 } }
        : { cartoon: { colorfunc: colorFunc } };
      viewer.setStyle({}, styleSpec);

      if (state.styleMode === "surface") {
        viewer.addSurface(root.$3Dmol.SurfaceType.VDW, { opacity: 0.65, colorfunc: colorFunc }, { chain: targetChain });
      }

      // Stick sidechains & labels for highlighted mutations / AltAll swaps
      if (state.colorMode === "mutations" && mutByResi.size > 0) {
        for (const [rKey, m] of mutByResi.entries()) {
          const sel = resSelForKey(targetChain, rKey);
          viewer.addStyle(sel, { stick: { color: mutCol, radius: 0.22 } });
          if (state.showLabels) {
            viewer.addLabel(`${m.ancState}${rKey}${m.descState}`, {
              fontSize: 11,
              backgroundColor: "rgba(15, 23, 42, 0.84)",
              fontColor: "#e0e7ff",
              borderRadius: 4,
              padding: 3,
            }, { ...sel, atom: "CA" });
          }
        }
      } else if (state.colorMode === "altall" && swapByResi.size > 0) {
        for (const [rKey, sw] of swapByResi.entries()) {
          const sel = resSelForKey(targetChain, rKey);
          viewer.addStyle(sel, { stick: { color: swapCol, radius: 0.22 } });
          if (state.showLabels) {
            viewer.addLabel(`${sw.mlState}${rKey}${sw.altState}`, {
              fontSize: 11,
              backgroundColor: "rgba(15, 23, 42, 0.84)",
              fontColor: "#fef3c7",
              borderRadius: 4,
              padding: 3,
            }, { ...sel, atom: "CA" });
          }
        }
      }

      // Highlight currently selected alignment site on 3D structure
      const pinnedAaSite = toAaSite(state.selectedSite);
      const selResKey = mapping ? mapping.aaSiteToPdb.get(pinnedAaSite) : undefined;
      if (state.highlightSelected && selResKey !== undefined) {
        const pinSel = resSelForKey(targetChain, selResKey);
        viewer.addStyle(
          pinSel,
          { stick: { color: "#14b8a6", radius: 0.28 }, sphere: { color: "#14b8a6", radius: 0.55, opacity: 0.85 } }
        );
        if (state.showLabels) {
          const siteObj = nodeAnalysis?.sites[pinnedAaSite - 1];
          const lblTxt = siteObj ? `Aln ${pinnedAaSite}: ${siteObj.mlState} (${siteObj.mlPP.toFixed(2)})` : `PDB #${selResKey}`;
          viewer.addLabel(lblTxt, {
            fontSize: 11,
            backgroundColor: "rgba(15, 118, 110, 0.92)",
            fontColor: "#ffffff",
            borderRadius: 4,
            padding: 4,
          }, { ...pinSel, atom: "CA" });
        }
      }

      viewer.setHoverable({}, true, (atom) => {
        if (!atom) return;
        const ch = normChain(atom.chain);
        const rKey = atomResKey(atom);
        const key = `${ch}:${rKey}`;
        if (key === state.lastHoveredKey) return;
        state.lastHoveredKey = key;
        state.hoveredResi = ch === targetChain ? rKey : null;
        if (els.readout) els.readout.innerHTML = formatReadout(rKey, ch, atom.resn, atom.b);
        renderInspector(state.hoveredResi, true, atom);
      }, () => {
        state.lastHoveredKey = null;
        state.hoveredResi = null;
        restorePinnedReadout();
        renderInspector(null, false, null);
      });

      viewer.setClickable({}, true, (atom) => {
        if (!atom || !mapping || normChain(atom.chain) !== targetChain) return;
        const aaSite = mapping.pdbToAaSite.get(atomResKey(atom));
        if (aaSite && state.callbacks.onSelectSite) {
          state.callbacks.onSelectSite(toGlobalSite(aaSite));
        }
      });

      if (doReload || state.needsZoom) {
        viewer.zoomTo();
        state.needsZoom = false;
      }
      viewer.spin(state.spinning ? "y" : false);
      viewer.render();
    }

    function resetCamera() {
      if (state.viewer) {
        state.viewer.zoomTo();
        state.viewer.render();
      }
    }

    function snapshotPng() {
      if (!state.viewer) return null;
      return state.viewer.pngURI();
    }

    return {
      setCallbacks,
      loadStructureText,
      clearStructure,
      hasStructure: () => !!state.parsed,
      update,
      render,
      setSelectedSite,
      setChainId: (ch) => { state.chainId = ch; state.hoveredResi = null; recomputeMapping(); render(false); },
      setAnchorId: (id) => { state.anchorId = id; state.hoveredResi = null; recomputeMapping(); render(false); },
      setColorMode: (m) => { state.colorMode = m; render(false); },
      setStyleMode: (m) => { state.styleMode = m; render(false); },
      setHighlightSelected: (v) => { state.highlightSelected = !!v; render(false); },
      setShowLabels: (v) => { state.showLabels = !!v; render(false); },
      setSpinning: (v) => { state.spinning = !!v; if (state.viewer) state.viewer.spin(state.spinning ? "y" : false); },
      focusResidue,
      resetCamera,
      snapshotPng,
    };
  }

  const api = {
    parseStructureResidues,
    alignSemiGlobal,
    alignStructureToDataset,
    createStructureView,
  };

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.StructureView = api;
  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
