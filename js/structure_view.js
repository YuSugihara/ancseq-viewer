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

  function parseStructureResidues(text, formatHint) {
    const isCif =
      formatHint === "cif" ||
      formatHint === "mmcif" ||
      (!formatHint && text.includes("_atom_site."));

    const chains = new Map();
    const seen = new Set();

    function addResidue(chain, resi, aa1, resn, bfactor) {
      const ch = chain || "A";
      const key = `${ch}:${resi}`;
      if (seen.has(key)) return;
      seen.add(key);
      if (!chains.has(ch)) chains.set(ch, []);
      chains.get(ch).push({ chain: ch, resi, aa1, resn, bfactor });
    }

    if (isCif) {
      const lines = text.split(/\r?\n/);
      let inAtomLoop = false;
      const cols = [];
      let idxGroup = -1, idxAtom = -1, idxAlt = -1, idxComp = -1, idxAsym = -1, idxSeq = -1, idxB = -1;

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
          if (idxGroup >= 0 && tok[idxGroup] !== "ATOM") continue;
          if (tok[idxAtom] !== "CA") continue;
          if (idxAlt >= 0 && tok[idxAlt] !== "." && tok[idxAlt] !== "?" && tok[idxAlt] !== "A") continue;
          const resi = parseInt(tok[idxSeq], 10);
          if (!Number.isFinite(resi)) continue;
          const resn = tok[idxComp].toUpperCase();
          const aa1 = AA3_TO_1[resn];
          if (!aa1) continue;
          const chain = idxAsym >= 0 ? tok[idxAsym] : "A";
          const bf = idxB >= 0 ? parseFloat(tok[idxB]) : 0;
          addResidue(chain, resi, aa1, resn, Number.isFinite(bf) ? bf : 0);
        }
      }
    } else {
      const lines = text.split(/\r?\n/);
      for (const line of lines) {
        if (!line.startsWith("ATOM  ")) continue;
        const atomName = line.slice(12, 16).trim();
        if (atomName !== "CA") continue;
        const altLoc = line[16];
        if (altLoc && altLoc !== " " && altLoc !== "A") continue;
        const resn = line.slice(17, 20).trim().toUpperCase();
        const aa1 = AA3_TO_1[resn];
        if (!aa1) continue;
        const chain = line[21].trim() || "A";
        const resi = parseInt(line.slice(22, 26).trim(), 10);
        if (!Number.isFinite(resi)) continue;
        const bf = parseFloat(line.slice(60, 66).trim());
        addResidue(chain, resi, aa1, resn, Number.isFinite(bf) ? bf : 0);
      }
    }

    for (const arr of chains.values()) {
      arr.sort((a, b) => a.resi - b.resi);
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
    const resiInfo = new Map();
    for (const r of chainResidues) resiInfo.set(r.resi, r);

    for (const [pdbIdx, tgtIdx] of best.pairs) {
      const res = chainResidues[pdbIdx];
      let alnSite = best.target.alnSites[tgtIdx];
      if (alphabet === "DNA") {
        // Map codon position to nucleotide center position
        alnSite = (alnSite - 1) * 3 + 1;
      }
      pdbToAln.set(res.resi, alnSite);
      alnToPdb.set(alnSite, res.resi);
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
      viewer: null,
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function ensureViewer() {
      if (state.viewer || !els.canvas || !root.$3Dmol) return state.viewer;
      const isDark = document.documentElement.dataset.theme === "dark";
      state.viewer = root.$3Dmol.createViewer(els.canvas, {
        backgroundColor: isDark ? "#0f172a" : "#f8fafc",
      });
      return state.viewer;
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
    }

    function update({ dataset, selectedNodeId, selectedSite, compareAncId, compareDescId, refSeqId, refMap, minProb, minGapProb, altAllThreshold, alphabet }) {
      const dsChanged = state.dataset !== dataset;
      state.dataset = dataset;
      state.selectedNodeId = selectedNodeId;
      state.selectedSite = selectedSite || 1;
      state.compareAncId = compareAncId;
      state.compareDescId = compareDescId;
      state.refSeqId = refSeqId || "";
      state.refMap = refMap || null;
      state.minProb = minProb;
      state.minGapProb = minGapProb;
      state.altAllThreshold = altAllThreshold;
      state.alphabet = alphabet;
      if (dsChanged || state.parsed) {
        recomputeMapping();
        populateSelectors();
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
        els.legend.innerHTML = `
          <span class="leg-item"><i class="sw" style="background:#4f46e5"></i>Substitutions (${mutCount}) on ${esc(state.compareAncId)} → ${esc(state.compareDescId)}</span>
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

      const viewer = ensureViewer();
      if (!viewer) return;

      const isDark = document.documentElement.dataset.theme === "dark";
      viewer.setBackgroundColor(isDark ? "#0f172a" : "#f8fafc");

      if (reloadModel) {
        viewer.clear();
        viewer.addModel(state.rawText, state.parsed.format);
      }

      viewer.resize();
      viewer.removeAllLabels();
      viewer.removeAllShapes();
      if (typeof viewer.removeAllSurfaces === "function") viewer.removeAllSurfaces();

      const mapping = state.mapping;
      const nodeAnalysis = state.dataset && state.selectedNodeId
        ? Analysis.analyzeNode(state.dataset, state.selectedNodeId, {
            minProb: state.minProb,
            minGapProb: state.minGapProb,
            alphabet: state.alphabet,
          })
        : null;

      // Collect mutations & AltAll swaps for active overlays
      const mutByResi = new Map();
      if (state.dataset && state.compareAncId && state.compareDescId && mapping) {
        const cmp = Analysis.compareNodes(state.dataset, state.compareAncId, state.compareDescId, {
          minProb: state.minProb,
          minGapProb: state.minGapProb,
          alphabet: state.alphabet,
        });
        if (cmp) {
          for (const m of cmp.mutations) {
            if (m.type !== "substitution") continue;
            const resi = mapping.alnToPdb.get(m.site);
            if (resi !== undefined) {
              mutByResi.set(resi, m);
            }
          }
        }
      }

      const swapByResi = new Map();
      if (state.dataset && state.selectedNodeId && mapping) {
        const alt = Analysis.buildAltAll(state.dataset, state.selectedNodeId, {
          altAllThreshold: state.altAllThreshold,
          minProb: state.minProb,
          minGapProb: state.minGapProb,
          alphabet: state.alphabet,
        });
        if (alt) {
          for (const sw of alt.swaps) {
            const resi = mapping.alnToPdb.get(sw.site);
            if (resi !== undefined) swapByResi.set(resi, sw);
          }
        }
      }

      const neutralCol = isDark ? "#475569" : "#cbd5e1";
      const mutCol = isDark ? "#818cf8" : "#4f46e5";
      const swapCol = "#d97706";
      const targetChain = state.chainId;

      const colorFunc = (atom) => {
        if ((atom.chain || "A") !== targetChain) return neutralCol;
        if (state.colorMode === "plddt") return plddtColor(atom.b || 0);
        if (!mapping) return neutralCol;
        const alnSite = mapping.pdbToAln.get(atom.resi);
        if (!alnSite) return neutralCol;

        if (state.colorMode === "mutations") {
          return mutByResi.has(atom.resi) ? mutCol : neutralCol;
        }
        if (state.colorMode === "altall") {
          return swapByResi.has(atom.resi) ? swapCol : neutralCol;
        }
        if (nodeAnalysis) {
          const siteObj = nodeAnalysis.sites[alnSite - 1];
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
        const resiList = Array.from(mutByResi.keys());
        viewer.addStyle({ chain: targetChain, resi: resiList }, { stick: { color: mutCol, radius: 0.22 } });
        if (state.showLabels) {
          for (const [resi, m] of mutByResi.entries()) {
            viewer.addLabel(`${m.ancState}${resi}${m.descState}`, {
              fontSize: 11,
              backgroundColor: "rgba(15, 23, 42, 0.84)",
              fontColor: "#e0e7ff",
              borderRadius: 4,
              padding: 3,
            }, { chain: targetChain, resi, atom: "CA" });
          }
        }
      } else if (state.colorMode === "altall" && swapByResi.size > 0) {
        const resiList = Array.from(swapByResi.keys());
        viewer.addStyle({ chain: targetChain, resi: resiList }, { stick: { color: swapCol, radius: 0.22 } });
        if (state.showLabels) {
          for (const [resi, sw] of swapByResi.entries()) {
            viewer.addLabel(`${sw.mlState}${resi}${sw.altState}`, {
              fontSize: 11,
              backgroundColor: "rgba(15, 23, 42, 0.84)",
              fontColor: "#fef3c7",
              borderRadius: 4,
              padding: 3,
            }, { chain: targetChain, resi, atom: "CA" });
          }
        }
      }

      // Highlight currently selected alignment site on 3D structure
      const selResi = mapping ? mapping.alnToPdb.get(state.selectedSite) : undefined;
      if (state.highlightSelected && selResi !== undefined) {
        viewer.addStyle(
          { chain: targetChain, resi: selResi },
          { stick: { color: "#14b8a6", radius: 0.28 }, sphere: { color: "#14b8a6", radius: 0.55, opacity: 0.85 } }
        );
        if (state.showLabels) {
          const siteObj = nodeAnalysis?.sites[state.selectedSite - 1];
          const lblTxt = siteObj ? `Aln ${state.selectedSite}: ${siteObj.mlState} (${siteObj.mlPP.toFixed(2)})` : `PDB #${selResi}`;
          viewer.addLabel(lblTxt, {
            fontSize: 11,
            backgroundColor: "rgba(15, 118, 110, 0.92)",
            fontColor: "#ffffff",
            borderRadius: 4,
            padding: 4,
          }, { chain: targetChain, resi: selResi, atom: "CA" });
        }
      }

      viewer.setHoverable({}, true, (atom) => {
        if (!els.readout || !atom) return;
        const alnSite = mapping && (atom.chain || "A") === targetChain ? mapping.pdbToAln.get(atom.resi) : null;
        const siteObj = alnSite && nodeAnalysis ? nodeAnalysis.sites[alnSite - 1] : null;
        const refEntry = alnSite && state.refMap ? state.refMap[alnSite - 1] : null;
        const mapTxt = siteObj
          ? ` · Aln site <strong>${alnSite}</strong> · ${esc(state.selectedNodeId)}: <code>${esc(siteObj.mlState)}</code> (Prob. ${siteObj.isGap ? siteObj.gapPP.toFixed(3) : siteObj.mlPP.toFixed(3)})`
          : "";
        const refTxt = refEntry && refEntry.refPos ? ` · Ref #${refEntry.refPos}` : "";
        els.readout.innerHTML =
          `<strong>${esc(atom.resn)} ${atom.resi}</strong> (Chain ${esc(atom.chain || "A")}, pLDDT ${(atom.b || 0).toFixed(1)})${mapTxt}${refTxt}`;
      }, () => {
        if (els.readout) {
          els.readout.textContent = "Hover or click any residue in 3D to sync with sequence & tree";
        }
      });

      viewer.setClickable({}, true, (atom) => {
        if (!atom || !mapping || (atom.chain || "A") !== targetChain) return;
        const alnSite = mapping.pdbToAln.get(atom.resi);
        if (alnSite && state.callbacks.onSelectSite) {
          state.callbacks.onSelectSite(alnSite);
        }
      });

      if (reloadModel) {
        viewer.zoomTo();
      }
      viewer.spin(state.spinning ? "y" : false);
      viewer.render();

      if (els.summaryBadge && mapping) {
        const pct = (mapping.identity * 100).toFixed(1);
        els.summaryBadge.textContent = `${state.structureName} · Mapped ${mapping.matchedCount}/${mapping.totalPdbResidues} aa (${pct}% id to ${mapping.anchorId})`;
      }
      renderLegend(mutByResi.size, swapByResi.size);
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
      update,
      render,
      setSelectedSite,
      setChainId: (ch) => { state.chainId = ch; recomputeMapping(); render(false); },
      setAnchorId: (id) => { state.anchorId = id; recomputeMapping(); render(false); },
      setColorMode: (m) => { state.colorMode = m; render(false); },
      setStyleMode: (m) => { state.styleMode = m; render(false); },
      setHighlightSelected: (v) => { state.highlightSelected = !!v; render(false); },
      setShowLabels: (v) => { state.showLabels = !!v; render(false); },
      setSpinning: (v) => { state.spinning = !!v; if (state.viewer) state.viewer.spin(state.spinning ? "y" : false); },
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
