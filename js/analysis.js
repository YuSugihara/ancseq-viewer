/* Posterior probability analysis, dynamic codon/AA translation, AltAll builder, and branch comparison */
(function (root) {
  "use strict";

  const isNode = typeof module !== "undefined" && module.exports;
  const GeneticCode = isNode
    ? require("./genetic_code.js")
    : root.AncseqViewer.GeneticCode;
  const Newick = isNode
    ? require("./newick.js")
    : root.AncseqViewer.Newick;

  const AA_TRANSLATION_STATES = GeneticCode.AMINO_ACIDS.concat(["*"]);
  const PROB_EPS = 1e-12;
  const UNKNOWN_STATE_TOKENS = new Set(["X", "N", "NNN", "???"]);

  function isStoredUnknownSite(dataset, nodeId, alpha, siteIdx) {
    const rawMl = dataset.mlStates?.[nodeId];
    if (dataset.mode === "DNA" && (alpha === "CODON" || alpha === "AA")) {
      const codMl = dataset.codonProbData?.mlStates?.[nodeId]?.[siteIdx];
      if (codMl && UNKNOWN_STATE_TOKENS.has(String(codMl).toUpperCase())) {
        return true;
      }
      if (rawMl) {
        const b = siteIdx * 3;
        const s1 = String(rawMl[b] || "").toUpperCase();
        const s2 = String(rawMl[b + 1] || "").toUpperCase();
        const s3 = String(rawMl[b + 2] || "").toUpperCase();
        if (
          UNKNOWN_STATE_TOKENS.has(s1) &&
          UNKNOWN_STATE_TOKENS.has(s2) &&
          UNKNOWN_STATE_TOKENS.has(s3)
        ) {
          return true;
        }
      }
      return false;
    }
    const tok = rawMl?.[siteIdx];
    return !!(tok && UNKNOWN_STATE_TOKENS.has(String(tok).toUpperCase()));
  }

  function getAvailableAlphabets(dataset) {
    if (!dataset) return [];
    if (dataset.mode === "AA") return ["AA"];
    if (dataset.mode === "CODON") return ["AA", "CODON"];
    if (dataset.mode === "DNA") {
      return dataset.canViewCodon ? ["AA", "CODON", "DNA"] : ["DNA"];
    }
    return ["AA"];
  }

  function getDefaultAlphabet(dataset) {
    if (!dataset) return "AA";
    if (dataset.mode === "AA") return "AA";
    if (dataset.mode === "CODON") return "AA";
    if (dataset.mode === "DNA") {
      if (dataset.runInfo?.cliOptions?.stopCodonProb || !dataset.canViewCodon) {
        return "DNA";
      }
      return "AA";
    }
    return "AA";
  }

  // Compute/cache raw probability matrix for a given (nodeId, alphabet)
  function getNodeProbMatrix(dataset, nodeId, alphabet) {
    const cacheKey = `mat:${nodeId}:${alphabet}`;
    if (dataset.cache.has(cacheKey)) {
      return dataset.cache.get(cacheKey);
    }

    const baseProbs = dataset.probs[nodeId];
    if (!baseProbs) return null;

    // Direct match to stored matrix
    if (
      (dataset.mode === "AA" && alphabet === "AA") ||
      (dataset.mode === "DNA" && alphabet === "DNA") ||
      (dataset.mode === "CODON" && alphabet === "CODON")
    ) {
      const res = {
        states: dataset.states,
        gapLabel: dataset.gapLabel,
        nStates: dataset.nStates,
        nSites: dataset.nSites,
        stride: dataset.stride,
        probs: baseProbs,
      };
      dataset.cache.set(cacheKey, res);
      return res;
    }

    // DNA -> CODON using ancseq's exact formula: P(xyz) = p1[x]*p2[y]*p3[z], P(---) = (g1+g2+g3)/3
    if (dataset.mode === "DNA" && alphabet === "CODON") {
      // If codonProbData was loaded directly, use its matrix
      if (dataset.codonProbData && dataset.codonProbData.probs[nodeId]) {
        const cpd = dataset.codonProbData;
        const res = {
          states: cpd.states,
          gapLabel: "---",
          nStates: cpd.nStates,
          nSites: cpd.nSites,
          stride: cpd.stride,
          probs: cpd.probs[nodeId],
        };
        dataset.cache.set(cacheKey, res);
        return res;
      }

      const nCodons = Math.floor(dataset.nSites / 3);
      const codons = GeneticCode.CODONS;
      const nStates = codons.length; // 64
      const stride = nStates + 1;
      const out = new Float64Array(nCodons * stride);

      // Map nucleotide column indices in dataset.states (usually A,C,G,T)
      const nucIdx = {};
      for (let i = 0; i < dataset.states.length; i++) {
        nucIdx[dataset.states[i].toUpperCase()] = i;
      }
      const iA = nucIdx.A ?? 0;
      const iC = nucIdx.C ?? 1;
      const iG = nucIdx.G ?? 2;
      const iT = nucIdx.T ?? 3;
      const nIdx = [iA, iC, iG, iT];
      const dnaStride = dataset.stride;
      const dnaGapIdx = dataset.nStates;

      for (let j = 0; j < nCodons; j++) {
        const o1 = (j * 3) * dnaStride;
        const o2 = (j * 3 + 1) * dnaStride;
        const o3 = (j * 3 + 2) * dnaStride;
        const outOff = j * stride;

        let cIdx = 0;
        for (let a = 0; a < 4; a++) {
          const p1 = baseProbs[o1 + nIdx[a]];
          for (let b = 0; b < 4; b++) {
            const p12 = p1 * baseProbs[o2 + nIdx[b]];
            for (let c = 0; c < 4; c++) {
              out[outOff + cIdx] = p12 * baseProbs[o3 + nIdx[c]];
              cIdx++;
            }
          }
        }
        out[outOff + nStates] =
          (baseProbs[o1 + dnaGapIdx] +
            baseProbs[o2 + dnaGapIdx] +
            baseProbs[o3 + dnaGapIdx]) / 3;
      }

      const res = {
        states: codons,
        gapLabel: "---",
        nStates,
        nSites: nCodons,
        stride,
        probs: out,
      };
      dataset.cache.set(cacheKey, res);
      return res;
    }

    // CODON (or DNA -> CODON) -> AA by summing synonymous codon probabilities
    if (alphabet === "AA" && (dataset.mode === "CODON" || dataset.mode === "DNA")) {
      const codonMat = getNodeProbMatrix(dataset, nodeId, "CODON");
      const nSites = codonMat.nSites;
      const aaStates = AA_TRANSLATION_STATES;
      const aaIdxMap = new Map(aaStates.map((aa, idx) => [aa, idx]));
      const codonToAaIdx = codonMat.states.map((cod) =>
        aaIdxMap.get(GeneticCode.translateCodon(cod)) ?? -1
      );
      const nStates = aaStates.length; // 21 (20 AAs + *)
      const stride = nStates + 1;
      const out = new Float64Array(nSites * stride);

      for (let s = 0; s < nSites; s++) {
        const cOff = s * codonMat.stride;
        const aOff = s * stride;
        for (let c = 0; c < codonMat.nStates; c++) {
          const ai = codonToAaIdx[c];
          if (ai >= 0) {
            out[aOff + ai] += codonMat.probs[cOff + c];
          }
        }
        out[aOff + nStates] = codonMat.probs[cOff + codonMat.nStates];
      }

      const res = {
        states: aaStates,
        gapLabel: "-",
        nStates,
        nSites,
        stride,
        probs: out,
      };
      dataset.cache.set(cacheKey, res);
      return res;
    }

    return null;
  }

  function analyzeNode(dataset, nodeId, { minProb = 0.20, minGapProb = 0.5, alphabet } = {}) {
    const alpha = alphabet || getDefaultAlphabet(dataset);
    const cacheKey = `node:${nodeId}:${alpha}:${minProb.toFixed(4)}:${minGapProb.toFixed(4)}`;
    if (dataset.cache.has(cacheKey)) {
      return dataset.cache.get(cacheKey);
    }

    const mat = getNodeProbMatrix(dataset, nodeId, alpha);
    if (!mat) return null;

    const { states, gapLabel, nStates, nSites, stride, probs } = mat;
    const unknownSymbol = alpha === "CODON" ? "NNN" : alpha === "DNA" ? "N" : "X";
    const sites = new Array(nSites);
    let ungappedPos = 0;
    let nonGapCount = 0;
    let ppCount = 0;
    let sumPP = 0;
    let countGe80 = 0;
    let countGe90 = 0;
    let ambiguousCount = 0;
    let gapCount = 0;
    const seqWithGaps = [];
    const seqUngapped = [];

    for (let i = 0; i < nSites; i++) {
      const off = i * stride;
      const gapPP = probs[off + nStates];

      // Find top-2 states in one pass
      let bestIdx = 0;
      let bestPP = -1;
      let secondIdx = -1;
      let secondPP = -1;
      let entropy = 0;

      for (let s = 0; s < nStates; s++) {
        const p = probs[off + s];
        if (p > 1e-9) {
          entropy -= p * Math.log2(p);
        }
        if (p > bestPP) {
          secondPP = bestPP;
          secondIdx = bestIdx;
          bestPP = p;
          bestIdx = s;
        } else if (p > secondPP) {
          secondPP = p;
          secondIdx = s;
        }
      }

      if (bestPP < 0) bestPP = 0;
      if (secondPP < 0) secondPP = 0;

      const isMissing =
        (bestPP <= PROB_EPS && gapPP <= PROB_EPS) ||
        isStoredUnknownSite(dataset, nodeId, alpha, i);
      const isGap = !isMissing && gapPP > minGapProb + PROB_EPS;
      const effBestPP = isMissing ? 0 : bestPP;
      const effSecondPP = isMissing ? 0 : secondPP;
      const mlState = isMissing ? unknownSymbol : isGap ? gapLabel : states[bestIdx];
      const secondState = !isMissing && secondIdx >= 0 ? states[secondIdx] : "";
      const isAmbiguous = !isMissing && !isGap && effSecondPP + PROB_EPS >= minProb;

      if (isGap) {
        gapCount++;
        seqWithGaps.push(gapLabel);
      } else {
        ungappedPos++;
        nonGapCount++;
        if (!isMissing) {
          ppCount++;
          sumPP += effBestPP;
          if (effBestPP + PROB_EPS >= 0.80) countGe80++;
          if (effBestPP + PROB_EPS >= 0.90) countGe90++;
        }
        if (isAmbiguous) ambiguousCount++;
        seqWithGaps.push(mlState);
        seqUngapped.push(mlState);
      }

      sites[i] = {
        site: i + 1,
        ungappedPos: isGap ? null : ungappedPos,
        mlState,
        bestState: isMissing ? unknownSymbol : states[bestIdx],
        mlPP: effBestPP,
        secondState,
        secondPP: effSecondPP,
        gapPP,
        isGap,
        isMissing,
        isAmbiguous,
        entropy,
        offset: off,
      };
    }

    const summary = {
      nodeId,
      alphabet: alpha,
      nSites,
      ungappedLength: nonGapCount,
      gapCount,
      ambiguousCount,
      meanPP: ppCount > 0 ? sumPP / ppCount : 0,
      fracGe80: ppCount > 0 ? countGe80 / ppCount : 0,
      fracGe90: ppCount > 0 ? countGe90 / ppCount : 0,
      countGe80,
      countGe90,
      seqWithGaps: alpha === "CODON" ? seqWithGaps.join("") : seqWithGaps.join(""),
      seqUngapped: seqUngapped.join(""),
    };

    const result = { mat, sites, summary };
    dataset.cache.set(cacheKey, result);
    return result;
  }

  function getSiteDistribution(analysisResult, site1Based) {
    if (!analysisResult || site1Based < 1 || site1Based > analysisResult.mat.nSites) {
      return [];
    }
    const { states, gapLabel, nStates, probs } = analysisResult.mat;
    const siteObj = analysisResult.sites[site1Based - 1];
    const off = siteObj.offset;
    const dist = [];
    for (let s = 0; s < nStates; s++) {
      const p = probs[off + s];
      if (p > 0.00005) {
        dist.push({ state: states[s], prob: p, isGap: false });
      }
    }
    dist.sort((a, b) => b.prob - a.prob);
    const gapP = probs[off + nStates];
    if (gapP > 0.00005 || dist.length === 0) {
      dist.push({ state: gapLabel, prob: gapP, isGap: true });
    }
    return dist;
  }

  function summarizeAllNodes(dataset, opts) {
    const map = new Map();
    for (const nodeId of dataset.nodeNames) {
      const a = analyzeNode(dataset, nodeId, opts);
      if (a) map.set(nodeId, a.summary);
    }
    return map;
  }

  function getExtantAlignedStates(dataset, tipId, alphabet) {
    const raw = dataset.extantSeqs.get(tipId);
    if (!raw) return null;

    if (dataset.mode === "AA" && alphabet === "AA") {
      return raw.split("");
    }
    if (dataset.mode === "DNA" && alphabet === "DNA") {
      return raw.split("");
    }
    if ((dataset.mode === "DNA" || dataset.mode === "CODON") && alphabet === "CODON") {
      const nCodons = Math.floor(raw.length / 3);
      const out = new Array(nCodons);
      for (let i = 0; i < nCodons; i++) {
        out[i] = raw.slice(i * 3, i * 3 + 3);
      }
      return out;
    }
    if ((dataset.mode === "DNA" || dataset.mode === "CODON") && alphabet === "AA") {
      const nCodons = Math.floor(raw.length / 3);
      const out = new Array(nCodons);
      for (let i = 0; i < nCodons; i++) {
        const cod = raw.slice(i * 3, i * 3 + 3);
        if (cod === "---") out[i] = "-";
        else if (cod.includes("-") || cod.includes("N") || cod.includes("X")) out[i] = "X";
        else out[i] = GeneticCode.translateCodon(cod);
      }
      return out;
    }
    return raw.split("");
  }

  function buildAltAll(dataset, nodeId, { altAllThreshold = 0.20, minProb = 0.20, minGapProb = 0.50, alphabet, includeGaps = false } = {}) {
    const analysis = analyzeNode(dataset, nodeId, { minProb, minGapProb, alphabet });
    if (!analysis) return null;

    const swaps = [];
    const stopCodonSites = [];
    const mlTokens = [];
    const altTokens = [];
    let mlSum = 0;
    let altSum = 0;
    let nonGapCount = 0;

    for (const s of analysis.sites) {
      if (s.isGap) {
        if (includeGaps) {
          mlTokens.push(s.mlState);
          altTokens.push(s.mlState);
        }
        continue;
      }
      nonGapCount++;
      mlTokens.push(s.mlState);
      mlSum += s.mlPP;
      if (s.mlState === "*") stopCodonSites.push(s.site);

      let altState = null;
      let altPP = 0;
      if (s.secondState && s.secondPP + PROB_EPS >= altAllThreshold) {
        if (analysis.summary.alphabet === "AA" && s.secondState === "*") {
          const dist = getSiteDistribution(analysis, s.site);
          const fallback = dist.find((d) => !d.isGap && d.state !== "*" && d.state !== s.mlState);
          if (fallback && fallback.prob + PROB_EPS >= altAllThreshold) {
            altState = fallback.state;
            altPP = fallback.prob;
          }
        } else {
          altState = s.secondState;
          altPP = s.secondPP;
        }
      }

      if (altState) {
        altTokens.push(altState);
        altSum += altPP;
        swaps.push({
          site: s.site,
          ungappedPos: s.ungappedPos,
          mlState: s.mlState,
          mlPP: s.mlPP,
          altState,
          altPP,
        });
      } else {
        altTokens.push(s.mlState);
        altSum += s.mlPP;
      }
    }

    return {
      nodeId,
      alphabet: analysis.summary.alphabet,
      altAllThreshold,
      includeGaps,
      mlSeq: mlTokens.join(""),
      altSeq: altTokens.join(""),
      mlTokens,
      altTokens,
      ungappedLength: nonGapCount,
      mlMeanPP: nonGapCount > 0 ? mlSum / nonGapCount : 0,
      altMeanPP: nonGapCount > 0 ? altSum / nonGapCount : 0,
      swaps,
      stopCodonSites,
    };
  }

  function getSequenceSitesForEntity(dataset, entityId, { minProb = 0.20, minGapProb = 0.50, alphabet } = {}) {
    const alpha = alphabet || getDefaultAlphabet(dataset);
    if (dataset.probs[entityId]) {
      const a = analyzeNode(dataset, entityId, { minProb, minGapProb, alphabet: alpha });
      return {
        id: entityId,
        isExtant: false,
        alphabet: alpha,
        sites: a.sites,
      };
    }
    const extStates = getExtantAlignedStates(dataset, entityId, alpha);
    if (!extStates) return null;
    let uPos = 0;
    const gapTok = alpha === "CODON" ? "---" : "-";
    const sites = extStates.map((st, idx) => {
      const isGap = st === "-" || st === "---";
      if (!isGap) uPos++;
      return {
        site: idx + 1,
        ungappedPos: isGap ? null : uPos,
        mlState: isGap ? gapTok : st,
        mlPP: 1.0,
        secondState: "",
        secondPP: 0,
        gapPP: isGap ? 1.0 : 0.0,
        isGap,
        isAmbiguous: false,
      };
    });
    return {
      id: entityId,
      isExtant: true,
      alphabet: alpha,
      sites,
    };
  }

  function compareNodes(dataset, ancId, descId, { minProb = 0.20, minGapProb = 0.50, alphabet } = {}) {
    const alpha = alphabet || getDefaultAlphabet(dataset);
    const anc = getSequenceSitesForEntity(dataset, ancId, { minProb, minGapProb, alphabet: alpha });
    const desc = getSequenceSitesForEntity(dataset, descId, { minProb, minGapProb, alphabet: alpha });
    if (!anc || !desc) return null;

    const path = Newick.findPathBetween(dataset.tree, ancId, descId);
    const isDirected = !!(path && path.isDirectDescendant);
    const isMissingOrUnknown = (siteObj) => {
      if (!siteObj || siteObj.isMissing) return true;
      if (siteObj.isGap) return false;
      const st = siteObj.mlState || "";
      if (alpha === "AA") return st === "X" || st === "?";
      return /[NX?.\-~!]/.test(st);
    };
    const n = Math.min(anc.sites.length, desc.sites.length);
    const mutations = [];
    let subCount = 0;
    let insCount = 0;
    let delCount = 0;
    let indelCount = 0;
    let nonsynCount = 0;
    let synCount = 0;
    let highConfCount = 0;

    for (let i = 0; i < n; i++) {
      const a = anc.sites[i];
      const d = desc.sites[i];
      if (isMissingOrUnknown(a) || isMissingOrUnknown(d)) continue;
      if (a.mlState === d.mlState) continue;

      let type = "substitution";
      if (a.isGap !== d.isGap) {
        if (!isDirected) {
          type = "indel";
          indelCount++;
        } else if (a.isGap && !d.isGap) {
          type = "insertion";
          insCount++;
        } else {
          type = "deletion";
          delCount++;
        }
      } else {
        subCount++;
      }

      let ancAA = null;
      let descAA = null;
      let synStatus = null;
      if (alpha === "CODON" && type === "substitution") {
        ancAA = GeneticCode.translateCodon(a.mlState);
        descAA = GeneticCode.translateCodon(d.mlState);
        if (ancAA === descAA) {
          synStatus = "synonymous";
          synCount++;
        } else {
          synStatus = "nonsynonymous";
          nonsynCount++;
        }
      }

      const minPP = Math.min(
        a.isGap ? a.gapPP : a.mlPP,
        d.isGap ? d.gapPP : d.mlPP
      );
      if (minPP + PROB_EPS >= 0.80) highConfCount++;

      mutations.push({
        site: i + 1,
        ancPos: a.ungappedPos,
        descPos: d.ungappedPos,
        ancState: a.mlState,
        descState: d.mlState,
        ancPP: a.isGap ? a.gapPP : a.mlPP,
        descPP: d.isGap ? d.gapPP : d.mlPP,
        minPP,
        type,
        ancAA,
        descAA,
        synStatus,
      });
    }

    return {
      ancId,
      descId,
      ancIsExtant: anc.isExtant,
      descIsExtant: desc.isExtant,
      isDirected,
      alphabet: alpha,
      path,
      mutations,
      counts: {
        total: mutations.length,
        substitutions: subCount,
        insertions: insCount,
        deletions: delCount,
        indels: insCount + delCount + indelCount,
        nonsynonymous: nonsynCount,
        synonymous: synCount,
        highConf: highConfCount,
      },
    };
  }

  function mapSiteAcrossTree(dataset, site1Based, { minProb = 0.20, minGapProb = 0.50, alphabet } = {}) {
    if (!dataset || !dataset.tree) return null;
    const alpha = alphabet || getDefaultAlphabet(dataset);
    const nodeStates = new Map();

    // Internal ancestral nodes
    for (const nodeId of dataset.nodeNames) {
      const a = analyzeNode(dataset, nodeId, { minProb, minGapProb, alphabet: alpha });
      if (!a || site1Based < 1 || site1Based > a.sites.length) continue;
      const s = a.sites[site1Based - 1];
      nodeStates.set(nodeId, {
        id: nodeId,
        state: s.mlState,
        prob: s.isGap ? s.gapPP : s.mlPP,
        isGap: s.isGap,
        isAmbiguous: s.isAmbiguous,
        isExtant: false,
      });
    }

    // Extant tip sequences
    for (const leaf of dataset.tree.leaves) {
      const extStates = getExtantAlignedStates(dataset, leaf.id, alpha);
      if (!extStates || site1Based < 1 || site1Based > extStates.length) continue;
      const st = extStates[site1Based - 1];
      const isGap = st === "-" || st === "---";
      nodeStates.set(leaf.id, {
        id: leaf.id,
        state: st,
        prob: 1.0,
        isGap,
        isAmbiguous: false,
        isExtant: true,
      });
    }

    // Evolutionary transitions along branches
    const mutations = new Map();
    for (const node of dataset.tree.nodes) {
      if (!node.parent) continue;
      const pInfo = nodeStates.get(node.parent.id);
      const cInfo = nodeStates.get(node.id);
      if (!pInfo || !cInfo || pInfo.state === cInfo.state) continue;
      const isIndel = pInfo.isGap || cInfo.isGap;
      let synStatus = null;
      if (alpha === "CODON" && !isIndel) {
        synStatus =
          GeneticCode.translateCodon(pInfo.state) === GeneticCode.translateCodon(cInfo.state)
            ? "synonymous"
            : "nonsynonymous";
      }
      mutations.set(node.id, {
        parentId: node.parent.id,
        childId: node.id,
        fromState: pInfo.state,
        toState: cInfo.state,
        fromProb: pInfo.prob,
        toProb: cInfo.prob,
        isIndel,
        synStatus,
        label: `${pInfo.state}→${cInfo.state}`,
      });
    }

    // Tally unique states for legend
    const counts = new Map();
    for (const info of nodeStates.values()) {
      counts.set(info.state, (counts.get(info.state) || 0) + 1);
    }
    const uniqueStates = Array.from(counts.entries())
      .map(([st, count]) => {
        const isGap = st === "-" || st === "---";
        return {
          state: st,
          count,
          isGap,
          color: isGap ? "#94a3b8" : GeneticCode.getResidueColor(st, alpha),
        };
      })
      .sort((a, b) => b.count - a.count);

    return {
      site: site1Based,
      alphabet: alpha,
      nodeStates,
      mutations,
      uniqueStates,
      mutationCount: mutations.size,
    };
  }

  function buildRefNumbering(dataset, refSeqId, alphabet) {
    if (!dataset || !refSeqId) return null;
    const alpha = alphabet || getDefaultAlphabet(dataset);
    const cacheKey = `ref:${refSeqId}:${alpha}`;
    if (dataset.cache.has(cacheKey)) {
      return dataset.cache.get(cacheKey);
    }

    let states = null;
    if (dataset.extantSeqs.has(refSeqId)) {
      states = getExtantAlignedStates(dataset, refSeqId, alpha);
    } else if (dataset.probs[refSeqId]) {
      const a = analyzeNode(dataset, refSeqId, { alphabet: alpha });
      if (a) states = a.sites.map((s) => s.mlState);
    }
    if (!states) return null;

    let pos = 0;
    const map = states.map((st) => {
      const isGap = !st || st === "-" || st === "---";
      if (!isGap) pos++;
      return {
        refPos: isGap ? null : pos,
        refState: st || "-",
        isGap,
      };
    });
    dataset.cache.set(cacheKey, map);
    return map;
  }

  const api = {
    AA_TRANSLATION_STATES,
    getAvailableAlphabets,
    getDefaultAlphabet,
    getNodeProbMatrix,
    analyzeNode,
    getSiteDistribution,
    summarizeAllNodes,
    getExtantAlignedStates,
    buildAltAll,
    getSequenceSitesForEntity,
    compareNodes,
    mapSiteAcrossTree,
    buildRefNumbering,
  };

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.Analysis = api;
  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
