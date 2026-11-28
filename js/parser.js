/* Client-side parser for ancseq output directories, zip archives, and standalone payloads */
(function (root) {
  "use strict";

  const isNode = typeof module !== "undefined" && module.exports;
  const GeneticCode = isNode
    ? require("./genetic_code.js")
    : root.AncseqViewer.GeneticCode;
  const Newick = isNode
    ? require("./newick.js")
    : root.AncseqViewer.Newick;

  function getFflate() {
    if (root.fflate) return root.fflate;
    if (isNode) {
      return require("../vendor/fflate.min.js");
    }
    throw new Error("fflate library is not loaded.");
  }

  function decodeUtf8(bytes) {
    if (typeof bytes === "string") return bytes;
    const dec = new TextDecoder("utf-8");
    return dec.decode(bytes);
  }

  function isGzipBytes(bytes) {
    return bytes && bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b;
  }

  function parseFastaEntries(text) {
    const entries = [];
    let curHeader = null;
    let chunks = [];
    const lines = text.split(/\r?\n/);
    for (let i = 0; i < lines.length; i++) {
      const line = lines[i].trim();
      if (!line) continue;
      if (line.startsWith(">")) {
        if (curHeader !== null) {
          entries.push({
            header: curHeader,
            firstWord: curHeader.split(/\s+/)[0],
            seq: chunks.join("").toUpperCase(),
          });
        }
        curHeader = line.slice(1).trim();
        chunks = [];
      } else {
        chunks.push(line);
      }
    }
    if (curHeader !== null) {
      entries.push({
        header: curHeader,
        firstWord: curHeader.split(/\s+/)[0],
        seq: chunks.join("").toUpperCase(),
      });
    }
    return entries;
  }

  function parseFasta(text) {
    const seqs = new Map();
    for (const e of parseFastaEntries(text)) {
      seqs.set(e.firstWord, e.seq);
    }
    return seqs;
  }

  function parseRunInfo(text) {
    const info = {
      ancseqVersion: null,
      iqtreeVersion: null,
      started: null,
      command: null,
      cliOptions: {},
    };
    if (!text) return info;
    for (const rawLine of text.split(/\r?\n/)) {
      const line = rawLine.trim();
      if (!line) continue;
      if (line.startsWith("ancseq version ")) {
        info.ancseqVersion = line.replace("ancseq version ", "").trim();
      } else if (line.toLowerCase().includes("iq-tree")) {
        info.iqtreeVersion = line;
      } else if (line.startsWith("Started:")) {
        info.started = line.replace("Started:", "").trim();
      } else if (line.startsWith("Command:")) {
        info.command = line.replace("Command:", "").trim();
      }
    }
    if (info.command) {
      const rawToks = info.command.match(/(?:[^\s"']+|"[^"]*"|'[^']*')+/g) || [];
      const toks = rawToks.map((t) => t.replace(/^['"]|['"]$/g, ""));
      for (let i = 0; i < toks.length; i++) {
        const tk = toks[i];
        let flag = tk;
        let val = null;
        const eqIdx = tk.indexOf("=");
        if (tk.startsWith("--") && eqIdx > 2) {
          flag = tk.slice(0, eqIdx);
          val = tk.slice(eqIdx + 1);
        } else if (i + 1 < toks.length && !toks[i + 1].startsWith("-")) {
          val = toks[i + 1];
        }
        if ((flag === "-m" || flag === "--mode") && val) {
          info.cliOptions.mode = val.toUpperCase();
        } else if (flag === "--outgroup" && val !== null) {
          info.cliOptions.outgroup = val;
        } else if (flag === "--min-prob" && val !== null) {
          const v = parseFloat(val);
          if (Number.isFinite(v)) info.cliOptions.minProb = v;
        } else if (flag === "--min-gap-prob" && val !== null) {
          const v = parseFloat(val);
          if (Number.isFinite(v)) info.cliOptions.minGapProb = v;
        } else if (flag === "--max-report" && val !== null) {
          const v = parseInt(val, 10);
          if (Number.isFinite(v)) info.cliOptions.maxReport = v;
        } else if (flag === "--model" && val !== null) {
          info.cliOptions.model = val;
        } else if (flag === "--fast") {
          info.cliOptions.fast = true;
        } else if (flag === "--asr-only") {
          info.cliOptions.asrOnly = true;
        } else if (flag === "--stop-codon-prob") {
          info.cliOptions.stopCodonProb = true;
        }
      }
    }
    return info;
  }

  function parseIqtreeLog(text) {
    if (!text) return {};
    const meta = {};
    const mBest = text.match(/Best-fit model:\s*([^\s]+)/);
    if (mBest) meta.bestModel = mBest[1];
    const mModel = text.match(/Model of substitution:\s*([^\s]+)/);
    if (!meta.bestModel && mModel) meta.bestModel = mModel[1];
    const mBoot = text.match(/Generating (\d+) samples for ultrafast bootstrap/);
    if (mBoot) meta.bootstrapReplicates = parseInt(mBoot[1], 10);
    return meta;
  }

  function detectModeFromStates(states) {
    const set = new Set(states);
    if (states.length === 4 && set.has("A") && set.has("C") && set.has("G") && set.has("T")) {
      return "DNA";
    }
    if (states.length >= 60 && states[0].length === 3) {
      return "CODON";
    }
    if (states.length >= 20 && states[0].length === 1) {
      return "AA";
    }
    return "AA";
  }

  function parseFullProbTsv(text) {
    const lines = text.split(/\r?\n/);
    let headerCols = null;
    let states = null;
    let gapLabel = "-";
    let nStates = 0;

    // First pass: find header, node list, and max site per node
    const nodeSiteCounts = new Map();
    let headerIdx = -1;
    for (let i = 0; i < lines.length; i++) {
      const line = lines[i];
      if (!line || line.startsWith("#")) continue;
      if (line.startsWith("Node\tSite\t")) {
        headerCols = line.split("\t");
        gapLabel = headerCols[headerCols.length - 1];
        states = headerCols.slice(3, headerCols.length - 1);
        nStates = states.length;
        headerIdx = i;
        break;
      }
    }
    if (!headerCols || nStates === 0) {
      throw new Error("Invalid ancseq probability TSV: missing 'Node\\tSite' header.");
    }

    for (let i = headerIdx + 1; i < lines.length; i++) {
      const line = lines[i];
      if (!line) continue;
      const t1 = line.indexOf("\t");
      if (t1 < 0) continue;
      const t2 = line.indexOf("\t", t1 + 1);
      if (t2 < 0) continue;
      const node = line.slice(0, t1);
      const site = parseInt(line.slice(t1 + 1, t2), 10);
      if (!Number.isFinite(site) || site < 1) continue;
      const prev = nodeSiteCounts.get(node) || 0;
      if (site > prev) nodeSiteCounts.set(node, site);
    }

    let nSites = 0;
    for (const c of nodeSiteCounts.values()) {
      if (c > nSites) nSites = c;
    }
    if (nSites === 0 || nodeSiteCounts.size === 0) {
      throw new Error("Probability TSV contains no site rows.");
    }

    const stride = nStates + 1; // states + gap prob at index nStates
    const probs = {};
    const mlStates = {};
    const nodeNames = Array.from(nodeSiteCounts.keys());
    for (const node of nodeNames) {
      probs[node] = new Float64Array(nSites * stride);
      mlStates[node] = new Array(nSites).fill(gapLabel);
    }

    // Second pass: populate typed arrays
    for (let i = headerIdx + 1; i < lines.length; i++) {
      const line = lines[i];
      if (!line) continue;
      const cols = line.split("\t");
      if (cols.length < 3 + stride) continue;
      const node = cols[0];
      const site = parseInt(cols[1], 10);
      if (!Number.isFinite(site) || site < 1 || site > nSites) continue;
      const arr = probs[node];
      if (!arr) continue;
      mlStates[node][site - 1] = cols[2];
      const offset = (site - 1) * stride;
      for (let s = 0; s < stride; s++) {
        const val = parseFloat(cols[3 + s]);
        arr[offset + s] = Number.isFinite(val) ? val : 0;
      }
    }

    return {
      states,
      gapLabel,
      nStates,
      nSites,
      stride,
      probs,
      mlStates,
      nodeNames,
      isSparseFromSort: false,
    };
  }

  function parseSortTsvFallback(text, hintMode) {
    // Fallback when user only uploads ancestral_state_result.sort.tsv
    const lines = text.split(/\r?\n/).filter((l) => l.length > 0);
    if (!lines.length) throw new Error("Empty sort.tsv file.");

    const firstCols = lines[0].split("\t");
    const nDataCols = firstCols.length - 2;
    const isCodonToken = (tok) => {
      const t = (tok || "").trim();
      return t.length === 3 || t === "---";
    };
    const isCodonLike =
      nDataCols % 4 === 0 &&
      nDataCols >= 8 &&
      (hintMode === "CODON" || lines.slice(0, 20).some((l) => isCodonToken(l.split("\t")[2])));
    const isDnaLike =
      !isCodonLike &&
      (hintMode === "DNA" ||
        lines.slice(0, 20).every((l) => {
          const t = (l.split("\t")[2] || "").trim().toUpperCase();
          return !t || t === "-" || t === "A" || t === "C" || t === "G" || t === "T";
        }));
    const k = isCodonLike ? nDataCols / 4 : nDataCols / 2;
    if (!Number.isInteger(k) || k < 1) {
      throw new Error("Unrecognized column structure in ancestral_state_result.sort.tsv.");
    }

    const states = isCodonLike
      ? GeneticCode.CODONS
      : isDnaLike
        ? GeneticCode.NUCLEOTIDES
        : GeneticCode.AMINO_ACIDS;
    const stateIndex = new Map(states.map((s, idx) => [s, idx]));
    const nStates = states.length;
    const stride = nStates + 1;
    const gapLabel = isCodonLike ? "---" : "-";

    const nodeMaxSite = new Map();
    for (const line of lines) {
      const cols = line.split("\t");
      const node = cols[0];
      const site = parseInt(cols[1], 10);
      if (!Number.isFinite(site)) continue;
      const prev = nodeMaxSite.get(node) || 0;
      if (site > prev) nodeMaxSite.set(node, site);
    }

    let nSites = 0;
    for (const c of nodeMaxSite.values()) if (c > nSites) nSites = c;

    const probs = {};
    const mlStates = {};
    const nodeNames = Array.from(nodeMaxSite.keys());
    for (const node of nodeNames) {
      probs[node] = new Float64Array(nSites * stride);
      mlStates[node] = new Array(nSites).fill(gapLabel);
    }

    for (const line of lines) {
      const cols = line.split("\t");
      const node = cols[0];
      const site = parseInt(cols[1], 10);
      if (!Number.isFinite(site) || site < 1 || site > nSites) continue;
      const arr = probs[node];
      const offset = (site - 1) * stride;
      const stateBlock = cols.slice(2, 2 + k);
      const probBlock = cols.slice(2 + k, 2 + 2 * k);

      mlStates[node][site - 1] = stateBlock[0] || gapLabel;
      for (let j = 0; j < k; j++) {
        const st = (stateBlock[j] || "").trim();
        const pr = parseFloat(probBlock[j]);
        if (!st || !Number.isFinite(pr)) continue;
        if (st === "-" || st === "---") {
          arr[offset + nStates] = pr;
        } else if (stateIndex.has(st)) {
          arr[offset + stateIndex.get(st)] = pr;
        }
      }
    }

    return {
      states,
      gapLabel,
      nStates,
      nSites,
      stride,
      probs,
      mlStates,
      nodeNames,
      modeOverride: isCodonLike ? "CODON" : isDnaLike ? "DNA" : "AA",
      isSparseFromSort: true,
    };
  }

  function classifyFileMap(rawFiles) {
    // rawFiles: Map<path, Uint8Array|string>
    const entries = [];
    for (const [rawPath, content] of rawFiles.entries()) {
      const norm = rawPath.replace(/\\/g, "/").replace(/^\.\//, "");
      const base = norm.split("/").pop();
      if (!base || base.startsWith(".") || norm.includes("__MACOSX/")) continue;
      entries.push({ path: norm, base, content });
    }

    const findBy = (pred) => entries.find(pred) || null;
    const findAllBy = (pred) => entries.filter(pred);

    const asrTreeFile =
      findBy((e) => e.base === "ancestral_state_result.treefile") ||
      findBy((e) => e.path.includes("30_result/") && e.base.endsWith(".treefile"));

    const fullTsvGz =
      findBy((e) => e.base === "ancestral_state_result.tsv.gz") ||
      findBy((e) => e.base === "ancestral_state_result.tsv");

    const codonTsvGz =
      findBy((e) => e.base === "ancestral_state_result.codon_prob.tsv.gz") ||
      findBy((e) => e.base === "ancestral_state_result.codon_prob.tsv");

    const sortTsv = findBy((e) => e.base === "ancestral_state_result.sort.tsv");
    const ancFastaWithGap = findBy((e) => e.base === "ancestral_state_result_with_gap.fasta");
    const ancFasta = findBy((e) => e.base === "ancestral_state_result.fasta");
    const runInfoFile = findBy((e) => e.base === "run_info.txt");

    const tree00File =
      findBy((e) => e.path.includes("00_tree/") && e.base.endsWith(".treefile")) ||
      findAllBy((e) => e.base.endsWith(".treefile") && e !== asrTreeFile && !e.path.includes("10_asr/") && !e.path.includes("20_indels/"))[0] ||
      null;

    const log00File =
      findBy((e) => e.path.includes("00_tree/") && e.base.endsWith(".log")) ||
      findAllBy((e) => e.base.endsWith(".log") && !e.path.includes("10_asr/") && !e.path.includes("20_indels/"))[0] ||
      null;

    const fastaExts = /\.(fa|fasta|fna|faa|fas|aln|fst|fsa|fnn|seq)$/i;
    const nonFastaExts = /\.(treefile|log|iqtree|bionj|mldist|gz|nex|contree|ufboot|out|err|phy|binary|ckp|splits|model|html|tsv)$/i;
    const looksLikeFastaHeader = (entry) => {
      try {
        const txt = decodeUtf8(
          entry.content instanceof Uint8Array ? entry.content.subarray(0, 64) : entry.content
        );
        return txt.trimStart().startsWith(">");
      } catch (_e) {
        return false;
      }
    };
    const extantFastaFile =
      findBy((e) => e.path.includes("00_tree/") && fastaExts.test(e.base) && !e.base.endsWith(".binary")) ||
      findBy((e) => e.path.includes("00_tree/") && !nonFastaExts.test(e.base) && looksLikeFastaHeader(e)) ||
      findAllBy(
        (e) =>
          fastaExts.test(e.base) &&
          e !== ancFastaWithGap &&
          e !== ancFasta &&
          !e.path.includes("10_asr/") &&
          !e.path.includes("30_result/")
      )[0] ||
      null;

    return {
      asrTreeFile,
      fullTsvGz,
      codonTsvGz,
      sortTsv,
      ancFastaWithGap,
      ancFasta,
      runInfoFile,
      tree00File,
      log00File,
      extantFastaFile,
    };
  }

  function readMaybeGzipText(entry) {
    if (!entry) return null;
    if (typeof entry.content === "string") return entry.content;
    const bytes = entry.content instanceof Uint8Array ? entry.content : new Uint8Array(entry.content);
    if (entry.base.endsWith(".gz") || isGzipBytes(bytes)) {
      const fflate = getFflate();
      return decodeUtf8(fflate.gunzipSync(bytes));
    }
    return decodeUtf8(bytes);
  }

  function uint8ToBase64(bytes) {
    if (isNode) {
      return Buffer.from(bytes).toString("base64");
    }
    let bin = "";
    const chunk = 0x8000;
    for (let i = 0; i < bytes.length; i += chunk) {
      bin += String.fromCharCode.apply(null, bytes.subarray(i, i + chunk));
    }
    return btoa(bin);
  }

  function base64ToUint8(b64) {
    if (isNode) {
      return new Uint8Array(Buffer.from(b64, "base64"));
    }
    const bin = atob(b64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) {
      bytes[i] = bin.charCodeAt(i);
    }
    return bytes;
  }

  function buildDatasetFromParsed({
    name,
    asrTreeText,
    bootTreeText,
    runInfoText,
    logText,
    extantFastaText,
    ancFastaText,
    probData,
    codonProbData,
    detectedFiles,
    rawMode,
  }) {
    const runInfo = parseRunInfo(runInfoText);
    const logMeta = parseIqtreeLog(logText);
    const asrTree = Newick.parseNewick(asrTreeText);
    let bootTree = null;
    let bootstrapMatched = 0;
    if (bootTreeText) {
      try {
        bootTree = Newick.parseNewick(bootTreeText);
        bootstrapMatched = Newick.mapBootstrapSupport(asrTree, bootTree);
      } catch (_err) {
        bootTree = null;
      }
    }

    let mode = rawMode || runInfo.cliOptions.mode || probData.modeOverride || detectModeFromStates(probData.states);
    if (probData.isSparseFromSort && probData.modeOverride) {
      mode = probData.modeOverride;
    }
    if (probData.states && probData.states.length > 0) {
      const slen = probData.states[0].length;
      if (mode === "DNA" && slen !== 1) {
        throw new Error(`Dataset mode mismatch: mode is DNA but states look like ${slen}-character tokens.`);
      }
      if (mode === "CODON" && slen !== 3) {
        throw new Error(`Dataset mode mismatch: mode is CODON but states have length ${slen}.`);
      }
      if (mode === "AA" && slen !== 1) {
        throw new Error(`Dataset mode mismatch: mode is AA but states look like ${slen}-character tokens.`);
      }
    }

    const extantSeqs = new Map();
    if (extantFastaText) {
      const entries = parseFastaEntries(extantFastaText);
      const normKey = (s) => String(s || "").replace(/[^A-Za-z0-9_.-]/g, "_");
      const firstWordCounts = new Map();
      for (const e of entries) {
        firstWordCounts.set(e.firstWord, (firstWordCounts.get(e.firstWord) || 0) + 1);
      }
      const byFullSanitized = new Map();
      const byFirstSanitized = new Map();
      for (const e of entries) {
        const sanitizedFull = normKey(e.header);
        if (!byFullSanitized.has(sanitizedFull)) byFullSanitized.set(sanitizedFull, e.seq);
        if (firstWordCounts.get(e.firstWord) === 1) {
          extantSeqs.set(e.firstWord, e.seq);
          const sf = normKey(e.firstWord);
          if (!byFirstSanitized.has(sf)) byFirstSanitized.set(sf, e.seq);
        } else {
          // Duplicate first-word headers (e.g. ">Mgk1 isolate A" & ">Mgk1 isolate B") — keep distinct sanitized keys
          extantSeqs.set(sanitizedFull, e.seq);
        }
      }
      for (const leaf of asrTree.leaves) {
        if (!extantSeqs.has(leaf.id)) {
          const nk = normKey(leaf.id);
          const matched = byFullSanitized.get(nk) ?? byFirstSanitized.get(nk);
          if (matched !== undefined) extantSeqs.set(leaf.id, matched);
        }
      }
    }
    const missingExtantCount =
      extantSeqs.size > 0
        ? asrTree.leaves.filter((l) => !extantSeqs.has(l.id)).length
        : 0;
    const ancFastaSeqs = ancFastaText ? parseFasta(ancFastaText) : new Map();

    // Verify if root/node IDs match probData
    const nodeNames = probData.nodeNames.filter((n) => asrTree.byId.has(n));
    const orderedNodes = Newick.getDisplayOrder(asrTree).internals.map((n) => n.id);
    const finalNodeNames = orderedNodes.filter((n) => probData.probs[n]);
    for (const n of nodeNames) {
      if (!finalNodeNames.includes(n)) finalNodeNames.push(n);
    }

    const canViewCodon =
      mode === "CODON" ||
      (mode === "DNA" && probData.nSites >= 3 && probData.nSites % 3 === 0);

    const dataset = {
      name: name || "ancseq_run",
      mode,
      canViewCodon,
      isSparseFromSort: !!probData.isSparseFromSort,
      tree: asrTree,
      asrTreeText,
      bootTreeText: bootTreeText || null,
      bootstrapMatched,
      missingExtantCount,
      runInfo,
      logMeta,
      extantSeqs,
      ancFastaSeqs,
      states: probData.states,
      gapLabel: probData.gapLabel,
      nStates: probData.nStates,
      nSites: probData.nSites,
      stride: probData.stride,
      probs: probData.probs,
      mlStates: probData.mlStates,
      codonProbData: codonProbData || null,
      nodeNames: finalNodeNames,
      detectedFiles: detectedFiles || {},
      cache: new Map(), // analysis cache
    };

    return dataset;
  }

  function parseFileMap(rawFiles, datasetName) {
    const files = classifyFileMap(rawFiles);
    if (!files.asrTreeFile) {
      throw new Error("Could not find 'ancestral_state_result.treefile' in the uploaded files.");
    }
    if (!files.fullTsvGz && !files.codonTsvGz && !files.sortTsv) {
      throw new Error(
        "Could not find posterior probability table ('ancestral_state_result.tsv.gz', '.codon_prob.tsv.gz', or '.sort.tsv')."
      );
    }

    const asrTreeText = readMaybeGzipText(files.asrTreeFile);
    const bootTreeText = readMaybeGzipText(files.tree00File);
    const runInfoText = readMaybeGzipText(files.runInfoFile);
    const logText = readMaybeGzipText(files.log00File);
    const extantFastaText = readMaybeGzipText(files.extantFastaFile);
    const ancFastaText = readMaybeGzipText(files.ancFastaWithGap);

    const runInfo = parseRunInfo(runInfoText);
    let probData = null;
    let codonProbData = null;
    let rawMode = runInfo.cliOptions.mode || null;

    if (files.fullTsvGz) {
      probData = parseFullProbTsv(readMaybeGzipText(files.fullTsvGz));
      if (!rawMode) rawMode = detectModeFromStates(probData.states);
    } else if (files.codonTsvGz) {
      probData = parseFullProbTsv(readMaybeGzipText(files.codonTsvGz));
      rawMode = "CODON";
    } else if (files.sortTsv) {
      probData = parseSortTsvFallback(readMaybeGzipText(files.sortTsv), rawMode);
      rawMode = probData.modeOverride;
    }

    if (files.codonTsvGz && files.fullTsvGz && rawMode === "DNA") {
      try {
        codonProbData = parseFullProbTsv(readMaybeGzipText(files.codonTsvGz));
      } catch (_e) {
        codonProbData = null;
      }
    }

    // Derive nice dataset name
    let finalName = datasetName;
    if (!finalName && files.extantFastaFile) {
      finalName = files.extantFastaFile.base.replace(/\.(fa|fasta|fna|faa|fas)$/i, "");
    }
    if (!finalName) {
      const p = files.asrTreeFile.path.split("/");
      finalName = p.length >= 3 ? p[p.length - 3] : "ancseq_run";
    }

    return buildDatasetFromParsed({
      name: finalName,
      asrTreeText,
      bootTreeText,
      runInfoText,
      logText,
      extantFastaText,
      ancFastaText,
      probData,
      codonProbData,
      rawMode,
      detectedFiles: {
        tree: !!files.asrTreeFile,
        probs: !!(files.fullTsvGz || files.codonTsvGz),
        sortOnly: !files.fullTsvGz && !files.codonTsvGz && !!files.sortTsv,
        bootstrapTree: !!files.tree00File,
        extantFasta: !!files.extantFastaFile,
        runInfo: !!files.runInfoFile,
        iqtreeLog: !!files.log00File,
        codonProbs: !!files.codonTsvGz,
      },
    });
  }

  function parseZipBuffer(buffer, nameHint) {
    const fflate = getFflate();
    const u8 = buffer instanceof Uint8Array ? buffer : new Uint8Array(buffer);
    const unzipped = fflate.unzipSync(u8);
    const map = new Map();
    for (const [k, v] of Object.entries(unzipped)) {
      if (v && v.length > 0) {
        map.set(k, v);
      }
    }
    const cleanHint = nameHint ? nameHint.replace(/\.zip$/i, "") : "";
    return parseFileMap(map, cleanHint);
  }

  function toSerializable(dataset) {
    const probsEncoded = {};
    for (const [nodeId, arr] of Object.entries(dataset.probs)) {
      const bytes = new Uint8Array(arr.buffer, arr.byteOffset, arr.byteLength);
      probsEncoded[nodeId] = uint8ToBase64(bytes);
    }
    const extantObj = {};
    for (const [k, v] of dataset.extantSeqs.entries()) {
      extantObj[k] = v;
    }
    return {
      format: "ancseq-viewer-bundle-v1",
      name: dataset.name,
      mode: dataset.mode,
      isSparseFromSort: dataset.isSparseFromSort,
      asrTreeText: dataset.asrTreeText,
      bootTreeText: dataset.bootTreeText,
      runInfo: dataset.runInfo,
      logMeta: dataset.logMeta,
      extantSeqs: extantObj,
      states: dataset.states,
      gapLabel: dataset.gapLabel,
      nStates: dataset.nStates,
      nSites: dataset.nSites,
      stride: dataset.stride,
      nodeNames: dataset.nodeNames,
      mlStates: dataset.mlStates,
      probsEncoded,
      detectedFiles: dataset.detectedFiles,
    };
  }

  function fromSerializable(bundle) {
    if (!bundle || bundle.format !== "ancseq-viewer-bundle-v1") {
      throw new Error("Unsupported standalone bundle format.");
    }
    const probs = {};
    const expectedElems = bundle.nSites * bundle.stride;
    for (const [nodeId, b64] of Object.entries(bundle.probsEncoded)) {
      const bytes = base64ToUint8(b64);
      const bpe = expectedElems > 0 ? Math.round(bytes.byteLength / expectedElems) : 8;
      if (bpe === 4) {
        const f32 = new Float32Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 4);
        probs[nodeId] = Float64Array.from(f32);
      } else {
        probs[nodeId] = new Float64Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 8);
      }
    }
    const asrTree = Newick.parseNewick(bundle.asrTreeText);
    let bootstrapMatched = 0;
    if (bundle.bootTreeText) {
      try {
        const bootTree = Newick.parseNewick(bundle.bootTreeText);
        bootstrapMatched = Newick.mapBootstrapSupport(asrTree, bootTree);
      } catch (_e) {}
    }
    const extantSeqs = new Map(Object.entries(bundle.extantSeqs || {}));
    const canViewCodon =
      bundle.mode === "CODON" ||
      (bundle.mode === "DNA" && bundle.nSites >= 3 && bundle.nSites % 3 === 0);

    return {
      name: bundle.name,
      mode: bundle.mode,
      canViewCodon,
      isSparseFromSort: !!bundle.isSparseFromSort,
      tree: asrTree,
      asrTreeText: bundle.asrTreeText,
      bootTreeText: bundle.bootTreeText,
      bootstrapMatched,
      missingExtantCount:
        extantSeqs.size > 0
          ? asrTree.leaves.filter((l) => !extantSeqs.has(l.id)).length
          : 0,
      runInfo: bundle.runInfo || { cliOptions: {} },
      logMeta: bundle.logMeta || {},
      extantSeqs,
      ancFastaSeqs: new Map(),
      states: bundle.states,
      gapLabel: bundle.gapLabel,
      nStates: bundle.nStates,
      nSites: bundle.nSites,
      stride: bundle.stride,
      probs,
      mlStates: bundle.mlStates,
      codonProbData: null,
      nodeNames: bundle.nodeNames,
      detectedFiles: bundle.detectedFiles || {},
      cache: new Map(),
    };
  }

  const api = {
    parseFasta,
    parseRunInfo,
    parseIqtreeLog,
    parseFullProbTsv,
    parseSortTsvFallback,
    parseFileMap,
    parseZipBuffer,
    toSerializable,
    fromSerializable,
    uint8ToBase64,
    base64ToUint8,
  };

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.Parser = api;
  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
