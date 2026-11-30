/* Main application controller for ancseq-viewer */
(function (root) {
  "use strict";

  const Parser = root.AncseqViewer.Parser;
  const Analysis = root.AncseqViewer.Analysis;
  const TreeView = root.AncseqViewer.TreeView;
  const SiteView = root.AncseqViewer.SiteView;
  const CompareView = root.AncseqViewer.CompareView;
  const SequenceView = root.AncseqViewer.SequenceView;
  const MsaView = root.AncseqViewer.MsaView;
  const StructureView = root.AncseqViewer.StructureView;
  const Exporter = root.AncseqViewer.Exporter;

  const state = {
    dataset: null,
    selectedNodeId: null,
    selectedSite: 1,
    refSeqId: "",
    compareAncId: null,
    compareDescId: null,
    comparePickStep: 0,
    alphabet: "AA",
    minProb: 0.20,
    minGapProb: 0.50,
    altAllThreshold: 0.20,
    includeGaps: false,
    mapSiteOnTree: false,
    treeMode: "phylogram",
    treeLadderize: "up",
    treeBootMode: "all",
    treeLabelMode: "smart",
    treeColorByPP: true,
    activeTab: "sites", // 'sites' | 'compare' | 'sequences' | 'msa' | 'structure'
    treeView: null,
    siteView: null,
    compareView: null,
    sequenceView: null,
    msaView: null,
    structureView: null,
  };

  function $(id) {
    return document.getElementById(id);
  }

  function esc(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function showToast(msg, isError = false) {
    const toast = $("toast");
    if (!toast) return;
    toast.textContent = msg;
    toast.classList.toggle("is-error", !!isError);
    toast.hidden = false;
    clearTimeout(showToast._timer);
    showToast._timer = setTimeout(() => {
      toast.hidden = true;
    }, 3200);
  }

  function setLoaderStatus(msg, isError = false) {
    const el = $("loader-status");
    if (!el) return;
    el.textContent = msg || "";
    el.classList.toggle("is-error", !!isError);
    el.hidden = !msg;
  }

  async function collectDroppedFiles(dataTransfer) {
    const rawMap = new Map();

    async function readEntry(entry, prefix) {
      if (entry.isFile) {
        await new Promise((resolve, reject) => {
          entry.file((file) => {
            const reader = new FileReader();
            reader.onload = () => {
              rawMap.set(prefix + file.name, new Uint8Array(reader.result));
              resolve();
            };
            reader.onerror = () => reject(reader.error);
            reader.readAsArrayBuffer(file);
          }, reject);
        });
      } else if (entry.isDirectory) {
        const dirReader = entry.createReader();
        const allEntries = [];
        while (true) {
          const batch = await new Promise((resolve, reject) => {
            dirReader.readEntries(resolve, reject);
          });
          if (!batch.length) break;
          allEntries.push(...batch);
        }
        for (const child of allEntries) {
          await readEntry(child, `${prefix}${entry.name}/`);
        }
      }
    }

    const items = dataTransfer.items ? Array.from(dataTransfer.items) : [];
    const entries = items
      .map((it) => (typeof it.webkitGetAsEntry === "function" ? it.webkitGetAsEntry() : null))
      .filter(Boolean);

    if (entries.length === 1 && entries[0].isFile && entries[0].name.toLowerCase().endsWith(".zip")) {
      const file = dataTransfer.files[0];
      const buf = await file.arrayBuffer();
      return Parser.parseZipBuffer(buf, file.name);
    }

    if (entries.length > 0) {
      for (const entry of entries) {
        await readEntry(entry, "");
      }
      if (rawMap.size === 1) {
        const [[onlyPath, bytes]] = Array.from(rawMap.entries());
        if (onlyPath.toLowerCase().endsWith(".zip")) {
          return Parser.parseZipBuffer(bytes, onlyPath);
        }
      }
      return Parser.parseFileMap(rawMap);
    }

    const files = Array.from(dataTransfer.files || []);
    return handleFileList(files);
  }

  async function handleFileList(fileList) {
    const files = Array.from(fileList || []);
    if (!files.length) return null;
    if (files.length === 1 && files[0].name.toLowerCase().endsWith(".zip")) {
      const buf = await files[0].arrayBuffer();
      return Parser.parseZipBuffer(buf, files[0].name);
    }
    const rawMap = new Map();
    for (const f of files) {
      const rel = f.webkitRelativePath || f.name;
      const buf = await f.arrayBuffer();
      rawMap.set(rel, new Uint8Array(buf));
    }
    return Parser.parseFileMap(rawMap);
  }

  async function loadDemo(url, label, demoStructure = null) {
    try {
      setLoaderStatus(`Loading ${label}…`);
      const resp = await fetch(url);
      if (!resp.ok) throw new Error(`HTTP ${resp.status} while fetching ${url}`);
      const buf = await resp.arrayBuffer();
      const ds = Parser.parseZipBuffer(buf, label);
      activateDataset(ds);
      if (demoStructure && state.structureView) {
        try {
          const sResp = await fetch(demoStructure.url);
          if (sResp.ok) {
            const pdbText = await sResp.text();
            state.structureView.loadStructureText(pdbText, demoStructure.name, demoStructure.format || "pdb");
            renderAllViews();
          }
        } catch (sErr) {
          console.warn("Could not preload demo structure:", sErr);
        }
      }
      setLoaderStatus("");
      showToast(`Loaded ${label}`);
    } catch (err) {
      console.error(err);
      setLoaderStatus(`Failed to load demo: ${err.message}`, true);
    }
  }

  function pickSmartInitialNode(ds, summaries) {
    const rootId = ds.tree.root.id;
    const rootSum = summaries.get(rootId);
    if (rootSum && rootSum.ambiguousCount > 0) return rootId;

    let bestId = ds.probs[rootId] ? rootId : ds.nodeNames[0];
    let bestScore = -1;
    for (const id of ds.nodeNames) {
      const s = summaries.get(id);
      if (!s) continue;
      // Prefer nodes with informative ambiguous sites and moderate uncertainty
      const score = s.ambiguousCount * 10 + (1 - s.meanPP);
      if (s.ambiguousCount > 0 && score > bestScore) {
        bestScore = score;
        bestId = id;
      }
    }
    return bestId;
  }

  function syncDefaultCompareForNode(nodeId) {
    if (!state.dataset) return;
    const ds = state.dataset;
    const node = ds.tree.byId.get(nodeId);
    if (node && node.parent && ds.probs[node.parent.id]) {
      state.compareAncId = node.parent.id;
      state.compareDescId = node.id;
    } else if (node && node.children.length > 0) {
      const ch = node.children.find((c) => !c.isLeaf && ds.probs[c.id]) || node.children[0];
      state.compareAncId = node.id;
      state.compareDescId = ch.id;
    }
  }

  function activateDataset(ds) {
    state.structureView?.clearStructure();
    state.dataset = ds;
    const cli = ds.runInfo?.cliOptions || {};
    state.minProb = ds.isSparseFromSort && Number.isFinite(cli.minProb) ? Math.max(0.20, cli.minProb) : 0.20;
    state.minGapProb = Number.isFinite(cli.minGapProb) ? cli.minGapProb : 0.50;
    state.alphabet = Analysis.getDefaultAlphabet(ds);
    state.selectedSite = 1;
    state.refSeqId = "";
    state.mapSiteOnTree = false;
    state.comparePickStep = 0;

    const summaries = Analysis.summarizeAllNodes(ds, {
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      alphabet: state.alphabet,
    });
    state.selectedNodeId = pickSmartInitialNode(ds, summaries);
    syncDefaultCompareForNode(state.selectedNodeId);

    $("loader-panel").hidden = true;
    $("workspace").hidden = false;
    document.body.classList.add("is-workspace-active");
    $("btn-load-other").hidden = false;
    $("btn-export-html").hidden = false;
    const pill = $("header-dataset-pill");
    if (pill) {
      pill.textContent = `${ds.name} · ${ds.mode}`;
      pill.hidden = false;
    }

    syncControlsUI();
    syncMsaLayoutClass();
    renderAllViews();
  }

  function syncControlsUI() {
    const ds = state.dataset;
    if (!ds) return;

    $("run-title").textContent = ds.name;
    const model = ds.logMeta?.bestModel || ds.runInfo?.cliOptions?.model || "—";
    const outgroup = ds.runInfo?.cliOptions?.outgroup;
    const f = ds.detectedFiles || {};

    const badges = [
      `<span class="meta-badge is-primary">${esc(ds.mode)} mode</span>`,
      `<span class="meta-badge">${ds.tree.leaves.length} tips · ${ds.nodeNames.length} nodes</span>`,
      `<span class="meta-badge">${ds.nSites} sites</span>`,
      `<span class="meta-badge">Model: ${esc(model)}</span>`,
    ];
    if (outgroup) badges.push(`<span class="meta-badge">Outgroup: ${esc(outgroup)}</span>`);
    if (ds.bootstrapMatched > 0) badges.push(`<span class="meta-badge">Bootstrap mapped</span>`);
    if (!f.extantFasta) badges.push(`<span class="meta-badge is-warn">No input FASTA</span>`);
    else if (ds.missingExtantCount > 0) {
      badges.push(`<span class="meta-badge is-warn">${ds.missingExtantCount} tip(s) missing FASTA</span>`);
    }
    $("run-badges").innerHTML = badges.join("");

    const summaryHost = $("run-summary-table-host");
    if (summaryHost) {
      const summaryRows = [
        { key: "Mode", html: `<span class="summary-pill is-primary">${esc(ds.mode)}</span>` },
        { key: "Tree", html: esc(`${ds.tree.leaves.length} tips · ${ds.nodeNames.length} ancestral nodes`) },
        { key: "Alignment", html: esc(`${ds.nSites} sites`) },
        { key: "Model", html: `<span class="mono">${esc(model)}</span>` },
      ];
      if (outgroup) {
        summaryRows.push({ key: "Outgroup", html: `<span class="mono">${esc(outgroup)}</span>` });
      }
      if (ds.bootstrapMatched > 0) {
        summaryRows.push({ key: "Bootstrap", html: "Mapped from 00_tree" });
      }
      if (!f.extantFasta) {
        summaryRows.push({ key: "Note", html: `<span class="summary-pill is-warn">No input FASTA</span>` });
      } else if (ds.missingExtantCount > 0) {
        summaryRows.push({
          key: "Note",
          html: `<span class="summary-pill is-warn">${esc(`${ds.missingExtantCount} tip(s) missing FASTA`)}</span>`,
        });
      }
      summaryHost.innerHTML =
        `<table class="summary-kv-table"><tbody>` +
        summaryRows.map((r) => `<tr><th>${esc(r.key)}</th><td>${r.html}</td></tr>`).join("") +
        `</tbody></table>`;
    }

    const infoLines = [];
    if (ds.runInfo?.ancseqVersion) infoLines.push(`ancseq ${ds.runInfo.ancseqVersion}`);
    if (ds.runInfo?.iqtreeVersion) infoLines.push(ds.runInfo.iqtreeVersion);
    if (ds.runInfo?.started) infoLines.push(`Started: ${ds.runInfo.started}`);
    if (ds.runInfo?.command) infoLines.push(`Command: ${ds.runInfo.command}`);
    const cmdBox = $("run-cmd-details");
    const runInfoBtn = $("btn-toggle-runinfo");
    const execSection = $("run-exec-section");
    if (cmdBox && runInfoBtn) {
      const hasInfo = infoLines.length > 0;
      if (execSection) execSection.hidden = !hasInfo;
      runInfoBtn.hidden = true;
      runInfoBtn.setAttribute("aria-expanded", hasInfo ? "true" : "false");
      cmdBox.hidden = !hasInfo;
      cmdBox.textContent = hasInfo ? infoLines.join(" · ") : "";
    }

    const avail = Analysis.getAvailableAlphabets(ds);
    const alphaLabels = { AA: "Amino Acid", CODON: "Codon", DNA: "Nucleotide" };
    const seg = $("alphabet-segmented");
    const staticBadge = $("alphabet-static-badge");
    if (avail.length <= 1) {
      seg.hidden = true;
      staticBadge.hidden = false;
      staticBadge.textContent = alphaLabels[avail[0]] || avail[0];
    } else {
      staticBadge.hidden = true;
      seg.hidden = false;
      seg.innerHTML = avail
        .map(
          (a) =>
            `<button type="button" class="seg-btn ${a === state.alphabet ? "is-active" : ""}" data-alpha="${a}">${alphaLabels[a] || a}</button>`
        )
        .join("");
      seg.querySelectorAll("button[data-alpha]").forEach((btn) => {
        btn.addEventListener("click", () => {
          const nextAlpha = btn.dataset.alpha;
          if (nextAlpha === state.alphabet) return;
          if (state.alphabet === "DNA" && (nextAlpha === "CODON" || nextAlpha === "AA")) {
            state.selectedSite = Math.max(1, Math.ceil(state.selectedSite / 3));
          } else if ((state.alphabet === "CODON" || state.alphabet === "AA") && nextAlpha === "DNA") {
            state.selectedSite = Math.max(1, (state.selectedSite - 1) * 3 + 1);
          }
          state.alphabet = nextAlpha;
          syncControlsUI();
          renderAllViews();
        });
      });
    }

    $("slider-min-prob").value = state.minProb.toFixed(2);
    $("val-min-prob").textContent = state.minProb.toFixed(2);
    $("slider-min-gap").value = state.minGapProb.toFixed(2);
    $("val-min-gap").textContent = state.minGapProb.toFixed(2);

    const refGroup = $("ref-seq-ctrl-group");
    const refSel = $("ref-seq-select");
    if (refGroup && refSel) {
      const tips = Array.from(ds.extantSeqs.keys());
      refGroup.hidden = tips.length === 0;
      if (tips.length > 0) {
        refSel.innerHTML =
          `<option value="" ${!state.refSeqId ? "selected" : ""}>None (Aln site)</option>` +
          tips.map((id) => `<option value="${esc(id)}" ${id === state.refSeqId ? "selected" : ""}>${esc(id)}</option>`).join("");
      }
    }
  }

  function syncTreeModeBar(siteMap) {
    const mode = state.mapSiteOnTree ? "map" : state.activeTab === "compare" ? "compare" : "inspect";
    $("tree-interaction-mode")?.querySelectorAll("button[data-treemode]").forEach((b) => {
      b.classList.toggle("is-active", b.dataset.treemode === mode);
    });

    const chip = $("tree-state-chip");
    const text = $("tree-state-text");
    const acts = $("tree-state-actions");
    const prevBtn = $("btn-sitemap-prev");
    const nextBtn = $("btn-sitemap-next");
    const exitBtn = $("btn-state-exit");
    if (chip && text && acts) {
      chip.classList.toggle("is-compare", mode === "compare");
      chip.classList.toggle("is-map", mode === "map");
      acts.hidden = !(mode === "map" || mode === "compare");
      if (prevBtn) prevBtn.hidden = mode !== "map";
      if (nextBtn) nextBtn.hidden = mode !== "map";
      if (exitBtn) exitBtn.title = mode === "compare" ? "Exit branch comparison" : "Turn off site mapping";
      if (mode === "map" && siteMap) {
        text.textContent = `Aln site #${siteMap.site} (${siteMap.alphabet}) · ${siteMap.mutationCount} mut`;
      } else if (mode === "compare") {
        if (state.comparePickStep === 1 || !state.compareAncId) {
          text.textContent = "Step 1/2: Click 1st node";
        } else if (state.comparePickStep === 2 || !state.compareDescId) {
          text.textContent = `From ${state.compareAncId} → Click 2nd`;
        } else {
          text.textContent = `${state.compareAncId} → ${state.compareDescId}`;
        }
      } else {
        text.textContent = state.selectedNodeId || "—";
      }
    }

    const chkMsa = $("msa-chk-mapsite");
    if (chkMsa) chkMsa.checked = state.mapSiteOnTree;

    const ppWrap = $("chk-tree-pp-wrap");
    const ppChk = $("chk-tree-pp");
    if (ppWrap && ppChk) {
      ppWrap.classList.toggle("is-disabled", state.mapSiteOnTree);
      ppChk.disabled = state.mapSiteOnTree;
    }
  }

  function computeCurrentSiteMap() {
    if (!state.dataset || !state.mapSiteOnTree) return null;
    return Analysis.mapSiteAcrossTree(state.dataset, state.selectedSite, {
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      alphabet: state.alphabet,
    });
  }

  function syncMsaLayoutClass() {
    const useFull =
      state.activeTab === "msa" &&
      state.msaView &&
      state.msaView.getLayoutMode() === "aligned" &&
      state.dataset &&
      state.dataset.extantSeqs.size > 0;
    $("split-grid")?.classList.toggle("is-full-msa", !!useFull);
  }

  function renderAllViews() {
    const ds = state.dataset;
    if (!ds) return;

    const summaries = Analysis.summarizeAllNodes(ds, {
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      alphabet: state.alphabet,
    });

    const nodeAnalysis = Analysis.analyzeNode(ds, state.selectedNodeId, {
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      alphabet: state.alphabet,
    });

    if (nodeAnalysis && state.selectedSite > nodeAnalysis.sites.length) {
      state.selectedSite = nodeAnalysis.sites.length;
    }

    const siteMap = computeCurrentSiteMap();
    const refMap = state.refSeqId ? Analysis.buildRefNumbering(ds, state.refSeqId, state.alphabet) : null;
    syncTreeModeBar(siteMap);

    state.treeView.updateData(ds, summaries, {
      selectedNodeId: state.selectedNodeId,
      compareAncId: state.compareAncId,
      compareDescId: state.compareDescId,
      comparePickStep: state.comparePickStep,
      siteMap,
      activeTab: state.activeTab,
    });

    state.siteView.update({
      dataset: ds,
      analysis: nodeAnalysis,
      selectedNodeId: state.selectedNodeId,
      selectedSite: state.selectedSite,
      refSeqId: state.refSeqId,
      refMap,
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      alphabet: state.alphabet,
      mapSiteOnTree: state.mapSiteOnTree,
    });

    state.compareView.update({
      dataset: ds,
      ancId: state.compareAncId,
      descId: state.compareDescId,
      comparePickStep: state.comparePickStep,
      selectedNodeId: state.selectedNodeId,
      selectedSite: state.selectedSite,
      refSeqId: state.refSeqId,
      refMap,
      mapSiteOnTree: state.mapSiteOnTree,
      hasStructure: !!state.structureView?.hasStructure(),
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      alphabet: state.alphabet,
    });

    state.sequenceView.update({
      dataset: ds,
      selectedNodeId: state.selectedNodeId,
      selectedSite: state.selectedSite,
      refSeqId: state.refSeqId,
      refMap,
      mapSiteOnTree: state.mapSiteOnTree,
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      altAllThreshold: state.altAllThreshold,
      includeGaps: state.includeGaps,
      alphabet: state.alphabet,
    });

    state.msaView.update({
      dataset: ds,
      summaries,
      selectedNodeId: state.selectedNodeId,
      selectedSite: state.selectedSite,
      minProb: state.minProb,
      minGapProb: state.minGapProb,
      alphabet: state.alphabet,
      siteMap,
      treeMode: state.treeMode,
      treeLadderize: state.treeLadderize,
      treeLabelMode: state.treeLabelMode,
      treeBootMode: state.treeBootMode,
      treeColorByPP: state.treeColorByPP,
    });

    if (state.structureView) {
      state.structureView.update({
        dataset: ds,
        selectedNodeId: state.selectedNodeId,
        selectedSite: state.selectedSite,
        compareAncId: state.compareAncId,
        compareDescId: state.compareDescId,
        refSeqId: state.refSeqId,
        refMap,
        mapSiteOnTree: state.mapSiteOnTree,
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        altAllThreshold: state.altAllThreshold,
        alphabet: state.alphabet,
      });
    }
  }

  function switchTab(tabName) {
    state.activeTab = tabName;
    if (tabName !== "compare") {
      state.comparePickStep = 0;
    } else if (!state.compareAncId || !state.compareDescId) {
      state.comparePickStep = 1;
    }
    document.querySelectorAll("#analysis-tabs .tab-btn").forEach((btn) => {
      const active = btn.dataset.tab === tabName;
      btn.classList.toggle("is-active", active);
      btn.setAttribute("aria-selected", active ? "true" : "false");
    });
    document.querySelectorAll(".analysis-pane .view-pane").forEach((pane) => {
      const active = pane.id === `pane-${tabName}`;
      pane.classList.toggle("is-active", active);
      pane.hidden = !active;
    });
    syncMsaLayoutClass();
    syncTreeModeBar(computeCurrentSiteMap());
    state.treeView.setOptions({ activeTab: tabName });
    if (tabName === "msa") {
      requestAnimationFrame(() => state.msaView.render());
    } else if (tabName === "structure") {
      requestAnimationFrame(() => state.structureView?.render(false));
    } else {
      requestAnimationFrame(() => state.treeView.render());
    }
  }

  function selectNode(nodeId) {
    if (!state.dataset || !state.dataset.probs[nodeId]) return;
    state.selectedNodeId = nodeId;
    state.comparePickStep = 0;
    syncDefaultCompareForNode(nodeId);
    if (state.activeTab === "compare") {
      switchTab("sites");
    }
    renderAllViews();
  }

  function enterComparePickStep1() {
    state.mapSiteOnTree = false;
    state.comparePickStep = 1;
    state.compareAncId = null;
    state.compareDescId = null;
    switchTab("compare");
    renderAllViews();
  }

  function exitCompareMode() {
    state.comparePickStep = 0;
    if (!state.compareAncId || !state.compareDescId) {
      syncDefaultCompareForNode(state.selectedNodeId);
    }
    if (state.activeTab === "compare") switchTab("sites");
    renderAllViews();
  }

  function handlePickCompareNode(nodeId) {
    if (!state.dataset) return;
    if (state.comparePickStep !== 2) {
      state.compareAncId = nodeId;
      state.compareDescId = null;
      state.comparePickStep = 2;
      renderAllViews();
      return;
    }
    if (nodeId === state.compareAncId) {
      showToast("Already selected as 1st endpoint — click a different node or tip.");
      return;
    }
    state.compareDescId = nodeId;
    state.comparePickStep = 0;
    renderAllViews();
  }

  function selectSite(site) {
    if (!state.dataset) return;
    const maxSites = state.alphabet === "DNA" ? state.dataset.nSites : Math.floor(state.dataset.nSites / (state.dataset.mode === "DNA" ? 3 : 1));
    state.selectedSite = Math.max(1, Math.min(maxSites, site));
    state.siteView.setSelectedSite(state.selectedSite);
    state.compareView.setSelectedSite(state.selectedSite);
    state.sequenceView.setSelectedSite(state.selectedSite);
    state.structureView?.setSelectedSite(state.selectedSite);
    if (state.mapSiteOnTree) {
      const siteMap = computeCurrentSiteMap();
      syncTreeModeBar(siteMap);
      state.treeView.setOptions({ siteMap });
      state.msaView.update({
        dataset: state.dataset,
        selectedNodeId: state.selectedNodeId,
        selectedSite: state.selectedSite,
        minProb: state.minProb,
        minGapProb: state.minGapProb,
        alphabet: state.alphabet,
        siteMap,
      });
    } else {
      state.msaView.setSelectedSite(state.selectedSite);
    }
  }

  function toggleMapSite(forceValue) {
    state.mapSiteOnTree = forceValue !== undefined ? !!forceValue : !state.mapSiteOnTree;
    renderAllViews();
  }

  function jumpToSite(site) {
    state.selectedSite = site;
    switchTab("sites");
    selectSite(site);
  }

  function initViews() {
    state.treeView = TreeView.createTreeView($("tree-svg-host"), $("tree-legend"), $("tree-hover-bar"));
    state.treeView.setCallbacks({
      onSelectNode: (nodeId) => selectNode(nodeId),
      onPickCompareNode: (nodeId) => handlePickCompareNode(nodeId),
      onSelectBranch: (ancId, descId) => {
        state.compareAncId = ancId;
        state.compareDescId = descId;
        state.comparePickStep = 0;
        if (state.dataset.probs[ancId]) state.selectedNodeId = ancId;
        switchTab("compare");
        renderAllViews();
      },
      onSelectTip: (tipId) => {
        if (!state.selectedNodeId) return;
        state.compareAncId = state.selectedNodeId;
        state.compareDescId = tipId;
        state.comparePickStep = 0;
        switchTab("compare");
        renderAllViews();
      },
    });

    state.siteView = SiteView.createSiteView({
      kpiHost: $("site-kpi-strip"),
      plotHost: $("site-plot-host"),
      plotTooltip: $("site-plot-tooltip"),
      detailHost: $("site-detail-card"),
      tableHost: $("site-table-host"),
    });
    state.siteView.setCallbacks({
      onSelectSite: (site) => selectSite(site),
      onSelectNode: (nodeId) => selectNode(nodeId),
      onToggleMapSite: () => toggleMapSite(),
    });

    state.compareView = CompareView.createCompareView({
      ancSelect: $("cmp-anc-select"),
      descSelect: $("cmp-desc-select"),
      summaryHost: $("cmp-summary-host"),
      codonFilters: $("cmp-codon-filters"),
      tableHost: $("cmp-table-host"),
      siteInspectorHost: $("cmp-site-inspector"),
    });
    state.compareView.setCallbacks({
      onSelectSite: (site) => selectSite(site),
      onToggleMapSite: () => toggleMapSite(),
      onOpenSiteTab: (site) => jumpToSite(site),
      onInspectNode: (nodeId) => selectNode(nodeId),
      onViewMutations3D: () => {
        $("str-color-seg")?.querySelectorAll("button").forEach((b) => {
          b.classList.toggle("is-active", b.dataset.strcolor === "mutations");
        });
        state.structureView?.setColorMode("mutations");
        switchTab("structure");
      },
    });

    state.sequenceView = SequenceView.createSequenceView({
      nodeBanner: $("seq-node-banner"),
      kpiHost: $("seq-kpi-strip"),
      swapsHost: $("seq-swaps-host"),
      seqHost: $("seq-formatted-host"),
      siteInspectorHost: $("seq-site-inspector"),
    });
    state.sequenceView.setCallbacks({
      onSelectSite: (site) => selectSite(site),
      onSelectNode: (nodeId) => selectNode(nodeId),
      onToggleMapSite: () => toggleMapSite(),
      onOpenSiteTab: (site) => jumpToSite(site),
    });

    state.msaView = MsaView.createMsaView({
      alignedShell: $("msa-aligned-shell"),
      alignedHeaderScroll: $("msa-aligned-header-scroll"),
      alignedHeaderCanvas: $("msa-aligned-header-canvas"),
      alignedRefLabel: $("msa-aligned-ref-label"),
      alignedTreeHost: $("msa-tree-host"),
      alignedLabels: $("msa-aligned-labels"),
      alignedScroll: $("msa-aligned-scroll"),
      alignedCanvas: $("msa-aligned-canvas"),
      listShell: $("msa-list-shell"),
      listOnlyToggles: $("msa-list-toggles"),
      labelList: $("msa-label-list"),
      scrollWrap: $("msa-scroll-wrap"),
      canvas: $("msa-canvas"),
      readout: $("msa-readout"),
      extantNotice: $("msa-extant-notice"),
    });
    state.msaView.setCallbacks({
      onSelectSite: (site) => selectSite(site),
      onSelectNode: (nodeId) => selectNode(nodeId),
      onSelectBranch: (ancId, descId) => {
        state.compareAncId = ancId;
        state.compareDescId = descId;
        if (state.dataset.probs[ancId]) state.selectedNodeId = ancId;
        switchTab("compare");
        renderAllViews();
      },
      onCompareTip: (tipId) => {
        if (!state.selectedNodeId) return;
        state.compareAncId = state.selectedNodeId;
        state.compareDescId = tipId;
        switchTab("compare");
        renderAllViews();
      },
    });

    if (StructureView) {
      state.structureView = StructureView.createStructureView({
        offlineNotice: $("str-offline-notice"),
        emptyCard: $("str-empty-card"),
        stageWrap: $("str-stage-wrap"),
        branchBar: $("str-branch-bar"),
        cmpAncSelect: $("str-cmp-anc"),
        cmpDescSelect: $("str-cmp-desc"),
        canvas: $("str-mol3d-canvas"),
        chainSelect: $("str-chain-select"),
        anchorSelect: $("str-anchor-select"),
        summaryBadge: $("str-summary-badge"),
        readout: $("str-readout"),
        legend: $("str-legend"),
        inspectorCard: $("str-inspector-card"),
        hotspotList: $("str-hotspot-list"),
      });
      state.structureView.setCallbacks({
        onSelectSite: (site) => selectSite(site),
        onToggleMapSite: (site) => {
          if (site !== undefined && site !== null) selectSite(site);
          toggleMapSite();
        },
        onOpenSiteTab: (site) => jumpToSite(site),
      });
    }
  }

  function initTheme() {
    try {
      const saved = localStorage.getItem("ancseq-viewer-theme");
      if (saved === "dark" || saved === "light") {
        document.documentElement.dataset.theme = saved;
      }
    } catch (_e) {}
  }

  function toggleTheme() {
    const next = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
    document.documentElement.dataset.theme = next;
    try {
      localStorage.setItem("ancseq-viewer-theme", next);
    } catch (_e) {}
    if (state.dataset) {
      state.treeView.render();
      state.siteView.render();
      state.msaView.render();
      state.structureView?.render(false);
    }
  }

  function openAboutModal() {
    const modal = $("about-modal");
    if (!modal) return;
    modal.hidden = false;
    $("btn-close-about")?.focus();
  }

  function closeAboutModal() {
    const modal = $("about-modal");
    if (!modal) return;
    modal.hidden = true;
  }

  function bindEvents() {
    function closePopovers(except) {
      document.querySelectorAll(".popover-menu[open]").forEach((det) => {
        if (det !== except) det.removeAttribute("open");
      });
    }

    document.querySelectorAll(".popover-menu").forEach((det) => {
      det.addEventListener("toggle", () => {
        if (det.open) closePopovers(det);
      });
    });

    $("btn-toggle-theme")?.addEventListener("click", toggleTheme);

    // About Modal
    $("btn-toggle-about")?.addEventListener("click", () => {
      closePopovers(null);
      openAboutModal();
    });
    $("btn-close-about")?.addEventListener("click", closeAboutModal);
    $("about-modal")?.addEventListener("click", (e) => {
      if (e.target === $("about-modal")) closeAboutModal();
    });

    // Run info collapsible
    $("btn-toggle-runinfo")?.addEventListener("click", () => {
      const box = $("run-cmd-details");
      const btn = $("btn-toggle-runinfo");
      if (!box || !btn) return;
      const open = box.hidden;
      box.hidden = !open;
      btn.textContent = open ? "Run info ▾" : "Run info ▸";
      btn.setAttribute("aria-expanded", open ? "true" : "false");
    });

    // Close export dropdowns and popovers after clicking an option or clicking outside
    document.querySelectorAll(".export-menu button").forEach((btn) => {
      btn.addEventListener("click", () => {
        btn.closest("details")?.removeAttribute("open");
      });
    });
    document.addEventListener("click", (e) => {
      document.querySelectorAll(".export-menu[open], .popover-menu[open]").forEach((det) => {
        if (!det.contains(e.target)) det.removeAttribute("open");
      });
    });

    // Load another dataset toggle
    $("btn-load-other")?.addEventListener("click", () => {
      const lp = $("loader-panel");
      lp.hidden = !lp.hidden;
      if (!lp.hidden) {
        window.scrollTo({ top: 0, behavior: "smooth" });
      }
    });

    // Export standalone HTML
    $("btn-export-html")?.addEventListener("click", async () => {
      try {
        showToast("Generating standalone offline HTML…");
        await Exporter.exportStandaloneHtml(state.dataset);
        showToast("Downloaded standalone HTML");
      } catch (err) {
        console.error(err);
        showToast(`HTML export failed: ${err.message}`, true);
      }
    });

    // Dropzone & file pickers
    const dz = $("dropzone");
    if (dz) {
      dz.addEventListener("dragover", (e) => {
        e.preventDefault();
        dz.classList.add("is-dragover");
      });
      dz.addEventListener("dragleave", () => dz.classList.remove("is-dragover"));
      dz.addEventListener("drop", async (e) => {
        e.preventDefault();
        dz.classList.remove("is-dragover");
        try {
          setLoaderStatus("Parsing dropped ancseq output…");
          const ds = await collectDroppedFiles(e.dataTransfer);
          if (ds) {
            activateDataset(ds);
            setLoaderStatus("");
            showToast(`Loaded ${ds.name}`);
          }
        } catch (err) {
          console.error(err);
          setLoaderStatus(err.message, true);
        }
      });
    }

    $("btn-pick-zip")?.addEventListener("click", () => $("input-zip").click());
    $("btn-pick-dir")?.addEventListener("click", () => $("input-dir").click());
    $("btn-pick-files")?.addEventListener("click", () => $("input-files").click());

    for (const id of ["input-zip", "input-dir", "input-files"]) {
      $(id)?.addEventListener("change", async (e) => {
        try {
          if (!e.target.files || !e.target.files.length) return;
          setLoaderStatus("Parsing selected files…");
          const ds = await handleFileList(e.target.files);
          if (ds) {
            activateDataset(ds);
            setLoaderStatus("");
            showToast(`Loaded ${ds.name}`);
          }
        } catch (err) {
          console.error(err);
          setLoaderStatus(err.message, true);
        } finally {
          e.target.value = "";
        }
      });
    }

    const demoPdb = { url: "data/AVR-Mgk1_AlphaFold2.pdb", name: "AVR-Mgk1_AlphaFold2.pdb", format: "pdb" };
    $("btn-demo-aa")?.addEventListener("click", () => loadDemo("data/demo_aa.zip", "AVR-Mgk (AA demo)", demoPdb));
    $("btn-demo-dna")?.addEventListener("click", () => loadDemo("data/demo_dna.zip", "AVR-Mgk (DNA + Codon demo)", demoPdb));

    // Reference numbering selector
    $("ref-seq-select")?.addEventListener("change", (e) => {
      state.refSeqId = e.target.value;
      renderAllViews();
    });

    // Threshold sliders
    $("slider-min-prob")?.addEventListener("input", (e) => {
      state.minProb = parseFloat(e.target.value);
      $("val-min-prob").textContent = state.minProb.toFixed(2);
      renderAllViews();
    });
    $("slider-min-gap")?.addEventListener("input", (e) => {
      state.minGapProb = parseFloat(e.target.value);
      $("val-min-gap").textContent = state.minGapProb.toFixed(2);
      renderAllViews();
    });
    $("btn-reset-thresholds")?.addEventListener("click", () => {
      state.minProb = 0.20;
      state.minGapProb = 0.50;
      $("slider-min-prob").value = "0.20";
      $("val-min-prob").textContent = "0.20";
      $("slider-min-gap").value = "0.50";
      $("val-min-gap").textContent = "0.50";
      renderAllViews();
    });

    // Explicit Tree Interaction Mode Bar
    $("tree-interaction-mode")?.querySelectorAll("button[data-treemode]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const tm = btn.dataset.treemode;
        if (tm === "inspect") {
          state.mapSiteOnTree = false;
          exitCompareMode();
        } else if (tm === "compare") {
          enterComparePickStep1();
        } else if (tm === "map") {
          state.comparePickStep = 0;
          toggleMapSite(true);
        }
      });
    });

    // Tree controls
    $("tree-search")?.addEventListener("input", (e) => state.treeView.setOptions({ searchQuery: e.target.value }));
    $("tree-mode-seg")?.querySelectorAll("button[data-mode]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.treeMode = btn.dataset.mode;
        $("tree-mode-seg").querySelectorAll("button").forEach((b) => b.classList.toggle("is-active", b.dataset.mode === state.treeMode));
        state.treeView.setOptions({ mode: state.treeMode });
        if (state.activeTab === "msa") renderAllViews();
      });
    });
    $("tree-ladderize")?.addEventListener("change", (e) => {
      state.treeLadderize = e.target.value;
      state.treeView.setOptions({ ladderize: state.treeLadderize });
      if (state.activeTab === "msa") renderAllViews();
    });
    $("tree-boot-mode")?.addEventListener("change", (e) => {
      state.treeBootMode = e.target.value;
      state.treeView.setOptions({ bootMode: state.treeBootMode });
    });
    $("tree-label-mode")?.addEventListener("change", (e) => {
      state.treeLabelMode = e.target.value;
      state.treeView.setOptions({ labelMode: state.treeLabelMode });
    });
    $("chk-tree-pp")?.addEventListener("change", (e) => {
      state.treeColorByPP = e.target.checked;
      state.treeView.setOptions({ colorByPP: state.treeColorByPP });
    });
    $("btn-state-exit")?.addEventListener("click", () => {
      if (state.mapSiteOnTree) toggleMapSite(false);
      else if (state.activeTab === "compare") exitCompareMode();
    });
    $("btn-sitemap-prev")?.addEventListener("click", () => selectSite(Math.max(1, state.selectedSite - 1)));
    $("btn-sitemap-next")?.addEventListener("click", () => selectSite(state.selectedSite + 1));

    let treeZoom = 1.0;
    $("tree-zoom-in")?.addEventListener("click", () => {
      treeZoom = Math.min(3.5, treeZoom * 1.25);
      state.treeView.setOptions({ zoom: treeZoom });
    });
    $("tree-zoom-out")?.addEventListener("click", () => {
      treeZoom = Math.max(0.6, treeZoom / 1.25);
      state.treeView.setOptions({ zoom: treeZoom });
    });
    $("tree-zoom-reset")?.addEventListener("click", () => {
      treeZoom = 1.0;
      state.treeView.setOptions({ zoom: 1.0 });
    });
    $("tree-export-svg")?.addEventListener("click", () => {
      Exporter.exportSvg(state.treeView.getSvg(), `${state.dataset.name}_tree.svg`);
    });
    $("tree-export-png")?.addEventListener("click", () => {
      Exporter.exportPng(state.treeView.getSvg(), `${state.dataset.name}_tree.png`);
    });

    // Analysis tabs
    document.querySelectorAll("#analysis-tabs .tab-btn").forEach((btn) => {
      btn.addEventListener("click", () => switchTab(btn.dataset.tab));
    });

    // Site tab controls
    $("site-xaxis-seg")?.querySelectorAll("button[data-xaxis]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("site-xaxis-seg").querySelectorAll("button").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.siteView.setXAxisMode(btn.dataset.xaxis);
      });
    });
    let siteZoom = 1.0;
    $("site-zoom-in")?.addEventListener("click", () => {
      siteZoom = Math.min(8, siteZoom * 1.4);
      state.siteView.setZoom(siteZoom);
    });
    $("site-zoom-out")?.addEventListener("click", () => {
      siteZoom = Math.max(1, siteZoom / 1.4);
      state.siteView.setZoom(siteZoom);
    });
    $("site-zoom-reset")?.addEventListener("click", () => {
      siteZoom = 1.0;
      state.siteView.setZoom(1.0);
    });
    $("site-export-svg")?.addEventListener("click", () => {
      Exporter.exportSvg(state.siteView.getPlotSvg(), `${state.dataset.name}_${state.selectedNodeId}_pp.svg`);
    });
    $("site-export-png")?.addEventListener("click", () => {
      Exporter.exportPng(state.siteView.getPlotSvg(), `${state.dataset.name}_${state.selectedNodeId}_pp.png`);
    });
    $("site-filter-seg")?.querySelectorAll("button[data-filter]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("site-filter-seg").querySelectorAll("button").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.siteView.setTableFilter(btn.dataset.filter);
      });
    });
    $("site-table-search")?.addEventListener("input", (e) => state.siteView.setTableSearch(e.target.value));
    $("site-export-tsv")?.addEventListener("click", () => {
      const tsv = state.siteView.exportTableTsv();
      Exporter.downloadText(tsv, `${state.dataset.name}_${state.selectedNodeId}_sites.tsv`, "text/tab-separated-values");
    });

    // Compare tab controls
    $("cmp-start-pick")?.addEventListener("click", () => enterComparePickStep1());
    $("cmp-cancel-pick")?.addEventListener("click", () => {
      state.comparePickStep = 0;
      if (!state.compareAncId || !state.compareDescId) syncDefaultCompareForNode(state.selectedNodeId);
      renderAllViews();
    });
    $("cmp-anc-select")?.addEventListener("change", (e) => {
      state.compareAncId = e.target.value;
      if (state.compareAncId && state.compareDescId) state.comparePickStep = 0;
      renderAllViews();
    });
    $("cmp-desc-select")?.addEventListener("change", (e) => {
      state.compareDescId = e.target.value;
      if (state.compareAncId && state.compareDescId) state.comparePickStep = 0;
      renderAllViews();
    });
    $("cmp-swap-btn")?.addEventListener("click", () => {
      if (!state.compareAncId || !state.compareDescId) return;
      const tmp = state.compareAncId;
      state.compareAncId = state.compareDescId;
      state.compareDescId = tmp;
      state.comparePickStep = 0;
      renderAllViews();
    });
    $("cmp-parent-btn")?.addEventListener("click", () => {
      const node = state.dataset?.tree?.byId.get(state.selectedNodeId);
      if (node && node.parent) {
        state.compareAncId = node.parent.id;
        state.compareDescId = node.id;
        state.comparePickStep = 0;
        renderAllViews();
      } else {
        showToast("Selected node is already the root.");
      }
    });
    $("cmp-root-btn")?.addEventListener("click", () => {
      if (!state.dataset) return;
      state.compareAncId = state.dataset.tree.root.id;
      state.compareDescId = state.selectedNodeId;
      state.comparePickStep = 0;
      renderAllViews();
    });
    document.querySelectorAll("#pane-compare [data-cmpfilter]").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#pane-compare [data-cmpfilter]").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.compareView.setFilterType(btn.dataset.cmpfilter);
      });
    });
    $("cmp-highconf-chk")?.addEventListener("change", (e) => state.compareView.setHighConfOnly(e.target.checked));
    $("cmp-export-tsv")?.addEventListener("click", () => {
      if (!state.compareAncId || !state.compareDescId) {
        showToast("Select two nodes to compare first.");
        return;
      }
      const tsv = state.compareView.exportTsv();
      Exporter.downloadText(tsv, `${state.dataset.name}_${state.compareAncId}_to_${state.compareDescId}.tsv`, "text/tab-separated-values");
    });

    // Sequence & AltAll tab controls
    $("seq-alt-slider")?.addEventListener("input", (e) => {
      state.altAllThreshold = parseFloat(e.target.value);
      $("seq-alt-val").textContent = state.altAllThreshold.toFixed(2);
      state.sequenceView.setAltAllThreshold(state.altAllThreshold);
      if (state.structureView) {
        const refMap = state.refSeqId && state.dataset ? Analysis.buildRefNumbering(state.dataset, state.refSeqId, state.alphabet) : null;
        state.structureView.update({
          dataset: state.dataset,
          selectedNodeId: state.selectedNodeId,
          selectedSite: state.selectedSite,
          compareAncId: state.compareAncId,
          compareDescId: state.compareDescId,
          refSeqId: state.refSeqId,
          refMap,
          mapSiteOnTree: state.mapSiteOnTree,
          minProb: state.minProb,
          minGapProb: state.minGapProb,
          altAllThreshold: state.altAllThreshold,
          alphabet: state.alphabet,
        });
      }
    });
    $("seq-include-gaps")?.addEventListener("change", (e) => {
      state.includeGaps = e.target.checked;
      state.sequenceView.setIncludeGaps(state.includeGaps);
    });
    $("seq-copy-ml")?.addEventListener("click", async () => {
      await Exporter.copyText(state.sequenceView.getMlFasta());
      showToast("Copied ML FASTA to clipboard");
    });
    $("seq-copy-alt")?.addEventListener("click", async () => {
      await Exporter.copyText(state.sequenceView.getAltAllFasta());
      showToast("Copied AltAll FASTA to clipboard");
    });
    $("seq-dl-pair")?.addEventListener("click", () => {
      const txt = state.sequenceView.getMlFasta() + "\n" + state.sequenceView.getAltAllFasta();
      Exporter.downloadText(txt, `${state.dataset.name}_${state.selectedNodeId}_ML_AltAll.fasta`);
    });
    $("seq-dl-all")?.addEventListener("click", () => {
      const txt = state.sequenceView.getAllNodesFasta();
      Exporter.downloadText(txt, `${state.dataset.name}_all_nodes_${state.alphabet}.fasta`);
    });

    // MSA tab controls
    $("msa-layout-seg")?.querySelectorAll("button[data-msalayout]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("msa-layout-seg").querySelectorAll("button").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.msaView.setLayoutMode(btn.dataset.msalayout);
        syncMsaLayoutClass();
        requestAnimationFrame(() => state.msaView.render());
      });
    });
    $("msa-color-seg")?.querySelectorAll("button[data-msacolor]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("msa-color-seg").querySelectorAll("button").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.msaView.setColorMode(btn.dataset.msacolor);
      });
    });
    $("msa-zoom-seg")?.querySelectorAll("button[data-msazoom]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("msa-zoom-seg").querySelectorAll("button").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.msaView.setZoomLevel(btn.dataset.msazoom);
      });
    });
    $("msa-chk-mapsite")?.addEventListener("change", (e) => toggleMapSite(e.target.checked));
    $("msa-chk-anc")?.addEventListener("change", (e) => state.msaView.setShowAncestors(e.target.checked));
    $("msa-chk-extant")?.addEventListener("change", (e) => state.msaView.setShowExtant(e.target.checked));
    $("msa-goto-btn")?.addEventListener("click", () => {
      const s = parseInt($("msa-goto-site").value, 10);
      if (Number.isFinite(s) && s >= 1) {
        selectSite(s);
        state.msaView.scrollToSite(s);
      }
    });

    // 3D Structure tab controls
    async function loadStructureFromFile(file) {
      if (!file || !state.structureView) return;
      const lower = file.name.toLowerCase();
      let text;
      if (lower.endsWith(".gz")) {
        const bytes = new Uint8Array(await file.arrayBuffer());
        text = new TextDecoder("utf-8").decode(root.fflate.gunzipSync(bytes));
      } else {
        text = await file.text();
      }
      const fmt = lower.includes(".cif") ? "cif" : "pdb";
      state.structureView.loadStructureText(text, file.name, fmt);
      showToast(`Loaded 3D structure: ${file.name}`);
    }

    const strDz = $("str-dropzone");
    if (strDz) {
      strDz.addEventListener("dragover", (e) => {
        e.preventDefault();
        strDz.classList.add("is-dragover");
      });
      strDz.addEventListener("dragleave", () => strDz.classList.remove("is-dragover"));
      strDz.addEventListener("drop", async (e) => {
        e.preventDefault();
        strDz.classList.remove("is-dragover");
        const file = e.dataTransfer?.files?.[0];
        if (file) {
          try {
            await loadStructureFromFile(file);
          } catch (err) {
            showToast(err.message, true);
          }
        }
      });
    }
    $("btn-str-pick")?.addEventListener("click", () => $("input-str-file").click());
    $("btn-str-change")?.addEventListener("click", () => $("input-str-file").click());
    $("btn-str-clear")?.addEventListener("click", () => {
      state.structureView?.clearStructure();
      renderAllViews();
      showToast("Cleared 3D structure");
    });
    $("input-str-file")?.addEventListener("change", async (e) => {
      const file = e.target.files?.[0];
      if (file) {
        try {
          await loadStructureFromFile(file);
        } catch (err) {
          showToast(err.message, true);
        } finally {
          e.target.value = "";
        }
      }
    });
    $("str-cmp-anc")?.addEventListener("change", (e) => {
      state.compareAncId = e.target.value;
      state.comparePickStep = 0;
      renderAllViews();
    });
    $("str-cmp-desc")?.addEventListener("change", (e) => {
      state.compareDescId = e.target.value;
      state.comparePickStep = 0;
      renderAllViews();
    });
    $("str-cmp-swap")?.addEventListener("click", () => {
      if (!state.compareAncId || !state.compareDescId) return;
      const tmp = state.compareAncId;
      state.compareAncId = state.compareDescId;
      state.compareDescId = tmp;
      state.comparePickStep = 0;
      renderAllViews();
    });
    $("str-cmp-parent")?.addEventListener("click", () => {
      const node = state.dataset?.tree?.byId.get(state.selectedNodeId);
      if (node && node.parent) {
        state.compareAncId = node.parent.id;
        state.compareDescId = node.id;
        state.comparePickStep = 0;
        renderAllViews();
      } else {
        showToast("Selected node is already the root.");
      }
    });
    $("str-cmp-root")?.addEventListener("click", () => {
      if (!state.dataset) return;
      state.compareAncId = state.dataset.tree.root.id;
      state.compareDescId = state.selectedNodeId;
      state.comparePickStep = 0;
      renderAllViews();
    });
    $("str-color-seg")?.querySelectorAll("button[data-strcolor]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("str-color-seg").querySelectorAll("button").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.structureView?.setColorMode(btn.dataset.strcolor);
      });
    });
    $("str-style-seg")?.querySelectorAll("button[data-strstyle]").forEach((btn) => {
      btn.addEventListener("click", () => {
        $("str-style-seg").querySelectorAll("button").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.structureView?.setStyleMode(btn.dataset.strstyle);
      });
    });
    $("str-chain-select")?.addEventListener("change", (e) => state.structureView?.setChainId(e.target.value));
    $("str-anchor-select")?.addEventListener("change", (e) => state.structureView?.setAnchorId(e.target.value));
    $("chk-str-highlight")?.addEventListener("change", (e) => state.structureView?.setHighlightSelected(e.target.checked));
    $("chk-str-labels")?.addEventListener("change", (e) => state.structureView?.setShowLabels(e.target.checked));
    $("chk-str-spin")?.addEventListener("change", (e) => state.structureView?.setSpinning(e.target.checked));
    $("btn-str-reset")?.addEventListener("click", () => state.structureView?.resetCamera());
    $("btn-str-png")?.addEventListener("click", () => {
      const uri = state.structureView?.snapshotPng();
      if (!uri) return;
      const a = document.createElement("a");
      a.href = uri;
      a.download = `${state.dataset?.name || "ancseq"}_${state.selectedNodeId || "structure"}_3d.png`;
      document.body.appendChild(a);
      a.click();
      a.remove();
    });

    // Keyboard shortcuts
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") {
        closePopovers(null);
        document.querySelectorAll(".export-menu[open]").forEach((det) => det.removeAttribute("open"));
        if ($("about-modal") && !$("about-modal").hidden) {
          closeAboutModal();
        }
        return;
      }
      if (!state.dataset || e.target.tagName === "INPUT" || e.target.tagName === "SELECT") return;
      if (e.key === "ArrowLeft") {
        selectSite(Math.max(1, state.selectedSite - 1));
      } else if (e.key === "ArrowRight") {
        selectSite(state.selectedSite + 1);
      }
    });

    let resizeTimer = null;
    window.addEventListener("resize", () => {
      if (!state.dataset) return;
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(() => {
        state.treeView.render();
        state.siteView.render();
        state.msaView.render();
        state.structureView?.render(false);
      }, 140);
    });
  }

  function applyStandaloneOfflinePolish() {
    document.querySelector(".demo-section")?.setAttribute("hidden", "");
    document.querySelectorAll(".brand-link").forEach((a) => a.setAttribute("href", "#top"));
  }

  function tryBootEmbeddedPayload() {
    const tag = $("ancseq-embedded-data");
    if (tag && tag.textContent.trim()) {
      try {
        const bytes = Parser.base64ToUint8(tag.textContent.trim());
        const jsonBytes = root.fflate.gunzipSync(bytes);
        const bundle = JSON.parse(new TextDecoder("utf-8").decode(jsonBytes));
        const ds = Parser.fromSerializable(bundle);
        applyStandaloneOfflinePolish();
        activateDataset(ds);
        return true;
      } catch (err) {
        console.error("Failed to decode embedded dataset:", err);
        setLoaderStatus(`Failed to load embedded dataset: ${err.message}`, true);
        return false;
      }
    }
    const zipTag = $("ancseq-embedded-zip");
    if (zipTag && zipTag.textContent.trim()) {
      try {
        const bytes = Parser.base64ToUint8(zipTag.textContent.trim());
        const ds = Parser.parseZipBuffer(bytes.buffer, zipTag.dataset.name || "ancseq_results");
        applyStandaloneOfflinePolish();
        activateDataset(ds);
        return true;
      } catch (err) {
        console.error("Failed to decode embedded ZIP dataset:", err);
        setLoaderStatus(`Failed to load embedded ZIP dataset: ${err.message}`, true);
        return false;
      }
    }
    return false;
  }

  document.addEventListener("DOMContentLoaded", () => {
    initTheme();
    initViews();
    bindEvents();
    tryBootEmbeddedPayload();
  });
})(typeof window !== "undefined" ? window : globalThis);
