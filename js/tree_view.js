/* Theme-aware interactive SVG phylogenetic tree renderer (with Site Mutation Mapping & MSA alignment lock) */
(function (root) {
  "use strict";

  const SVG_NS = "http://www.w3.org/2000/svg";
  const GeneticCode = root.AncseqViewer.GeneticCode;
  const Newick = root.AncseqViewer.Newick;

  function el(tag, attrs, text) {
    const node = document.createElementNS(SVG_NS, tag);
    if (attrs) {
      for (const [k, v] of Object.entries(attrs)) {
        if (v !== undefined && v !== null) node.setAttribute(k, String(v));
      }
    }
    if (text !== undefined) node.textContent = text;
    return node;
  }

  function esc(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function getThemePalette() {
    const isDark = typeof document !== "undefined" && document.documentElement.dataset.theme === "dark";
    return isDark
      ? {
          bg: "#111827",
          branch: "#64748b",
          path: "#818cf8",
          accent: "#14b8a6",
          tipText: "#f1f5f9",
          tipMatch: "#fbbf24",
          nodeLabel: "#cbd5e1",
          bootText: "#94a3b8",
          scaleText: "#94a3b8",
          nodeStroke: "#111827",
          mutPillBg: "#1e1b4b",
          mutPillStroke: "#818cf8",
          mutPillText: "#e0e7ff",
        }
      : {
          bg: "#ffffff",
          branch: "#64748b",
          path: "#4f46e5",
          accent: "#0f766e",
          tipText: "#0f172a",
          tipMatch: "#d97706",
          nodeLabel: "#334155",
          bootText: "#64748b",
          scaleText: "#475569",
          nodeStroke: "#ffffff",
          mutPillBg: "#eef2ff",
          mutPillStroke: "#4f46e5",
          mutPillText: "#312e81",
        };
  }

  function parseBootMin(bootStr) {
    if (!bootStr) return null;
    const nums = String(bootStr)
      .split("/")
      .map((s) => parseFloat(s))
      .filter((n) => Number.isFinite(n));
    return nums.length ? Math.min(...nums) : null;
  }

  function createTreeView(containerEl, legendEl, hoverBarEl) {
    const state = {
      dataset: null,
      summaries: new Map(),
      selectedNodeId: null,
      compareAncId: null,
      compareDescId: null,
      comparePickStep: 0,
      mode: "phylogram",
      ladderize: "up",
      bootMode: "all",   // 'all' | 'lt95' | 'off'
      labelMode: "smart", // 'smart' | 'all' | 'off'
      colorByPP: true,
      zoom: 1.0,
      searchQuery: "",
      siteMap: null,
      activeTab: "sites",
      alignMode: false,
      fixedRowH: 20,
      showTipLabels: true,
      lastSvg: null,
      callbacks: {},
    };

    const defaultHint = "Hover a node or branch for details · Click any node to inspect";

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function updateData(dataset, summaries, opts = {}) {
      state.dataset = dataset;
      state.summaries = summaries || new Map();
      if (opts.selectedNodeId !== undefined) state.selectedNodeId = opts.selectedNodeId;
      if (opts.compareAncId !== undefined) state.compareAncId = opts.compareAncId;
      if (opts.compareDescId !== undefined) state.compareDescId = opts.compareDescId;
      if (opts.comparePickStep !== undefined) state.comparePickStep = opts.comparePickStep;
      if (opts.siteMap !== undefined) state.siteMap = opts.siteMap;
      if (opts.activeTab !== undefined) state.activeTab = opts.activeTab;
      if (opts.fixedRowH !== undefined) state.fixedRowH = opts.fixedRowH;
      if (opts.alignMode !== undefined) state.alignMode = opts.alignMode;
      if (opts.showTipLabels !== undefined) state.showTipLabels = opts.showTipLabels;
      render();
      resetHoverBar();
    }

    function setOptions(opts) {
      Object.assign(state, opts);
      render();
      if (opts.activeTab !== undefined || opts.comparePickStep !== undefined || opts.siteMap !== undefined) {
        resetHoverBar();
      }
    }

    function setHoverBar(html) {
      if (!hoverBarEl) return;
      hoverBarEl.innerHTML = html || defaultHint;
    }

    function resetHoverBar() {
      if (!hoverBarEl) return;
      if (state.siteMap) {
        hoverBarEl.innerHTML =
          `<strong>Site #${state.siteMap.site} (${state.siteMap.alphabet})</strong> · ` +
          `${state.siteMap.mutationCount} evolutionary transition${state.siteMap.mutationCount === 1 ? "" : "s"} mapped · Hover node or branch`;
      } else if (state.activeTab === "compare") {
        if (state.comparePickStep === 2 && state.compareAncId) {
          hoverBarEl.innerHTML =
            `<strong>Step 2/2:</strong> Starting from <strong>${esc(state.compareAncId)}</strong> — now click a <strong>2nd node or tip</strong>`;
        } else if (state.comparePickStep === 1 || !state.compareAncId || !state.compareDescId) {
          hoverBarEl.innerHTML =
            `<strong>Step 1/2:</strong> Click a <strong>1st node or extant tip</strong> on the tree (or click any branch directly)`;
        } else {
          hoverBarEl.innerHTML =
            `<strong>Comparing ${esc(state.compareAncId)} → ${esc(state.compareDescId)}</strong> · Click any node to start a new pick, click a branch, or click × to exit`;
        }
      } else {
        hoverBarEl.textContent = defaultHint;
      }
    }

    function computeLayout(tree, outgroupId) {
      Newick.ladderize(tree, state.ladderize);
      const nLeaves = tree.leaves.length;

      let rowH, padTop, padBottom, padLeft, labelMargin, hostW, plotW, W, H;
      const showAnyLabel = state.labelMode !== "off";
      if (state.alignMode) {
        rowH = state.fixedRowH || 20;
        padTop = rowH / 2;
        padBottom = rowH / 2;
        padLeft = showAnyLabel ? (state.siteMap ? 84 : 58) : (state.siteMap ? 40 : 22);
        labelMargin = 16;
        hostW = Math.max(240, containerEl.clientWidth || 300);
        plotW = Math.max(120, hostW - padLeft - labelMargin);
        W = padLeft + plotW + labelMargin;
        H = nLeaves * rowH;
      } else {
        rowH = Math.max(22, Math.round(27 * state.zoom));
        padTop = 24;
        padBottom = 36;
        padLeft = showAnyLabel ? (state.siteMap ? 92 : 66) : (state.siteMap ? 42 : 28);

        let maxLabelChars = 10;
        for (const l of tree.leaves) {
          let len = outgroupId && l.id === outgroupId ? l.id.length + 11 : l.id.length;
          if (state.siteMap) len += 5;
          if (len > maxLabelChars) maxLabelChars = len;
        }
        labelMargin = state.showTipLabels
          ? Math.min(300, Math.max(140, Math.ceil(maxLabelChars * 7.2) + 32))
          : 16;
        hostW = Math.max(440, containerEl.clientWidth || 540);
        plotW = Math.max(200, Math.round((hostW - padLeft - labelMargin) * Math.max(1, state.zoom * 0.85)));
        W = padLeft + plotW + labelMargin;
        H = padTop + Math.max(1, nLeaves - 1) * rowH + padBottom;
      }

      const displayOrder = Newick.getDisplayOrder(tree);
      const posMap = new Map();
      displayOrder.leaves.forEach((leaf, idx) => {
        posMap.set(leaf.id, { y: padTop + idx * rowH, x: 0 });
      });

      const heightMap = new Map();
      function calcPost(node) {
        if (node.isLeaf) {
          heightMap.set(node.id, 0);
          return;
        }
        let maxChildH = 0;
        for (const ch of node.children) {
          calcPost(ch);
          const chH = heightMap.get(ch.id) + 1;
          if (chH > maxChildH) maxChildH = chH;
        }
        heightMap.set(node.id, maxChildH);
        const firstY = posMap.get(node.children[0].id).y;
        const lastY = posMap.get(node.children[node.children.length - 1].id).y;
        posMap.set(node.id, { y: (firstY + lastY) / 2, x: 0 });
      }
      calcPost(tree.root);

      const usePhylogram = state.mode === "phylogram" && tree.maxDist > 0;
      const rootH = Math.max(1, heightMap.get(tree.root.id) || 1);

      for (const node of tree.nodes) {
        const p = posMap.get(node.id);
        if (usePhylogram) {
          p.x = padLeft + (node.distFromRoot / tree.maxDist) * plotW;
        } else {
          const h = heightMap.get(node.id) || 0;
          p.x = padLeft + ((rootH - h) / rootH) * plotW;
        }
      }

      return { W, H, padLeft, plotW, posMap, usePhylogram, rowH };
    }

    function renderLegend(usePhylogram, maxDist) {
      if (!legendEl) return;
      if (state.siteMap) {
        const sm = state.siteMap;
        const chips = sm.uniqueStates
          .slice(0, 12)
          .map(
            (st) =>
              `<span class="site-state-chip"><i class="sw" style="background:${st.color}"></i><strong class="mono">${esc(st.state)}</strong> <span class="muted">(${st.count})</span></span>`
          )
          .join("");
        legendEl.innerHTML = `
          <div class="tree-legend-row">
            <span class="leg-title">Site #${sm.site} (${sm.alphabet}):</span>
            ${chips}
            <span class="tree-scale-note"><strong>${sm.mutationCount}</strong> transition${sm.mutationCount === 1 ? "" : "s"}</span>
          </div>
        `;
        return;
      }

      const scaleTxt = usePhylogram && maxDist > 0
        ? `<span class="tree-scale-note">Depth: ${maxDist.toFixed(3)} subst/site</span>`
        : `<span class="tree-scale-note">Cladogram (equalized tips)</span>`;
      legendEl.innerHTML = `
        <div class="tree-legend-row">
          <span class="leg-title" title="Mean empirical Bayes posterior probability across non-gap sites">Node Mean Posterior Prob.:</span>
          <span class="leg-item"><i class="sw" style="background:#0f766e"></i>≥ 0.90</span>
          <span class="leg-item"><i class="sw" style="background:#0284c7"></i>0.80–0.90</span>
          <span class="leg-item"><i class="sw" style="background:#d97706"></i>0.50–0.80</span>
          <span class="leg-item"><i class="sw" style="background:#dc2626"></i>&lt; 0.50</span>
          ${scaleTxt}
        </div>
      `;
    }

    function render() {
      if (!containerEl || !state.dataset || !state.dataset.tree) return;
      const tree = state.dataset.tree;
      const outgroupId = state.dataset.runInfo?.cliOptions?.outgroup || null;
      const { W, H, padLeft, plotW, posMap, usePhylogram } = computeLayout(tree, outgroupId);
      const pal = getThemePalette();
      const q = (state.searchQuery || "").trim().toLowerCase();
      const sm = state.siteMap;
      const isCompareMode = state.activeTab === "compare" && !sm;

      // Highlight comparison path ONLY on the Branch Compare tab (when siteMap is OFF and both endpoints picked)
      const pathEdges = new Set();
      if (isCompareMode && state.comparePickStep === 0 && state.compareAncId && state.compareDescId) {
        const pathInfo = Newick.findPathBetween(tree, state.compareAncId, state.compareDescId);
        if (pathInfo && pathInfo.nodes.length > 1) {
          for (let i = 0; i < pathInfo.nodes.length - 1; i++) {
            const a = pathInfo.nodes[i].id;
            const b = pathInfo.nodes[i + 1].id;
            pathEdges.add(`${a}->${b}`);
            pathEdges.add(`${b}->${a}`);
          }
        }
      }

      const svg = el("svg", {
        viewBox: `0 0 ${W} ${H}`,
        width: W,
        height: H,
        class: "phylo-svg",
        role: "img",
        "aria-label": "Phylogenetic tree with ancestral node posterior probabilities",
      });

      svg.appendChild(
        el("style", {}, `
          .tree-branch { fill: none; stroke: ${pal.branch}; stroke-width: 1.6; stroke-linecap: round; stroke-linejoin: round; }
          .tree-branch.is-path { stroke: ${pal.path}; stroke-width: 2.8; }
          .tree-branch-hit { fill: none; stroke: transparent; stroke-width: 12; cursor: pointer; }
          .tree-tip-text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; font-size: 12px; fill: ${pal.tipText}; cursor: pointer; }
          .tree-tip-text.is-match { fill: ${pal.tipMatch}; font-weight: 700; }
          .tree-tip-text.is-compare { fill: ${pal.path}; font-weight: 700; text-decoration: underline; }
          .tree-node-lbl { font-family: Menlo, Consolas, monospace; font-size: 10.5px; font-weight: 600; fill: ${pal.nodeLabel}; paint-order: stroke; stroke: ${pal.bg}; stroke-width: 3.5px; stroke-linejoin: round; cursor: pointer; }
          .tree-node-lbl.is-selected { fill: ${pal.accent}; font-weight: 800; }
          .tree-boot-lbl { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; font-size: 9.5px; font-weight: 600; fill: ${pal.bootText}; paint-order: stroke; stroke: ${pal.bg}; stroke-width: 3px; stroke-linejoin: round; pointer-events: none; }
          .tree-mut-rect { fill: ${pal.mutPillBg}; stroke: ${pal.mutPillStroke}; stroke-width: 1; rx: 3; }
          .tree-mut-text { font-family: Menlo, Consolas, monospace; font-size: 9.5px; font-weight: 700; fill: ${pal.mutPillText}; pointer-events: none; }
          .tree-scale-text { font-family: Menlo, Consolas, monospace; font-size: 10.5px; fill: ${pal.scaleText}; }
        `)
      );

      const branchLayer = el("g", { class: "layer-branches" });
      const bootLayer = el("g", { class: "layer-boot" });
      const mutLayer = el("g", { class: "layer-mutations" });
      const nodeLayer = el("g", { class: "layer-nodes" });
      const labelLayer = el("g", { class: "layer-labels" });
      const placedLabels = [];
      const placedMutPills = [];

      for (const node of tree.nodes) {
        if (!node.parent) continue;
        const pPos = posMap.get(node.parent.id);
        const cPos = posMap.get(node.id);
        const mut = sm ? sm.mutations.get(node.id) : null;
        const isPath = mut ? true : pathEdges.has(`${node.parent.id}->${node.id}`);
        const d = `M ${pPos.x.toFixed(1)} ${pPos.y.toFixed(1)} V ${cPos.y.toFixed(1)} H ${cPos.x.toFixed(1)}`;

        branchLayer.appendChild(
          el("path", { d, class: isPath ? "tree-branch is-path" : "tree-branch" })
        );

        const hit = el("path", { d, class: "tree-branch-hit" });
        hit.addEventListener("mouseenter", () => {
          if (mut) {
            const syn = mut.synStatus ? ` (${mut.synStatus})` : "";
            setHoverBar(
              `<strong>Site ${sm.site} Transition:</strong> ` +
                `<code>${esc(mut.fromState)}</code> (${esc(node.parent.id)}, ${mut.fromProb.toFixed(3)}) → ` +
                `<code>${esc(mut.toState)}</code> (${esc(node.id)}, ${mut.isExtant ? "extant" : mut.toProb.toFixed(3)})${esc(syn)}`
            );
          } else {
            const hint = state.activeTab === "compare"
              ? "Click to compare this branch directly"
              : "Click to select node · Shift+Click to compare branch";
            setHoverBar(
              `<strong>Branch:</strong> ${esc(node.parent.id)} → ${esc(node.id)} · ` +
                `Length: <span class="mono">${node.length.toFixed(5)}</span> · <em>${hint}</em>`
            );
          }
        });
        hit.addEventListener("mouseleave", resetHoverBar);
        hit.addEventListener("click", (evt) => {
          evt.stopPropagation();
          if ((state.activeTab === "compare" || evt.shiftKey) && state.callbacks.onSelectBranch) {
            state.callbacks.onSelectBranch(node.parent.id, node.id);
          } else if (!node.isLeaf && state.dataset.probs[node.id] && state.callbacks.onSelectNode) {
            state.callbacks.onSelectNode(node.id);
          } else if (node.parent && state.dataset.probs[node.parent.id] && state.callbacks.onSelectNode) {
            state.callbacks.onSelectNode(node.parent.id);
          }
        });
        branchLayer.appendChild(hit);

        const segLen = cPos.x - pPos.x;

        if (state.bootMode !== "off" && !node.isLeaf && node.bootstrap && segLen >= 20) {
          const minBoot = parseBootMin(node.bootstrap);
          const showThisBoot = state.bootMode === "all" || (minBoot !== null && minBoot < 95);
          if (showThisBoot) {
            const bx = pPos.x + segLen * 0.48;
            const by = cPos.y + 11;
            bootLayer.appendChild(
              el("text", { x: bx.toFixed(1), y: by.toFixed(1), "text-anchor": "middle", class: "tree-boot-lbl" }, node.bootstrap)
            );
          }
        }

        // Draw evolutionary transition pill on mutated branches when Site Map is active
        if (mut) {
          const mx = pPos.x + Math.max(10, segLen * 0.5);
          const my = cPos.y - 8;
          const collides = placedMutPills.some((p) => Math.abs(p.x - mx) < 38 && Math.abs(p.y - my) < 13);
          if (!collides || segLen >= 28) {
            placedMutPills.push({ x: mx, y: my });
            const pillW = Math.max(26, mut.label.length * 5.8 + 8);
            const pillH = 13;
            mutLayer.appendChild(
              el("rect", {
                x: (mx - pillW / 2).toFixed(1),
                y: (my - pillH + 3).toFixed(1),
                width: pillW.toFixed(1),
                height: pillH,
                class: "tree-mut-rect",
              })
            );
            mutLayer.appendChild(
              el(
                "text",
                {
                  x: mx.toFixed(1),
                  y: my.toFixed(1),
                  "text-anchor": "middle",
                  class: "tree-mut-text",
                },
                mut.label
              )
            );
          }
        }
      }

      for (const node of tree.nodes) {
        const pos = posMap.get(node.id);
        if (node.isLeaf) {
          const isMatch = q && node.id.toLowerCase().includes(q);
          const isCmp = isCompareMode && (node.id === state.compareAncId || node.id === state.compareDescId);
          const isOut = outgroupId && node.id === outgroupId;
          const tipState = sm ? sm.nodeStates.get(node.id) : null;
          const tipFill = tipState
            ? tipState.isGap
              ? "#94a3b8"
              : GeneticCode.getResidueColor(tipState.state, sm.alphabet)
            : isCmp
              ? pal.path
              : pal.branch;

          if (isCmp) {
            nodeLayer.appendChild(
              el("circle", {
                cx: pos.x.toFixed(1),
                cy: pos.y.toFixed(1),
                r: 7.2,
                fill: "none",
                stroke: pal.path,
                "stroke-width": 1.8,
              })
            );
          }

          const tipDot = el("circle", {
            cx: pos.x.toFixed(1),
            cy: pos.y.toFixed(1),
            r: tipState ? 4.4 : isCmp ? 4.2 : 2.6,
            fill: tipFill,
            stroke: tipState ? pal.nodeStroke : "none",
            "stroke-width": tipState ? 1.2 : 0,
          });
          nodeLayer.appendChild(tipDot);

          if (state.showTipLabels) {
            const txtClass = [
              "tree-tip-text",
              isMatch ? "is-match" : "",
              isCmp ? "is-compare" : "",
            ].filter(Boolean).join(" ");

            const statePrefix = tipState ? `[${tipState.state}] ` : "";
            const displayTxt = `${statePrefix}${node.id}${isOut ? " [outgroup]" : ""}`;
            const tipText = el(
              "text",
              { x: (pos.x + 8).toFixed(1), y: (pos.y + 3.5).toFixed(1), class: txtClass },
              displayTxt
            );
            tipText.addEventListener("mouseenter", () => {
              const stTxt = tipState ? ` · Site ${sm.site}: <code>${esc(tipState.state)}</code>` : "";
              let tipHint = `Click to inspect parent ${esc(node.parent?.id || "")}`;
              if (isCompareMode) {
                if (state.comparePickStep === 2 && state.compareAncId) {
                  tipHint = node.id === state.compareAncId
                    ? "1st point selected · Click a different node or tip"
                    : `Click as 2nd point (compare ${esc(state.compareAncId)} → ${esc(node.id)})`;
                } else {
                  tipHint = "Click as 1st comparison point";
                }
              }
              setHoverBar(
                `<strong>Extant Tip:</strong> ${esc(node.id)}${stTxt} · ` +
                  `Length: <span class="mono">${node.length.toFixed(5)}</span> · <em>${tipHint}</em>`
              );
            });
            tipText.addEventListener("mouseleave", resetHoverBar);
            tipText.addEventListener("click", (evt) => {
              evt.stopPropagation();
              if (evt.shiftKey && state.callbacks.onSelectTip) {
                state.callbacks.onSelectTip(node.id, true);
              } else if (isCompareMode && state.callbacks.onPickCompareNode) {
                state.callbacks.onPickCompareNode(node.id);
              } else if (state.activeTab === "compare" && state.callbacks.onSelectTip) {
                state.callbacks.onSelectTip(node.id, evt.shiftKey);
              } else if (node.parent && state.dataset.probs[node.parent.id] && state.callbacks.onSelectNode) {
                state.callbacks.onSelectNode(node.parent.id);
              }
            });
            labelLayer.appendChild(tipText);
          }
        } else {
          const summary = state.summaries.get(node.id);
          const meanPP = summary ? summary.meanPP : null;
          const nodeState = sm ? sm.nodeStates.get(node.id) : null;

          const fill = nodeState
            ? nodeState.isGap
              ? "#94a3b8"
              : GeneticCode.getResidueColor(nodeState.state, sm.alphabet)
            : state.colorByPP && meanPP !== null
              ? GeneticCode.confidenceColor(meanPP)
              : pal.accent;

          const isSelected = !isCompareMode && node.id === state.selectedNodeId;
          const isCmp = isCompareMode && (node.id === state.compareAncId || node.id === state.compareDescId);
          const isPick1st = isCompareMode && state.comparePickStep === 2 && node.id === state.compareAncId;
          const isMatch = q && node.id.toLowerCase().includes(q);

          const onNodeHover = () => {
            if (nodeState) {
              setHoverBar(
                `<strong>${esc(node.id)}</strong> (${node.leafCount} tips) · ` +
                  `Site ${sm.site}: <code>${esc(nodeState.state)}</code> (Prob. ${nodeState.prob.toFixed(4)})` +
                  (node.bootstrap ? ` · Boot: ${esc(node.bootstrap)}` : "")
              );
              return;
            }
            const ppTxt = summary ? summary.meanPP.toFixed(3) : "—";
            const ambTxt = summary ? `${summary.ambiguousCount} ambig · ${summary.gapCount} gaps` : "No table";
            const bootTxt = node.bootstrap ? ` · Support: ${esc(node.bootstrap)}` : "";
            let cmpHint = "";
            if (isCompareMode) {
              if (state.comparePickStep === 2 && state.compareAncId) {
                cmpHint = node.id === state.compareAncId
                  ? " · <em>1st point selected · Click a 2nd node or tip</em>"
                  : ` · <em>Click as 2nd point (compare ${esc(state.compareAncId)} → ${esc(node.id)})</em>`;
              } else {
                cmpHint = " · <em>Click as 1st point (or click × above to exit Compare)</em>";
              }
            }
            setHoverBar(
              `<strong>${esc(node.id)}</strong> (${node.leafCount} tips) · ` +
                `Mean Posterior Prob.: <span class="mono">${ppTxt}</span> · ${ambTxt}${bootTxt}${cmpHint}`
            );
          };
          const onNodeClick = (evt) => {
            evt.stopPropagation();
            if (evt.shiftKey && state.callbacks.onSelectBranch && state.selectedNodeId && state.selectedNodeId !== node.id) {
              state.callbacks.onSelectBranch(state.selectedNodeId, node.id);
            } else if (isCompareMode && state.callbacks.onPickCompareNode) {
              state.callbacks.onPickCompareNode(node.id);
            } else if (state.callbacks.onSelectNode) {
              state.callbacks.onSelectNode(node.id);
            }
          };

          if (isSelected) {
            nodeLayer.appendChild(
              el("circle", {
                cx: pos.x.toFixed(1),
                cy: pos.y.toFixed(1),
                r: 9.5,
                fill: "none",
                stroke: pal.accent,
                "stroke-width": 2.4,
              })
            );
          } else if (isCmp) {
            nodeLayer.appendChild(
              el("circle", {
                cx: pos.x.toFixed(1),
                cy: pos.y.toFixed(1),
                r: 9.0,
                fill: "none",
                stroke: pal.path,
                "stroke-width": 2.2,
              })
            );
          } else if (isMatch) {
            nodeLayer.appendChild(
              el("circle", {
                cx: pos.x.toFixed(1),
                cy: pos.y.toFixed(1),
                r: 8.5,
                fill: "none",
                stroke: pal.path,
                "stroke-width": 1.6,
                "stroke-dasharray": "2,2",
              })
            );
          }

          const circle = el("circle", {
            cx: pos.x.toFixed(1),
            cy: pos.y.toFixed(1),
            r: isSelected || isCmp ? 6.2 : 5.2,
            fill,
            stroke: pal.nodeStroke,
            "stroke-width": 1.6,
            style: "pointer-events:none",
          });
          nodeLayer.appendChild(circle);

          // Generous click target above branch lines for effortless single-node selection
          const nodeHit = el("circle", {
            cx: pos.x.toFixed(1),
            cy: pos.y.toFixed(1),
            r: 12,
            fill: "transparent",
            style: "cursor:pointer",
          });
          nodeHit.addEventListener("mouseenter", onNodeHover);
          nodeHit.addEventListener("mouseleave", resetHoverBar);
          nodeHit.addEventListener("click", onNodeClick);
          nodeLayer.appendChild(nodeHit);

          const showNodeId = state.labelMode !== "off";
          const wantLabel = (showNodeId || nodeState || isPick1st) && state.dataset.probs[node.id];
          if (wantLabel) {
            const baseLbl = showNodeId
              ? nodeState
                ? `${node.id} [${nodeState.state}]`
                : node.id
              : nodeState
                ? `[${nodeState.state}]`
                : node.id;
            const labelTxt = isPick1st ? `${baseLbl} [1st]` : baseLbl;
            const lx = pos.x - 7;
            const ly = pos.y - 6.5;
            const collidesLabel = placedLabels.some((p) => Math.abs(p.x - lx) < 48 && Math.abs(p.y - ly) < 12);
            const collidesMut = placedMutPills.some((p) => Math.abs(p.x - (lx - 18)) < 36 && Math.abs(p.y - ly) < 14);
            const forceShow = isSelected || isCmp || isMatch || state.labelMode === "all";
            if ((!collidesLabel && !collidesMut) || forceShow) {
              placedLabels.push({ x: lx, y: ly });
              const lbl = el(
                "text",
                {
                  x: lx.toFixed(1),
                  y: ly.toFixed(1),
                  "text-anchor": "end",
                  class: isSelected ? "tree-node-lbl is-selected" : "tree-node-lbl",
                },
                labelTxt
              );
              lbl.addEventListener("mouseenter", onNodeHover);
              lbl.addEventListener("mouseleave", resetHoverBar);
              lbl.addEventListener("click", onNodeClick);
              labelLayer.appendChild(lbl);
            }
          }
        }
      }

      if (!state.alignMode && usePhylogram && tree.maxDist > 0) {
        const rawStep = tree.maxDist * 0.2;
        const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
        const niceUnits = [1, 2, 5, 10];
        let stepVal = niceUnits[0] * mag;
        for (const u of niceUnits) {
          if (u * mag >= rawStep * 0.7) {
            stepVal = u * mag;
            break;
          }
        }
        const barPx = (stepVal / tree.maxDist) * plotW;
        const barY = H - 14;
        const scaleG = el("g", { class: "layer-scale" });
        scaleG.appendChild(
          el("line", {
            x1: padLeft,
            y1: barY,
            x2: (padLeft + barPx).toFixed(1),
            y2: barY,
            stroke: pal.branch,
            "stroke-width": 1.6,
          })
        );
        scaleG.appendChild(
          el("text", { x: (padLeft + barPx + 6).toFixed(1), y: barY + 3.5, class: "tree-scale-text" }, String(Number(stepVal.toPrecision(2))))
        );
        svg.appendChild(scaleG);
      }

      svg.appendChild(branchLayer);
      svg.appendChild(bootLayer);
      svg.appendChild(nodeLayer);
      svg.appendChild(labelLayer);
      svg.appendChild(mutLayer);

      containerEl.innerHTML = "";
      containerEl.appendChild(svg);
      state.lastSvg = svg;
      renderLegend(usePhylogram, tree.maxDist);
      resetHoverBar();
    }

    return {
      setCallbacks,
      updateData,
      setOptions,
      render,
      getSvg: () => state.lastSvg,
    };
  }

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.TreeView = { createTreeView };
})(typeof window !== "undefined" ? window : globalThis);
