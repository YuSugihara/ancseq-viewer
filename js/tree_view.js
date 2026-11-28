/* Theme-aware interactive SVG phylogenetic tree renderer */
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

  function getThemePalette() {
    const isDark = typeof document !== "undefined" && document.documentElement.dataset.theme === "dark";
    return isDark
      ? {
          bg: "#111827",
          branch: "#64748b",
          path: "#fb7185",
          accent: "#14b8a6",
          tipText: "#f1f5f9",
          tipMatch: "#fb7185",
          nodeLabel: "#cbd5e1",
          nodeLabelBg: "rgba(17, 24, 39, 0.86)",
          bootText: "#94a3b8",
          scaleText: "#94a3b8",
          nodeStroke: "#111827",
        }
      : {
          bg: "#ffffff",
          branch: "#64748b",
          path: "#e11d48",
          accent: "#0f766e",
          tipText: "#0f172a",
          tipMatch: "#e11d48",
          nodeLabel: "#334155",
          nodeLabelBg: "rgba(255, 255, 255, 0.88)",
          bootText: "#64748b",
          scaleText: "#475569",
          nodeStroke: "#ffffff",
        };
  }

  function createTreeView(containerEl, legendEl, tooltipEl) {
    const state = {
      dataset: null,
      summaries: new Map(),
      selectedNodeId: null,
      compareAncId: null,
      compareDescId: null,
      mode: "phylogram",
      ladderize: "up",
      showBootstrap: true,
      showNodeLabels: true,
      colorByPP: true,
      zoom: 1.0,
      searchQuery: "",
      lastSvg: null,
      callbacks: {},
    };

    function setCallbacks(cbs) {
      state.callbacks = cbs || {};
    }

    function updateData(dataset, summaries, opts = {}) {
      state.dataset = dataset;
      state.summaries = summaries || new Map();
      if (opts.selectedNodeId !== undefined) state.selectedNodeId = opts.selectedNodeId;
      if (opts.compareAncId !== undefined) state.compareAncId = opts.compareAncId;
      if (opts.compareDescId !== undefined) state.compareDescId = opts.compareDescId;
      render();
    }

    function setOptions(opts) {
      Object.assign(state, opts);
      render();
    }

    function computeLayout(tree, outgroupId) {
      Newick.ladderize(tree, state.ladderize);

      const nLeaves = tree.leaves.length;
      const rowH = Math.max(20, Math.round(26 * state.zoom));
      const padTop = 24;
      const padBottom = 36;
      const padLeft = state.showNodeLabels ? 58 : 26;

      let maxLabelChars = 10;
      for (const l of tree.leaves) {
        const dispLen = outgroupId && l.id === outgroupId ? l.id.length + 11 : l.id.length;
        if (dispLen > maxLabelChars) maxLabelChars = dispLen;
      }
      const labelMargin = Math.min(280, Math.max(135, Math.ceil(maxLabelChars * 7.2) + 28));
      const hostW = Math.max(460, containerEl.clientWidth || 540);
      const plotW = Math.max(210, Math.round((hostW - padLeft - labelMargin) * Math.max(1, state.zoom * 0.85)));
      const W = padLeft + plotW + labelMargin;
      const H = padTop + Math.max(1, nLeaves - 1) * rowH + padBottom;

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

      return { W, H, padLeft, plotW, posMap, usePhylogram };
    }

    function showTooltip(evt, html) {
      if (!tooltipEl) return;
      tooltipEl.innerHTML = html;
      tooltipEl.hidden = false;
      const rect = containerEl.getBoundingClientRect();
      const x = evt.clientX - rect.left + 12;
      const y = evt.clientY - rect.top - 10;
      tooltipEl.style.left = `${Math.max(8, Math.min(rect.width - 220, x))}px`;
      tooltipEl.style.top = `${Math.max(8, y)}px`;
    }

    function hideTooltip() {
      if (tooltipEl) tooltipEl.hidden = true;
    }

    function renderLegend(usePhylogram, maxDist) {
      if (!legendEl) return;
      const stops = [0.4, 0.55, 0.7, 0.85, 0.95, 1.0].map((v) => GeneticCode.confidenceColor(v));
      const grad = `linear-gradient(90deg, ${stops.join(", ")})`;
      const scaleTxt = usePhylogram && maxDist > 0
        ? `<span class="tree-scale-note">Depth: ${maxDist.toFixed(3)} subst/site</span>`
        : `<span class="tree-scale-note">Cladogram (equalized tips)</span>`;
      legendEl.innerHTML = `
        <div class="tree-legend-row">
          <span class="leg-title">Node Mean PP:</span>
          <span class="pp-grad-bar" style="background:${grad}"></span>
          <span class="pp-grad-labels"><span>&lt;0.5</span><span>0.75</span><span>0.90</span><span>1.0</span></span>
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

      const pathEdges = new Set();
      if (state.compareAncId && state.compareDescId) {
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
          .tree-tip-text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; font-size: 11.5px; fill: ${pal.tipText}; cursor: pointer; }
          .tree-tip-text.is-match { fill: ${pal.tipMatch}; font-weight: 700; }
          .tree-tip-text.is-compare { fill: ${pal.accent}; font-weight: 700; text-decoration: underline; }
          .tree-node-lbl { font-family: Menlo, Consolas, monospace; font-size: 9.5px; font-weight: 600; fill: ${pal.nodeLabel}; paint-order: stroke; stroke: ${pal.bg}; stroke-width: 3.5px; stroke-linejoin: round; cursor: pointer; }
          .tree-node-lbl.is-selected { fill: ${pal.accent}; font-weight: 800; }
          .tree-boot-lbl { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; font-size: 9px; font-weight: 600; fill: ${pal.bootText}; paint-order: stroke; stroke: ${pal.bg}; stroke-width: 3px; stroke-linejoin: round; pointer-events: none; }
          .tree-scale-text { font-family: Menlo, Consolas, monospace; font-size: 10px; fill: ${pal.scaleText}; }
        `)
      );

      const branchLayer = el("g", { class: "layer-branches" });
      const bootLayer = el("g", { class: "layer-boot" });
      const nodeLayer = el("g", { class: "layer-nodes" });
      const labelLayer = el("g", { class: "layer-labels" });
      const placedLabels = [];

      for (const node of tree.nodes) {
        if (!node.parent) continue;
        const pPos = posMap.get(node.parent.id);
        const cPos = posMap.get(node.id);
        const isPath = pathEdges.has(`${node.parent.id}->${node.id}`);
        const d = `M ${pPos.x.toFixed(1)} ${pPos.y.toFixed(1)} V ${cPos.y.toFixed(1)} H ${cPos.x.toFixed(1)}`;

        branchLayer.appendChild(
          el("path", { d, class: isPath ? "tree-branch is-path" : "tree-branch" })
        );

        const hit = el("path", { d, class: "tree-branch-hit" });
        hit.addEventListener("mouseenter", (evt) => {
          showTooltip(
            evt,
            `<strong>Branch: ${node.parent.id} → ${node.id}</strong><br>` +
              `Length: ${node.length.toFixed(5)}<br>` +
              `<em>Click to compare this branch</em>`
          );
        });
        hit.addEventListener("mouseleave", hideTooltip);
        hit.addEventListener("click", (evt) => {
          evt.stopPropagation();
          if (state.callbacks.onSelectBranch) {
            state.callbacks.onSelectBranch(node.parent.id, node.id);
          }
        });
        branchLayer.appendChild(hit);

        // Place bootstrap support cleanly below the horizontal branch segment when wide enough
        if (state.showBootstrap && !node.isLeaf && node.bootstrap) {
          const segLen = cPos.x - pPos.x;
          if (segLen >= 20) {
            const bx = pPos.x + segLen * 0.48;
            const by = cPos.y + 10.5;
            bootLayer.appendChild(
              el("text", { x: bx.toFixed(1), y: by.toFixed(1), "text-anchor": "middle", class: "tree-boot-lbl" }, node.bootstrap)
            );
          }
        }
      }

      for (const node of tree.nodes) {
        const pos = posMap.get(node.id);
        if (node.isLeaf) {
          const isMatch = q && node.id.toLowerCase().includes(q);
          const isCmp = node.id === state.compareAncId || node.id === state.compareDescId;
          const isOut = outgroupId && node.id === outgroupId;
          nodeLayer.appendChild(
            el("circle", {
              cx: pos.x.toFixed(1),
              cy: pos.y.toFixed(1),
              r: isCmp ? 3.8 : 2.6,
              fill: isCmp ? pal.path : pal.branch,
            })
          );

          const txtClass = [
            "tree-tip-text",
            isMatch ? "is-match" : "",
            isCmp ? "is-compare" : "",
          ].filter(Boolean).join(" ");

          const displayTxt = isOut ? `${node.id} [outgroup]` : node.id;
          const tipText = el(
            "text",
            { x: (pos.x + 7).toFixed(1), y: (pos.y + 3.5).toFixed(1), class: txtClass },
            displayTxt
          );
          tipText.addEventListener("mouseenter", (evt) => {
            showTooltip(
              evt,
              `<strong>Extant Tip: ${node.id}</strong><br>` +
                `Branch length: ${node.length.toFixed(5)}<br>` +
                `<em>Click to compare from ${state.selectedNodeId || "ancestor"}</em>`
            );
          });
          tipText.addEventListener("mouseleave", hideTooltip);
          tipText.addEventListener("click", (evt) => {
            evt.stopPropagation();
            if (state.callbacks.onSelectTip) {
              state.callbacks.onSelectTip(node.id, evt.shiftKey);
            }
          });
          labelLayer.appendChild(tipText);
        } else {
          const summary = state.summaries.get(node.id);
          const meanPP = summary ? summary.meanPP : null;
          const fill = state.colorByPP && meanPP !== null
            ? GeneticCode.confidenceColor(meanPP)
            : pal.accent;
          const isSelected = node.id === state.selectedNodeId;
          const isCmp = node.id === state.compareAncId || node.id === state.compareDescId;
          const isMatch = q && node.id.toLowerCase().includes(q);

          const onNodeHover = (evt) => {
            const ppTxt = summary ? summary.meanPP.toFixed(3) : "—";
            const ambTxt = summary ? `${summary.ambiguousCount} ambig · ${summary.gapCount} gaps` : "No probability table";
            const bootTxt = node.bootstrap ? `<br>Support: ${node.bootstrap}` : "";
            showTooltip(
              evt,
              `<strong>${node.id}</strong> (${node.leafCount} tips)<br>` +
                `Mean PP: ${ppTxt}<br>${ambTxt}${bootTxt}<br>` +
                `<em>Click to inspect · Shift+Click to compare</em>`
            );
          };
          const onNodeClick = (evt) => {
            evt.stopPropagation();
            if (evt.shiftKey && state.callbacks.onSelectBranch && state.selectedNodeId && state.selectedNodeId !== node.id) {
              state.callbacks.onSelectBranch(state.selectedNodeId, node.id);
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
                "stroke-width": 2.2,
              })
            );
          } else if (isCmp || isMatch) {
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
            r: isSelected ? 6.0 : 5.0,
            fill,
            stroke: pal.nodeStroke,
            "stroke-width": 1.6,
            style: "cursor:pointer",
          });
          circle.addEventListener("mouseenter", onNodeHover);
          circle.addEventListener("mouseleave", hideTooltip);
          circle.addEventListener("click", onNodeClick);
          nodeLayer.appendChild(circle);

          if (state.showNodeLabels && state.dataset.probs[node.id]) {
            const lx = pos.x - 7;
            const ly = pos.y - 6.5;
            const collides = placedLabels.some((p) => Math.abs(p.x - lx) < 42 && Math.abs(p.y - ly) < 12);
            if (!collides || isSelected) {
              placedLabels.push({ x: lx, y: ly });
              const lbl = el(
                "text",
                {
                  x: lx.toFixed(1),
                  y: ly.toFixed(1),
                  "text-anchor": "end",
                  class: isSelected ? "tree-node-lbl is-selected" : "tree-node-lbl",
                },
                node.id
              );
              lbl.addEventListener("mouseenter", onNodeHover);
              lbl.addEventListener("mouseleave", hideTooltip);
              lbl.addEventListener("click", onNodeClick);
              labelLayer.appendChild(lbl);
            }
          }
        }
      }

      if (usePhylogram && tree.maxDist > 0) {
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

      containerEl.innerHTML = "";
      containerEl.appendChild(svg);
      state.lastSvg = svg;
      renderLegend(usePhylogram, tree.maxDist);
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
