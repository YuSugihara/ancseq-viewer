/* Newick parser and phylogenetic tree utilities */
(function (root) {
  "use strict";

  function stripComments(str) {
    // Remove Newick [...] comments outside of quotes
    let out = "";
    let inQuote = null;
    let inComment = 0;
    for (let i = 0; i < str.length; i++) {
      const ch = str[i];
      if (inComment > 0) {
        if (ch === "[") inComment++;
        else if (ch === "]") inComment--;
        continue;
      }
      if (inQuote) {
        out += ch;
        if (ch === inQuote && str[i - 1] !== "\\") {
          inQuote = null;
        }
      } else {
        if (ch === "'" || ch === '"') {
          inQuote = ch;
          out += ch;
        } else if (ch === "[") {
          inComment = 1;
        } else {
          out += ch;
        }
      }
    }
    return out;
  }

  function tokenize(newick) {
    const clean = stripComments(newick.trim());
    const tokens = [];
    let i = 0;
    while (i < clean.length) {
      const ch = clean[i];
      if (/\s/.test(ch)) {
        i++;
        continue;
      }
      if (ch === "(" || ch === ")" || ch === "," || ch === ":" || ch === ";") {
        tokens.push({ type: ch, value: ch });
        i++;
        continue;
      }
      if (ch === "'" || ch === '"') {
        const q = ch;
        let val = "";
        i++;
        while (i < clean.length) {
          if (clean[i] === q) {
            if (clean[i + 1] === q) {
              val += q;
              i += 2;
              continue;
            }
            i++;
            break;
          }
          val += clean[i];
          i++;
        }
        tokens.push({ type: "STR", value: val });
        continue;
      }
      let val = "";
      while (i < clean.length) {
        const c = clean[i];
        if (/\s/.test(c) || c === "(" || c === ")" || c === "," || c === ":" || c === ";") {
          break;
        }
        val += c;
        i++;
      }
      tokens.push({ type: "STR", value: val });
    }
    return tokens;
  }

  function parseNewick(newickStr) {
    if (!newickStr || !newickStr.trim()) {
      throw new Error("Empty Newick tree string.");
    }
    const tokens = tokenize(newickStr);
    let pos = 0;

    function peek() {
      return tokens[pos] || null;
    }
    function next() {
      return tokens[pos++] || null;
    }

    function parseSubtree() {
      const node = {
        label: "",
        length: 0,
        hasLength: false,
        children: [],
        origChildren: [],
        parent: null,
        bootstrap: null,
      };

      const tok = peek();
      if (tok && tok.type === "(") {
        next(); // consume '('
        if (peek() && peek().type !== ")") {
          while (true) {
            const child = parseSubtree();
            child.parent = node;
            node.children.push(child);
            if (peek() && peek().type === ",") {
              next();
            } else {
              break;
            }
          }
        }
        if (!peek() || peek().type !== ")") {
          throw new Error("Malformed Newick: missing closing ')'.");
        }
        next(); // consume ')'
      }

      if (peek() && peek().type === "STR") {
        node.label = next().value;
      }

      if (peek() && peek().type === ":") {
        next(); // consume ':'
        if (peek() && peek().type === "STR") {
          const parsed = Number.parseFloat(next().value);
          if (Number.isFinite(parsed)) {
            node.length = Math.max(0, parsed);
            node.hasLength = true;
          }
        }
      }

      node.origChildren = node.children.slice();
      return node;
    }

    const rootNode = parseSubtree();
    if (peek() && peek().type === ";") next();
    return indexTree(rootNode);
  }

  function indexTree(rootNode) {
    const nodes = [];
    const leaves = [];
    const internalNodes = [];
    const byId = new Map();
    let autoIdx = 1;

    function walk(node, parent, depth, distFromRoot) {
      node.parent = parent;
      node.depth = depth;
      node.distFromRoot = distFromRoot;
      node.isLeaf = node.children.length === 0;

      let candidateId = node.label ? node.label.trim() : "";
      if (!candidateId || byId.has(candidateId)) {
        if (node.isLeaf && candidateId) {
          let suffix = 2;
          while (byId.has(`${candidateId}_${suffix}`)) suffix++;
          candidateId = `${candidateId}_${suffix}`;
        } else {
          const prefix = parent === null ? "Root" : "Node_";
          while (byId.has(`${prefix}${autoIdx}`) || (prefix === "Root" && byId.has("Root"))) {
            autoIdx++;
          }
          candidateId = prefix === "Root" && !byId.has("Root") ? "Root" : `${prefix}${autoIdx++}`;
        }
      }
      node.id = candidateId;
      byId.set(node.id, node);
      nodes.push(node);

      if (node.isLeaf) {
        node.leafCount = 1;
        node.leafNames = [node.id];
        leaves.push(node);
      } else {
        internalNodes.push(node);
        let count = 0;
        const leafNames = [];
        for (const ch of node.children) {
          walk(ch, node, depth + 1, distFromRoot + (ch.length || 0));
          count += ch.leafCount;
          for (const ln of ch.leafNames) leafNames.push(ln);
        }
        node.leafCount = count;
        node.leafNames = leafNames;
      }
    }

    walk(rootNode, null, 0, 0);

    let maxDist = 0;
    let maxDepth = 0;
    for (const n of nodes) {
      if (n.distFromRoot > maxDist) maxDist = n.distFromRoot;
      if (n.depth > maxDepth) maxDepth = n.depth;
    }

    return {
      root: rootNode,
      nodes,
      leaves,
      internalNodes,
      byId,
      maxDist,
      maxDepth,
    };
  }

  function refreshMetrics(tree) {
    let maxDist = 0;
    let maxDepth = 0;
    const leaves = [];
    const internalNodes = [];
    const nodes = [];

    function walk(node, parent, depth, distFromRoot) {
      node.parent = parent;
      node.depth = depth;
      node.distFromRoot = distFromRoot;
      node.isLeaf = node.children.length === 0;
      nodes.push(node);
      if (distFromRoot > maxDist) maxDist = distFromRoot;
      if (depth > maxDepth) maxDepth = depth;
      if (node.isLeaf) {
        node.leafCount = 1;
        node.leafNames = [node.id];
        leaves.push(node);
      } else {
        internalNodes.push(node);
        let count = 0;
        const names = [];
        for (const ch of node.children) {
          walk(ch, node, depth + 1, distFromRoot + (ch.length || 0));
          count += ch.leafCount;
          for (const nm of ch.leafNames) names.push(nm);
        }
        node.leafCount = count;
        node.leafNames = names;
      }
    }

    walk(tree.root, null, 0, 0);
    tree.nodes = nodes;
    tree.leaves = leaves;
    tree.internalNodes = internalNodes;
    tree.maxDist = maxDist;
    tree.maxDepth = maxDepth;
    return tree;
  }

  function canonicalSplitKey(subset, allLeavesSorted) {
    const subsetSet = new Set(subset);
    if (subsetSet.size === 0 || subsetSet.size === allLeavesSorted.length) {
      return null;
    }
    const sideA = [];
    const sideB = [];
    for (const leaf of allLeavesSorted) {
      if (subsetSet.has(leaf)) sideA.push(leaf);
      else sideB.push(leaf);
    }
    if (sideA.length < sideB.length) return sideA.join("\0");
    if (sideB.length < sideA.length) return sideB.join("\0");
    const sA = sideA.join("\0");
    const sB = sideB.join("\0");
    return sA <= sB ? sA : sB;
  }

  function mapBootstrapSupport(asrTree, bootTree) {
    if (!asrTree || !bootTree) return 0;
    const allLeaves = asrTree.leaves.map((l) => l.id).sort();
    const bootLeaves = bootTree.leaves.map((l) => l.id).sort();
    if (allLeaves.length !== bootLeaves.length) return 0;
    for (let i = 0; i < allLeaves.length; i++) {
      if (allLeaves[i] !== bootLeaves[i]) return 0;
    }

    const supportMap = new Map();
    for (const node of bootTree.internalNodes) {
      if (node === bootTree.root) continue;
      const lbl = (node.label || "").trim();
      if (!lbl) continue;
      const key = canonicalSplitKey(node.leafNames, bootLeaves);
      if (key) supportMap.set(key, lbl);
    }

    let matched = 0;
    for (const node of asrTree.internalNodes) {
      if (node === asrTree.root) continue;
      const key = canonicalSplitKey(node.leafNames, allLeaves);
      if (key && supportMap.has(key)) {
        node.bootstrap = supportMap.get(key);
        matched++;
      }
    }
    return matched;
  }

  function ladderize(tree, direction) {
    if (!tree || !tree.root) return tree;
    function sortRec(node) {
      if (node.isLeaf) return;
      for (const ch of node.children) sortRec(ch);
      if (direction === "none") {
        node.children = node.origChildren.slice();
      } else if (direction === "up") {
        // Larger clades at the top
        node.children.sort((a, b) => b.leafCount - a.leafCount);
      } else if (direction === "down") {
        // Larger clades at the bottom
        node.children.sort((a, b) => a.leafCount - b.leafCount);
      }
    }
    sortRec(tree.root);
    return refreshMetrics(tree);
  }

  function findPathBetween(tree, idA, idB) {
    if (!tree) return null;
    const nodeA = tree.byId.get(idA);
    const nodeB = tree.byId.get(idB);
    if (!nodeA || !nodeB) return null;

    const ancestorsA = [];
    const ancestorSetA = new Set();
    let cur = nodeA;
    while (cur) {
      ancestorsA.push(cur);
      ancestorSetA.add(cur);
      cur = cur.parent;
    }

    const pathFromB = [];
    let lca = nodeB;
    while (lca && !ancestorSetA.has(lca)) {
      pathFromB.push(lca);
      lca = lca.parent;
    }
    if (!lca) return null;

    const pathFromA = [];
    let totalLength = 0;
    for (const n of ancestorsA) {
      pathFromA.push(n);
      if (n === lca) break;
      totalLength += n.length || 0;
    }
    for (const n of pathFromB) {
      totalLength += n.length || 0;
    }

    const ordered = pathFromA.concat(pathFromB.slice().reverse());
    const isDirectDescendant = lca === nodeA;
    return {
      lca,
      nodes: ordered,
      totalLength,
      isDirectDescendant,
      steps: ordered.length - 1,
    };
  }

  function getDisplayOrder(tree) {
    // Returns leaves in top-to-bottom display order, and internal nodes in pre-order
    const leaves = [];
    const internals = [];
    function walk(node) {
      if (node.isLeaf) {
        leaves.push(node);
      } else {
        internals.push(node);
        for (const ch of node.children) walk(ch);
      }
    }
    if (tree && tree.root) walk(tree.root);
    return { leaves, internals };
  }

  const api = {
    parseNewick,
    mapBootstrapSupport,
    ladderize,
    findPathBetween,
    getDisplayOrder,
    refreshMetrics,
  };

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.Newick = api;
  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
