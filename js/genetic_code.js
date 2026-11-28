/* Genetic code, amino acid chemistry, and publication-safe color palettes */
(function (root) {
  "use strict";

  const NUCLEOTIDES = ["A", "C", "G", "T"];

  const AMINO_ACIDS = [
    "A", "R", "N", "D", "C",
    "Q", "E", "G", "H", "I",
    "L", "K", "M", "F", "P",
    "S", "T", "W", "Y", "V",
  ];

  const CODONS = [];
  for (const n1 of NUCLEOTIDES) {
    for (const n2 of NUCLEOTIDES) {
      for (const n3 of NUCLEOTIDES) {
        CODONS.push(n1 + n2 + n3);
      }
    }
  }

  // Standard genetic code (NCBI Table 1, matching Biopython Seq.translate())
  const CODON_TO_AA = {
    TTT: "F", TTC: "F", TTA: "L", TTG: "L",
    TCT: "S", TCC: "S", TCA: "S", TCG: "S",
    TAT: "Y", TAC: "Y", TAA: "*", TAG: "*",
    TGT: "C", TGC: "C", TGA: "*", TGG: "W",
    CTT: "L", CTC: "L", CTA: "L", CTG: "L",
    CCT: "P", CCC: "P", CCA: "P", CCG: "P",
    CAT: "H", CAC: "H", CAA: "Q", CAG: "Q",
    CGT: "R", CGC: "R", CGA: "R", CGG: "R",
    ATT: "I", ATC: "I", ATA: "I", ATG: "M",
    ACT: "T", ACC: "T", ACA: "T", ACG: "T",
    AAT: "N", AAC: "N", AAA: "K", AAG: "K",
    AGT: "S", AGC: "S", AGA: "R", AGG: "R",
    GTT: "V", GTC: "V", GTA: "V", GTG: "V",
    GCT: "A", GCC: "A", GCA: "A", GCG: "A",
    GAT: "D", GAC: "D", GAA: "E", GAG: "E",
    GGT: "G", GGC: "G", GGA: "G", GGG: "G",
  };

  const AA_NAMES = {
    A: "Alanine", R: "Arginine", N: "Asparagine", D: "Aspartate",
    C: "Cysteine", Q: "Glutamine", E: "Glutamate", G: "Glycine",
    H: "Histidine", I: "Isoleucine", L: "Leucine", K: "Lysine",
    M: "Methionine", F: "Phenylalanine", P: "Proline", S: "Serine",
    T: "Threonine", W: "Tryptophan", Y: "Tyrosine", V: "Valine",
    "*": "Stop", "-": "Gap", X: "Unknown",
  };

  const AA_GROUP = {
    A: "hydrophobic", V: "hydrophobic", I: "hydrophobic", L: "hydrophobic",
    M: "hydrophobic", F: "aromatic", W: "aromatic", Y: "aromatic",
    K: "positive", R: "positive", H: "positive",
    D: "negative", E: "negative",
    S: "polar", T: "polar", N: "polar", Q: "polar",
    C: "cysteine", G: "special", P: "special",
    "*": "stop", "-": "gap",
  };

  const AA_COLORS = {
    // Hydrophobic (ocean slate-blue)
    A: "#2563eb", V: "#2563eb", I: "#2563eb", L: "#2563eb", M: "#1d4ed8",
    // Aromatic (indigo-cyan)
    F: "#0891b2", W: "#0891b2", Y: "#0e7490",
    // Positive (rose-coral)
    K: "#e11d48", R: "#e11d48", H: "#f43f5e",
    // Negative (violet)
    D: "#7c3aed", E: "#7c3aed",
    // Polar uncharged (emerald-teal)
    S: "#059669", T: "#059669", N: "#0d9488", Q: "#0d9488",
    // Special / Cysteine
    C: "#d97706",
    G: "#64748b",
    P: "#ca8a04",
    // Stop / Gap
    "*": "#991b1b",
    "-": "#cbd5e1",
  };

  const DNA_COLORS = {
    A: "#059669",
    C: "#0284c7",
    G: "#d97706",
    T: "#e11d48",
    U: "#e11d48",
    "-": "#cbd5e1",
  };

  function translateCodon(codon) {
    if (!codon) return "?";
    const c = codon.toUpperCase();
    if (c === "---" || c === "-") return "-";
    return CODON_TO_AA[c] || "X";
  }

  function getResidueColor(state, alphabet) {
    if (!state) return "#94a3b8";
    const s = state.toUpperCase();
    if (s === "-" || s === "---") return "#cbd5e1";
    if (alphabet === "DNA") {
      return DNA_COLORS[s] || "#64748b";
    }
    if (alphabet === "CODON") {
      const aa = translateCodon(s);
      return AA_COLORS[aa] || "#64748b";
    }
    return AA_COLORS[s] || "#64748b";
  }

  function hexToRgb(hex) {
    const clean = hex.replace("#", "");
    return [
      parseInt(clean.slice(0, 2), 16),
      parseInt(clean.slice(2, 4), 16),
      parseInt(clean.slice(4, 6), 16),
    ];
  }

  function lerpColor(hexA, hexB, t) {
    const clamped = Math.max(0, Math.min(1, t));
    const [r1, g1, b1] = hexToRgb(hexA);
    const [r2, g2, b2] = hexToRgb(hexB);
    const r = Math.round(r1 + (r2 - r1) * clamped);
    const g = Math.round(g1 + (g2 - g1) * clamped);
    const b = Math.round(b1 + (b2 - b1) * clamped);
    return `rgb(${r}, ${g}, ${b})`;
  }

  // Viridian -> Teal -> Amber -> Rose-Coral scientific confidence gradient
  function confidenceColor(pp) {
    if (pp === null || pp === undefined || Number.isNaN(pp)) return "#94a3b8";
    const v = Math.max(0, Math.min(1, pp));
    if (v >= 0.90) return lerpColor("#0d9488", "#0f766e", (v - 0.90) / 0.10);
    if (v >= 0.75) return lerpColor("#d97706", "#0d9488", (v - 0.75) / 0.15);
    if (v >= 0.50) return lerpColor("#e11d48", "#d97706", (v - 0.50) / 0.25);
    return "#e11d48";
  }

  function confidenceBandColor(pp) {
    if (pp >= 0.90) return "#0f766e";
    if (pp >= 0.80) return "#0d9488";
    if (pp >= 0.50) return "#d97706";
    return "#e11d48";
  }

  function confidenceLabel(pp) {
    if (pp >= 0.90) return "Very high (≥0.90)";
    if (pp >= 0.80) return "High (0.80–0.90)";
    if (pp >= 0.50) return "Moderate (0.50–0.80)";
    return "Low (<0.50)";
  }

  const api = {
    NUCLEOTIDES,
    AMINO_ACIDS,
    CODONS,
    CODON_TO_AA,
    AA_NAMES,
    AA_GROUP,
    AA_COLORS,
    DNA_COLORS,
    translateCodon,
    getResidueColor,
    confidenceColor,
    confidenceBandColor,
    confidenceLabel,
  };

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.GeneticCode = api;
  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
