/* SVG, PNG, FASTA, TSV, clipboard, and Standalone HTML exporters */
(function (root) {
  "use strict";

  const Parser = root.AncseqViewer.Parser;

  function triggerDownload(blob, filename) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function downloadText(text, filename, mime = "text/plain;charset=utf-8") {
    triggerDownload(new Blob([text], { type: mime }), filename);
  }

  async function copyText(text) {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      await navigator.clipboard.writeText(text);
      return true;
    }
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.style.position = "fixed";
    ta.style.left = "-9999px";
    document.body.appendChild(ta);
    ta.select();
    document.execCommand("copy");
    ta.remove();
    return true;
  }

  function serializeSvg(svgEl) {
    if (!svgEl) return null;
    const clone = svgEl.cloneNode(true);
    clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
    clone.setAttribute("xmlns:xlink", "http://www.w3.org/1999/xlink");
    const vb = clone.getAttribute("viewBox");
    if (vb && (!clone.getAttribute("width") || !clone.getAttribute("height"))) {
      const parts = vb.split(/\s+/).map(Number);
      if (parts.length === 4) {
        clone.setAttribute("width", String(parts[2]));
        clone.setAttribute("height", String(parts[3]));
      }
    }
    // Insert white background rect so exported SVG/PNG has crisp paper background
    const bg = document.createElementNS("http://www.w3.org/2000/svg", "rect");
    bg.setAttribute("x", "0");
    bg.setAttribute("y", "0");
    bg.setAttribute("width", "100%");
    bg.setAttribute("height", "100%");
    bg.setAttribute("fill", "#ffffff");
    clone.insertBefore(bg, clone.firstChild);
    return new XMLSerializer().serializeToString(clone);
  }

  function exportSvg(svgEl, filename) {
    const str = serializeSvg(svgEl);
    if (!str) return false;
    downloadText('<?xml version="1.0" encoding="UTF-8"?>\n' + str, filename, "image/svg+xml;charset=utf-8");
    return true;
  }

  function exportPng(svgEl, filename, scale = 2) {
    return new Promise((resolve, reject) => {
      const str = serializeSvg(svgEl);
      if (!str) return reject(new Error("No SVG available."));
      const img = new Image();
      const blob = new Blob([str], { type: "image/svg+xml;charset=utf-8" });
      const url = URL.createObjectURL(blob);
      img.onload = () => {
        const w = (img.width || 800) * scale;
        const h = (img.height || 500) * scale;
        const canvas = document.createElement("canvas");
        canvas.width = w;
        canvas.height = h;
        const ctx = canvas.getContext("2d");
        ctx.fillStyle = "#ffffff";
        ctx.fillRect(0, 0, w, h);
        ctx.drawImage(img, 0, 0, w, h);
        URL.revokeObjectURL(url);
        canvas.toBlob((pngBlob) => {
          if (!pngBlob) return reject(new Error("PNG encoding failed."));
          triggerDownload(pngBlob, filename);
          resolve(true);
        }, "image/png");
      };
      img.onerror = () => {
        URL.revokeObjectURL(url);
        reject(new Error("Could not render SVG for PNG export."));
      };
      img.src = url;
    });
  }

  async function fetchAssetText(url) {
    const resp = await fetch(url);
    if (!resp.ok) throw new Error(`Failed to fetch asset ${url}: ${resp.status}`);
    return resp.text();
  }

  function escapeScriptContent(js) {
    return js.replace(/<\/script/gi, "<\\/script");
  }

  async function exportStandaloneHtml(dataset) {
    if (!dataset) throw new Error("No dataset loaded.");
    const fflate = root.fflate;
    if (!fflate) throw new Error("fflate library missing.");

    // Compress dataset into gzip+base64 payload
    const bundle = Parser.toSerializable(dataset);
    const jsonBytes = new TextEncoder().encode(JSON.stringify(bundle));
    const gzBytes = fflate.gzipSync(jsonBytes, { level: 6 });
    const b64Payload = Parser.uint8ToBase64(gzBytes);

    // Gather HTML template, CSS, and JS (from inline elements if already standalone, else fetch)
    const isAlreadyStandalone = !!document.getElementById("ancseq-inline-style");
    let cssText = "";
    const scriptChunks = [];
    let docClone;

    if (isAlreadyStandalone) {
      cssText = document.getElementById("ancseq-inline-style").textContent;
      document.querySelectorAll("script[data-ancseq-bundle]").forEach((sc) => {
        scriptChunks.push(sc.textContent);
      });
      docClone = document.documentElement.cloneNode(true);
    } else {
      const scriptUrls = Array.from(document.querySelectorAll("script[data-ancseq-bundle]")).map((s) =>
        s.getAttribute("src")
      );
      const [htmlText, css, ...scripts] = await Promise.all([
        fetchAssetText("index.html"),
        fetchAssetText("css/style.css"),
        ...scriptUrls.map((u) => fetchAssetText(u)),
      ]);
      cssText = css;
      for (const s of scripts) scriptChunks.push(s);
      const parsedDoc = new DOMParser().parseFromString(htmlText, "text/html");
      docClone = parsedDoc.documentElement;
    }

    docClone.querySelector("#ancseq-embedded-data")?.remove();
    docClone.querySelector("#ancseq-embedded-zip")?.remove();
    const toastClone = docClone.querySelector("#toast");
    if (toastClone) toastClone.setAttribute("hidden", "");
    docClone.querySelector(".demo-section")?.setAttribute("hidden", "");
    docClone.querySelectorAll(".brand-link").forEach((a) => a.setAttribute("href", "#top"));
    const head = docClone.querySelector("head");
    const body = docClone.querySelector("body");
    docClone.querySelectorAll('script[src="vendor/3Dmol-min.js"]').forEach((sc) => {
      sc.setAttribute("src", "https://yusugihara.github.io/ancseq-viewer/vendor/3Dmol-min.js");
      sc.setAttribute("async", "");
    });

    // Replace stylesheet link with inline style
    head.querySelectorAll('link[rel="stylesheet"]').forEach((l) => l.remove());
    const styleTag = document.createElement("style");
    styleTag.id = "ancseq-inline-style";
    styleTag.textContent = cssText;
    head.appendChild(styleTag);

    // Update page title
    const titleEl = head.querySelector("title");
    if (titleEl) {
      titleEl.textContent = `ancseq-viewer · ${dataset.name} (${dataset.mode})`;
    }

    // Remove old bundle scripts
    body.querySelectorAll("script[data-ancseq-bundle]").forEach((s) => s.remove());

    // Add embedded data tag before scripts
    const dataTag = document.createElement("script");
    dataTag.id = "ancseq-embedded-data";
    dataTag.type = "application/gzip-base64";
    dataTag.textContent = b64Payload;
    body.appendChild(dataTag);

    // Inline all scripts safely
    for (const code of scriptChunks) {
      const sc = document.createElement("script");
      sc.setAttribute("data-ancseq-bundle", "1");
      sc.textContent = escapeScriptContent(code);
      body.appendChild(sc);
    }

    const html = "<!DOCTYPE html>\n" + docClone.outerHTML;
    const safeName = (dataset.name || "ancseq_run").replace(/[^A-Za-z0-9_.-]+/g, "_");
    downloadText(html, `ancseq-viewer_${safeName}.html`, "text/html;charset=utf-8");
    return true;
  }

  const api = {
    downloadText,
    copyText,
    exportSvg,
    exportPng,
    exportStandaloneHtml,
  };

  root.AncseqViewer = root.AncseqViewer || {};
  root.AncseqViewer.Exporter = api;
})(typeof window !== "undefined" ? window : globalThis);
