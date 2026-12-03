/* ClinVar network explorer: the ego network of one disease, gene or variant.
 *
 *   disease -> diseases sharing a P/LP variant (or a gene)      precomputed pairs, notebook 1.4
 *   gene    -> genes sharing a disease                          walked here from 1.3's gene edges
 *   variant -> variants sharing a disease                       walked here from 1.3's allele edges
 *
 * Everything the page knows about the data goes through the "data access" block
 * (search, getItem, getNeighbours, sharedBetween). When this moves into Gen2Phen those become
 * API calls and the drawing code does not change.
 *
 * An item is identified by a ref {kind, id}: kind is "disease" | "gene" | "variant"; id is the
 * MedGen CUI, the gene symbol, or the ClinVar AlleleID (as a string).
 */
(function () {
  "use strict";

  const NET = window.CLINVAR_NET;
  const statusEl = document.getElementById("status");
  if (!NET || typeof d3 === "undefined") {
    statusEl.textContent = "Data not loaded. Run: python scripts/build_disease_explorer_data.py";
    return;
  }

  const fmt = d3.format(",");
  const keyOf = (ref) => `${ref.kind}:${ref.id}`;
  const plural = (n, word) => `${fmt(n)} ${word}${n === 1 ? "" : "s"}`;

  // ================================================================ data access
  // ---- diseases
  const diseases = NET.nodes.map(([cui, name, category, nAlleles, nGenes], i) => ({
    i, cui, name, category, nAlleles, nGenes, lower: name.toLowerCase(),
  }));
  const diseaseByCui = new Map(diseases.map((n) => [n.cui, n]));
  const diseaseAdj = {}; // layer -> per disease [{j, nShared, jaccard}]

  function diseaseAdjacency(layer) {
    if (!diseaseAdj[layer]) {
      const adj = diseases.map(() => []);
      for (const [a, b, n, j] of NET.layers[layer].edges) {
        adj[a].push({ j: b, nShared: n, jaccard: j / 1e6 });
        adj[b].push({ j: a, nShared: n, jaccard: j / 1e6 });
      }
      diseaseAdj[layer] = adj;
    }
    return diseaseAdj[layer];
  }

  // ---- genes (always loaded, small)
  const G = NET.genes;
  const geneIndex = new Map(G.symbols.map((s, i) => [s, i]));
  const geneLowerIndex = new Map(G.symbols.map((s, i) => [s.toLowerCase(), i]));
  const geneDis = (g) => G.dis.slice(G.disOffsets[g], G.disOffsets[g + 1]);
  let diseaseGenes = null; // disease -> gene indices, built on first use
  function genesOfDisease(d) {
    if (!diseaseGenes) diseaseGenes = invert(G.disOffsets, G.dis, diseases.length);
    return diseaseGenes[d];
  }

  // ---- variants (22 MB, loaded on demand)
  let V = null;
  let variantsPromise = null;
  let variantIndex = null; // AlleleID string -> row
  let variantLower = null;
  let diseaseVariants = null;
  function loadVariants() {
    if (!variantsPromise) {
      variantsPromise = new Promise((resolve, reject) => {
        const s = document.createElement("script");
        s.src = "variants_data.js";
        s.onload = () => {
          V = window.CLINVAR_VARIANTS;
          if (!V) return reject(new Error("variants_data.js did not define CLINVAR_VARIANTS"));
          variantIndex = new Map(V.alleleId.map((a, i) => [String(a), i]));
          variantLower = V.name.map((n) => n.toLowerCase());
          resolve(V);
        };
        s.onerror = () => reject(new Error("variants_data.js not found"));
        document.head.append(s);
      });
      variantsPromise.catch(() => {});
    }
    return variantsPromise;
  }
  const variantDis = (v) => V.dis.slice(V.disOffsets[v], V.disOffsets[v + 1]);
  function variantsOfDisease(d) {
    if (!diseaseVariants) diseaseVariants = invert(V.disOffsets, V.dis, diseases.length);
    return diseaseVariants[d];
  }
  // a gene string that is a real symbol, not "-" or a region description such as "subset of 12 genes"
  const validGene = (s) => !!s && s !== "-" && !/\s/.test(s);
  function variantLabel(v) {
    const name = V.name[v];
    const m = name.match(/^[^(]*\(([^)]+)\):(.+)$/); // NM_x.y(GENE):c.123A>G (p.X) -> GENE c.123A>G (p.X)
    return m ? `${m[1]} ${m[2]}` : name || `Allele ${V.alleleId[v]}`;
  }

  /** CSR owner->members inverted to member->owners, as arrays of owner indices. */
  function invert(offsets, members, nMembers) {
    const out = Array.from({ length: nMembers }, () => []);
    for (let o = 0; o + 1 < offsets.length; o++) {
      for (let k = offsets[o]; k < offsets[o + 1]; k++) out[members[k]].push(o);
    }
    return out;
  }

  /** Sorted-array intersection. */
  function intersect(a, b) {
    const out = [];
    let i = 0, j = 0;
    while (i < a.length && j < b.length) {
      if (a[i] === b[j]) { out.push(a[i]); i++; j++; } else if (a[i] < b[j]) i++; else j++;
    }
    return out;
  }

  /** One item as the page shows it. Returns null when unknown (or variants not loaded). */
  function getItem(ref, layer) {
    if (ref.kind === "disease") {
      const n = diseaseByCui.get(ref.id);
      if (!n) return null;
      const L = NET.layers[layer];
      return {
        kind: "disease", id: n.cui, idx: n.i, key: keyOf(ref), name: n.name, label: n.name,
        degree: L.degree[n.i], group: L.module[n.i], category: n.category,
        nAlleles: n.nAlleles, nGenes: n.nGenes,
      };
    }
    if (ref.kind === "gene") {
      const g = geneIndex.get(ref.id);
      if (g === undefined) return null;
      return {
        kind: "gene", id: ref.id, idx: g, key: keyOf(ref), name: ref.id, label: ref.id,
        degree: G.degree[g], group: null, nDiseases: G.disOffsets[g + 1] - G.disOffsets[g],
        nVariants: G.nVariants[g],
      };
    }
    if (ref.kind === "variant") {
      if (!V) return null;
      const v = variantIndex.get(String(ref.id));
      if (v === undefined) return null;
      const gene = V.geneTable[V.gene[v]];
      return {
        kind: "variant", id: String(V.alleleId[v]), idx: v, key: keyOf(ref), name: V.name[v],
        label: variantLabel(v), degree: V.degree[v], group: validGene(gene) ? gene : null, gene,
        type: V.typeTable[V.type[v]], significance: V.sigTable[V.sig[v]],
        nDiseases: V.disOffsets[v + 1] - V.disOffsets[v],
      };
    }
    return null;
  }

  /** Everything of kind `to` linked to `ref` (default: the same kind), strongest first. */
  function getNeighbours(ref, layer, to = ref.kind) {
    const c = getItem(ref, layer);
    if (!c) return [];
    if (to !== ref.kind) return crossNeighbours(c, to, layer);
    let out;
    if (ref.kind === "disease") {
      out = diseaseAdjacency(layer)[c.idx].map((e) => ({
        ...getItem({ kind: "disease", id: diseases[e.j].cui }, layer), nShared: e.nShared, jaccard: e.jaccard,
      }));
    } else {
      // walk centre -> its diseases -> their members, counting shared diseases per member
      const own = ref.kind === "gene" ? geneDis(c.idx) : variantDis(c.idx);
      const members = ref.kind === "gene" ? genesOfDisease : variantsOfDisease;
      const size = ref.kind === "gene"
        ? (g) => G.disOffsets[g + 1] - G.disOffsets[g]
        : (v) => V.disOffsets[v + 1] - V.disOffsets[v];
      const count = new Map();
      for (const d of own) for (const m of members(d)) if (m !== c.idx) count.set(m, (count.get(m) || 0) + 1);
      out = [];
      for (const [m, n] of count) {
        const id = ref.kind === "gene" ? G.symbols[m] : String(V.alleleId[m]);
        const item = getItem({ kind: ref.kind, id }, layer);
        item.nShared = n;
        item.jaccard = n / (own.length + size(m) - n);
        out.push(item);
      }
    }
    for (const d of out) d.same = c.group !== null && d.group === c.group;
    out.sort((x, y) => y.nShared - x.nShared || y.jaccard - x.jaccard || (y.same - x.same) || byId(x, y));
    return out;
  }
  const byId = (x, y) => (x.kind === "variant" ? +x.id - +y.id : x.id < y.id ? -1 : x.id > y.id ? 1 : 0);

  let geneVariants = null; // gene index -> variant rows whose GeneSymbol is that gene
  function variantsOfGene(g) {
    if (!geneVariants) {
      geneVariants = G.symbols.map(() => []);
      const tableToGene = V.geneTable.map((s) => (geneIndex.has(s) ? geneIndex.get(s) : -1));
      for (let v = 0; v < V.gene.length; v++) { const gi = tableToGene[V.gene[v]]; if (gi >= 0) geneVariants[gi].push(v); }
    }
    return geneVariants[g];
  }

  /**
   * Links to another kind. All need the variant file.
   *   disease -> gene     genes implicated in the disease; weight = its P/LP variants in that gene
   *   gene    -> disease  diseases the gene is implicated in; weight = the gene's P/LP variants in it
   *   disease -> variant  the disease's P/LP variants (no weight; ranked by how many diseases each has)
   *   gene    -> variant  the variants in the gene (same)
   *   variant -> disease  its diseases (no weight; ranked by each disease's variant count)
   *   variant -> gene     every gene linked to the variant's diseases; weight = diseases in common
   * `size` is what the circle shows: P/LP variants for a disease, diseases for a gene or variant.
   */
  function crossNeighbours(c, to, layer) {
    const count = new Map(); // target index -> weight (null = unweighted)
    const add = (m, w = 1) => count.set(m, (count.get(m) || 0) + w);
    const from = c.kind;
    if (from === "disease" && to === "gene") {
      for (const v of variantsOfDisease(c.idx)) { const g = geneIndex.get(V.geneTable[V.gene[v]]); if (g !== undefined) add(g); }
      for (const g of genesOfDisease(c.idx)) if (!count.has(g)) add(g); // edge from 1.3 with no counted variant
    } else if (from === "gene" && to === "disease") {
      for (const v of variantsOfGene(c.idx)) for (const d of variantDis(v)) add(d);
      for (const d of geneDis(c.idx)) if (!count.has(d)) add(d);
    } else if (from === "disease" && to === "variant") {
      for (const v of variantsOfDisease(c.idx)) count.set(v, null);
    } else if (from === "gene" && to === "variant") {
      for (const v of variantsOfGene(c.idx)) count.set(v, null);
    } else if (from === "variant" && to === "disease") {
      for (const d of variantDis(c.idx)) count.set(d, null);
    } else if (from === "variant" && to === "gene") {
      for (const d of variantDis(c.idx)) for (const g of genesOfDisease(d)) add(g);
    }
    const out = [];
    for (const [m, w] of count) {
      const id = to === "disease" ? diseases[m].cui : to === "gene" ? G.symbols[m] : String(V.alleleId[m]);
      const item = getItem({ kind: to, id }, layer);
      item.nShared = w;
      item.jaccard = null;
      item.size = to === "disease" ? item.nAlleles : item.nDiseases;
      item.same = from === "variant" && to === "gene" && item.id === c.gene;
      out.push(item);
    }
    out.sort((x, y) => (y.nShared || 0) - (x.nShared || 0) || (y.same - x.same) || y.size - x.size || byId(x, y));
    return out;
  }

  /** What links a pair, as {kind, idx[]}. Null when nothing useful can be listed (or variants are not loaded). */
  function sharedRefs(a, b, layer) {
    if (a.kind !== b.kind) {
      const pair = `${a.kind}>${b.kind}`;
      if (pair === "variant>gene") return { kind: "disease", idx: intersect(variantDis(a.idx), geneDis(b.idx)) };
      if (pair === "disease>gene") return { kind: "variant", idx: variantsOfDisease(a.idx).filter((v) => V.geneTable[V.gene[v]] === b.id) };
      if (pair === "gene>disease") return { kind: "variant", idx: variantsOfGene(a.idx).filter((v) => variantDis(v).includes(b.idx)) };
      return null;
    }
    if (a.kind === "gene") return { kind: "disease", idx: intersect(geneDis(a.idx), geneDis(b.idx)) };
    if (a.kind === "variant") return { kind: "disease", idx: intersect(variantDis(a.idx), variantDis(b.idx)) };
    if (layer === "gene") return { kind: "gene", idx: intersect(genesOfDisease(a.idx), genesOfDisease(b.idx)) };
    if (V) return { kind: "variant", idx: intersect(variantsOfDisease(a.idx), variantsOfDisease(b.idx)) };
    return null; // shared variants of two diseases need the variant file
  }

  /** The same, as display names (tooltip). */
  function sharedBetween(a, b, layer) {
    const r = sharedRefs(a, b, layer);
    return r && r.idx.map((i) => nameOf(r.kind, i));
  }
  const nameOf = (kind, i) => (kind === "disease" ? diseases[i].name : kind === "gene" ? G.symbols[i] : variantLabel(i));
  const refOf = (kind, i) => ({ kind, id: kind === "disease" ? diseases[i].cui : kind === "gene" ? G.symbols[i] : String(V.alleleId[i]) });

  /** Every whitespace-separated token must appear (so "BRCA2 c.5946del" finds the HGVS name). */
  function search(query, limits = { disease: 5, gene: 5, variant: 6 }) {
    const q = query.trim().toLowerCase();
    const res = { disease: [], gene: [], variant: [], variantsPending: false };
    if (q.length < 2) return res;
    const tokens = q.split(/\s+/);
    const deg = NET.layers.variant.degree;
    const wordStart = (s, pos) => pos === 0 || /[\s,(;:/.-]/.test(s[pos - 1]);
    // position of the first token if every token is present, else -1
    const matchAll = (hay) => {
      for (let k = 1; k < tokens.length; k++) if (hay.indexOf(tokens[k]) < 0) return -1;
      return hay.indexOf(tokens[0]);
    };
    const rankOf = (hay, pos) => (pos === 0 ? 1 : wordStart(hay, pos) ? 2 : 3);
    // highlight the first token inside whatever label is displayed
    const hl = (label) => {
      const i = label.toLowerCase().indexOf(tokens[0]);
      return i < 0 ? null : [i, i + tokens[0].length];
    };

    let hits = [];
    for (const n of diseases) {
      const cuiHit = n.cui.toLowerCase() === q;
      const pos = cuiHit ? 0 : matchAll(n.lower);
      if (pos < 0) continue;
      hits.push({ ref: { kind: "disease", id: n.cui }, label: n.name, hl: hl(n.name),
        meta: `${n.cui} · ${fmt(deg[n.i])} links`,
        rank: cuiHit ? 0 : rankOf(n.lower, pos), deg: deg[n.i], len: n.name.length });
    }
    res.disease = top(hits, limits.disease);

    hits = [];
    if (tokens.length === 1) {
      G.symbols.forEach((s, g) => {
        const l = s.toLowerCase();
        const pos = l.indexOf(q);
        if (pos < 0) return;
        hits.push({ ref: { kind: "gene", id: s }, label: s, hl: [pos, pos + q.length],
          meta: `${fmt(G.disOffsets[g + 1] - G.disOffsets[g])} diseases · ${fmt(G.nVariants[g])} variants`,
          rank: l === q ? 0 : pos === 0 ? 1 : 3, deg: G.degree[g], len: s.length });
      });
    }
    res.gene = top(hits, limits.gene);
    res.exactGene = geneLowerIndex.has(q);
    res.variantLike = /^\d+$/.test(q) || /(^|[\s:(])[cpgnm]\.|>|:/.test(q);

    if (!V) { res.variantsPending = true; return res; }
    hits = [];
    const idHit = tokens.length === 1 ? variantIndex.get(q) : undefined;
    if (idHit !== undefined) hits.push(variantHit(idHit, 0));
    for (let v = 0; v < variantLower.length; v++) {
      if (v === idHit) continue;
      const pos = matchAll(variantLower[v]);
      if (pos >= 0) hits.push(variantHit(v, rankOf(variantLower[v], pos)));
    }
    res.variantTotal = hits.length;
    res.variant = top(hits, limits.variant);
    for (const h of res.variant) { h.label = variantLabel(h.v); h.hl = hl(h.label); }
    return res;

    function variantHit(v, rank) {
      return { v, ref: { kind: "variant", id: String(V.alleleId[v]) },
        meta: `Allele ${V.alleleId[v]} · ${plural(V.disOffsets[v + 1] - V.disOffsets[v], "disease")}`,
        title: V.name[v], rank, deg: V.degree[v], len: V.name[v].length };
    }
    function top(list, n) {
      list.sort((a, b) => a.rank - b.rank || b.deg - a.deg || a.len - b.len);
      return list.slice(0, n);
    }
  }

  // ================================================================ state
  const state = { ref: null, to: "disease", layer: "variant", topN: 40, mesh: false, history: [] };
  const csvBtn = document.getElementById("csv");
  let tableNow = null; // what the table currently shows, for the CSV download

  const KIND_TEXT = {
    disease: {
      one: "disease", many: "diseases", Title: "Disease",
      unit: () => (state.layer === "variant" ? "variants" : "genes"),
    },
    gene: { one: "gene", many: "genes", Title: "Gene", unit: () => "diseases" },
    variant: { one: "variant", many: "variants", Title: "Variant", unit: () => "diseases" },
  };
  const T = () => KIND_TEXT[state.ref ? state.ref.kind : "disease"];

  // ================================================================ search box
  const q = document.getElementById("q");
  const list = document.getElementById("results");
  let active = -1;
  let options = [];
  let searchTimer = null;

  function renderResults() {
    const text = q.value.trim();
    list.replaceChildren();
    options = [];
    if (text.length < 2) { closeList(); return; }
    // re-render when the variant file arrives, but only if the list is still open
    const reopen = () => { if (!list.hidden) renderResults(); };
    if (!V && !variantsFailed) loadVariants().then(reopen, () => { variantsFailed = true; reopen(); });
    const res = search(text);
    // an exact gene symbol puts genes first; something that looks like HGVS or an AlleleID puts variants first
    const groups = [["disease", "Diseases"], ["gene", "Genes"], ["variant", "Variants"]];
    const first = res.exactGene ? "gene" : res.variantLike ? "variant" : "disease";
    groups.sort((a, b) => (b[0] === first) - (a[0] === first));
    for (const [kind, title] of groups) {
      const items = res[kind];
      const head = document.createElement("li");
      head.className = "group";
      head.setAttribute("role", "presentation");
      head.textContent = kind === "variant" && res.variantTotal > items.length
        ? `${title} · ${fmt(res.variantTotal)} matches, best ${items.length} shown` : title;
      if (kind === "variant" && res.variantsPending) {
        list.append(head, note(variantsFailed ? "Variant data could not be loaded." : "Loading variants…"));
        continue;
      }
      if (!items.length) continue;
      list.append(head);
      for (const h of items) {
        const idx = options.length;
        options.push(h);
        const li = document.createElement("li");
        li.id = `opt-${idx}`;
        li.setAttribute("role", "option");
        const name = document.createElement("span");
        name.className = "opt-name";
        if (h.hl) {
          const m = document.createElement("mark");
          m.textContent = h.label.slice(h.hl[0], h.hl[1]);
          name.append(h.label.slice(0, h.hl[0]), m, h.label.slice(h.hl[1]));
        } else name.textContent = h.label;
        if (h.title) li.title = h.title;
        const meta = document.createElement("span");
        meta.className = "meta";
        meta.textContent = h.meta;
        li.append(name, meta);
        li.addEventListener("mousedown", (ev) => { ev.preventDefault(); choose(idx); });
        list.append(li);
      }
    }
    if (!options.length && !res.variantsPending) list.append(note("Nothing matches that name, symbol or ID."));
    active = options.length ? 0 : -1;
    markActive();
    list.hidden = false;
    q.setAttribute("aria-expanded", "true");
  }
  function note(text) {
    const li = document.createElement("li");
    li.className = "note";
    li.setAttribute("aria-disabled", "true");
    li.textContent = text;
    return li;
  }
  function closeList() { list.hidden = true; q.setAttribute("aria-expanded", "false"); }
  function markActive() {
    list.querySelectorAll('[role="option"]').forEach((li) => li.setAttribute("aria-selected", String(li.id === `opt-${active}`)));
    if (active >= 0) {
      q.setAttribute("aria-activedescendant", `opt-${active}`);
      document.getElementById(`opt-${active}`).scrollIntoView({ block: "nearest" });
    }
  }
  function moveActive(step) {
    if (!options.length) return;
    active = (active + step + options.length) % options.length;
    markActive();
  }
  function choose(idx) {
    const h = options[idx];
    if (!h) return;
    closeList();
    select(h.ref);
  }

  q.addEventListener("input", () => { clearTimeout(searchTimer); searchTimer = setTimeout(renderResults, 120); });
  q.addEventListener("focus", () => { if (q.value.trim().length >= 2) renderResults(); });
  q.addEventListener("blur", closeList);
  q.addEventListener("keydown", (ev) => {
    if (ev.key === "ArrowDown") { ev.preventDefault(); moveActive(1); }
    else if (ev.key === "ArrowUp") { ev.preventDefault(); moveActive(-1); }
    else if (ev.key === "Enter") {
      ev.preventDefault();
      clearTimeout(searchTimer);
      if (!options.length || list.hidden) renderResults();
      choose(active);
    } else if (ev.key === "Escape") closeList();
  });

  // ================================================================ controls
  let variantsFailed = false;
  document.querySelectorAll('input[name="layer"]').forEach((r) =>
    r.addEventListener("change", () => { state.layer = r.value; render(); }));
  document.querySelectorAll('input[name="to"]').forEach((r) =>
    r.addEventListener("change", () => { state.to = r.value; render(); }));
  const topn = document.getElementById("topn");
  const topnOut = document.getElementById("topn-out");
  topn.addEventListener("input", () => { state.topN = +topn.value; topnOut.textContent = topn.value; render(); });
  document.getElementById("mesh").addEventListener("change", (ev) => { state.mesh = ev.target.checked; render(); });
  const back = document.getElementById("back");
  back.addEventListener("click", () => {
    const prev = state.history.pop();
    if (prev) select(prev.ref, { push: false, to: prev.to });
  });
  const setLayer = (layer) => {
    state.layer = layer;
    document.querySelector(`input[name="layer"][value="${layer}"]`).checked = true;
  };
  const setTo = (to) => {
    state.to = to;
    document.querySelector(`input[name="to"][value="${to}"]`).checked = true;
  };

  /**
   * Make `ref` the centre. "Links to" resets to the centre's own kind whenever the kind changes,
   * unless `to` is given (Back, or a link that names it). Variant refs wait for the variant file.
   */
  function select(ref, { push = true, to = null } = {}) {
    if (ref.kind === "variant" && !V) {
      statusEl.textContent = "Loading variant data…";
      loadVariants().then(() => select(ref, { push, to }), (err) => {
        variantsFailed = true;
        statusEl.textContent = `Could not load variants (${err.message}). Run the build script.`;
      });
      return;
    }
    if (!getItem(ref, state.layer)) {
      if (!state.ref) render();
      statusEl.textContent = `Not found: ${ref.kind} “${ref.id}”. Search for a disease, gene or variant.`;
      return;
    }
    if (push && state.ref && keyOf(state.ref) !== keyOf(ref)) state.history.push({ ref: state.ref, to: state.to });
    const kindChanged = !state.ref || state.ref.kind !== ref.kind;
    state.ref = ref;
    if (to) setTo(to); else if (kindChanged) setTo(ref.kind);
    q.value = getItem(ref, state.layer).label;
    render();
  }

  function syncHash() {
    const { kind, id } = state.ref;
    const h = `#${kind}:${encodeURIComponent(id)}` +
      (state.to !== kind ? `&to=${state.to}` : "") +
      (kind === "disease" && state.to === "disease" ? `&layer=${state.layer}` : "") + `&top=${state.topN}`;
    try { if (location.hash !== h) history.replaceState(null, "", h); } catch (_) { /* URL sync is optional */ }
  }

  // ================================================================ view text
  /** Every word the page shows depends on (centre kind, linked kind). */
  function view() {
    const from = state.ref ? state.ref.kind : "disease";
    const to = state.ref ? state.to : "disease";
    const F = KIND_TEXT[from], K = KIND_TEXT[to];
    const v = { from, to, same: from === to, F, K, one: K.one, many: K.many, Title: K.Title };
    if (v.same) {
      const unit = F.unit();
      return Object.assign(v, {
        weight: `Shared ${unit}`, rankBy: `shared ${unit}`, by: ` by shared ${unit}`,
        line: `Line width: how many ${unit} the two ${K.many} share`,
        size: `Circle size: how many ${K.many} it links to in total`, sizeHead: "Links",
        tieUnit: (n) => `${fmt(n)} shared ${n === 1 ? unit.replace(/s$/, "") : unit}`,
      });
    }
    const pair = `${from}>${to}`;
    const t = {
      "disease>gene": { weight: "P/LP variants", rankBy: "P/LP variants in each gene", line: "Line width: the disease's P/LP variants in that gene" },
      "gene>disease": { weight: "P/LP variants", rankBy: "the gene's P/LP variants in each disease", line: "Line width: the gene's P/LP variants linked to that disease" },
      "disease>variant": { weight: null, rankBy: "how many diseases each variant is linked to", line: "Equal lines: each variant is linked to the disease" },
      "gene>variant": { weight: null, rankBy: "how many diseases each variant is linked to", line: "Equal lines: each variant is in the gene" },
      "variant>disease": { weight: null, rankBy: "each disease's P/LP variant count", line: "Equal lines: the variant is linked to each disease" },
      "variant>gene": { weight: "Shared diseases", rankBy: "how many of the variant's diseases each gene is linked to", line: "Line width: how many of the variant's diseases the gene is linked to" },
    }[pair];
    return Object.assign(v, t, {
      by: "",
      size: to === "disease" ? "Circle size: how many P/LP variants the disease has" : `Circle size: how many diseases the ${K.one} is linked to`,
      sizeHead: to === "disease" ? "Variants" : "Diseases",
      tieUnit: () => "the same rank",
    });
  }
  const needsVariants = () => state.ref && (state.ref.kind === "variant" || state.to === "variant" || state.to !== state.ref.kind);

  // ================================================================ graph
  const svg = d3.select("#graph");
  const root = svg.append("g");
  const gMesh = root.append("g");
  const gLinks = root.append("g");
  const gNodes = root.append("g");
  const gLabels = root.append("g");
  const zoom = d3.zoom().scaleExtent([0.2, 6]).on("zoom", (ev) => root.attr("transform", ev.transform));
  svg.call(zoom).on("dblclick.zoom", null);
  const tip = document.getElementById("tip");
  const empty = document.getElementById("empty");
  let sim = null;
  // set by drawGraph: highlight one node by key, exactly as hovering it does (used by the table)
  let highlightNode = () => {};
  const MESH_CAP = 1500;

  // largest total link count per kind, for the circle-size scale of same-kind views
  const maxDegree = { disease: {}, gene: d3.max(G.degree) };
  const radiusFor = (kind) => {
    const max = kind === "disease" ? (maxDegree.disease[state.layer] ??= d3.max(NET.layers[state.layer].degree))
      : kind === "gene" ? maxDegree.gene : (maxDegree.variant ??= d3.max(V.degree));
    const s = d3.scaleLog().domain([1, 1 + max]).range([5, 28]).clamp(true);
    return (deg) => s(1 + deg);
  };

  function render() {
    back.disabled = state.history.length === 0;
    csvBtn.disabled = true; // re-enabled once the table is filled
    const kind = state.ref ? state.ref.kind : null;
    document.getElementById("layer-seg").hidden = !!state.ref && !(kind === "disease" && state.to === "disease");
    document.getElementById("to-seg").hidden = !state.ref;
    if (!state.ref) {
      renderLegend();
      statusEl.textContent = "Search for a disease, gene or variant to see what it is connected to.";
      return;
    }
    if (needsVariants() && !V) {
      statusEl.textContent = "Loading variant data…";
      loadVariants().then(render, (err) => {
        variantsFailed = true;
        statusEl.textContent = `Linking to variants needs variants_data.js (${err.message}). Run the build script.`;
      });
      return;
    }
    renderLegend();
    syncHash();
    const t = view();
    const centre = getItem(state.ref, state.layer);
    const all = getNeighbours(state.ref, state.layer, state.to);
    const sameAll = t.same ? all : getNeighbours(state.ref, state.layer);
    const shown = all.slice(0, state.topN);
    document.getElementById("th-name").textContent = t.Title;
    document.getElementById("th-shared").textContent = t.weight || "Link";
    document.getElementById("th-jac").textContent = t.same ? "Jaccard" : "";
    document.getElementById("th-links").textContent = t.sizeHead;
    document.getElementById("table-title").textContent = `Linked ${t.many}`;
    renderDetail(centre, sameAll);
    renderTable(centre, shown, t);
    tableNow = { centre, shown, t };
    csvBtn.disabled = !shown.length;

    if (!all.length) {
      showEmpty(centre, t);
      statusEl.textContent = `${centre.label}: no linked ${t.many}${t.same && kind === "disease" ? " on this layer" : ""}.`;
    } else {
      empty.hidden = true;
      let s = all.length > shown.length
        ? `Showing the top ${fmt(shown.length)} of ${fmt(all.length)} ${t.many} linked to ${centre.label}, ranked by ${t.rankBy}.`
        : `${fmt(all.length)} ${all.length === 1 ? t.one : t.many} linked to ${centre.label}${t.by}.`;
      if (all.length > shown.length) {
        const last = shown[shown.length - 1];
        const tie = (d) => d.nShared === last.nShared && (t.same ? d.jaccard === last.jaccard : d.size === last.size);
        const tied = all.filter(tie).length;
        const inView = shown.filter(tie).length;
        if (tied > inView) {
          s += ` ${fmt(tied)} are tied at ${t.tieUnit(last.nShared)}` + (t.same ? ` (Jaccard ${last.jaccard.toFixed(3)})` : "") +
            `; ${fmt(inView)} of them ${inView === 1 ? "is" : "are"} shown, ` +
            (t.to === "variant" ? (t.same ? "same gene first, then " : "") + "by AlleleID."
              : t.to === "gene" ? (t.from === "variant" ? "its own gene first, then " : "") + "alphabetically."
              : (t.same ? "same module first, then " : "") + "by ID.");
        }
      }
      statusEl.textContent = s;
    }
    drawGraph(centre, shown, t);
  }

  function showEmpty(centre, t) {
    empty.replaceChildren();
    const p = document.createElement("p");
    if (t.same && centre.kind === "disease") {
      p.textContent = `No other disease shares a pathogenic ${state.layer} with “${centre.name}” in ClinVar.`;
      empty.append(p);
      const other = state.layer === "variant" ? "gene" : "variant";
      const otherDeg = NET.layers[other].degree[centre.idx];
      if (otherDeg > 0) {
        const b = document.createElement("button");
        b.type = "button";
        b.textContent = `Show shared ${other}s instead (${fmt(otherDeg)} links)`;
        b.addEventListener("click", () => { setLayer(other); render(); });
        empty.append(b);
      }
    } else if (t.same) {
      p.textContent = centre.kind === "gene"
        ? `No other gene is linked to a disease that ${centre.name} is linked to in ClinVar.`
        : `No other P/LP variant in ClinVar is linked to the same disease${centre.nDiseases === 1 ? "" : "s"} as this one.`;
      empty.append(p);
    } else {
      p.textContent = `ClinVar links no ${t.many} to ${centre.label}.`;
      empty.append(p);
    }
    empty.hidden = false;
  }

  function drawGraph(centre, shown, t) {
    if (sim) sim.stop();
    const { width, height } = svg.node().getBoundingClientRect();
    svg.attr("viewBox", [-width / 2, -height / 2, width, height]);
    svg.call(zoom.transform, d3.zoomIdentity);

    // circle size: same kind = total links (global log scale); other kind = `size`, scaled on screen
    const shrink = shown.length > 80 ? 0.6 : 1;
    let radius, sizeOf;
    if (t.same) {
      const base = radiusFor(centre.kind);
      sizeOf = (d) => d.degree;
      radius = (d) => (d.role === "centre" ? base(d.degree) + 4 : base(d.degree) * shrink);
    } else {
      const s = d3.scaleLog().domain([1, 1 + (d3.max(shown, (d) => d.size) || 1)]).range([5, 26]).clamp(true);
      sizeOf = (d) => d.size;
      radius = (d) => (d.role === "centre" ? 18 : s(1 + d.size) * shrink);
    }

    const cNode = { ...centre, role: "centre", fx: 0, fy: 0 };
    const nbrs = shown.map((d) => ({
      ...d, role: t.same ? (centre.kind === "gene" ? "nbr" : d.same ? "same" : "other")
        : t.from === "variant" && t.to === "gene" ? (d.same ? "same" : "other") : "nbr",
    }));
    const simNodes = [cNode, ...nbrs];
    const links = nbrs.map((d) => ({ source: cNode, target: d, nShared: d.nShared, jaccard: d.jaccard }));

    // links among the neighbours on screen, strongest first, capped. Through diseases, the
    // centre's own diseases are left out: every neighbour shares them, so they would join everyone.
    let mesh = [];
    let meshTotal = 0;
    if (state.mesh && nbrs.length) {
      if (t.to === "disease") {
        const pos = new Map(nbrs.map((d) => [d.idx, d]));
        const adj = diseaseAdjacency(state.layer);
        for (const d of nbrs) for (const e of adj[d.idx]) if (e.j > d.idx && pos.has(e.j)) mesh.push({ source: d, target: pos.get(e.j), nShared: e.nShared });
      } else {
        const exclude = new Set(t.same ? [] : centre.kind === "disease" ? [centre.idx] : centre.kind === "variant" ? variantDis(centre.idx) : []);
        const dis = nbrs.map((d) => (t.to === "gene" ? geneDis(d.idx) : variantDis(d.idx)).filter((x) => !exclude.has(x)));
        for (let a = 0; a < nbrs.length; a++) for (let b = a + 1; b < nbrs.length; b++) {
          const n = intersect(dis[a], dis[b]).length;
          if (n) mesh.push({ source: nbrs[a], target: nbrs[b], nShared: n });
        }
      }
      mesh.sort((x, y) => y.nShared - x.nShared);
      meshTotal = mesh.length;
      mesh = mesh.slice(0, MESH_CAP);
      if (meshTotal > mesh.length) statusEl.textContent += ` Drawing the ${fmt(mesh.length)} strongest of ${fmt(meshTotal)} links between neighbours.`;
    }

    // distance: same kind = Jaccard, other kind = link weight; both scaled over what is on screen
    // (a hub's overlaps are all small, so an absolute scale would put everyone on one ring)
    const strength = (d) => (t.same ? d.jaccard : d.nShared || 0);
    const sExt = d3.extent(nbrs, strength);
    const sNorm = sExt[1] > sExt[0] ? d3.scaleSqrt().domain(sExt).range([0, 1]) : () => 0.5;
    const maxShared = d3.max(nbrs, (d) => d.nShared || 1) || 1;
    const lineWidth = d3.scaleSqrt().domain([1, Math.max(2, maxShared)]).range([1.2, 11]).clamp(true);
    const labelled = new Set(nbrs.slice(0, 8).map((d) => d.key)); // direct labels: top 8 only

    gMesh.selectAll("line").data(mesh).join("line").attr("class", "mesh");
    const linkSel = gLinks.selectAll("line").data(links, (d) => d.target.key).join("line")
      .attr("class", "link").attr("stroke-width", (d) => (d.nShared === null ? 1.5 : lineWidth(d.nShared)));

    const nodeSel = gNodes.selectAll("g.node").data(simNodes, (d) => d.key).join((enter) => {
      const g = enter.append("g");
      g.append("circle").attr("class", "hit");
      g.append("circle").attr("class", "dot");
      return g;
    }).attr("class", (d) => `node ${d.role}`)
      .attr("tabindex", 0).attr("role", "button")
      .attr("aria-label", (d) => d.role === "centre" ? `${d.label} (centre)`
        : t.weight ? `${d.label}, ${d.nShared} ${t.weight.replace(/^Shared/, "shared")}` : d.label);
    nodeSel.select("circle.dot").attr("r", radius);
    nodeSel.select("circle.hit").attr("r", (d) => Math.max(12, radius(d) + 6));

    const labelSel = gLabels.selectAll("text").data(simNodes.filter((d) => d.role === "centre" || labelled.has(d.key)), (d) => d.key)
      .join("text").attr("class", (d) => `label${d.role === "centre" ? " centre-label" : ""}`)
      .text((d) => (d.label.length > 42 ? d.label.slice(0, 40) + "…" : d.label));

    nodeSel
      .on("click", (ev, d) => { if (d.role !== "centre") select({ kind: d.kind, id: d.id }); })
      .on("keydown", (ev, d) => { if ((ev.key === "Enter" || ev.key === " ") && d.role !== "centre") { ev.preventDefault(); select({ kind: d.kind, id: d.id }); } })
      .on("mouseenter focus", (ev, d) => hover(d, true, ev))
      .on("mousemove", (ev) => placeTip(ev))
      .on("mouseleave blur", (ev, d) => hover(d, false))
      .call(d3.drag()
        .on("start", (ev, d) => { if (!ev.active) sim.alphaTarget(0.2).restart(); if (d.role !== "centre") { d.fx = d.x; d.fy = d.y; } })
        .on("drag", (ev, d) => { if (d.role !== "centre") { d.fx = ev.x; d.fy = ev.y; } })
        .on("end", (ev, d) => { if (!ev.active) sim.alphaTarget(0); if (d.role !== "centre") { d.fx = null; d.fy = null; } }));

    const short = Math.min(width, height);
    sim = d3.forceSimulation(simNodes)
      .force("link", d3.forceLink(links).distance((d) => short * 0.12 + (1 - sNorm(strength(d.target))) * short * 0.28).strength(0.6))
      .force("charge", d3.forceManyBody().strength(nbrs.length > 80 ? -60 : -140))
      .force("collide", d3.forceCollide((d) => radius(d) + 3))
      .on("tick", () => {
        linkSel.attr("x1", (d) => d.source.x).attr("y1", (d) => d.source.y).attr("x2", (d) => d.target.x).attr("y2", (d) => d.target.y);
        gMesh.selectAll("line").attr("x1", (d) => d.source.x).attr("y1", (d) => d.source.y).attr("x2", (d) => d.target.x).attr("y2", (d) => d.target.y);
        nodeSel.attr("transform", (d) => `translate(${d.x},${d.y})`);
        // labels point away from the centre so they do not cross the wheel
        labelSel.attr("text-anchor", (d) => (d.role !== "centre" && d.x < 0 ? "end" : "start"))
          .attr("x", (d) => d.x + (d.role !== "centre" && d.x < 0 ? -1 : 1) * (radius(d) + 5)).attr("y", (d) => d.y + 4);
      });

    highlightNode = (key, on) => {
      const d = simNodes.find((n) => n.key === key);
      if (d) hover(d, on, null);
    };

    function hover(d, on, ev) {
      nodeSel.classed("dim", on && d.role !== "centre" ? (o) => o.key !== d.key && o.role !== "centre" : false);
      linkSel.classed("hot", (l) => on && l.target.key === d.key);
      document.querySelectorAll("#table tbody tr").forEach((tr) => tr.classList.toggle("hot", on && tr.dataset.key === d.key));
      if (!on) { tip.hidden = true; return; }
      tip.replaceChildren();
      const s = document.createElement("strong");
      s.textContent = d.label;
      tip.append(s);
      if (d.kind === "variant" && d.name !== d.label) {
        const full = document.createElement("div"); full.className = "full"; full.textContent = d.name; tip.append(full);
      }
      const rows = [[idLabel(d.kind), d.id]];
      if (d.kind === "disease") rows.push(["P/LP variants", fmt(d.nAlleles)]);
      if (d.kind !== "disease") rows.push(["Diseases", fmt(d.nDiseases)]);
      rows.push([`Links to`, `${fmt(d.degree)} ${KIND_TEXT[d.kind].many}`]);
      if (d.kind === "variant") rows.push(["Gene", d.gene || "–"]);
      if (d.role !== "centre") {
        if (t.weight) rows.unshift([t.weight, fmt(d.nShared)]);
        if (t.same) rows.splice(1, 0, ["Jaccard", d.jaccard.toFixed(3)]);
        if (t.same && d.kind === "disease") rows.push(["Module", d.same ? "same as centre" : "different"]);
        if (t.same && d.kind === "variant") rows.push(["Same gene as centre", d.same ? "yes" : "no"]);
        if (t.from === "variant" && t.to === "gene") rows.push(["The variant's own gene", d.same ? "yes" : "no"]);
      }
      for (const [k, v] of rows) tip.append(row(k, v));
      if (d.role !== "centre") {
        const shared = sharedBetween(centre, d, state.layer);
        if (shared && shared.length) {
          const sh = document.createElement("div");
          sh.className = "shared";
          const what = t.same ? "Shared" : t.to === "gene" && t.from === "variant" ? "Through" : "Variants";
          sh.textContent = `${what}: ${shared.slice(0, 3).join("; ")}${shared.length > 3 ? `; +${fmt(shared.length - 3)} more` : ""}`;
          tip.append(sh);
        }
        const hint = document.createElement("div"); hint.className = "hint-row"; hint.textContent = "Click to centre"; tip.append(hint);
      }
      tip.hidden = false;
      if (ev && ev.clientX !== undefined) placeTip(ev);
      else placeTipAtNode(d);
    }
  }

  const idLabel = (kind) => (kind === "disease" ? "MedGen CUI" : kind === "gene" ? "Symbol" : "AlleleID");
  function row(k, v) {
    const r = document.createElement("div");
    r.className = "row";
    const kk = document.createElement("span"); kk.textContent = k;
    const vv = document.createElement("b"); vv.textContent = v;
    r.append(kk, vv);
    return r;
  }

  /** Tooltip beside a node's circle, for hovers that do not come from the mouse (table, keyboard). */
  function placeTipAtNode(d) {
    const el = gNodes.selectAll("g.node").filter((n) => n.key === d.key).select("circle.dot").node();
    if (!el) return;
    const r = el.getBoundingClientRect();
    placeTip({ clientX: r.right, clientY: r.top + r.height / 2 - 14 });
  }

  function placeTip(ev) {
    const box = svg.node().parentElement.getBoundingClientRect();
    let x = ev.clientX - box.left + 14, y = ev.clientY - box.top + 14;
    if (x + 320 > box.width) x -= 350;
    tip.style.left = `${x}px`;
    tip.style.top = `${y}px`;
  }

  // ================================================================ side panel
  function renderLegend() {
    const t = view();
    const ul = document.getElementById("legend-list");
    ul.replaceChildren();
    const swatch = (cls) => `<svg width="22" height="22" viewBox="0 0 22 22" aria-hidden="true"><circle cx="11" cy="11" r="7" class="${cls}"/></svg>`;
    const entries = [[swatch("n-centre"), `The ${t.F.one} you picked`]];
    if (t.same && t.from === "disease") entries.push([swatch("n-same"), "Same network module (Leiden) as the centre"], [swatch("n-other"), "A different module"]);
    else if (t.same && t.from === "variant") entries.push([swatch("n-same"), "In the same gene as the centre"], [swatch("n-other"), "In a different gene"]);
    else if (t.from === "variant" && t.to === "gene") entries.push([swatch("n-same"), "The variant's own gene"], [swatch("n-other"), "Another gene linked to its diseases"]);
    else entries.push([swatch("n-same"), t.same ? "A gene linked to the same disease" : `A linked ${t.one}`]);
    entries.push(
      [`<svg width="22" height="22" viewBox="0 0 22 22" aria-hidden="true"><line x1="1" y1="7" x2="21" y2="7" class="l-key thin"/><line x1="1" y1="16" x2="21" y2="16" class="l-key ${t.same || t.weight ? "thick" : "thin"}"/></svg>`, t.line],
      ['<svg width="22" height="22" viewBox="0 0 22 22" aria-hidden="true"><circle cx="6" cy="14" r="4" class="n-key"/><circle cx="15" cy="11" r="7" class="n-key"/></svg>', t.size],
      ['<svg width="22" height="22" viewBox="0 0 22 22" aria-hidden="true"><circle cx="4" cy="11" r="3" class="n-key"/><circle cx="18" cy="11" r="3" class="n-key"/><line x1="7" y1="11" x2="15" y2="11" class="l-key thin"/></svg>',
        t.same ? "Closer to the centre: higher Jaccard overlap" : t.weight ? `Closer to the centre: more ${t.weight.replace(/^Shared/, "shared")}` : "Distance carries no meaning here"]);
    for (const [icon, text] of entries) {
      const li = document.createElement("li");
      li.innerHTML = icon; // static markup only; text goes through textContent
      const span = document.createElement("span"); span.textContent = text;
      li.append(span);
      ul.append(li);
    }
  }

  const chipsOpen = new Set(); // titles of expanded link groups (Genes, Diseases, Gene)
  /** `all` is always the same-kind neighbour list, whatever the graph is showing. */
  function renderDetail(c, all) {
    const el = document.getElementById("detail");
    el.replaceChildren();
    const t = KIND_TEXT[c.kind];
    const h = document.createElement("h2"); h.textContent = `Selected ${t.one}`;
    const name = document.createElement("p"); name.className = "name"; name.textContent = c.kind === "variant" ? c.name : c.label;
    const idp = document.createElement("p"); idp.className = "cui";
    const a = document.createElement("a");
    a.target = "_blank"; a.rel = "noopener";
    let stats;
    const chips = []; // [title, items, linksTo] groups of cross-links
    if (c.kind === "disease") {
      a.href = `https://www.ncbi.nlm.nih.gov/medgen/${encodeURIComponent(c.id)}`;
      a.textContent = `MedGen ${c.id}`;
      idp.append(a, document.createTextNode(c.category ? ` · ${c.category}` : ""));
      const same = all.filter((d) => d.same).length;
      stats = [[fmt(c.nAlleles), "P/LP variants"], [fmt(c.nGenes), "genes"],
        [fmt(all.length), `diseases sharing ${t.unit()}`],
        [all.length ? `${Math.round((100 * same) / all.length)}%` : "–", "of those in its module"]];
      chips.push(["Genes", genesOfDisease(c.idx).map((g) => ({ kind: "gene", id: G.symbols[g], label: G.symbols[g], deg: G.degree[g] })), "gene"]);
    } else if (c.kind === "gene") {
      a.href = `https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(c.id)}%5Bsym%5D+AND+human%5Borgn%5D`;
      a.textContent = `NCBI Gene: ${c.id}`;
      idp.append(a);
      stats = [[fmt(c.nVariants), "P/LP variants"], [fmt(c.nDiseases), "diseases"],
        [fmt(all.length), "genes sharing a disease"], [all.length ? fmt(all[0].nShared) : "–", "most diseases shared with one gene"]];
      chips.push(["Diseases", geneDis(c.idx).map((d) => ({ kind: "disease", id: diseases[d].cui, label: diseases[d].name, deg: NET.layers.variant.degree[d] })), "disease"]);
    } else {
      a.href = `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(c.id)}%5Balleleid%5D`;
      a.textContent = `ClinVar AlleleID ${c.id}`;
      idp.append(a, document.createTextNode(` · ${c.type} · ${c.significance}`));
      const sameGene = all.filter((d) => d.same).length;
      stats = [[fmt(c.nDiseases), c.nDiseases === 1 ? "disease" : "diseases"], [c.gene || "–", "gene"],
        [fmt(all.length), "variants sharing a disease"],
        [all.length && c.group ? `${Math.round((100 * sameGene) / all.length)}%` : "–", "of those in the same gene"]];
      if (c.group && geneIndex.has(c.group)) chips.push(["Gene", [{ kind: "gene", id: c.group, label: c.group, deg: 0 }], "gene"]);
      chips.push(["Diseases", variantDis(c.idx).map((d) => ({ kind: "disease", id: diseases[d].cui, label: diseases[d].name, deg: NET.layers.variant.degree[d] })), "disease"]);
    }
    const box = document.createElement("div"); box.className = "stats";
    for (const [v, k] of stats) {
      const s = document.createElement("div"); s.className = "stat";
      const vv = document.createElement("div"); vv.className = "v"; vv.textContent = v;
      const kk = document.createElement("div"); kk.className = "k"; kk.textContent = k;
      s.append(vv, kk); box.append(s);
    }
    el.append(h, name, idp, box);
    // cross-links: jump from a disease to its genes, from a gene or variant to its diseases
    for (const [title, items, kind] of chips) {
      if (!items || !items.length) continue;
      items.sort((x, y) => y.deg - x.deg);
      // collapsed by default; an expanded group stays expanded while you move around
      const open = chipsOpen.has(title);
      const wrap = document.createElement("div"); wrap.className = "chips";
      const ht = document.createElement("div"); ht.className = "chips-title";
      const body = document.createElement("div"); body.className = "chips-body";
      body.id = `chips-${title.toLowerCase()}`;
      body.hidden = !open;
      const tg = document.createElement("button");
      tg.type = "button"; tg.className = "chips-toggle";
      tg.setAttribute("aria-expanded", String(open));
      tg.setAttribute("aria-controls", body.id);
      tg.innerHTML = '<svg class="chev" width="10" height="10" viewBox="0 0 10 10" aria-hidden="true"><path d="M3 1.5 6.5 5 3 8.5" fill="none" stroke="currentColor" stroke-width="1.6"/></svg>';
      tg.append(document.createTextNode(`${title} (${fmt(items.length)})`));
      tg.addEventListener("click", () => {
        const now = body.hidden;
        body.hidden = !now;
        tg.setAttribute("aria-expanded", String(now));
        if (now) chipsOpen.add(title); else chipsOpen.delete(title);
      });
      ht.append(tg);
      if (state.to !== kind && items.length > 1) {
        const all_ = document.createElement("button");
        all_.type = "button"; all_.className = "chip-link"; all_.textContent = "show as graph";
        all_.addEventListener("click", () => { setTo(kind); render(); });
        ht.append(all_);
      }
      if (items.length > 12) {
        const note = document.createElement("div"); note.className = "chips-note";
        note.textContent = `Top 12 of ${fmt(items.length)}, most linked first`;
        body.append(note);
      }
      for (const it of items.slice(0, 12)) {
        const b = document.createElement("button");
        b.type = "button"; b.className = "chip"; b.textContent = it.label;
        b.title = `Centre on ${it.kind} ${it.label}`;
        b.addEventListener("click", () => select({ kind: it.kind, id: it.id }));
        body.append(b);
      }
      wrap.append(ht, body);
      el.append(wrap);
    }
  }

  /** The grey line under a row's name: its ID, plus module or gene context. Table and CSV share it. */
  function subLine(c, d, t) {
    let sub = d.kind === "variant" ? `Allele ${d.id} · ${d.gene || "no gene"}` : d.kind === "disease" ? d.id : "";
    if (t.same && d.kind === "disease") sub += d.same ? " · same module" : " · other module";
    if (t.same && d.kind === "variant" && d.same) sub += " (same gene)";
    if (t.from === "variant" && t.to === "gene" && d.same) sub = "the variant's own gene";
    return sub;
  }

  function renderTable(c, shown, t) {
    closePop();
    const tbody = document.querySelector("#table tbody");
    tbody.replaceChildren();
    if (!shown.length) {
      const tr = document.createElement("tr"); const td = document.createElement("td");
      td.colSpan = 4; td.textContent = "None."; tr.append(td); tbody.append(tr);
      return;
    }
    for (const d of shown) {
      const tr = document.createElement("tr");
      tr.dataset.key = d.key;
      tr.tabIndex = 0;
      const td0 = document.createElement("td");
      const primary = t.same ? c.kind === "gene" || d.same : !(t.from === "variant" && t.to === "gene") || d.same;
      const sw = document.createElement("span"); sw.className = "swatch";
      sw.style.background = `var(${primary ? "--series-1" : "--series-2"})`;
      const small = document.createElement("span"); small.className = "cui-small";
      small.textContent = subLine(c, d, t);
      td0.append(sw, document.createTextNode(d.label), small);
      tr.append(td0);
      const cells = [
        [d.nShared === null ? "–" : fmt(d.nShared), d.nShared === null ? null : "shared"],
        [t.same ? d.jaccard.toFixed(3) : "", null],
        [fmt(t.same ? d.degree : d.size), "size"],
      ];
      for (const [v, cell] of cells) {
        const td = document.createElement("td"); td.className = "num";
        if (cell && v !== "0") td.append(countButton(v, () => countList(cell, c, d, t)));
        else td.textContent = v;
        tr.append(td);
      }
      tr.addEventListener("click", () => select({ kind: d.kind, id: d.id }));
      tr.addEventListener("mouseenter", () => highlightNode(d.key, true));
      tr.addEventListener("mouseleave", () => highlightNode(d.key, false));
      tr.addEventListener("focus", () => highlightNode(d.key, true));
      tr.addEventListener("blur", () => highlightNode(d.key, false));
      tr.addEventListener("keydown", (ev) => { if (ev.key === "Enter") select({ kind: d.kind, id: d.id }); });
      tbody.append(tr);
    }
  }

  // ================================================================ CSV download
  // Exports exactly the rows the table shows (the top N), with the table's own column headings.
  // The file name carries the selected item and the controls that shaped the table.
  const csvCell = (v) => {
    let s = v === null || v === undefined ? "" : String(v);
    if (typeof v === "string" && /^[=+\-@\t\r]/.test(s)) s = "'" + s; // keep spreadsheets from running it as a formula
    return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const slug = (s) => String(s).normalize("NFKD").replace(/[\u0300-\u036f]/g, "")
    .replace(/[^A-Za-z0-9.]+/g, "-").replace(/^-+|-+$/g, "").slice(0, 60) || "item";

  function csvFileName({ centre, shown, t }) {
    const parts = ["clinvar", `${centre.kind}-${slug(centre.id)}`];
    const query = (q.value || centre.label || "").trim();
    if (query && slug(query).toLowerCase() !== slug(centre.id).toLowerCase()) parts.push(slug(query));
    parts.push(`linked-${t.many}`);
    if (centre.kind === "disease" && state.to === "disease") parts.push(`via-shared-${state.layer}s`);
    parts.push(`top-${state.topN}`);
    if (shown.length < state.topN) parts.push(`${shown.length}-rows`);
    return parts.join("_") + ".csv";
  }

  function tableCsv({ centre, shown, t }) {
    const head = [t.Title, "ID", "Detail"];
    if (t.weight) head.push(t.weight); // cross-kind views without a weight show "–" in the table; skip the empty column
    if (t.same) head.push("Jaccard");
    head.push(t.sizeHead);
    const rows = shown.map((d) => {
      const r = [d.label, d.id, subLine(centre, d, t)];
      if (t.weight) r.push(d.nShared);
      if (t.same) r.push(+d.jaccard.toFixed(6));
      r.push(t.same ? d.degree : d.size);
      return r;
    });
    return "\ufeff" + [head, ...rows].map((r) => r.map(csvCell).join(",")).join("\r\n") + "\r\n";
  }

  csvBtn.addEventListener("click", () => {
    if (!tableNow || !tableNow.shown.length) return;
    const blob = new Blob([tableCsv(tableNow)], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url; a.download = csvFileName(tableNow);
    document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
    statusEl.textContent = `Downloaded ${plural(tableNow.shown.length, "row")} as ${a.download}.`;
  });

  document.getElementById("source").textContent =
    `Source: ${NET.meta.source}. Data built ${NET.meta.built}. ${fmt(diseases.length)} diseases, ${fmt(G.symbols.length)} genes; variants load on first use.`;

  // ================================================================ legend dock
  // Click the button to pin the legend open; hover opens it until the pointer leaves.
  {
    const dock = document.getElementById("dock");
    const panel = document.getElementById("legend-pop");
    const toggle = document.getElementById("legend-toggle");
    let pinned = false, hovering = false, suppressHover = false, hideTimer = null;
    const sync = () => {
      const open = pinned || (hovering && !suppressHover);
      panel.hidden = !open;
      toggle.setAttribute("aria-expanded", String(open));
    };
    const close = () => { pinned = false; suppressHover = true; sync(); toggle.focus(); };
    toggle.addEventListener("click", () => {
      if (pinned) close();
      else { pinned = true; suppressHover = false; sync(); }
    });
    document.getElementById("legend-close").addEventListener("click", close);
    dock.addEventListener("pointerenter", (ev) => {
      if (ev.pointerType !== "mouse") return;
      clearTimeout(hideTimer); hovering = true; sync();
    });
    dock.addEventListener("pointerleave", (ev) => {
      if (ev.pointerType !== "mouse") return;
      hideTimer = setTimeout(() => { hovering = false; suppressHover = false; sync(); }, 150);
    });
    document.addEventListener("keydown", (ev) => { if (ev.key === "Escape" && !panel.hidden) close(); });
  }

  // ================================================================ count popover
  // A count in the table opens the list behind it. Hover shows it, leaving hides it (with a short
  // grace so the pointer can move into it), a click pins it; outside click, × or Escape closes.
  const pop = document.createElement("div");
  pop.className = "count-pop";
  pop.hidden = true;
  pop.setAttribute("role", "dialog");
  document.body.append(pop);
  let popPinned = false, popAnchor = null, popTimer = null;

  function countButton(text, spec) {
    const b = document.createElement("button");
    b.type = "button"; b.className = "count"; b.textContent = text;
    b.setAttribute("aria-haspopup", "dialog");
    b.title = "Hover to see the list, click to pin it";
    b.addEventListener("mouseenter", () => { clearTimeout(popTimer); if (!popPinned) openPop(b, spec, false); });
    b.addEventListener("mouseleave", () => { if (!popPinned) popTimer = setTimeout(closePop, 150); });
    b.addEventListener("click", (ev) => { ev.stopPropagation(); openPop(b, spec, true); });
    // Enter/Space pin instead of re-centring the row; other keys (Escape) carry on
    b.addEventListener("keydown", (ev) => { if (ev.key === "Enter" || ev.key === " ") ev.stopPropagation(); });
    return b;
  }
  pop.addEventListener("mouseenter", () => clearTimeout(popTimer));
  pop.addEventListener("mouseleave", () => { if (!popPinned) popTimer = setTimeout(closePop, 150); });
  // capture phase: d3-zoom stops pointer events on the graph before they would bubble here
  document.addEventListener("pointerdown", (ev) => {
    if (popPinned && !pop.contains(ev.target) && !ev.target.closest(".count")) closePop();
  }, true);
  document.addEventListener("keydown", (ev) => { if (ev.key === "Escape" && !pop.hidden) closePop(); }, true);
  window.addEventListener("resize", () => { if (!pop.hidden && popAnchor) placePop(); });

  function closePop() {
    clearTimeout(popTimer);
    if (popAnchor) popAnchor.classList.remove("open");
    pop.hidden = true; popPinned = false; popAnchor = null;
  }

  /**
   * What a count cell stands for. "shared": what the row and the centre share. "size": the row's
   * own list (its links for same-kind views; its diseases or variants otherwise).
   * Returns {title, context, kind, items} or {pending: Promise} while the variant file loads.
   */
  function countList(cell, c, d, t) {
    if (cell === "shared") {
      const r = sharedRefs(c, d, state.layer);
      if (!r) return V ? null : { pending: loadVariants() };
      return { title: t.weight || "Shared", context: `${c.label} ↔ ${d.label}`, kind: r.kind, items: r.idx.map((i) => ({ i })) };
    }
    if (t.same) {
      const nb = getNeighbours({ kind: d.kind, id: d.id }, state.layer);
      return { title: `${KIND_TEXT[d.kind].Title}s linked to it`, context: `${d.label}${t.by}`, kind: d.kind,
        items: nb.map((n) => ({ i: n.idx, extra: `${fmt(n.nShared)} shared`, keep: true })) };
    }
    if (t.to === "disease") return { title: "P/LP variants", context: d.label, kind: "variant", items: variantsOfDisease(d.idx).map((i) => ({ i })) };
    const dis = t.to === "gene" ? geneDis(d.idx) : variantDis(d.idx);
    return { title: "Diseases", context: d.label, kind: "disease", items: dis.map((i) => ({ i })) };
  }

  function infoOf(kind, i) {
    if (kind === "disease") {
      const n = diseases[i];
      return { label: n.name, meta: `${n.cui} · ${fmt(n.nAlleles)} P/LP variants · ${fmt(n.nGenes)} genes · ${n.category || "–"}`, rank: n.nAlleles };
    }
    if (kind === "gene") {
      const nd = G.disOffsets[i + 1] - G.disOffsets[i];
      return { label: G.symbols[i], meta: `${plural(nd, "disease")} · ${fmt(G.nVariants[i])} P/LP variants · links to ${fmt(G.degree[i])} genes`, rank: nd };
    }
    const nd = V.disOffsets[i + 1] - V.disOffsets[i];
    return { label: variantLabel(i), meta: `Allele ${V.alleleId[i]} · ${V.typeTable[V.type[i]]} · ${V.sigTable[V.sig[i]]} · ${plural(nd, "disease")}`, rank: nd, title: V.name[i] };
  }

  function openPop(anchor, spec, pin) {
    clearTimeout(popTimer);
    if (popAnchor && popAnchor !== anchor) popAnchor.classList.remove("open");
    popAnchor = anchor;
    popPinned = !!pin;
    anchor.classList.add("open");
    const list = spec();
    pop.replaceChildren();
    pop.classList.toggle("pinned", popPinned);
    if (list && list.pending) {
      pop.append(popHead("Loading variants…", "", 0));
      list.pending.then(() => { if (popAnchor === anchor) openPop(anchor, spec, popPinned); }, () => {
        if (popAnchor === anchor) { pop.replaceChildren(popHead("Variant data could not be loaded", "", 0)); }
      });
    } else if (!list || !list.items.length) {
      pop.append(popHead("Nothing to list", "", 0));
    } else {
      renderPopList(list);
    }
    pop.hidden = false;
    placePop();
  }

  function popHead(title, context, n) {
    const head = document.createElement("div"); head.className = "pop-head";
    const tt = document.createElement("div"); tt.className = "pop-title";
    tt.textContent = n ? `${title} (${fmt(n)})` : title;
    const cx = document.createElement("div"); cx.className = "pop-ctx"; cx.textContent = context;
    const x = document.createElement("button");
    x.type = "button"; x.className = "pop-close"; x.textContent = "×"; x.setAttribute("aria-label", "Close");
    x.addEventListener("click", closePop);
    const left = document.createElement("div"); left.append(tt, cx);
    head.append(left, x);
    return head;
  }

  const POP_MAX = 300;
  function renderPopList(list) {
    const rows = list.items.map((it) => ({ ...it, ...infoOf(list.kind, it.i) }));
    if (!rows.every((r) => r.keep)) rows.sort((a, b) => b.rank - a.rank || (a.label < b.label ? -1 : 1));
    for (const r of rows) r.lower = `${r.label} ${r.meta}`.toLowerCase();
    pop.append(popHead(list.title, list.context, rows.length));
    let filter = null;
    if (rows.length > 12) {
      filter = document.createElement("input");
      filter.type = "search"; filter.className = "pop-filter";
      filter.placeholder = `Filter ${fmt(rows.length)} ${KIND_TEXT[list.kind].many}…`;
      filter.addEventListener("focus", () => { popPinned = true; pop.classList.add("pinned"); });
      filter.addEventListener("input", draw);
      pop.append(filter);
    }
    const ul = document.createElement("ul"); ul.className = "pop-list";
    const foot = document.createElement("div"); foot.className = "pop-foot";
    pop.append(ul, foot);
    draw();

    function draw() {
      const f = filter ? filter.value.trim().toLowerCase() : "";
      const match = f ? rows.filter((r) => r.lower.includes(f)) : rows;
      ul.replaceChildren();
      for (const r of match.slice(0, POP_MAX)) {
        const li = document.createElement("li");
        const b = document.createElement("button"); b.type = "button"; b.className = "pop-item";
        const nm = document.createElement("span"); nm.className = "pop-name"; nm.textContent = r.label;
        if (r.title) nm.title = r.title;
        const mt = document.createElement("span"); mt.className = "pop-meta";
        mt.textContent = r.extra ? `${r.extra} · ${r.meta}` : r.meta;
        b.append(nm, mt);
        b.addEventListener("click", () => { const ref = refOf(list.kind, r.i); closePop(); select(ref); });
        li.append(b); ul.append(li);
      }
      foot.textContent = match.length > POP_MAX
        ? `Showing ${fmt(POP_MAX)} of ${fmt(match.length)}${f ? " matches" : ""}. Type to filter. Click an entry to centre on it.`
        : `${fmt(match.length)} ${f ? "match" + (match.length === 1 ? "" : "es") : "shown"}. Click an entry to centre on it.`;
    }
  }

  function placePop() {
    const r = popAnchor.getBoundingClientRect();
    const w = pop.offsetWidth, h = pop.offsetHeight;
    let left = r.left - w - 10;
    if (left < 8) left = Math.min(window.innerWidth - w - 8, r.right + 10);
    const top = Math.max(8, Math.min(r.top - 10, window.innerHeight - h - 8));
    pop.style.left = `${left}px`;
    pop.style.top = `${top}px`;
  }

  // ================================================================ start
  window.addEventListener("resize", () => { if (state.ref) render(); });
  // #disease:C0878544&layer=gene&top=40 · #gene:H1-4&to=disease · #variant:15041 · legacy #C0878544&layer=…
  const m = location.hash.match(/^#(?:(disease|gene|variant):)?([^&]+)(.*)$/);
  if (m) {
    const kind = m[1] || "disease";
    let id = m[2];
    try { id = decodeURIComponent(id); } catch (_) { /* keep raw */ }
    const params = new URLSearchParams(m[3].replace(/^&/, ""));
    if (["variant", "gene"].includes(params.get("layer"))) setLayer(params.get("layer"));
    const to = ["disease", "gene", "variant"].includes(params.get("to")) ? params.get("to") : null;
    if (params.get("top")) { state.topN = Math.min(200, Math.max(5, +params.get("top") || 40)); topn.value = state.topN; topnOut.textContent = state.topN; }
    select({ kind, id }, { push: false, to });
  } else {
    render();
    q.focus();
  }

  // exposed for the future Gen2Phen integration and for console testing
  window.networkExplorer = { getItem, getNeighbours, sharedBetween, search, select, loadVariants };
})();
