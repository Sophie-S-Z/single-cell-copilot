"use strict";

const $ = (sel) => document.querySelector(sel);
const $$ = (sel) => document.querySelectorAll(sel);
const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const num = (n) => n.toLocaleString("en-US");
const pct = (x) => `${Math.round(x * 100)}%`;
const plural = (n, word) => `${num(n)} ${word}${n === 1 ? "" : "s"}`;

const STATUS = {
  contested: { name: "Contested", color: "--contested" },
  mixed: { name: "Mixed", color: "--mixed" },
  weak: { name: "Weak match", color: "--unsure" },
  unknown: { name: "Not checked", color: "--unsure" },
  unmatched: { name: "No matching term", color: "--unsure" },
  supported: { name: "Supported", color: "--supported" },
};
const ORDER = Object.keys(STATUS);

const BEST = 0.7; // a clear match scores about this much, so weak matches keep short bars

let S = null; // state from the server
const cells = { xy: null, codes: null, gene: null };
const ui = { sel: null, mode: "check", gene: "", pick: null, name: "", note: "", hits: null, hit: 0, busy: "" };

/* ---------- server ---------- */

async function api(path, body) {
  const init = body === undefined ? {} : { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) };
  const res = await fetch(path, init);
  const data = await res.json().catch(() => ({ error: `The server answered ${res.status}.` }));
  if (!res.ok) throw new Error(data.error || `The server answered ${res.status}.`);
  return data;
}

const decode = (b64, Type) => new Type(Uint8Array.from(atob(b64), (c) => c.charCodeAt(0)).buffer);

function setState(s) {
  S = s;
  cells.codes = decode(s.codes, Uint16Array);
  if (!S.clusters.some((c) => c.name === ui.sel)) ui.sel = queue()[0].name;
}

/** Send a change and show the new state. One change runs at a time. */
async function act(path, body, busy) {
  if (ui.busy) return false;
  ui.busy = busy || "Working…";
  document.body.setAttribute("aria-busy", "true");
  if (busy) toast(busy, false, true);
  try {
    setState(await api(path, body));
    if (busy) $("#toast").hidden = true;
    return true;
  } catch (e) {
    toast(e.message, true);
    return false;
  } finally {
    ui.busy = "";
    document.body.removeAttribute("aria-busy");
  }
}

let toastTimer = 0;
function toast(text, error = false, stay = false) {
  const t = $("#toast");
  t.textContent = text;
  t.classList.toggle("error", error);
  t.hidden = false;
  clearTimeout(toastTimer);
  if (!stay) toastTimer = setTimeout(() => (t.hidden = true), error ? 7000 : 3000);
}

/* ---------- state helpers ---------- */

const needs = (c) => c.status !== "supported" && !c.decision.reviewed;
const color = (c) => css(STATUS[c.status].color);
const cluster = () => S.clusters.find((c) => c.name === ui.sel);
const title = (c) => c.decision.name || `Cluster ${c.name}`;

/** Clusters in review order: the ones that need a person first, the largest first in each group. */
function queue() {
  const rank = (c) => (needs(c) ? 0 : 1);
  return [...S.clusters].sort(
    (a, b) => rank(a) - rank(b) || (needs(a) ? ORDER.indexOf(a.status) - ORDER.indexOf(b.status) : 0) || b.cells - a.cells,
  );
}

function select(name) {
  ui.sel = name;
  const c = cluster();
  ui.pick = c.decision.id ? { id: c.decision.id, name: c.term } : null;
  ui.name = c.decision.name;
  ui.note = c.decision.note;
  ui.hits = null;
  render();
  $("#panel").scrollTop = 0;
  $(".item[aria-current='true']")?.scrollIntoView({ block: "nearest" });
}

function choose(id, name) {
  const c = cluster();
  ui.pick = { id, name };
  // Keep the lab's own wording when the choice goes back to the current term.
  ui.name = id === c.decision.id && c.decision.name ? c.decision.name : name;
  ui.hits = null;
  renderPanel();
  renderEvidence();
}

/* ---------- map ---------- */

function mapBox() {
  const cv = $("#map"), r = cv.getBoundingClientRect(), pad = 28;
  const { x0, x1, y0, y1 } = cells.box;
  const k = Math.min((r.width - 2 * pad) / (x1 - x0 || 1), (r.height - 2 * pad) / (y1 - y0 || 1));
  const ox = (r.width - k * (x1 - x0)) / 2, oy = (r.height - k * (y1 - y0)) / 2;
  return { r, x: (v) => ox + (v - x0) * k, y: (v) => r.height - oy - (v - y0) * k };
}

function rampColor(t) {
  const stops = [[228, 230, 225], [134, 182, 239], [13, 54, 107]];
  const p = Math.min(Math.max(t, 0), 1) * 2, i = Math.min(Math.floor(p), 1), f = p - i;
  return stops[i].map((a, j) => Math.round(a + (stops[i + 1][j] - a) * f));
}

function draw() {
  const cv = $("#map");
  if (!cells.xy || !S) return;
  const { r, x, y } = mapBox();
  const dpr = window.devicePixelRatio || 1;
  cv.width = Math.round(r.width * dpr);
  cv.height = Math.round(r.height * dpr);
  const ctx = cv.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  const n = cells.codes.length;
  const size = Math.min(Math.max(260 / Math.sqrt(n), 1.4), 5);
  const sel = S.clusters.findIndex((c) => c.name === ui.sel);
  const dot = (i) => ctx.fillRect(x(cells.xy[2 * i]) - size / 2, y(cells.xy[2 * i + 1]) - size / 2, size, size);

  if (ui.mode === "gene" && cells.gene) {
    let max = 0;
    for (const v of cells.gene) if (v > max) max = v;
    const bins = Array.from({ length: 12 }, () => []); // low cells first, so high cells stay on top
    for (let i = 0; i < n; i++) bins[max ? Math.min(11, Math.floor((cells.gene[i] / max) * 12)) : 0].push(i);
    bins.forEach((b, k) => { ctx.fillStyle = `rgb(${rampColor(k / 11)})`; b.forEach(dot); });
  } else {
    const groups = S.clusters.map(() => []);
    for (let i = 0; i < n; i++) groups[cells.codes[i]].push(i);
    const paint = (k, alpha) => { ctx.globalAlpha = alpha; ctx.fillStyle = color(S.clusters[k]); groups[k].forEach(dot); };
    groups.forEach((_, k) => k !== sel && paint(k, 0.3));
    if (sel >= 0) paint(sel, 0.95);
    ctx.globalAlpha = 1;
  }
  drawLabels(ctx, r, x, y);
}

/** Names above each cluster. The selected one goes first and a name never covers another. */
function drawLabels(ctx, r, x, y) {
  const taken = [];
  const list = S.clusters.map((c, k) => ({ c, k })).sort((a, b) => (b.c.name === ui.sel) - (a.c.name === ui.sel) || b.c.cells - a.c.cells);
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  for (const { c, k } of list) {
    const mid = cells.anchor(k);
    if (!mid) continue;
    const on = c.name === ui.sel;
    ctx.font = `${on ? 600 : 400} 12px ${css("--font")}`;
    const full = title(c), text = full.length > 30 ? `${full.slice(0, 29)}…` : full;
    const w = ctx.measureText(text).width + 8;
    const cx = Math.min(Math.max(x(mid[0]), w / 2 + 4), r.width - w / 2 - 4), cy = Math.max(y(mid[1]) - 12, 12);
    const box = [cx - w / 2, cy - 9, cx + w / 2, cy + 9];
    if (taken.some((t) => box[0] < t[2] && box[2] > t[0] && box[1] < t[3] && box[3] > t[1])) continue;
    taken.push(box);
    ctx.fillStyle = "rgba(255,255,255,0.82)";
    ctx.fillRect(box[0], box[1], w, 18);
    ctx.fillStyle = css(on ? "--ink" : "--ink-2");
    ctx.fillText(text, cx, cy);
  }
}

/** The top of the cluster near its median cell, so the name sits on the main island and covers few cells. */
function anchorOf(k) {
  const xs = [], ys = [];
  for (let i = 0; i < cells.codes.length; i++) if (cells.codes[i] === k) { xs.push(cells.xy[2 * i]); ys.push(cells.xy[2 * i + 1]); }
  if (!xs.length) return null;
  const med = (a) => [...a].sort((p, q) => p - q)[a.length >> 1];
  const mx = med(xs), my = med(ys);
  let best = 0, d = Infinity;
  xs.forEach((v, i) => { const e = (v - mx) ** 2 + (ys[i] - my) ** 2; if (e < d) { d = e; best = i; } });
  // Climb while cells continue above the median cell without a large gap.
  const span = (cells.box.y1 - cells.box.y0) / 40;
  let top = ys[best];
  for (const v of ys.filter((v, i) => v > top && Math.abs(xs[i] - xs[best]) < 2 * span).sort((p, q) => p - q)) {
    if (v - top > span) break;
    top = v;
  }
  return [xs[best], top];
}

function cellAt(ev) {
  const { r, x, y } = mapBox();
  const px = ev.clientX - r.left, py = ev.clientY - r.top;
  let best = -1, d = 14 * 14;
  for (let i = 0; i < cells.codes.length; i++) {
    const e = (x(cells.xy[2 * i]) - px) ** 2 + (y(cells.xy[2 * i + 1]) - py) ** 2;
    if (e < d) { d = e; best = i; }
  }
  return { i: best, px, py, w: r.width };
}

async function showGene(name) {
  const gene = cells.genes.get(name.trim().toUpperCase());
  if (!gene) return toast(`No gene named ${name.trim()} in this file.`, true);
  try {
    cells.gene = decode((await api(`/api/gene?${new URLSearchParams({ name: gene })}`)).values, Float32Array);
    ui.gene = gene;
    ui.mode = "gene";
    renderToolbar();
    draw();
  } catch (e) {
    toast(e.message, true);
  }
}

/* ---------- render ---------- */

function render() {
  const anchors = new Map();
  cells.anchor = (k) => { if (!anchors.has(k)) anchors.set(k, anchorOf(k)); return anchors.get(k); };
  renderBar();
  renderQueue();
  renderToolbar();
  renderPanel();
  renderEvidence();
  draw();
}

function renderBar() {
  document.title = `${S.file} · single-cell-copilot`;
  $("#file-name").textContent = S.file;
  $("#file-meta").innerHTML = [plural(S.cells, "cell"), plural(S.clusters.length, "cluster"), S.species].map((t) => `<span>${esc(t)}</span>`).join("");
  $("#tissue").value = S.tissue || "";
}

function renderQueue() {
  const all = queue(), open = all.filter(needs), rest = all.filter((c) => !needs(c));
  const sub = (c) => {
    const parts = [c.status !== "supported" && STATUS[c.status].name, title(c) !== c.name && `cluster ${c.name}`, c.decision.reviewed && "confirmed"];
    const text = parts.filter(Boolean).join(", ");
    return text && `<span class="sub">${esc(text[0].toUpperCase() + text.slice(1))}</span>`;
  };
  const row = (c) => `<li><button class="item" type="button" data-cluster="${esc(c.name)}" aria-current="${c.name === ui.sel}" style="--c:var(${STATUS[c.status].color})">
    <span class="dot"></span><span class="name" title="${esc(title(c))}">${esc(title(c))}</span><span class="count">${num(c.cells)}</span>
    ${sub(c)}</button></li>`;
  const pending = rest.some((c) => !c.decision.reviewed);
  $("#queue").innerHTML = `
    <section><header><h2>Needs you</h2><span class="meta">${open.length}</span></header>
      ${open.length ? `<ul>${open.map(row).join("")}</ul>` : `<p class="done">Every contested cluster is settled.</p>`}</section>
    <section><header><h2>${pending ? "Supported" : "Settled"}</h2>
      ${pending ? `<button id="btn-accept" class="plain" type="button">Confirm all</button>` : `<span class="meta">${rest.length}</span>`}</header>
      <ul>${rest.map(row).join("")}</ul></section>`;
}

function renderToolbar() {
  $$("[data-mode]").forEach((b) => b.setAttribute("aria-checked", String(b.dataset.mode === ui.mode)));
  if (document.activeElement !== $("#gene")) $("#gene").value = ui.gene;
  if (ui.mode === "gene") {
    $("#legend").innerHTML = `<span>${esc(ui.gene)}</span><span>none</span><span class="ramp"></span><span>highest</span>`;
    return;
  }
  const seen = new Set(S.clusters.map((c) => c.status)), names = new Map();
  for (const k of ORDER) if (seen.has(k)) names.set(STATUS[k].color, [...(names.get(STATUS[k].color) || []), STATUS[k].name]);
  $("#legend").innerHTML = [...names].map(([k, t]) => `<span><span class="dot" style="--c:var(${k})"></span>${t.join(", ")}</span>`).join("");
}

function renderPanel() {
  const c = cluster(), d = c.decision;
  const options = c.candidates.map((x) => ({ ...x }));
  const add = (id, name, score, tag) => {
    const known = options.find((o) => o.id === id);
    if (known) known.tag = tag;
    else options.unshift({ id, name, score, tag });
  };
  if (ui.pick && !options.some((o) => o.id === ui.pick.id) && ui.pick.id !== d.id) add(ui.pick.id, ui.pick.name, null, "Your choice");
  if (d.id) add(d.id, c.term, c.score, d.source === "file" ? "Label in the file" : "Current label");
  const note = S.review?.notes.filter((n) => n.cluster === c.name) || [];
  const changed = ui.pick?.id !== (d.id || undefined) || ui.name.trim() !== d.name;

  $("#panel").innerHTML = `
    <div>
      <h2>${esc(title(c))}</h2>
      <p class="facts">${plural(c.cells, "cell")}, ${num(c.genes)} genes per cell, ${(c.mito * 100).toFixed(1)}% mitochondrial</p>
    </div>
    <div>
      <p class="status"><span class="dot" style="--c:var(${STATUS[c.status].color})"></span>${STATUS[c.status].name}</p>
      <p class="why">${esc(c.why)}</p>
    </div>
    ${c.second ? `<div class="action"><button id="btn-split" class="quiet" type="button">Split off ${plural(c.second.cells, "cell")}</button></div>` : ""}
    ${c.parent ? `<div class="action"><span class="facts">Split from cluster ${esc(c.parent)}.</span><button id="btn-join" class="quiet" type="button">Undo the split</button></div>` : ""}
    ${note.map((n) => `<p class="note">${esc(n.advice)}</p>`).join("")}
    <div>
      <h3>Cell type</h3>
      <div role="radiogroup" aria-label="Cell type">${options.map((o) => `
        <label class="cand"><input type="radio" name="cand" value="${esc(o.id)}" data-name="${esc(o.name)}"${ui.pick?.id === o.id ? " checked" : ""}>
          <span class="t">${esc(o.name)}${o.tag ? `<small>${o.tag}</small>` : ""}</span>
          <span class="s">${o.score === null ? "" : `<i style="width:${Math.min(Math.max(o.score / BEST, 0), 1) * 100}%"></i>`}</span>
          <span class="v" title="Marker score">${o.score === null ? "–" : o.score.toFixed(2)}</span></label>`).join("")}</div>
    </div>
    <div class="field"><label for="search">Another cell type</label>
      <input id="search" type="text" placeholder="Search the Cell Ontology" autocomplete="off" spellcheck="false">
      <div id="hits" class="hits" hidden></div></div>
    <div class="field"><label for="name">Name in your data</label><input id="name" type="text" value="${esc(ui.name)}" spellcheck="false"></div>
    <div class="field"><label for="note">Note for the report</label><textarea id="note">${esc(ui.note)}</textarea></div>
    <button id="btn-confirm" class="primary confirm" type="button">${confirmText(d, changed)}</button>
    <p class="keys"><kbd>J</kbd> <kbd>K</kbd> next and previous cluster, <kbd>Enter</kbd> confirm</p>`;
}

const confirmText = (d, changed) =>
  changed && d.name ? "Change label" : d.reviewed ? "Go to next" : cluster().status === "contested" ? "Keep this label" : "Confirm label";

const cache = new Map(); // marker rows, by cluster composition and term
async function markerRows(c, id) {
  const key = `${c.name}|${c.cells}|${S.clusters.length}|${id}`;
  if (!cache.has(key)) {
    const rows = api(`/api/markers?${new URLSearchParams({ cluster: c.name, id })}`);
    rows.catch(() => cache.delete(key)); // a failed request is asked again next time
    cache.set(key, rows);
  }
  return cache.get(key);
}

async function renderEvidence() {
  const c = cluster(), label = c.decision.id;
  // Left: the current label. Right: the choice under test, the second population, or the strongest rival.
  const rival = ui.pick && ui.pick.id !== label ? ui.pick.id : c.second?.id || c.candidates.find((x) => x.id !== label)?.id;
  const ids = [label, rival].filter(Boolean);
  const token = (renderEvidence.token = {});
  let sets;
  try {
    sets = await Promise.all(ids.map((id) => markerRows(c, id)));
  } catch (e) {
    return toast(e.message, true);
  }
  if (token !== renderEvidence.token) return; // a newer selection is on screen
  const column = (set, id) => `<div><h3 title="${esc(set.name)}">${esc(set.name)}</h3>
    <p class="cap">${id === label ? "Markers of the current label" : id === c.second?.id ? "Markers of the second population" : "Markers of the alternative"}</p>
    ${set.rows.length ? set.rows.map((g) => `<button class="gene" type="button" data-gene="${esc(g.gene)}" title="${esc(g.gene)}: ${pct(g.in)} of this cluster, ${pct(g.out)} of the highest other cluster">
      <b>${esc(g.gene)}</b><span class="track"><i style="width:${g.in * 100}%"></i><u style="left:calc(${g.out * 100}% - 1px)"></u></span><span class="v">${pct(g.in)}</span></button>`).join("")
      : `<p class="why">The reference has no marker list for this type.</p>`}</div>`;
  $("#evidence").innerHTML = `${ids.map((id, i) => column(sets[i], id)).join("")}
    <div><h3>What stands out</h3><p class="cap">Highest in this cluster</p>
      <div class="genes">${c.top_genes.map((g) => `<button type="button" data-gene="${esc(g.gene)}" title="${pct(g.in)} here, ${pct(g.out)} in the highest other cluster">${esc(g.gene)}</button>`).join("")}</div></div>
    <p class="key"><span><i></i>cells with the gene in this cluster</span><span><u></u>highest other cluster</span></p>`;
}

/* ---------- actions ---------- */

async function confirm() {
  const c = cluster();
  const next = queue().filter(needs).find((x) => x.name !== c.name);
  const body = { cluster: c.name, id: ui.pick?.id ?? null, name: ui.name, note: ui.note, reviewed: true };
  if (await act("/api/label", body)) {
    toast(`${title(cluster())} confirmed.`);
    select(next ? next.name : c.name);
  }
}

async function change(path, body, busy, done) {
  if (await act(path, body, busy)) {
    select(ui.sel);
    if (done) toast(done);
  }
}

function step(by) {
  const all = queue(), i = all.findIndex((c) => c.name === ui.sel);
  select(all[(i + by + all.length) % all.length].name);
}

async function searchTerms(q) {
  const { hits } = q.trim() ? await api(`/api/search?${new URLSearchParams({ q })}`) : { hits: null };
  if ($("#search").value !== q) return;
  ui.hits = hits;
  ui.hit = 0;
  renderHits();
}

function renderHits() {
  const box = $("#hits");
  box.hidden = !ui.hits;
  box.innerHTML = !ui.hits ? "" : ui.hits.length
    ? ui.hits.map((h, i) => `<button type="button" class="${i === ui.hit ? "on" : ""}" data-id="${esc(h.id)}" data-name="${esc(h.name)}"><span>${esc(h.name)}</span><small>${esc(h.id)}</small></button>`).join("")
    : "<p>No cell type matches. Try a broader word.</p>";
}

function dialog(html) {
  $("#dialog").innerHTML = html;
  if (!$("#dialog").open) $("#dialog").showModal();
}

function openExport() {
  const open = S.clusters.filter(needs).length;
  dialog(`<h2>Export the labels</h2>
    <p>${open ? `${plural(open, "cluster")} still ${open === 1 ? "needs" : "need"} you. The report marks ${open === 1 ? "it" : "them"} as not reviewed.` : "Every contested cluster is settled."}</p>
    <dl><dt>Folder</dt><dd>${esc(S.out)}</dd>
      <dt>Files</dt><dd>Labelled .h5ad, cell table for Scanpy or Seurat, HTML report with a methods paragraph, and a log that replays this review.</dd></dl>
    <footer><button class="quiet" type="button" data-close>Cancel</button><button id="btn-write" class="primary" type="button">Export</button></footer>`);
}

async function writeFiles() {
  $("#btn-write").disabled = true;
  $("#btn-write").textContent = "Exporting…";
  if (!(await act("/api/export", {}))) return $("#dialog").close();
  dialog(`<h2>Exported</h2><dl>${Object.values(S.exported).map((f) => `<dt>${esc(f.split(/[\\/]/).pop())}</dt><dd>${esc(f)}</dd>`).join("")}</dl>
    <footer><a class="quiet" href="/report" target="_blank" rel="noopener">Open report</a><button class="primary" type="button" data-close>Done</button></footer>`);
}

async function openAdvice() {
  let sent;
  try {
    sent = await api("/api/summary");
  } catch (e) {
    return toast(e.message, true);
  }
  dialog(`<h2>Ask Claude for a second opinion</h2>
    <p>Claude sees only the text below: gene names, shares, scores and labels. No cell leaves this machine. Sign in with <code>ant auth login</code> or set ANTHROPIC_API_KEY.</p>
    <pre>${esc(JSON.stringify(sent, null, 1))}</pre>
    <footer><button class="quiet" type="button" data-close>Cancel</button><button id="btn-send" class="primary" type="button">Send summary</button></footer>`);
}

async function sendAdvice() {
  $("#dialog").close();
  if (!(await act("/api/advice", {}, "Claude reads the summary. This takes about a minute."))) return;
  render();
  dialog(`<h2>Second opinion</h2><p>${esc(S.review.summary)}</p>
    <dl>${S.review.notes.map((n) => `<dt>${esc(n.cluster)}</dt><dd>${esc(n.advice)}</dd>`).join("")}</dl>
    <footer><button class="primary" type="button" data-close>Close</button></footer>`);
}

/* ---------- events ---------- */

document.addEventListener("click", (ev) => {
  const b = ev.target.closest("button");
  if (!b) { if (ui.hits && !ev.target.closest(".field")) { ui.hits = null; renderHits(); } return; }
  const d = b.dataset;
  if (d.cluster !== undefined) select(d.cluster);
  else if (d.gene) showGene(d.gene);
  else if (d.id) choose(d.id, d.name);
  else if (d.mode === "check") { ui.mode = "check"; renderToolbar(); draw(); }
  else if (d.mode === "gene") showGene(ui.gene || cluster().top_genes[0]?.gene || "");
  else if (d.close !== undefined) $("#dialog").close();
  else if (b.id === "btn-confirm") confirm();
  else if (b.id === "btn-accept") change("/api/accept", {}, "", "Supported labels confirmed.");
  else if (b.id === "btn-split") change("/api/split", { cluster: ui.sel }, "Splitting the cluster…", "Cluster split. Check both parts.");
  else if (b.id === "btn-join") change("/api/join", { cluster: ui.sel }, "Undoing the split…", "Split undone.");
  else if (b.id === "btn-export") openExport();
  else if (b.id === "btn-write") writeFiles();
  else if (b.id === "btn-advice") openAdvice();
  else if (b.id === "btn-send") sendAdvice();
});

document.addEventListener("change", (ev) => {
  const t = ev.target;
  if (t.name !== "cand") return;
  choose(t.value, t.dataset.name);
  $(`#panel input[name="cand"][value="${CSS.escape(t.value)}"]`)?.focus(); // the panel was drawn again
});

document.addEventListener("input", (ev) => {
  const t = ev.target;
  if (t.id === "search") searchTerms(t.value).catch((e) => toast(e.message, true));
  if (t.id === "note") ui.note = t.value;
  if (t.id === "name") {
    ui.name = t.value;
    const d = cluster().decision;
    $("#btn-confirm").textContent = confirmText(d, ui.pick?.id !== (d.id || undefined) || ui.name.trim() !== d.name);
  }
});

document.addEventListener("keydown", (ev) => {
  const t = ev.target;
  if (t.id === "search" && ui.hits) {
    const n = ui.hits.length;
    if (ev.key === "Escape") ui.hits = null;
    else if (n && ev.key === "ArrowDown") ui.hit = (ui.hit + 1) % n;
    else if (n && ev.key === "ArrowUp") ui.hit = (ui.hit + n - 1) % n;
    else if (n && ev.key === "Enter") return choose(ui.hits[ui.hit].id, ui.hits[ui.hit].name);
    else return;
    ev.preventDefault();
    return renderHits();
  }
  if (t.id === "gene" && ev.key === "Enter") return showGene(t.value);
  if (t.id === "name" && ev.key === "Enter") return confirm();
  // A chosen candidate keeps the focus, so Enter there confirms it too.
  if (t.closest("input:not([type=radio]), textarea, select, dialog") || ev.metaKey || ev.ctrlKey || ev.altKey) return;
  if (ev.key === "j") step(1);
  else if (ev.key === "k") step(-1);
  else if (ev.key === "Enter" && !t.closest("button")) confirm();
});

$("#gene").addEventListener("change", (ev) => ev.target.value && showGene(ev.target.value));
$("#tissue").addEventListener("change", (ev) => change("/api/tissue", { tissue: ev.target.value }, "Scoring the clusters again…"));

let frame = 0;
$("#map").addEventListener("mousemove", (ev) => {
  cancelAnimationFrame(frame);
  frame = requestAnimationFrame(() => {
    if (!S || !cells.xy) return;
    const { i, px, py, w } = cellAt(ev), tip = $("#tip");
    tip.hidden = i < 0;
    if (i < 0) return;
    const c = S.clusters[cells.codes[i]];
    tip.textContent = ui.mode === "gene" ? `${title(c)}, ${ui.gene} ${cells.gene[i].toFixed(2)}` : `${title(c)}, ${STATUS[c.status].name.toLowerCase()}`;
    tip.style.top = `${Math.max(py - 32, 4)}px`;
    tip.style.left = `${Math.min(px + 10, w - tip.offsetWidth - 6)}px`;
  });
});
$("#map").addEventListener("mouseleave", () => { cancelAnimationFrame(frame); $("#tip").hidden = true; });
$("#map").addEventListener("click", (ev) => {
  const { i } = cellAt(ev);
  if (i >= 0) select(S.clusters[cells.codes[i]].name);
});
new ResizeObserver(draw).observe($(".map"));

async function start() {
  const [m, s] = await Promise.all([api("/api/map"), api("/api/state")]);
  cells.xy = decode(m.xy, Float32Array);
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (let i = 0; i < cells.xy.length; i += 2) {
    x0 = Math.min(x0, cells.xy[i]); x1 = Math.max(x1, cells.xy[i]);
    y0 = Math.min(y0, cells.xy[i + 1]); y1 = Math.max(y1, cells.xy[i + 1]);
  }
  cells.box = { x0, x1, y0, y1 };
  cells.genes = new Map(m.genes.map((g) => [g.toUpperCase(), g]));
  $("#tissue").innerHTML = `<option value="">all tissues</option>${m.tissues.map((t) => `<option>${esc(t)}</option>`).join("")}`;
  setState(s);
  $("#genes").innerHTML = [...new Set(S.clusters.flatMap((c) => c.top_genes.map((g) => g.gene)))].sort().map((g) => `<option value="${esc(g)}">`).join("");
  select(ui.sel);
}
start().catch((e) => toast(`Could not load the review: ${e.message}`, true, true));
