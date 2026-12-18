// Laser figures for the heights section: a map of laser readings over Roraima and Kukenán, one ICESat-2
// track across Roraima, and highest points before/after the correction. Data: laser.json (laserfigs.py).
(() => {
const NS = 'http://www.w3.org/2000/svg';
const el = (tag, attrs = {}, parent) => { const e = document.createElementNS(NS, tag); for (const k in attrs) e.setAttribute(k, attrs[k]); if (parent) parent.appendChild(e); return e };
const fmt = v => Math.round(v).toLocaleString('en-US');
// laser minus radar height: diverging, grey midpoint
const bin = d => d > 300 ? 'hi' : d > 50 ? 'mid' : d < -50 ? 'neg' : 'ok';

function map(root, D) {
  const [la0, la1, lo0, lo1] = D.box, W = 864, H = 720;
  const svg = el('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Map of Roraima and Kukenán with laser readings coloured by how far the radar model is below them' }, root);
  el('image', { href: 'img/laser-relief.png', x: 0, y: 0, width: W, height: H, preserveAspectRatio: 'none' }, svg);
  const g = { ok: el('g', { class: 'lz-ok' }, svg), neg: el('g', { class: 'lz-neg' }, svg), mid: el('g', { class: 'lz-mid' }, svg), hi: el('g', { class: 'lz-hi' }, svg) };
  for (const [lo, la, d] of D.pts) el('circle', { cx: ((lo - lo0) / (lo1 - lo0) * W).toFixed(1), cy: ((la1 - la) / (la1 - la0) * H).toFixed(1), r: 2.6 }, g[bin(d)]);
  // the profile track and place names
  const P = D.profile, X = lo => (lo - lo0) / (lo1 - lo0) * W, Y = la => (la1 - la) / (la1 - la0) * H;
  el('line', { x1: X(P.start[1]), y1: Y(P.start[0]), x2: X(P.end[1]), y2: Y(P.end[0]), class: 'lz-track' }, svg);
  const t = el('text', { x: X(P.start[1]) + 8, y: Y(P.start[0]) + 4, class: 'lz-lbl' }, svg); t.textContent = 'profile track';
  [['Roraima', -60.745, 5.205], ['Kukenán', -60.836, 5.222]].forEach(([n, lo, la]) => { const e = el('text', { x: X(lo), y: Y(la), class: 'lz-name', 'text-anchor': 'middle' }, svg); e.textContent = n });
}

function profile(root, D) {
  const P = D.profile, W = 620, H = 330, m = { l: 66, r: 16, t: 14, b: 34 };
  const x0 = 0, x1 = P.km[P.km.length - 1], y0 = 600, y1 = 3000;
  const X = v => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  const svg = el('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Height along one ICESat-2 track across Roraima: the laser rises about 435 m above the radar model on the summit and matches it in the lowland' }, root);
  for (let v = 1000; v <= 3000; v += 500) {
    el('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), class: 'lz-grid' }, svg);
    const t = el('text', { x: m.l - 6, y: Y(v) + 4, class: 'lz-ax', 'text-anchor': 'end' }, svg); t.textContent = fmt(v) + (v === 3000 ? ' m' : '');
  }
  for (let v = 0; v <= x1; v += 2) { const t = el('text', { x: X(v), y: H - m.b + 18, class: 'lz-ax', 'text-anchor': 'middle' }, svg); t.textContent = v + (v === 12 ? ' km' : '') }
  const line = (k, cls) => el('path', { d: P.km.map((v, i) => (i ? 'L' : 'M') + X(v).toFixed(1) + ' ' + Y(P[k][i]).toFixed(1)).join(''), class: cls }, svg);
  line('dem', 'lz-dem'); line('corrected', 'lz-cor');
  const dots = el('g', { class: 'lz-dots' }, svg);
  P.km.forEach((v, i) => el('circle', { cx: X(v).toFixed(1), cy: Y(P.laser[i]).toFixed(1), r: 2.2 }, dots));
  // the summit gap, labelled where it is largest
  const top = P.laser.indexOf(Math.max(...P.laser));
  el('line', { x1: X(P.km[top]), x2: X(P.km[top]), y1: Y(P.dem[top]), y2: Y(P.laser[top]) + 4, class: 'lz-gap' }, svg);
  const g = el('text', { x: W - m.r, y: Y(P.dem[top]) + 24, class: 'lz-lbl', 'text-anchor': 'end' }, svg); g.textContent = `${fmt(P.laser[top] - P.dem[top])} m low`;
  const lx = m.l + 12;
  [['Laser readings', 'lz-k-dot', Y(2930)], ['Corrected', 'lz-k-cor', Y(2730)], ['Radar model', 'lz-k-dem', Y(2530)]].forEach(([s, c, y]) => {
    if (c === 'lz-k-dot') el('circle', { cx: lx + 6, cy: y - 4, r: 3, class: c }, svg); else el('line', { x1: lx, x2: lx + 14, y1: y - 4, y2: y - 4, class: c }, svg);
    const t = el('text', { x: lx + 20, y, class: 'lz-ax' }, svg); t.textContent = s;
  });
  // hover: nearest reading
  const tip = document.createElement('div'); tip.className = 'lz-tip'; tip.hidden = true; root.appendChild(tip);
  const cross = el('line', { y1: m.t, y2: H - m.b, class: 'lz-cross', visibility: 'hidden' }, svg);
  const hit = el('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: 'transparent' }, svg);
  const move = e => {
    const r = svg.getBoundingClientRect(), sx = (e.clientX - r.left) / r.width * W;
    let i = 0, best = 1e9; P.km.forEach((v, j) => { const d = Math.abs(X(v) - sx); if (d < best) { best = d; i = j } });
    cross.setAttribute('x1', X(P.km[i])); cross.setAttribute('x2', X(P.km[i])); cross.setAttribute('visibility', 'visible');
    tip.innerHTML = `<b>${P.km[i].toFixed(1)} km</b><span>Laser ${fmt(P.laser[i])} m</span><span>Radar ${fmt(P.dem[i])} m</span><span>Corrected ${fmt(P.corrected[i])} m</span>`;
    tip.hidden = false; tip.style.left = Math.min(r.width - 150, Math.max(0, e.clientX - r.left + 12)) + 'px'; tip.style.top = Math.max(0, e.clientY - r.top - 70) + 'px';
  };
  hit.addEventListener('pointermove', move); hit.addEventListener('pointerleave', () => { tip.hidden = true; cross.setAttribute('visibility', 'hidden') });
}

function dumbbell(root, D) {
  const B = D.bars, W = 620, row = 32, m = { l: 150, r: 70, t: 22, b: 26 }, H = m.t + B.length * row + m.b;
  const v0 = 1400, v1 = 3000, X = v => m.l + (v - v0) / (v1 - v0) * (W - m.l - m.r);
  const svg = el('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Highest point of each plateau before and after the laser correction' }, root);
  for (let v = 1500; v <= 3000; v += 500) {
    el('line', { x1: X(v), x2: X(v), y1: m.t - 6, y2: H - m.b, class: 'lz-grid' }, svg);
    const t = el('text', { x: X(v), y: H - m.b + 18, class: 'lz-ax', 'text-anchor': 'middle' }, svg); t.textContent = fmt(v) + (v === 3000 ? ' m' : '');
  }
  const k1 = el('text', { x: X(v0), y: 12, class: 'lz-ax' }, svg); k1.innerHTML = '<tspan class="lz-k-before">●</tspan> radar model   <tspan class="lz-k-after">●</tspan> corrected   <tspan class="lz-k-survey">◆</tspan> GNSS survey';
  B.forEach((b, i) => {
    const y = m.t + i * row + row / 2, nm = b.name || 'No name (no. ' + b.n + ')';
    const t = el('text', { x: m.l - 10, y: y + 4, class: 'lz-ax lz-row', 'text-anchor': 'end' }, svg); t.textContent = nm.replace(/ (Tepuy|Massif|Tepuy Massif)$/, '');
    el('line', { x1: X(b.top_dem), x2: X(b.top) - 6, y1: y, y2: y, class: 'lz-bar' }, svg);
    el('circle', { cx: X(b.top_dem), cy: y, r: 5, class: 'lz-before' }, svg);
    el('circle', { cx: X(b.top), cy: y, r: 5, class: 'lz-after' }, svg);
    const v = el('text', { x: X(b.top) + 10, y: y + 4, class: 'lz-ax' }, svg); v.textContent = '+' + fmt(b.top - b.top_dem) + ' m';
    if (b.n === 31) {                                    // Gilbertson's 2026 GNSS survey of Roraima's summit
      el('path', { d: `M${X(2805.8)} ${y - 20} l4 6 l-4 6 l-4 -6 z`, class: 'lz-survey' }, svg);
    }
  });
}

function init() {
  const host = document.getElementById('laser-figs');
  if (!host) return;
  fetch('laser.json').then(r => r.json()).then(D => {
    map(host.querySelector('[data-f=map]'), D);
    profile(host.querySelector('[data-f=profile]'), D);
    dumbbell(host.querySelector('[data-f=bars]'), D);
  }).catch(e => { host.querySelectorAll('.lz-plot').forEach(p => p.textContent = 'Figure could not load.'); console.error(e) });
}
if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init); else init();
})();
