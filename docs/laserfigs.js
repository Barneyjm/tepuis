// Laser figures for the heights section (bump ?v= here and in index.html when laser.json changes shape): a map of laser readings over Roraima and Kukenán, a laser
// track across a chosen tepui, and highest points before/after the correction. Data: laser.json (laserfigs.py).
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
  const X = lo => (lo - lo0) / (lo1 - lo0) * W, Y = la => (la1 - la) / (la1 - la0) * H;
  [['Roraima', -60.745, 5.205], ['Kukenán', -60.836, 5.222]].forEach(([n, lo, la]) => { const e = el('text', { x: X(lo), y: Y(la), class: 'lz-name', 'text-anchor': 'middle' }, svg); e.textContent = n });
  // the track shown in the profile, when it lies on this map
  const line = el('line', { class: 'lz-track' }, svg), lbl = el('text', { class: 'lz-lbl' }, svg); lbl.textContent = 'profile track';
  const inBox = ([la, lo]) => la > la0 && la < la1 && lo > lo0 && lo < lo1;
  return P => {
    const on = inBox(P.start) && inBox(P.end);
    line.style.display = lbl.style.display = on ? '' : 'none';
    if (!on) return;
    line.setAttribute('x1', X(P.start[1])); line.setAttribute('y1', Y(P.start[0])); line.setAttribute('x2', X(P.end[1])); line.setAttribute('y2', Y(P.end[0]));
    lbl.setAttribute('x', X(P.start[1]) + 8); lbl.setAttribute('y', Y(P.start[0]) + 4);
  };
}

// one laser track across a tepui, with a switch between tepuis
function profile(root, D, onPick) {
  const W = 620, H = 330, m = { l: 66, r: 16, t: 14, b: 34 };
  const bar = document.createElement('div'); bar.className = 'lz-switch'; bar.setAttribute('role', 'group'); bar.setAttribute('aria-label', 'Choose a tepui');
  D.profiles.forEach((P, k) => { const b = document.createElement('button'); b.type = 'button'; b.textContent = P.name; b.dataset.k = k; bar.appendChild(b) });
  const key = document.createElement('div'); key.className = 'lz-key';
  key.innerHTML = '<span><i class="lz-k-dot"></i>laser readings</span><span><b class="lz-k-dem"></b>radar model</span><span><b class="lz-k-cor"></b>corrected</span>';
  const plot = document.createElement('div'); plot.className = 'lz-plot';
  root.append(bar, key, plot);
  const cap = root.parentElement.querySelector('figcaption');
  const tip = document.createElement('div'); tip.className = 'lz-tip'; tip.hidden = true;

  function draw(k) {
    const P = D.profiles[k];
    bar.querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.k == k));
    plot.textContent = ''; plot.appendChild(tip); tip.hidden = true;
    const all = P.laser.concat(P.dem, P.corrected), step = Math.max(...all) - Math.min(...all) > 1200 ? 500 : 250;
    const y0 = Math.floor((Math.min(...all) - 50) / step) * step, y1 = Math.ceil((Math.max(...all) + 50) / step) * step;
    const x1 = P.km[P.km.length - 1], xs = x1 > 12 ? 4 : x1 > 6 ? 2 : 1;
    const X = v => m.l + v / x1 * (W - m.l - m.r), Y = v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
    const gap = P.laser.map((v, i) => v - P.dem[i]), hiG = gap.filter(v => v > 100).sort((a, b) => a - b);
    const low = hiG.length >= 5, typ = low ? hiG[hiG.length >> 1] : 0;   // the typical summit gap, not a one-off
    let top = 0; if (low) gap.forEach((v, i) => { if (Math.abs(v - typ) < 40 && P.laser[i] > P.laser[top]) top = i });
    const svg = el('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': `Height along one ${P.inst} track across ${P.name}, laser readings against the radar model` }, plot);
    for (let v = y0; v <= y1; v += step) {
      el('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), class: 'lz-grid' }, svg);
      const t = el('text', { x: m.l - 6, y: Y(v) + 4, class: 'lz-ax', 'text-anchor': 'end' }, svg); t.textContent = fmt(v) + (v + step > y1 ? ' m' : '');
    }
    for (let v = 0; v <= x1; v += xs) { const t = el('text', { x: X(v), y: H - m.b + 18, class: 'lz-ax', 'text-anchor': 'middle' }, svg); t.textContent = v + (v + xs > x1 ? ' km' : '') }
    const line = (k, cls) => el('path', { d: P.km.map((v, i) => (i ? 'L' : 'M') + X(v).toFixed(1) + ' ' + Y(P[k][i]).toFixed(1)).join(''), class: cls }, svg);
    line('dem', 'lz-dem'); if (low) line('corrected', 'lz-cor');
    const dots = el('g', { class: 'lz-dots' }, svg);
    P.km.forEach((v, i) => el('circle', { cx: X(v).toFixed(1), cy: Y(P.laser[i]).toFixed(1), r: 2.2 }, dots));
    if (low) {   // the summit gap, marked where it is largest
      const x = X(P.km[top]), right = x > W / 2;
      el('line', { x1: x, x2: x, y1: Y(P.dem[top]), y2: Y(P.laser[top]) + 4, class: 'lz-gap' }, svg);
      const g = el('text', { x: x + (right ? -8 : 8), y: Y(P.dem[top]) + 22, class: 'lz-lbl', 'text-anchor': right ? 'end' : 'start' }, svg); g.textContent = `${fmt(typ)} m low`;
    }
    key.querySelector('span:last-child').style.display = low ? '' : 'none';
    if (cap) cap.textContent = `One ${P.inst} track across ${P.name}, north to south. ` + (low
      ? `On top the radar model is about ${fmt(typ)} m too low; the laser follows the wall all the way.`
      : `Here the radar model was right: laser and radar agree, cliffs included.`);
    // hover: nearest reading
    const cross = el('line', { y1: m.t, y2: H - m.b, class: 'lz-cross', visibility: 'hidden' }, svg);
    const hit = el('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: 'transparent' }, svg);
    hit.addEventListener('pointermove', e => {
      const r = svg.getBoundingClientRect(), sx = (e.clientX - r.left) / r.width * W;
      let i = 0, best = 1e9; P.km.forEach((v, j) => { const d = Math.abs(X(v) - sx); if (d < best) { best = d; i = j } });
      cross.setAttribute('x1', X(P.km[i])); cross.setAttribute('x2', X(P.km[i])); cross.setAttribute('visibility', 'visible');
      tip.innerHTML = `<b>${P.km[i].toFixed(1)} km</b><span>Laser ${fmt(P.laser[i])} m</span><span>Radar ${fmt(P.dem[i])} m</span>` + (low ? `<span>Corrected ${fmt(P.corrected[i])} m</span>` : '');
      tip.hidden = false; tip.style.left = Math.min(r.width - 150, Math.max(0, e.clientX - r.left + 12)) + 'px'; tip.style.top = Math.max(0, e.clientY - r.top - 70) + 'px';
    });
    hit.addEventListener('pointerleave', () => { tip.hidden = true; cross.setAttribute('visibility', 'hidden') });
    onPick(P);
  }
  bar.addEventListener('click', e => { const b = e.target.closest('button'); if (b) draw(+b.dataset.k) });
  draw(0);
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


// Why tops go missing: the radar records height modulo one step and the processor counts wraps,
// assuming no jump between neighbouring pixels is over half a step. A cliff breaks that.
// Where the wall is too steep to count, the toy joins the top on by the smallest jump that fits the
// phase. (Counting pixel by pixel up an even wall aliases: it can run downhill and lose more than the cliff.)
function wrapDemo(root) {
  const N = 120, W = 640, H = 470, L = 56, R = 12, PW = W - L - R;
  const ctl = document.createElement('div'); ctl.className = 'wr-ctl';
  const mk = (id, label, min, max, step, val) => {
    const r = document.createElement('label'); r.innerHTML = `<span>${label}</span><input type="range" min="${min}" max="${max}" step="${step}" value="${val}"><b></b>`;
    ctl.appendChild(r); return r;
  };
  const rH = mk('h', 'Cliff height', 0, 600, 10, 440), rS = mk('s', 'Radar step', 30, 60, 1, 48), rW = mk('w', 'Wall width', 1, 45, 1, 1);
  const out = document.createElement('div'); out.className = 'wr-out';
  const svg = el('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'A tepui wall, the radar\'s wrapped height, and the height rebuilt by counting wraps, which loses whole steps at the cliff' });
  root.append(ctl, out, svg);
  const X = i => L + i * PW / (N - 1);
  function draw() {
    const Hc = +rH.querySelector('input').value, S = +rS.querySelector('input').value, Wd = +rW.querySelector('input').value;
    rH.querySelector('b').textContent = Hc + ' m'; rS.querySelector('b').textContent = S + ' m'; rW.querySelector('b').textContent = Wd * 30 + ' m';
    // flat ground with a little relief that fades out at the wall, so the wall rises by exactly Hc
    const A = 40, B = A + Wd, rise = Hc / Wd, broke = rise >= S / 2, k = broke ? Math.round(Hc / S) : 0, miss = k * S;
    const z = [], u = [];
    for (let i = 0; i < N; i++) {
      const t = Math.min(1, Math.max(0, (i - A) / Wd)), fade = Math.min(1, Math.max(A - i, i - B, 0) / 8);
      z.push(14 + fade * (8 * Math.sin(i / 7) + 4 * Math.sin(i / 2.3)) + Hc * t);
      u.push(z[i] - miss * t);
    }
    const wr = z.map(v => ((v % S) + S) % S);
    out.innerHTML = `<span>Rise per pixel <b class="${broke ? 'wr-bad' : ''}">${rise.toFixed(1)} m</b> (limit ${(S / 2).toFixed(1)})</span><span>True cliff <b>${fmt(Hc)} m</b></span><span>Rebuilt <b>${fmt(Hc - miss)} m</b></span><span>Missing <b class="${k ? 'wr-bad' : ''}">${fmt(miss)} m${k ? ` (${k} step${k > 1 ? 's' : ''})` : ''}</b></span>`;
    svg.textContent = '';
    const top = Math.max(650, Hc + 40);
    const panel = (y0, h, lo, hi, title, sub) => {
      el('rect', { x: L, y: y0, width: PW, height: h, class: 'wr-box' }, svg);
      const a = el('text', { x: L, y: y0 - 8, class: 'lz-lbl' }, svg); a.textContent = title;
      const b = el('text', { x: W - R, y: y0 - 8, class: 'lz-ax', 'text-anchor': 'end' }, svg); b.textContent = sub;
      return v => y0 + h - (v - lo) / (hi - lo) * h;
    };
    const line = (arr, Y, cls) => el('path', { d: arr.map((v, i) => (i ? 'L' : 'M') + X(i).toFixed(1) + ' ' + Y(v).toFixed(1)).join(''), class: cls }, svg);
    const Y1 = panel(28, 118, -50, top, '1. The ground', 'a tepui wall');
    line(z, Y1, 'wr-true');
    const Y2 = panel(184, 84, 0, S, '2. What the radar records', `height mod ${S} m`);
    const p2 = [];
    for (let i = 0; i < N; i++) p2.push((i && Math.floor(z[i] / S) === Math.floor(z[i - 1] / S) ? 'L' : 'M') + X(i).toFixed(1) + ' ' + Y2(wr[i]).toFixed(1));
    el('path', { d: p2.join(''), class: 'wr-wrap' }, svg);
    for (let i = A; i <= B; i++) el('circle', { cx: X(i), cy: Y2(wr[i]), r: 2.5, class: 'wr-dot' }, svg);
    const Y3 = panel(306, 118, -50, top, '3. Rebuilt by counting wraps', broke ? 'smallest jump that fits' : 'every wrap counted');
    line(z, Y3, 'wr-ghost'); line(u, Y3, 'wr-rebuilt');
    if (k) {
      const m = N - 10, x = X(m), a = Y3(z[m]), b = Y3(u[m]);
      el('line', { x1: x, x2: x, y1: a, y2: b, class: 'lz-gap' }, svg);
      const t = el('text', { x: x - 6, y: b - a > 40 ? (a + b) / 2 + 6 : a - 8, class: 'lz-lbl', 'text-anchor': 'end' }, svg); t.textContent = `${fmt(miss)} m low`;
    }
    const key = el('text', { x: L, y: H - 12, class: 'lz-ax' }, svg); key.textContent = 'Dashed: true ground. Pink: rebuilt.';
  }
  ctl.addEventListener('input', draw); draw();
}

function init() {
  const wd = document.getElementById('wrap-demo'); if (wd) wrapDemo(wd);
  const host = document.getElementById('laser-figs');
  if (!host) return;
  fetch('laser.json?v=7').then(r => r.json()).then(D => {
    const setTrack = map(host.querySelector('[data-f=map]'), D);
    profile(host.querySelector('[data-f=profile]'), D, setTrack);
    dumbbell(host.querySelector('[data-f=bars]'), D);
  }).catch(e => { host.querySelectorAll('[data-f]').forEach(p => p.textContent = 'Figure could not load (' + e.message + '). Try reloading.'); console.error(e) });
}
if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init); else init();
})();
