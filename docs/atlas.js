/* Interactive map of every detected plateau, and a 3D viewer for each one.
   Data from atlas.py: atlas/base.jpg, atlas/shapes.json, atlas/geology.json, tiles/<n>.png, tiles/index.json. */
(function () {
'use strict';
const W = 3000, H = 2100;                                  // world pixels: 300 per degree, 68-58 W, 7-0 N
const X = lon => (lon + 68) * 300, Y = lat => (7 - lat) * 300;
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const fmt = n => Math.round(n).toLocaleString('en-US');
const COUNTRY = { VE: 'Venezuela', BR: 'Brazil', GY: 'Guyana', CO: 'Colombia', SR: 'Suriname' };

function parse(t) {
  const [h, ...rs] = t.trim().split('\n'); const k = h.split(',');
  return rs.map(r => { const v = r.split(','); const o = {}; k.forEach((kk, i) => { const x = v[i]; o[kk] = x !== '' && !isNaN(x) ? +x : x }); return o });
}
let dataP = null, geoP = null;
function data() {
  return dataP ||= Promise.all([fetch('plateaus.csv').then(r => r.text()), fetch('atlas/shapes.json').then(r => r.json())]).then(([csv, shapes]) => {
    const all = parse(csv), by = new Map(all.map(r => [r.n, r]));
    const top = shapes.map(s => Object.assign(by.get(s.n), { rings: s.rings })).filter(Boolean);
    top.forEach(p => {
      let x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
      p.rings.forEach(rg => rg.forEach(([lo, la]) => { const x = X(lo), y = Y(la); x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y) }));
      p.box = [x0, y0, x1, y1];
      p.label = p.name ? String(p.name) : '';
      p.inside = all.filter(r => r.within === p.n).length;
      p.rock = p.on_roraima === '' || p.on_roraima == null ? 'na' : p.on_roraima >= 0.5 ? 'on' : 'off';
    });
    top.sort((a, b) => b.area_km2 - a.area_km2);
    return { all, top };
  });
}
const geology = () => geoP ||= fetch('atlas/geology.json').then(r => r.json());
const ringsPath = rings => rings.map(rg => 'M' + rg.map(([lo, la]) => X(lo).toFixed(1) + ',' + Y(la).toFixed(1)).join('L') + 'Z').join('');
const title = p => p.label || 'No name found (no. ' + p.n + ')';
// Google Maps satellite view centred on the plateau, zoomed so the whole outline fits
const gmaps = p => { const span = Math.max(1.2, Math.sqrt(p.area_km2) * 1.8), z = Math.max(9, Math.min(16, Math.round(Math.log2(80150 / span) - 0.3)));
  return `https://www.google.com/maps/@?api=1&map_action=map&center=${p.lat},${p.lon}&zoom=${z}&basemap=satellite` };
// metrics the map and table can rank by: [label, value, format]
const RANKS = {
  area: ['Summit area', p => p.area_km2, v => fmt(v) + ' km²'],
  drop: ['Drop to foot', p => p.drop_m, v => fmt(v) + ' m'],
  wall: ['Median wall height', p => p.wall_med_m, v => fmt(v) + ' m'],
  wall90: ['Tallest walls (90th pct)', p => p.wall_p90_m, v => fmt(v) + ' m'],
  cliff: ['Share of rim that is cliff', p => p.rim_cliff, v => Math.round(v * 100) + '%'],
  top: ['Highest point', p => p.top_m, v => fmt(v) + ' m'],
};
// what the NASA laser check found for this plateau (see the heights note on the page)
const laserTxt = p => {
  const o = +p.laser_offset_m || 0, st = String(p.laser_check || '');
  if (o) return 'corrected ' + (o > 0 ? '+' : '−') + fmt(Math.abs(o)) + ' m';
  if (/^(checked|corrected|radar)/.test(st)) return st.includes('part') ? 'partly checked, no shift' : 'checked, no shift';
  return 'not checked';
};
const gradeTxt = p => p.grade === 'clear' ? 'Clear tepui' : 'Possible tepui';

/* ---------- map ---------- */
function Atlas(root, opt) {
  opt = Object.assign({ mode: 'grade', geology: false, hud: true, revealGeology: false }, opt);
  root.classList.add('at'); if (opt.mode === 'rock') root.classList.add('rock');
  root.innerHTML = `${opt.hud ? '<div class="at-hud"></div>' : ''}
  <div class="at-main"><div class="at-view" tabindex="0" aria-label="Map of tepui-type plateaus. Use the search box to find one, plus and minus to zoom.">
    <div class="at-world"><img src="atlas/base.jpg" alt="" width="3000" height="2100" decoding="async">
      <svg viewBox="0 0 ${W} ${H}" aria-hidden="true">
        <defs><pattern id="at-hatch" width="10" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(40)"><rect width="10" height="10" fill="#ffab3d" fill-opacity=".22"/><line x1="0" y1="0" x2="0" y2="10" stroke="#ffab3d" stroke-opacity=".55" stroke-width="3"/></pattern></defs>
        <g class="at-geo"></g><g class="at-shapes"></g><g class="at-dots"></g></svg></div>
    <div class="at-lbls"></div>
    <div class="at-zoom"><button class="at-btn" data-z="in" aria-label="Zoom in">+</button><button class="at-btn" data-z="out" aria-label="Zoom out">−</button><button class="at-btn" data-z="home" aria-label="Show the whole region" style="font-size:15px">⤢</button></div>
    <div class="at-hint">Use ⌘ or Ctrl + scroll to zoom, or the + button</div>
    <div class="at-tip" hidden></div>
    <div class="at-card" hidden></div>
  </div><div class="at-rankp" hidden></div></div>
  <div class="at-bar"></div><div class="at-leg"></div>`;
  const q = s => root.querySelector(s);
  const rankp = q('.at-rankp'), view = q('.at-view'), world = q('.at-world'), lbls = q('.at-lbls'), tip = q('.at-tip'), card = q('.at-card'), hint = q('.at-hint');
  const gShapes = q('.at-shapes'), gDots = q('.at-dots'), gGeo = q('.at-geo');
  let k = 1, s = 1, smin = 1, tx = 0, ty = 0, P = [], sel = null, els = new Map();

  // view transform
  function fit() { k = view.clientWidth / W; clamp(); apply() }
  function clamp() {
    const vw = view.clientWidth, vh = view.clientHeight;
    smin = Math.max(1, vh / H / k);                        // fill the frame on tall (phone) layouts
    s = Math.min(Math.max(s, smin), 40);
    const sc = k * s;
    const ww = W * sc, wh = H * sc;
    tx = ww <= vw ? (vw - ww) / 2 : Math.min(0, Math.max(vw - ww, tx));
    ty = wh <= vh ? (vh - wh) / 2 : Math.min(0, Math.max(vh - wh, ty));
  }
  let raf = 0;
  function apply() {
    const sc = k * s;
    world.style.transform = `translate(${tx}px,${ty}px) scale(${sc})`;
    world.style.setProperty('--sw', (1.4 / sc) + 'px'); world.style.setProperty('--sw2', (1 / sc) + 'px'); world.style.setProperty('--sw3', (2.6 / sc) + 'px');
    world.style.setProperty('--dash', `${6 / sc} ${5 / sc}`);
    view.classList.toggle('zoomed', s > smin * 1.05);
    cancelAnimationFrame(raf); raf = requestAnimationFrame(after);
  }
  function after() {
    const sc = k * s;
    for (const p of P) {
      const e = els.get(p.n); if (!e) continue;
      const span = Math.max(p.box[2] - p.box[0], p.box[3] - p.box[1]) * sc;
      const r = Math.max(2.6, Math.min(6, 1.2 + Math.sqrt(p.area_km2) * 0.55)) / sc;
      e.dot.setAttribute('r', r.toFixed(3));
      e.dot.classList.toggle('far', span > 16);       // the outline is big enough: hide the dot
    }
    labels();
  }
  function zoomAt(f, cx, cy, anim) {
    const ns = Math.min(Math.max(s * f, 1), 40), sc0 = k * s, sc1 = k * ns;
    const wx = (cx - tx) / sc0, wy = (cy - ty) / sc0;
    go(ns, cx - wx * sc1, cy - wy * sc1, anim);
  }
  let anim = 0;
  function go(ns, ntx, nty, animate) {
    cancelAnimationFrame(anim);
    if (!animate || matchMedia('(prefers-reduced-motion: reduce)').matches) { s = ns; tx = ntx; ty = nty; clamp(); apply(); return }
    const s0 = s, x0 = tx, y0 = ty, t0 = performance.now(), D = 650;
    // clamp the target first so the animation ends where it will stay
    const keep = [s, tx, ty]; s = ns; tx = ntx; ty = nty; clamp(); const [s1, x1, y1] = [s, tx, ty]; [s, tx, ty] = keep;
    const step = t => { const u = Math.min(1, (t - t0) / D), e = u < .5 ? 4 * u * u * u : 1 - Math.pow(-2 * u + 2, 3) / 2;
      s = s0 + (s1 - s0) * e; tx = x0 + (x1 - x0) * e; ty = y0 + (y1 - y0) * e; apply(); if (u < 1) anim = requestAnimationFrame(step) };
    anim = requestAnimationFrame(step);
  }
  function focus(p) {
    const [x0, y0, x1, y1] = p.box, vw = view.clientWidth, vh = view.clientHeight;
    const bw = Math.max(x1 - x0, 6), bh = Math.max(y1 - y0, 6);
    const ns = Math.min(40, Math.max(1, Math.min(vw * 0.38 / (bw * k), vh * 0.38 / (bh * k))));
    const sc = k * ns, cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
    go(ns, vw * (vw > 640 ? 0.42 : 0.5) - cx * sc, vh * (vw > 640 ? 0.5 : 0.35) - cy * sc, true);
  }

  // labels: biggest named plateaus first, skip any that would overlap
  function labels() {
    const sc = k * s, vw = view.clientWidth, vh = view.clientHeight, boxes = [], out = [];
    const minArea = 900 / (s * s);                         // show smaller ones as you zoom in
    ranked().forEach((p, i) => {                           // rank badges first, so names make room for them
      const x = ((p.box[0] + p.box[2]) / 2) * sc + tx, y = ((p.box[1] + p.box[3]) / 2) * sc + ty;
      if (x < -20 || x > vw + 20 || y < -20 || y > vh + 20) return;
      boxes.push([x - 12, y - 12, x + 12, y + 12]);
      out.push(`<div class="at-rk ${p.grade}" style="left:${x.toFixed(1)}px;top:${y.toFixed(1)}px">${i + 1}</div>`);
    });
    for (const p of P) {
      if (!p.label || out.length > 50) continue;
      if (root.classList.contains('hide-clear') && p.grade === 'clear') continue;
      if (root.classList.contains('hide-poss') && p.grade === 'possible') continue;
      if (p.area_km2 < Math.min(minArea, p.grade === 'clear' ? 25 : 200) && !(sel && sel.n === p.n)) continue;
      const x = ((p.box[0] + p.box[2]) / 2) * sc + tx, y = p.box[1] * sc + ty;
      if (x < -50 || x > vw + 50 || y < 0 || y > vh + 20) continue;
      const name = p.label.length > 26 ? p.label.slice(0, 25) + '…' : p.label, big = p.area_km2 > 400;
      const w = name.length * (big ? 7.6 : 6.6) + 8, h = big ? 18 : 16, b = [x - w / 2, y - 8 - h, x + w / 2, y - 8];
      if (boxes.some(o => b[0] < o[2] && b[2] > o[0] && b[1] < o[3] && b[3] > o[1])) continue;
      boxes.push(b); out.push(`<div class="at-lbl${big ? ' big' : ''}" style="left:${x.toFixed(1)}px;top:${y.toFixed(1)}px">${esc(name)}</div>`);
    }
    lbls.innerHTML = out.join('');
  }

  // ranking: top 10 of the plateaus currently shown, by the chosen measure
  let rankKey = '';
  const shown = p => !(root.classList.contains('hide-clear') && p.grade === 'clear') && !(root.classList.contains('hide-poss') && p.grade === 'possible') && !(root.classList.contains('noname') && p.label);
  function ranked() {
    if (!rankKey) return [];
    const f = RANKS[rankKey][1];
    return P.filter(p => shown(p) && f(p) !== '' && f(p) != null).sort((a, b) => f(b) - f(a)).slice(0, 10);
  }
  function renderRank() {
    root.classList.toggle('ranking', !!rankKey);
    if (!rankKey) { rankp.hidden = true; return }
    const [name, f, fm] = RANKS[rankKey], top = ranked();
    rankp.innerHTML = `<div class="hd"><b>Top 10: ${esc(name.toLowerCase())}</b><button class="at-btn x" aria-label="Close ranking">×</button></div><ol>${top.map(p =>
      `<li><button data-n="${p.n}"><i style="background:${p.grade === 'clear' ? 'var(--at-clear)' : 'var(--at-poss)'}"></i><span>${esc(p.label || 'No name (no. ' + p.n + ')')}</span><em>${esc(fm(f(p)))}</em></button></li>`).join('')}</ol>${rankKey === 'top' ? '<p>Corrected with NASA laser readings where checked; 86 plateaus are unchecked and may read low.</p>' : ''}`;
    rankp.hidden = false;
  }
  rankp.addEventListener('click', e => {
    if (e.target.closest('.x')) { setRank(''); return }
    const b = e.target.closest('[data-n]'); if (b) select(P.find(p => p.n === +b.dataset.n), true);
  });
  rankp.addEventListener('pointerdown', e => e.stopPropagation());
  function setRank(key) { rankKey = key; const sel = q('.at-rank'); if (sel) sel.value = key; renderRank(); labels() }

  // tooltip and card
  function facts(p) {
    const rows = [['Summit area', fmt(p.area_km2) + ' km²'], ['Drop to foot', fmt(p.drop_m) + ' m'], ['Rim that is cliff', Math.round(p.rim_cliff * 100) + '%'],
      ['Median wall', p.wall_med_m === '' ? '–' : fmt(p.wall_med_m) + ' m'], ['On Roraima rock', p.rock === 'na' ? 'not mapped' : Math.round(p.on_roraima * 100) + '%'],
      ['Country', COUNTRY[p.country] || p.country || '–'], ['Laser height check', laserTxt(p)]];
    if (p.inside) rows.splice(1, 0, ['Summits inside', p.inside]);
    return rows;
  }
  function showTip(p, ev) {
    const r = view.getBoundingClientRect();
    tip.innerHTML = `<b>${esc(title(p))}</b><span>${gradeTxt(p)} · ${fmt(p.area_km2)} km² · ${fmt(p.drop_m)} m drop</span>`;
    tip.hidden = false;
    const x = ev.clientX - r.left, y = ev.clientY - r.top;
    tip.style.left = Math.min(x + 14, r.width - tip.offsetWidth - 6) + 'px';
    tip.style.top = (y + 16 + tip.offsetHeight > r.height ? y - tip.offsetHeight - 10 : y + 16) + 'px';
  }
  function select(p, zoom) {
    if (sel) { const e = els.get(sel.n); e && (e.path.classList.remove('sel'), e.dot.classList.remove('sel')) }
    sel = p;
    if (!p) { card.hidden = true; labels(); return }
    const e = els.get(p.n); e.path.classList.add('sel'); e.dot.classList.add('sel');
    const col = p.grade === 'clear' ? 'var(--at-clear)' : 'var(--at-poss)';
    card.innerHTML = `<button class="at-btn x" aria-label="Close">×</button><div class="k" style="color:${col}">${gradeTxt(p)}${p.label ? '' : ' · no name in GeoNames or OSM'}</div>
      <h3>${esc(title(p))}</h3>${p.other_names ? `<div style="font-size:13px;color:#9fb3ba">also ${esc(String(p.other_names).split(';').slice(0, 3).join(', '))}</div>` : ''}
      <dl>${facts(p).map(([a, b]) => `<dt>${a}</dt><dd>${esc(b)}</dd>`).join('')}</dl>
      <button class="at-go">Explore in 3D <span aria-hidden="true">→</span></button>
      <a class="at-sat" href="${gmaps(p)}" target="_blank" rel="noopener">Satellite view in Google Maps ↗</a>`;
    card.hidden = false;
    card.querySelector('.x').onclick = () => select(null);
    card.querySelector('.at-go').onclick = () => Viewer.open(p.n);
    if (zoom) focus(p); else labels();
  }

  // pointer: drag to pan, pinch to zoom, click to select
  const pts = new Map(); let moved = 0, last = null, pinch = null;
  view.addEventListener('pointerdown', e => {
    if (e.target.closest('.at-card,.at-zoom')) return;
    pts.set(e.pointerId, { x: e.clientX, y: e.clientY }); moved = 0;
    if (pts.size === 2) { const [a, b] = [...pts.values()]; pinch = { d: Math.hypot(a.x - b.x, a.y - b.y), s } }
    last = { x: e.clientX, y: e.clientY };
  });
  view.addEventListener('pointermove', e => {
    const hit = e.target.closest('.at-p,.at-d');
    if (!pts.size) {
      for (const el of view.querySelectorAll('.hot')) el.classList.remove('hot');
      if (hit) { const p = hit.__p; const x = els.get(p.n); x.path.classList.add('hot'); x.dot.classList.add('hot'); showTip(p, e) } else tip.hidden = true;
      return;
    }
    if (!pts.has(e.pointerId)) return;
    pts.set(e.pointerId, { x: e.clientX, y: e.clientY });
    if (pts.size === 2 && pinch) {
      const [a, b] = [...pts.values()], d = Math.hypot(a.x - b.x, a.y - b.y), r = view.getBoundingClientRect();
      zoomAt(pinch.s * d / pinch.d / s, (a.x + b.x) / 2 - r.left, (a.y + b.y) / 2 - r.top); moved = 99; return;
    }
    const dx = e.clientX - last.x, dy = e.clientY - last.y; moved += Math.abs(dx) + Math.abs(dy); last = { x: e.clientX, y: e.clientY };
    if (s > smin * 1.01 && moved > 4) { if (!view.classList.contains('drag')) { view.classList.add('drag'); try { view.setPointerCapture(e.pointerId) } catch (_) {} } tx += dx; ty += dy; clamp(); apply(); tip.hidden = true }
  });
  const up = e => {
    if (!pts.has(e.pointerId)) return;
    pts.delete(e.pointerId); if (pts.size < 2) pinch = null;
    view.classList.remove('drag');
    if (e.type === 'pointerup' && moved < 6 && pts.size === 0) {
      const hit = e.target.closest('.at-p,.at-d');
      if (hit) select(hit.__p, true); else if (!e.target.closest('.at-card,.at-zoom')) select(null);
    }
  };
  view.addEventListener('pointerup', up); view.addEventListener('pointercancel', up);
  view.addEventListener('pointerleave', () => { if (!pts.size) { tip.hidden = true; for (const el of view.querySelectorAll('.hot')) el.classList.remove('hot') } });
  let ht;
  view.addEventListener('wheel', e => {
    if (!(e.ctrlKey || e.metaKey)) { hint.classList.add('show'); clearTimeout(ht); ht = setTimeout(() => hint.classList.remove('show'), 1200); return }
    e.preventDefault(); const r = view.getBoundingClientRect();
    zoomAt(Math.exp(-e.deltaY * (e.deltaMode ? 0.05 : 0.0025)), e.clientX - r.left, e.clientY - r.top);
  }, { passive: false });
  view.addEventListener('dblclick', e => { const r = view.getBoundingClientRect(); zoomAt(2, e.clientX - r.left, e.clientY - r.top, true) });
  q('.at-zoom').addEventListener('click', e => {
    const z = e.target.closest('[data-z]')?.dataset.z; if (!z) return;
    const vw = view.clientWidth / 2, vh = view.clientHeight / 2;
    if (z === 'home') { select(null); go(smin, (view.clientWidth - W * k * smin) / 2, 0, true) } else zoomAt(z === 'in' ? 2 : 0.5, vw, vh, true);
  });
  view.addEventListener('keydown', e => {
    const m = { '+': 'in', '=': 'in', '-': 'out', '0': 'home' }[e.key]; if (m) q(`[data-z=${m}]`).click();
    const a = { ArrowLeft: [60, 0], ArrowRight: [-60, 0], ArrowUp: [0, 60], ArrowDown: [0, -60] }[e.key];
    if (a && s > smin * 1.01) { e.preventDefault(); tx += a[0]; ty += a[1]; clamp(); apply() }
    if (e.key === 'Escape') select(null);
  });
  new ResizeObserver(() => { const ow = k; fit(); if (ow && ow !== k) { /* keep same view centre */ } }).observe(view);

  // geology layer
  let geoOn = false;
  async function setGeo(on) {
    geoOn = on;
    if (on && !gGeo.childNodes.length) {
      const g = await geology();
      gGeo.innerHTML = `<path class="ror" d="${ringsPath(g.roraima)}"/><path class="ven" d="${ringsPath(g.venezuela)}"/>`;
      void gGeo.getBoundingClientRect();
    }
    gGeo.classList.toggle('show', geoOn);
    const c = q('[data-l=geo]'); c && c.setAttribute('aria-pressed', geoOn);
  }

  // stats strip, layer buttons and legend for the current mode
  let mode = opt.mode;
  function chrome() {
    const clear = P.filter(p => p.grade === 'clear'), poss = P.filter(p => p.grade === 'possible'), sum = a => a.reduce((t, p) => t + p.area_km2, 0);
    const unnamed = P.filter(p => !p.label).length, on = P.filter(p => p.rock === 'on').length, off = P.filter(p => p.rock === 'off').length, na = P.filter(p => p.rock === 'na').length;
    const hud = q('.at-hud');
    if (hud) hud.innerHTML = mode === 'rock'
      ? `<b class="n">${Math.round(on / (on + off) * 100)}%</b><div class="t">of plateaus mapped in Venezuela sit on Roraima Group sandstone</div><div class="s"><span><i style="background:var(--at-clear)"></i>${on} on it</span><span><i style="background:var(--at-off)"></i>${off} off it</span><span><i style="background:var(--at-none)"></i>${na} outside the map</span></div>`
      : `<b class="n">${P.length}</b><div class="t">tepui-type plateaus found in the elevation data</div><div class="s"><span><i style="background:var(--at-clear)"></i>${clear.length} clear</span><span><i style="background:var(--at-poss)"></i>${poss.length} possible</span><span>${fmt(sum(P))} km² of summit</span><span>${unnamed} with no name</span></div>`;
    const chips = mode === 'rock'
      ? [['geo', 'Roraima Group rock', '#ffab3d', geoOn]]
      : [['clear', `Clear (${clear.length})`, '#ff3d9a', true], ['poss', `Possible (${poss.length})`, '#5aa8ff', true], ['geo', 'Roraima Group rock', '#ffab3d', geoOn], ['noname', `Only no-name (${unnamed})`, '#fff', false]];
    q('.at-bar').innerHTML = `<span class="at-seg" role="group" aria-label="Map view">${[['grade', 'Plateaus'], ['rock', 'Roraima sandstone']].map(([m, t]) => `<button data-mode="${m}" aria-pressed="${m === mode}">${t}</button>`).join('')}</span>` + chips.map(([id, t, c, on]) => `<button class="at-chip" data-l="${id}" aria-pressed="${on}"><i style="background:${c}"></i>${esc(t)}</button>`).join('') +
      (mode === 'rock' ? '' : `<select class="at-rank" aria-label="Rank plateaus by"><option value="">Rank by…</option>${Object.entries(RANKS).map(([k2, r]) => `<option value="${k2}"${k2 === rankKey ? ' selected' : ''}>${esc(r[0])}</option>`).join('')}</select>`) +
      `<input class="at-find" type="search" list="${listId}" placeholder="Find a tepui…" aria-label="Find a tepui by name"><datalist id="${listId}">${P.filter(p => p.label).map(p => `<option value="${esc(p.label)}">`).join('')}</datalist>`;
    q('.at-leg').innerHTML = mode === 'rock'
      ? `<span><i style="background:repeating-linear-gradient(130deg,#ffab3d88 0 3px,#ffab3d33 3px 7px);outline:1px solid #ffab3d"></i>Roraima Group on the USGS geologic map (Venezuela only)</span><span><i style="border:1.5px dashed #fff"></i>Venezuela</span><span><i style="background:var(--at-clear)"></i>Plateau mostly on it</span><span><i style="background:var(--at-off)"></i>Plateau mostly off it</span><span><i style="background:var(--at-none)"></i>Brazil and Guyana: not mapped</span>`
      : `<span><i style="background:var(--at-clear)"></i>Clear tepui: 25% or more of the rim is cliff, top 400 m or more above its foot</span><span><i style="background:var(--at-poss)"></i>Possible: 15–25% cliff or a smaller drop</span><span>Click any plateau to explore it in 3D</span>`;
  }
  const listId = 'at-list-' + Math.random().toString(36).slice(2, 8);
  function setMode(m) {
    if (m === mode || !P.length) { mode = m; return }
    mode = m; select(null); rankKey = ''; renderRank();
    root.classList.toggle('rock', m === 'rock'); root.classList.remove('hide-clear', 'hide-poss', 'noname');
    geoOn = m === 'rock'; chrome(); setGeo(geoOn);
    go(smin, (view.clientWidth - W * k * smin) / 2, 0, false);
  }

  data().then(({ top }) => {
    P = top;
    const NS = 'http://www.w3.org/2000/svg', fragS = document.createDocumentFragment(), fragD = document.createDocumentFragment();
    for (const p of [...P].reverse()) {                      // small ones on top
      const cls = `${p.grade} ${p.rock} ${p.label ? 'named' : 'unnamed'}`;
      const path = document.createElementNS(NS, 'path'); path.setAttribute('d', ringsPath(p.rings)); path.setAttribute('class', 'at-p ' + cls); path.setAttribute('fill-rule', 'evenodd'); path.__p = p;
      const [x0, y0, x1, y1] = p.box, dot = document.createElementNS(NS, 'circle');
      dot.setAttribute('cx', ((x0 + x1) / 2).toFixed(1)); dot.setAttribute('cy', ((y0 + y1) / 2).toFixed(1)); dot.setAttribute('class', 'at-d ' + cls); dot.__p = p;
      fragS.appendChild(path); fragD.appendChild(dot); els.set(p.n, { path, dot });
    }
    gShapes.appendChild(fragS); gDots.appendChild(fragD);
    const clear = P.filter(p => p.grade === 'clear'), poss = P.filter(p => p.grade === 'possible'), sum = a => a.reduce((t, p) => t + p.area_km2, 0);
    const unnamed = P.filter(p => !p.label).length;
    chrome();
    q('.at-bar').addEventListener('click', e => {
      const md = e.target.closest('[data-mode]'); if (md) { setMode(md.dataset.mode); return }
      const b = e.target.closest('[data-l]'); if (!b) return;
      const on = b.getAttribute('aria-pressed') !== 'true'; b.setAttribute('aria-pressed', on);
      const l = b.dataset.l;
      if (l === 'geo') setGeo(on); else if (l === 'noname') root.classList.toggle('noname', on); else root.classList.toggle('hide-' + l, !on);
      renderRank(); labels();
    });
    q('.at-bar').addEventListener('change', e => {
      if (e.target.matches('.at-rank')) { setRank(e.target.value); return }
      if (!e.target.matches('.at-find')) return;
      const v = e.target.value.trim().toLowerCase(); if (!v) return;
      const p = P.find(p => p.label.toLowerCase() === v) || P.find(p => p.label.toLowerCase().includes(v) || String(p.other_names).toLowerCase().includes(v));
      if (p) select(p, true);
    });
    fit();
    if (opt.geology) setGeo(true);
  }).catch(err => { console.error(err); q('.at-bar').textContent = 'Could not load the map data.' });

  return { select: n => data().then(() => { const p = P.find(p => p.n === n); p && select(p, true) }), setGeo, setMode, rank: setRank, view: () => root };
}

/* ---------- 3D viewer: one dialog, one WebGL context, reused for every plateau ---------- */
const Viewer = (() => {
  let dlg, view, msg, three = null, R = null, cur = null, idx = null, loop = 0, list = [], tileCache = new Map();
  function load(src) { return new Promise((res, rej) => { const s = document.createElement('script'); s.src = src; s.onload = res; s.onerror = rej; document.head.appendChild(s) }) }
  function lib() {
    return three ||= load('https://cdn.jsdelivr.net/npm/three@0.128.0/build/three.min.js')
      .then(() => load('https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js'));
  }
  function webgl() { try { const c = document.createElement('canvas'); return !!(window.WebGLRenderingContext && (c.getContext('webgl') || c.getContext('experimental-webgl'))) } catch (e) { return false } }
  function build() {
    dlg = document.createElement('dialog'); dlg.className = 'v3'; dlg.setAttribute('aria-label', 'Plateau in 3D');
    dlg.innerHTML = `<div class="v3-wrap"><div class="v3-view"><div class="v3-msg">Loading…</div></div>
      <aside class="v3-side"><div><div class="k"></div><h2></h2></div><p class="v3-hidem">Drag to turn, scroll or pinch to zoom, right-drag or two fingers to move. Heights are from the Copernicus 30 m model, corrected with NASA laser readings where they could be checked.</p>
      <dl></dl>
      <label>Vertical exaggeration <span class="exv">2.0×</span><input class="ex" type="range" min="1" max="4" step="0.1" value="2"></label>
      <div class="v3-row"><button data-v="home">Reset view</button><button data-v="top">From above</button><button data-v="low">Along the walls</button></div>
      <a class="v3-sat" target="_blank" rel="noopener">Satellite view in Google Maps ↗</a>
      <div class="v3-row"><button data-v="prev">← Next larger</button><button data-v="next">Next smaller →</button></div>
      <div class="v3-key v3-hidem"><div><i style="background:#ff3d9a"></i>Rim of the plateau as detected</div><div><i style="background:#56483f"></i>Summit</div><div><i style="background:#b09272"></i>Cliff, steeper than 40°</div><div><i style="background:#6c7c48"></i>Slopes</div><div><i style="background:#2d5233"></i>Lowland forest</div></div>
      </aside></div><button class="v3-close">Close ✕</button>`;
    document.body.appendChild(dlg);
    view = dlg.querySelector('.v3-view'); msg = dlg.querySelector('.v3-msg');
    dlg.querySelector('.v3-close').onclick = close;
    dlg.addEventListener('close', stop);
    dlg.addEventListener('cancel', () => stop());
    dlg.querySelector('.ex').addEventListener('input', e => { dlg.querySelector('.exv').textContent = (+e.target.value).toFixed(1) + '×'; if (R && R.mesh) { R.mesh.scale.y = +e.target.value } });
    dlg.querySelector('.v3-row').parentElement.addEventListener('click', e => {
      const v = e.target.closest('[data-v]')?.dataset.v; if (!v || !cur) return;
      if (v === 'prev' || v === 'next') { const i = list.findIndex(p => p.n === cur.n), j = i + (v === 'next' ? 1 : -1); if (list[j]) show(list[j].n); return }
      R && R.view && R.view(v);
    });
  }
  function initRenderer() {
    const T = THREE;
    const renderer = new T.WebGLRenderer({ antialias: true, alpha: true, powerPreference: 'default' });
    renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 1.75));
    view.appendChild(renderer.domElement);
    const cam = new T.PerspectiveCamera(40, 1, 0.05, 2000);
    const ctl = new T.OrbitControls(cam, renderer.domElement);
    ctl.enableDamping = true; ctl.maxPolarAngle = Math.PI * 0.495;
    const scene = new T.Scene();
    scene.add(new T.HemisphereLight(0xe4f1ff, 0x5b4a33, 0.6));
    const sun = new T.DirectionalLight(0xfff1dc, 0.95); sun.position.set(-0.55, 0.62, -0.55); scene.add(sun);
    renderer.domElement.addEventListener('webglcontextlost', e => {
      e.preventDefault(); stop(); msg.textContent = 'The graphics card dropped the 3D view. Close and open it again to reload.'; msg.hidden = false;
      const dead = R; R = null; try { dead.ctl.dispose() } catch (_) {} dead.renderer.domElement.remove();
    });
    const size = () => { const w = view.clientWidth, h = view.clientHeight; if (!w || !h) return; renderer.setSize(w, h, false); cam.aspect = w / h; cam.updateProjectionMatrix() };
    new ResizeObserver(size).observe(view); size();
    R = { renderer, cam, ctl, scene, size, mesh: null, tag: null };
  }
  async function tile(n) {
    if (tileCache.has(n)) return tileCache.get(n);
    const img = new Image(); img.src = 'tiles/' + n + '.png'; await img.decode();
    const c = document.createElement('canvas'); c.width = img.width; c.height = img.height;
    const g = c.getContext('2d', { willReadFrequently: true }); g.drawImage(img, 0, 0);
    const px = g.getImageData(0, 0, c.width, c.height).data;
    const meta = idx[n], N = c.width * c.height, Hm = new Float32Array(N), M = new Uint8Array(N);
    for (let i = 0; i < N; i++) { Hm[i] = meta.min + px[4 * i] * 256 + px[4 * i + 1]; M[i] = px[4 * i + 2] > 127 ? 1 : 0 }
    const t = { meta, w: c.width, h: c.height, Hm, M };
    if (tileCache.size > 3) tileCache.delete(tileCache.keys().next().value);
    tileCache.set(n, t); return t;
  }
  const mix = (a, b, t) => a.map((v, i) => v + (b[i] - v) * Math.max(0, Math.min(1, t)));
  const C = { forest: [0.16, 0.30, 0.19], slope: [0.42, 0.48, 0.27], talus: [0.55, 0.47, 0.36], cliff: [0.69, 0.57, 0.45], top: [0.34, 0.28, 0.25], topHi: [0.45, 0.39, 0.33], rim: [1, 0.24, 0.6] };
  function mesh(t, p) {
    const T = THREE, { w, h, Hm, M, meta } = t, kx = meta.dx / 1000, kz = meta.dy / 1000, base = meta.min;
    const pos = new Float32Array(w * h * 3), col = new Float32Array(w * h * 3), cx = (w - 1) * kx / 2, cz = (h - 1) * kz / 2;
    const foot = p.foot_m || base, rim = p.rim_level_m || meta.max;
    for (let r = 0; r < h; r++) for (let c = 0; c < w; c++) {
      const i = r * w + c, z = Hm[i];
      pos[3 * i] = c * kx - cx; pos[3 * i + 1] = (z - base) / 1000; pos[3 * i + 2] = r * kz - cz;
      const zl = Hm[r * w + Math.max(c - 1, 0)], zr = Hm[r * w + Math.min(c + 1, w - 1)], zu = Hm[Math.max(r - 1, 0) * w + c], zd = Hm[Math.min(r + 1, h - 1) * w + c];
      const sl = Math.atan(Math.hypot((zr - zl) / (2 * meta.dx), (zd - zu) / (2 * meta.dy))) * 180 / Math.PI;
      let k;
      if (M[i]) {
        const edge = !M[r * w + Math.max(c - 1, 0)] || !M[r * w + Math.min(c + 1, w - 1)] || !M[Math.max(r - 1, 0) * w + c] || !M[Math.min(r + 1, h - 1) * w + c];
        k = edge ? C.rim : mix(C.top, C.topHi, (z - rim) / Math.max(200, meta.max - rim));
        if (!edge && sl > 30) k = mix(k, C.cliff, (sl - 30) / 20);
      } else {
        const u = (z - foot) / Math.max(150, rim - foot);
        k = z < foot ? mix(C.forest, C.slope, (z - base) / Math.max(150, foot - base) * 0.5) : mix(C.slope, C.talus, u);
        if (sl > 22) k = mix(k, C.cliff, (sl - 22) / 20);
      }
      col.set(k, 3 * i);
    }
    const ix = new Uint32Array((w - 1) * (h - 1) * 6); let q = 0;
    for (let r = 0; r < h - 1; r++) for (let c = 0; c < w - 1; c++) { const a = r * w + c, b = a + 1, e = a + w, f = e + 1; ix[q++] = a; ix[q++] = e; ix[q++] = b; ix[q++] = b; ix[q++] = e; ix[q++] = f }
    const g = new T.BufferGeometry();
    g.setAttribute('position', new T.BufferAttribute(pos, 3)); g.setAttribute('color', new T.BufferAttribute(col, 3)); g.setIndex(new T.BufferAttribute(ix, 1));
    g.computeVertexNormals();
    // skirt: a dark base so the block reads as a solid cut-out
    const m = new T.Mesh(g, new T.MeshLambertMaterial({ vertexColors: true }));
    const top = { x: (p.top_lon - meta.lon0) / (meta.lon1 - meta.lon0) * (w - 1) * kx - cx, z: (meta.lat0 - p.top_lat) / (meta.lat0 - meta.lat1) * (h - 1) * kz - cz, y: (p.top_m - base) / 1000 };
    return { m, ext: Math.max(w * kx, h * kz), top, relief: (meta.max - base) / 1000 };
  }
  async function show(n) {
    cur = list.find(p => p.n === n); if (!cur) return;
    const p = cur;
    dlg.querySelector('.k').textContent = (p.grade === 'clear' ? 'Clear tepui' : 'Possible tepui') + ' · no. ' + p.n;
    dlg.querySelector('.k').style.color = p.grade === 'clear' ? '#ff3d9a' : '#5aa8ff';
    dlg.querySelector('h2').textContent = title(p);
    dlg.querySelector('dl').innerHTML = [['Summit area', fmt(p.area_km2) + ' km²'], ['Highest point', fmt(p.top_m) + ' m'], ['Laser height check', laserTxt(p)], ['Drop to foot', fmt(p.drop_m) + ' m'], ['Rim that is cliff', Math.round(p.rim_cliff * 100) + '%'], ['Median wall', p.wall_med_m === '' ? '–' : fmt(p.wall_med_m) + ' m'], ['Country', COUNTRY[p.country] || p.country || '–'], ['Grid shown', idx[n] ? (idx[n].res || 90) + ' m' : '–']].map(([a, b]) => `<dt>${a}</dt><dd>${esc(b)}</dd>`).join('');
    dlg.querySelector('.v3-sat').href = gmaps(p);
    const i = list.findIndex(q => q.n === n);
    dlg.querySelector('[data-v=prev]').disabled = i <= 0; dlg.querySelector('[data-v=next]').disabled = i >= list.length - 1;
    msg.hidden = false; msg.textContent = 'Loading terrain…';
    try {
      const [t] = await Promise.all([tile(n), lib()]);
      if (cur !== p) return;
      if (!R) initRenderer();
      if (R.mesh) { R.scene.remove(R.mesh); R.mesh.geometry.dispose(); R.mesh.material.dispose(); R.mesh = null }
      if (R.tag) { R.tag.el.remove(); R.tag = null }
      const b = mesh(t, p); R.mesh = b.m; R.mesh.scale.y = +dlg.querySelector('.ex').value; R.scene.add(R.mesh);
      const el = document.createElement('div'); el.className = 'v3-tag'; el.innerHTML = `${esc(p.label || 'No name found')}<small>${fmt(p.top_m)} m</small>`; view.appendChild(el);
      R.tag = { el, ...b.top };
      const E = b.ext, cam = R.cam, ctl = R.ctl;
      ctl.minDistance = E * 0.08; ctl.maxDistance = E * 3; cam.near = E / 500; cam.far = E * 10; cam.updateProjectionMatrix();
      const goTo = (pp, tt) => { cam.position.set(...pp); ctl.target.set(...tt); ctl.update() };
      R.view = v => {
        const ex = R.mesh.scale.y, y = b.relief * ex * 0.5;
        if (v === 'top') goTo([0, E * 1.25, 0.001], [0, 0, 0]);
        else if (v === 'low') goTo([E * 0.05, y * 0.9 + E * 0.05, E * 0.62], [0, y, 0]);
        else { const narrow = cam.aspect < 1.1; goTo([E * 0.5, E * (narrow ? 0.75 : 0.5) + y, E * (narrow ? 1.15 : 0.85)], [0, y * 0.5, 0]) }
      };
      R.size(); R.view('home');
      msg.hidden = true; start();
    } catch (err) { console.error(err); msg.hidden = false; msg.textContent = 'Could not load this plateau’s terrain.' }
  }
  const v3 = { x: 0, y: 0, z: 0 };
  function start() {
    cancelAnimationFrame(loop);
    let vec = null;
    const frame = () => {
      if (!R || !dlg.open) return;
      R.ctl.update(); R.renderer.render(R.scene, R.cam);
      if (R.tag) {
        vec ||= new THREE.Vector3();
        vec.set(R.tag.x, R.tag.y * R.mesh.scale.y + 0.05, R.tag.z).project(R.cam);
        const w = view.clientWidth, h = view.clientHeight;
        R.tag.el.hidden = vec.z > 1; R.tag.el.style.left = ((vec.x + 1) / 2 * w) + 'px'; R.tag.el.style.top = ((1 - vec.y) / 2 * h) + 'px';
      }
      loop = requestAnimationFrame(frame);
    };
    loop = requestAnimationFrame(frame);
  }
  function stop() { cancelAnimationFrame(loop); loop = 0 }
  function close() { stop(); dlg.close() }
  async function open(n) {
    if (!dlg) build();
    if (!dlg.open) dlg.showModal();
    if (!webgl()) { msg.hidden = false; msg.textContent = 'This browser cannot show 3D graphics (WebGL is off or unavailable).'; return }
    const [{ top }, ix] = await Promise.all([data(), idx ? idx : fetch('tiles/index.json').then(r => r.json())]);
    idx = ix; list = top;
    show(n);
  }
  return { open };
})();

window.TepuiAtlas = { Atlas, Viewer, gmaps, RANKS, laserTxt };
})();
