/* 2D plots: sequential colour ramp, azimuth/elevation atlas, tFSC curve chart, density histogram.
 * Colours are the validated dark-surface tokens from the data-viz palette: one-hue blue ramp for magnitude
 * (resolution in A; lighter = worse, because on a dark surface the ramp anchors flip), categorical slots
 * 1 / 2 / 3 for current / worst / best view. */
(function (global) {
  'use strict';

  const C = {
    surface: '#1a1a19', plane: '#0d0d0d', ink: '#ffffff', ink2: '#c3c2b7', muted: '#898781', grid: '#2c2c2a', base: '#383835',
    cur: '#3987e5', worst: '#d95926', best: '#199e70',
  };

  // Blue steps 700 -> 100: t = 0 (best resolution) is the dark end, t = 1 (worst) the light end.
  const RAMP = ['#0d366b', '#104281', '#184f95', '#1c5cab', '#256abf', '#2a78d6', '#3987e5', '#5598e7', '#6da7ec', '#86b6ef', '#9ec5f4', '#b7d3f6', '#cde2fb']
    .map((h) => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)]);

  function ramp(t) {
    t = t < 0 ? 0 : t > 1 ? 1 : t;
    const x = t * (RAMP.length - 1), i = Math.min(RAMP.length - 2, Math.floor(x)), f = x - i, a = RAMP[i], b = RAMP[i + 1];
    return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f];
  }

  /** Float32 resolution grid -> RGBA8 using the ramp over [lo, hi]. */
  function colorize(grid, lo, hi) {
    const out = new Uint8Array(grid.length * 4), span = Math.max(hi - lo, 1e-9);
    for (let i = 0; i < grid.length; i++) {
      const c = ramp((grid[i] - lo) / span);
      out[4 * i] = c[0]; out[4 * i + 1] = c[1]; out[4 * i + 2] = c[2]; out[4 * i + 3] = 255;
    }
    return out;
  }

  function setupCanvas(cv, cssH) {
    const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cssH || cv.clientHeight;
    if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
    const ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }

  function marker(ctx, x, y, filled) {
    ctx.beginPath(); ctx.arc(x, y, 5.5, 0, 2 * Math.PI);
    ctx.fillStyle = C.surface; ctx.fill();                       // 2px surface ring
    ctx.beginPath(); ctx.arc(x, y, 3.5, 0, 2 * Math.PI);
    if (filled) { ctx.fillStyle = C.ink; ctx.fill(); } else { ctx.lineWidth = 1.5; ctx.strokeStyle = C.ink; ctx.stroke(); }
  }

  /**
   * Azimuth (-180..180) by elevation (-90..90) atlas of the resolution grid.
   * base: offscreen canvas holding the colourised grid. views: [{az, el, filled}] in degrees.
   */
  const atlasGeom = { l: 30, r: 6, t: 6, b: 18 };
  function drawAtlas(cv, base, views) {
    const { ctx, w, h } = setupCanvas(cv, 170), g = atlasGeom, pw = w - g.l - g.r, ph = h - g.t - g.b;
    ctx.clearRect(0, 0, w, h);
    ctx.imageSmoothingEnabled = true;
    if (base) ctx.drawImage(base, g.l, g.t, pw, ph); else { ctx.fillStyle = C.plane; ctx.fillRect(g.l, g.t, pw, ph); }
    ctx.lineWidth = 1; ctx.strokeStyle = 'rgba(255,255,255,0.14)'; ctx.fillStyle = C.muted; ctx.font = '11px system-ui, "Segoe UI", sans-serif';
    ctx.textBaseline = 'middle'; ctx.textAlign = 'right';
    for (const el of [-60, -30, 0, 30, 60]) {
      const y = g.t + (90 - el) / 180 * ph;
      ctx.beginPath(); ctx.moveTo(g.l, y + 0.5); ctx.lineTo(g.l + pw, y + 0.5); ctx.stroke();
      ctx.fillText(el + '°', g.l - 5, y);
    }
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    for (const az of [-180, -90, 0, 90, 180]) {
      const x = g.l + (az + 180) / 360 * pw;
      if (az > -180 && az < 180) { ctx.beginPath(); ctx.moveTo(x + 0.5, g.t); ctx.lineTo(x + 0.5, g.t + ph); ctx.stroke(); }
      ctx.fillText(az + '°', Math.min(Math.max(x, g.l + 10), g.l + pw - 12), g.t + ph + 3);
    }
    for (const v of views || []) {
      const x = g.l + (v.az + 180) / 360 * pw, y = g.t + (90 - v.el) / 180 * ph;
      marker(ctx, x, y, v.filled);
    }
  }

  function atlasHit(cv, ev) {
    const g = atlasGeom, r = cv.getBoundingClientRect(), pw = r.width - g.l - g.r, ph = 170 - g.t - g.b;
    const x = ev.clientX - r.left - g.l, y = ev.clientY - r.top - g.t;
    if (x < 0 || y < 0 || x > pw || y > ph) return null;
    return { az: -180 + x / pw * 360, el: 90 - y / ph * 180 };
  }

  const NICE_RES = [100, 50, 30, 20, 15, 10, 8, 6, 5, 4, 3.5, 3, 2.5, 2.2, 2, 1.8, 1.6, 1.4, 1.2, 1.0, 0.8];
  const curveGeom = { l: 34, r: 12, t: 10, b: 30 };

  /**
   * tFSC chart. d = { S, N, apix, cutoff, current, best, worst, all[], crossing: {shell,res,status} | null, hover }
   * Curves are Float32Array(S) (value at shell s is index s - 1); x is spatial frequency, labelled in A.
   */
  function drawCurves(cv, d) {
    const { ctx, w, h } = setupCanvas(cv, 200), g = curveGeom, pw = w - g.l - g.r, ph = h - g.t - g.b;
    ctx.clearRect(0, 0, w, h);
    const fNyq = d.S / (d.N * d.apix), X = (shell) => g.l + (shell / d.S) * pw, Y = (v) => g.t + (1 - Math.min(1.02, Math.max(-0.02, v))) * ph;
    ctx.font = '11px system-ui, "Segoe UI", sans-serif'; ctx.lineWidth = 1;

    ctx.strokeStyle = C.grid; ctx.fillStyle = C.muted; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    for (const v of [0, 0.5, 1]) {
      ctx.beginPath(); ctx.moveTo(g.l, Math.round(Y(v)) + 0.5); ctx.lineTo(g.l + pw, Math.round(Y(v)) + 0.5); ctx.stroke();
      ctx.fillText(v.toString(), g.l - 5, Y(v));
    }
    // x ticks: resolutions in A, greedily spaced
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    let lastX = -1e9;
    for (const res of NICE_RES) {
      const f = 1 / res;
      if (f > fNyq * 1.001) continue;
      const x = g.l + (f / fNyq) * pw;
      if (x < g.l + 14 || x - lastX < 38 || x > g.l + pw - 4) continue;
      ctx.strokeStyle = C.grid; ctx.beginPath(); ctx.moveTo(Math.round(x) + 0.5, g.t); ctx.lineTo(Math.round(x) + 0.5, g.t + ph); ctx.stroke();
      ctx.fillText(res.toString(), x, g.t + ph + 4);
      lastX = x;
    }
    ctx.fillStyle = C.muted; ctx.textAlign = 'right';
    ctx.fillText('Å', g.l + pw + 8, g.t + ph + 4);

    // baseline and cutoff
    ctx.strokeStyle = C.base; ctx.beginPath(); ctx.moveTo(g.l, Math.round(Y(0)) + 0.5); ctx.lineTo(g.l + pw, Math.round(Y(0)) + 0.5); ctx.stroke();
    ctx.strokeStyle = C.muted; ctx.beginPath(); ctx.moveTo(g.l, Math.round(Y(d.cutoff)) + 0.5); ctx.lineTo(g.l + pw, Math.round(Y(d.cutoff)) + 0.5); ctx.stroke();
    ctx.fillStyle = C.ink2; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
    ctx.fillText(d.cutoff.toString(), g.l + 4, Y(d.cutoff) - 2);

    function line(c, color, width, alpha) {
      if (!c) return;
      ctx.strokeStyle = color; ctx.lineWidth = width; ctx.globalAlpha = alpha; ctx.lineJoin = 'round'; ctx.lineCap = 'round';
      ctx.beginPath();
      let pen = false;
      for (let s = 1; s <= d.S; s++) {
        const v = c[s - 1];
        if (v !== v) { pen = false; continue; }
        if (pen) ctx.lineTo(X(s), Y(v)); else { ctx.moveTo(X(s), Y(v)); pen = true; }
      }
      ctx.stroke(); ctx.globalAlpha = 1;
    }
    ctx.save();
    ctx.beginPath(); ctx.rect(g.l, g.t - 3, pw, ph + 6); ctx.clip();
    for (const c of d.all || []) line(c, C.ink2, 1, 0.10);
    line(d.best, C.best, 2, 1);
    line(d.worst, C.worst, 2, 1);
    line(d.current, C.cur, 2, 1);
    ctx.restore();

    if (d.crossing && d.crossing.status === 0) {
      const x = X(d.crossing.shell), y = Y(d.cutoff);
      marker(ctx, x, y, true);
      ctx.fillStyle = C.ink; ctx.font = '600 12px system-ui, "Segoe UI", sans-serif'; ctx.textBaseline = 'bottom';
      const label = d.crossing.res.toFixed(2) + ' Å', tw = ctx.measureText(label).width;
      ctx.textAlign = x + tw + 12 > g.l + pw ? 'right' : 'left';
      ctx.fillText(label, x + (ctx.textAlign === 'left' ? 8 : -8), y - 8);
    }
    if (d.hover) {
      const x = Math.round(X(d.hover)) + 0.5;
      ctx.strokeStyle = 'rgba(255,255,255,0.35)'; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x, g.t); ctx.lineTo(x, g.t + ph); ctx.stroke();
    }
  }

  function curveHit(cv, ev, S) {
    const g = curveGeom, r = cv.getBoundingClientRect(), pw = r.width - g.l - g.r;
    const x = ev.clientX - r.left - g.l;
    if (x < -6 || x > pw + 6) return null;
    return Math.max(1, Math.min(S, Math.round(x / pw * S)));
  }

  /** Log-count histogram of the density with the threshold marked. */
  function drawHistogram(cv, hist, lo, hi, level) {
    const { ctx, w, h } = setupCanvas(cv, 56);
    ctx.clearRect(0, 0, w, h);
    if (!hist) return;
    let max = 1;
    for (let i = 0; i < hist.length; i++) if (hist[i] > max) max = hist[i];
    const lmax = Math.log1p(max), bw = w / hist.length;
    ctx.fillStyle = '#4b4a46';
    for (let i = 0; i < hist.length; i++) {
      const bh = Math.log1p(hist[i]) / lmax * (h - 4);
      if (bh > 0.5) ctx.fillRect(i * bw, h - bh, Math.max(1, bw - 0.5), bh);
    }
    const x = (level - lo) / (hi - lo) * w;
    ctx.fillStyle = C.cur; ctx.fillRect(Math.min(w - 2, Math.max(0, x - 1)), 0, 2, h);
  }

  global.Plots = { C, ramp, colorize, drawAtlas, atlasHit, drawCurves, curveHit, drawHistogram };
})(window);
