/* tFSC viewer: UI glue. See README.md for how the pieces fit together. */
(function () {
  'use strict';

  const $ = (id) => document.getElementById(id);
  const clamp = (v, a, b) => (v < a ? a : v > b ? b : v);
  const DEG = Math.PI / 180;

  // ------------------------------------------------------------------------------- quaternions [w, x, y, z]
  const qmul = (a, b) => [
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
    a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
    a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
    a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]];
  const qnorm = (q) => { const n = Math.hypot(q[0], q[1], q[2], q[3]) || 1; return [q[0] / n, q[1] / n, q[2] / n, q[3] / n]; };
  const qaxis = (ax, ang) => { const s = Math.sin(ang / 2) / (Math.hypot(ax[0], ax[1], ax[2]) || 1); return [Math.cos(ang / 2), ax[0] * s, ax[1] * s, ax[2] * s]; };
  function qmat(q) {
    const [w, x, y, z] = q;
    return [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w),
      2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
      2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)];
  }
  function qfrom2(a, b) {                          // shortest rotation taking unit vector a to b
    const c = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    const w = 1 + a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    if (w < 1e-8) {
      const p = Math.abs(a[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
      return qnorm([0, a[1] * p[2] - a[2] * p[1], a[2] * p[0] - a[0] * p[2], a[0] * p[1] - a[1] * p[0]]);
    }
    return qnorm([w, c[0], c[1], c[2]]);
  }
  function slerp(a, b, t) {
    let d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    if (d < 0) { b = b.map((v) => -v); d = -d; }
    if (d > 0.9995) return qnorm(a.map((v, i) => v + (b[i] - v) * t));
    const th = Math.acos(d), s = Math.sin(th), wa = Math.sin((1 - t) * th) / s, wb = Math.sin(t * th) / s;
    return a.map((v, i) => v * wa + b[i] * wb);
  }

  // --------------------------------------------------------------------------------------------------- state
  const S = {
    map: null, fsc: null,
    cutoff: 0.143, theta: 20, nDirs: 3072, layoutChoice: 'auto', layoutUsed: null, fscApix: 1, apixEdited: false, apixSource: '',
    bins: null, evaluate: null, axes: null, curves: null, res: null, status: null, summary: null,
    latlong: null, atlasBase: null, allCurves: [], liveCurve: null, liveDir: [0, 0, 1], live: null,
    level: 0, hist: null, sinPhi: 1 - Math.cos(20 * DEG), hover: 0,
  };
  const V = { q: [1, 0, 0, 0], zoom: 1, pan: [0, 0] };
  let renderer = null, raf = 0, dirty = true, interacting = false, idleTimer = 0, anim = null, analysisToken = 0;

  const el = {};
  for (const id of ['gl', 'hud', 'readout', 'roCutoff', 'roValue', 'roUnit', 'roNote', 'roMarker', 'roBest', 'roWorst', 'roDir', 'roRank', 'roMedian',
    'empty', 'busy', 'busyText', 'busyBar', 'dropOverlay', 'stage', 'mapFile', 'fscFile', 'mapInfo', 'fscInfo', 'fileMsg', 'demoBtn', 'demoBtn2',
    'level', 'levelNum', 'hist', 'histInfo', 'atlas', 'atlasTip', 'cbarMin', 'cbarMax', 'bestBtn', 'worstBtn', 'exportBtn', 'legend', 'curve', 'curveTip',
    'tableBody', 'cutoff', 'theta', 'phiInfo', 'nDirs', 'layout', 'fscApix', 'settingsInfo', 'shellMode', 'shellAlpha', 'proj', 'surfColor', 'invert',
    'ires', 'quality', 'resetBtn', 'shotBtn', 'gpu', 'gpuInfo', 'tplCanvas', 'tplEmpty', 'tplStale', 'tplStatus', 'tplDensity', 'tplMargin',
    'tplLowpass', 'tplBox', 'tplApix', 'tplInvert', 'tplMake', 'tplSave']) el[id] = $(id);

  // ------------------------------------------------------------------------------------------------ messages
  function message(text, isErr) {
    el.fileMsg.textContent = text || '';
    el.fileMsg.hidden = !text;
    el.fileMsg.className = 'msg' + (isErr ? ' err' : '');
  }
  function busy(text, frac) {
    if (text === null) { el.busy.hidden = true; return; }
    el.busy.hidden = false; el.busyText.textContent = text; el.busyBar.style.width = Math.round(clamp(frac || 0, 0, 1) * 100) + '%';
  }
  const fmtRes = (r) => (r < 10 ? r.toFixed(2) : r.toFixed(1));
  const sgn = (v, d) => { const s = v.toFixed(d); return (Number(s) >= 0 ? '+' : '−') + s.replace('-', ''); };   // never "-0.0"

  // -------------------------------------------------------------------------------------------------- render
  function fitView() {
    const rad = renderer && renderer.hasVol ? renderer.boundRadius : 50;
    V.zoom = 0.42 * Math.min(el.gl.clientWidth, el.gl.clientHeight) / rad;
    V.pan = [0, 0]; V.q = [1, 0, 0, 0];
    requestDraw();
  }

  function hexToRgb(h) { return [parseInt(h.slice(1, 3), 16) / 255, parseInt(h.slice(3, 5), 16) / 255, parseInt(h.slice(5, 7), 16) / 255]; }

  function interactiveScale() {
    if (el.ires.value !== 'auto') return parseFloat(el.ires.value);
    const n = renderer && renderer.hasVol ? Math.max(...renderer.dims) : 0;
    return n > 160 ? clamp(160 / n + 0.15, 0.5, 1) : 1;
  }

  function requestDraw(interactive) {
    dirty = true;
    if (interactive) {
      interacting = true; clearTimeout(idleTimer);
      idleTimer = setTimeout(() => { interacting = false; dirty = true; schedule(); }, 160);
    }
    schedule();
  }
  function schedule() { if (!raf) raf = requestAnimationFrame(frame); }

  function frame(now) {
    raf = 0;
    if (anim) {
      const t = clamp((now - anim.t0) / anim.ms, 0, 1), e = t * t * (3 - 2 * t);
      V.q = slerp(anim.q0, anim.q1, e);
      dirty = true;
      if (t >= 1) { anim = null; }
    }
    if (!dirty) return;
    dirty = false;
    drawScene(interacting || anim ? interactiveScale() : 1);
    updateReadout();
    drawHud();
    updateTemplateStale();
    if (anim) { interacting = true; clearTimeout(idleTimer); idleTimer = setTimeout(() => { interacting = false; dirty = true; schedule(); }, 160); schedule(); }
  }

  function drawScene(scale) {
    if (!renderer) return;
    renderer.draw({
      R: qmat(V.q), zoom: V.zoom, pan: V.pan, persp: el.proj.value === 'persp', level: S.level, invert: el.invert.checked,
      step: parseFloat(el.quality.value), surf: hexToRgb(el.surfColor.value), bg: [13 / 255, 13 / 255, 13 / 255],
      shellMode: S.latlong ? parseInt(el.shellMode.value, 10) : 0, shellAlpha: parseFloat(el.shellAlpha.value), scale,
    });
  }

  function drawHud() {
    const cv = el.hud, dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight;
    if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
    const ctx = cv.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, w, h);
    // centre mark: the view axis
    ctx.strokeStyle = 'rgba(255,255,255,0.28)'; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(w / 2 - 8, h / 2 + 0.5); ctx.lineTo(w / 2 + 8, h / 2 + 0.5); ctx.moveTo(w / 2 + 0.5, h / 2 - 8); ctx.lineTo(w / 2 + 0.5, h / 2 + 8); ctx.stroke();
    // axes triad
    const R = qmat(V.q), ox = 54, oy = h - 54, L = 30;
    ctx.font = '600 11px system-ui, "Segoe UI", sans-serif'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    const axes = ['x', 'y', 'z'].map((n, i) => ({ n, vx: R[i], vy: R[3 + i], vz: R[6 + i] })).sort((a, b) => a.vz - b.vz);
    for (const a of axes) {
      const x = ox + a.vx * L, y = oy - a.vy * L, front = a.vz >= 0;
      ctx.strokeStyle = front ? '#c3c2b7' : 'rgba(195,194,183,0.4)'; ctx.lineWidth = 2; ctx.lineCap = 'round';
      ctx.beginPath(); ctx.moveTo(ox, oy); ctx.lineTo(x, y); ctx.stroke();
      ctx.fillStyle = front ? '#ffffff' : 'rgba(255,255,255,0.45)';
      ctx.fillText(a.n, ox + a.vx * (L + 10), oy - a.vy * (L + 10));
    }
  }

  // -------------------------------------------------------------------------------------------------- readout
  function updateReadout() {
    const R = qmat(V.q), c = [R[6], R[7], R[8]];           // camera position direction in the map frame
    S.liveDir = c;
    const az = Math.atan2(c[1], c[0]) / DEG, elv = Math.asin(clamp(c[2], -1, 1)) / DEG;
    el.roDir.textContent = 'az ' + sgn(az, 1) + '°  el ' + sgn(elv, 1) + '°';
    el.roDir.title = 'x ' + sgn(c[0], 3) + '  y ' + sgn(c[1], 3) + '  z ' + sgn(c[2], 3);

    S.live = null;
    if (S.evaluate && S.summary) {
      const N = S.fsc.nx;
      S.evaluate(c[0], c[1], c[2], S.sinPhi, S.liveCurve);
      S.live = TFSC.findCrossing(S.liveCurve, 0, S.bins.S, S.cutoff, N, S.fscApix);
    }
    const L = S.live;
    el.roCutoff.textContent = S.cutoff;
    if (!L) {
      el.roValue.textContent = '—'; el.roNote.hidden = true; el.roMarker.style.left = '0%';
      el.roRank.textContent = '—'; el.roMedian.textContent = '—'; el.roBest.textContent = 'best'; el.roWorst.textContent = 'worst';
      el.roUnit.style.display = 'none';
    } else {
      const sm = S.summary;
      el.roUnit.style.display = '';
      el.roValue.textContent = (L.status === 1 ? '≤ ' : '') + fmtRes(L.res);
      el.roNote.hidden = L.status === 0;
      el.roNote.textContent = L.status === 1 ? 'FSC never drops below the cutoff: limited by Nyquist' : 'FSC is already below the cutoff at the lowest shell';
      const t = sm.worst > sm.best ? clamp((L.res - sm.best) / (sm.worst - sm.best), 0, 1) : 0;
      el.roMarker.style.left = (t * 100).toFixed(1) + '%';
      el.roBest.textContent = 'best ' + fmtRes(sm.best) + ' Å'; el.roWorst.textContent = 'worst ' + fmtRes(sm.worst) + ' Å';
      const beaten = 1 - TFSC.fractionBetterThan(sm.sorted, L.res);          // share of views with a worse (larger) resolution
      el.roRank.textContent = beaten >= 0.995 ? 'best of all views' : beaten <= 0.005 ? 'worst of all views' : 'better than ' + Math.round(beaten * 100) + '% of views';
      el.roMedian.textContent = fmtRes(sm.median) + ' Å';
    }
    drawAtlas(az, elv);
    drawCurve();
    if (el.tableBody.closest('details').open) updateTable();
  }

  function drawAtlas(az, elv) {
    const anti = { az: az > 0 ? az - 180 : az + 180, el: -elv };
    Plots.drawAtlas(el.atlas, S.atlasBase, S.summary ? [{ az: anti.az, el: anti.el, filled: false }, { az, el: elv, filled: true }] : []);
  }

  function curveData() {
    const sm = S.summary, Sn = S.bins.S;
    return {
      S: Sn, N: S.fsc.nx, apix: S.fscApix, cutoff: S.cutoff, current: S.liveCurve,
      best: S.curves.subarray(sm.bestIdx * Sn, (sm.bestIdx + 1) * Sn), worst: S.curves.subarray(sm.worstIdx * Sn, (sm.worstIdx + 1) * Sn),
      all: S.allCurves, crossing: S.live, hover: S.hover,
    };
  }
  function drawCurve() {
    if (!S.summary) { Plots.drawCurves(el.curve, { S: 1, N: 2, apix: 1, cutoff: S.cutoff, all: [], current: null, crossing: null }); return; }
    Plots.drawCurves(el.curve, curveData());
  }

  function updateTable() {
    const d = S.summary && S.live ? curveData() : null;
    el.tableBody.textContent = '';
    if (!d) return;
    const step = Math.max(1, Math.round(d.S / 10));
    for (let s = step; s <= d.S; s += step) {
      const tr = document.createElement('tr');
      const cells = [s, (d.N * d.apix / s).toFixed(2), d.current[s - 1], d.best[s - 1], d.worst[s - 1]];
      cells.forEach((v, i) => { const td = document.createElement('td'); td.textContent = i >= 2 ? (v !== v ? '—' : v.toFixed(3)) : v; tr.appendChild(td); });
      el.tableBody.appendChild(tr);
    }
  }

  // ------------------------------------------------------------------------------------------ file loading
  async function readFile(file) { return MRC.parse(await file.arrayBuffer(), file.name); }

  function describe(v) {
    return v.nx + '×' + v.ny + '×' + v.nz + ' · ' + (v.apixValid ? v.apix.toFixed(3) + ' Å/px' : 'pixel size unknown');
  }

  function setMap(m) {
    S.map = m;
    renderer.setVolume(m.data, m.nx, m.ny, m.nz, m.stats);
    const { min, max, mean, std } = m.stats;
    el.level.min = 0; el.level.max = 1000;
    S.hist = new Uint32Array(200);
    const span = max - min || 1;
    for (let i = 0; i < m.data.length; i++) { const v = m.data[i]; if (v === v) S.hist[Math.min(199, ((v - min) / span * 200) | 0)]++; }
    setLevel(Math.min(mean + 2 * std, min + 0.5 * span), true);
    el.mapInfo.textContent = m.name + ' — ' + describe(m) + (renderer.downsampled ? ' (shown at half size)' : '');
    el.mapInfo.title = el.mapInfo.textContent; el.mapInfo.classList.add('ok');
    if (!m.apixValid) message('The map header has no usable pixel size; resolution values use the FSC voxel size below.', true);
    syncApixDefault();
    resetTemplate();
    fitView();
    updateEmpty();
  }

  async function setFsc(f) {
    if (f.nx !== f.ny || f.ny !== f.nz) { message('The 3D FSC volume must be cubic (this one is ' + f.nx + '×' + f.ny + '×' + f.nz + ').', true); return; }
    S.fsc = f; S.bins = null; S.curves = null; S.summary = null; S.latlong = null; S.atlasBase = null; S.evaluate = null;
    el.fscInfo.textContent = f.name + ' — ' + describe(f); el.fscInfo.title = el.fscInfo.textContent; el.fscInfo.classList.add('ok');
    const { min, max } = f.stats;
    if (min < -0.5 || max > 1.5) message('This volume has values from ' + min.toFixed(2) + ' to ' + max.toFixed(2) + '. A 3D FSC volume should lie between 0 and 1. Is this the right file?', true);
    else message('');
    S.apixEdited = false; syncApixDefault();
    updateEmpty();
    await runAnalysis({ rebin: true });
  }

  function syncApixDefault() {
    if (!S.fsc || S.apixEdited) return;
    const useMap = S.map && S.map.nx === S.fsc.nx && S.map.apixValid;
    S.fscApix = useMap ? S.map.apix : S.fsc.apix;
    S.apixSource = useMap ? 'from the map header' : S.fsc.apixValid ? 'from the FSC header' : 'not in any header: set it';
    el.fscApix.value = S.fscApix.toFixed(4).replace(/0+$/, '').replace(/\.$/, '');
    syncTemplateApix();
    updateSettingsInfo();
    if (S.curves) updateResolutions();
  }

  function updateSettingsInfo() {
    el.phiInfo.textContent = (TFSC.phiFromTheta(S.theta) / DEG).toFixed(2) + '°';
    const bits = [];
    if (S.fsc) {
      bits.push('Voxel size ' + S.apixSource + '.');
      if (S.layoutUsed) bits.push('Fourier origin: ' + (S.layoutUsed === 'center' ? 'box centre' : 'box corner') + '.');
      bits.push('Nyquist ' + (2 * S.fscApix).toFixed(2) + ' Å.');
    }
    el.settingsInfo.textContent = bits.join(' ');
  }

  function updateEmpty() { el.empty.hidden = !!(S.map || S.fsc); }

  async function loadFiles(files) {
    files = Array.from(files).filter((f) => f);
    if (!files.length) return;
    try {
      let mapFile = null, fscFile = null;
      if (files.length >= 2) {
        fscFile = files.find((f) => /fsc/i.test(f.name)) || files[1];
        mapFile = files.find((f) => f !== fscFile);
      } else {
        const f = files[0];
        if (/fsc/i.test(f.name) || (S.map && !S.fsc)) fscFile = f; else mapFile = f;
      }
      if (mapFile) setMap(await readFile(mapFile));
      if (fscFile) await setFsc(await readFile(fscFile));
    } catch (e) { message(e.message, true); console.error(e); busy(null); }
  }

  async function loadUrl(mapUrl, fscUrl) {
    const get = async (u) => MRC.parse(await (await fetch(u)).arrayBuffer(), u.split('/').pop());
    try { if (mapUrl) setMap(await get(mapUrl)); if (fscUrl) await setFsc(await get(fscUrl)); } catch (e) { message(e.message, true); }
  }

  async function loadDemo() {
    busy('Generating demo data…', 0.2);
    await new Promise((r) => setTimeout(r, 20));
    const d = Demo.make(96, 1.2);
    setMap(d.map);
    await setFsc(d.fsc);
    // open on an oblique view so the mapping is visible straight away
    V.q = qnorm(qmul(qaxis([1, 0, 0], -62 * DEG), qaxis([0, 0, 1], 25 * DEG)));
    requestDraw();
  }

  // ------------------------------------------------------------------------------------------- density UI
  function setLevel(v, updateSlider) {
    const { min, max, mean, std } = S.map.stats;
    S.level = clamp(v, min, max);
    if (updateSlider) el.level.value = ((S.level - min) / (max - min || 1)) * 1000;
    el.levelNum.value = Number(S.level.toPrecision(4));
    const frac = S.hist ? histFractionAbove(S.level) : 0;
    el.histInfo.textContent = 'Level ' + sgn((S.level - mean) / (std || 1), 1) + ' σ from the mean · ' + (frac * 100).toFixed(frac < 0.1 ? 1 : 0) + '% of voxels above';
    Plots.drawHistogram(el.hist, S.hist, min, max, S.level);
    requestDraw(true);
  }
  function histFractionAbove(v) {
    const { min, max } = S.map.stats, n = S.hist.length;
    const x = (v - min) / (max - min || 1) * n, i = clamp(Math.floor(x), 0, n - 1);
    let above = 0, tot = 0;
    for (let k = 0; k < n; k++) { tot += S.hist[k]; if (k > i) above += S.hist[k]; }
    above += S.hist[i] * (1 - (x - i));
    return tot ? above / tot : 0;
  }

  // ---------------------------------------------------------------------------------------------- analysis
  async function runAnalysis(opt) {
    if (!S.fsc) return;
    const token = ++analysisToken, cancelled = () => token !== analysisToken;
    try {
      const N = S.fsc.nx;
      if (opt.rebin || !S.bins) {
        S.layoutUsed = S.layoutChoice === 'auto' ? TFSC.detectLayout(S.fsc.data, N) : S.layoutChoice;
        updateSettingsInfo();
        busy('Binning Fourier voxels…', 0);
        S.bins = await TFSC.buildBins(S.fsc.data, N, S.layoutUsed, { onProgress: (f) => busy('Binning Fourier voxels…', f * 0.5), cancelled });
        if (!S.bins) return;
        S.evaluate = null; S.curves = null;
        S.liveCurve = new Float32Array(S.bins.S);
      }
      const hemi = S.nDirs >> 1;
      if (!S.axes || S.axes.length / 3 !== hemi) { S.axes = TFSC.fibonacciHemisphere(hemi); S.curves = null; }
      if (opt.rebin || !S.curves) {
        S.sinPhi = 1 - Math.cos(S.theta * DEG);
        busy('Computing tFSC for ' + S.nDirs + ' viewing directions…', 0.5);
        const curves = await TFSC.computeCurves(S.bins, S.axes, S.sinPhi, { onProgress: (f) => busy('Computing tFSC for ' + S.nDirs + ' viewing directions…', 0.5 + f * 0.5), cancelled });
        if (!curves) return;
        S.curves = curves;
        S.evaluate = TFSC.makeEvaluator(S.bins);
        const every = Math.max(1, Math.floor(hemi / 150)); S.allCurves = [];
        for (let a = 0; a < hemi; a += every) S.allCurves.push(S.curves.subarray(a * S.bins.S, (a + 1) * S.bins.S));
      }
      busy(null);
      updateResolutions();
    } catch (e) { busy(null); message(e.message, true); console.error(e); }
  }

  /** Everything that depends on the cutoff / voxel size but not on the expensive curves. */
  function updateResolutions() {
    if (!S.curves) return;
    const nAx = S.axes.length / 3, r = TFSC.resolutions(S.curves, nAx, S.bins.S, S.cutoff, S.fsc.nx, S.fscApix);
    S.res = r.res; S.status = r.status; S.summary = TFSC.summarize(r.res);
    S.latlong = TFSC.buildLatLong(S.axes, S.res, 360, 180);
    const lo = S.summary.best, hi = Math.max(S.summary.worst, lo + 1e-6);
    const rgba = Plots.colorize(S.latlong, lo, hi);
    S.shellRGBA = rgba;
    renderer.setShell(rgba, 360, 180);
    // atlas: top row = +90 deg, so flip rows
    const flip = new Uint8ClampedArray(rgba.length);
    for (let i = 0; i < 180; i++) flip.set(rgba.subarray((179 - i) * 360 * 4, (180 - i) * 360 * 4), i * 360 * 4);
    const off = document.createElement('canvas'); off.width = 360; off.height = 180;
    off.getContext('2d').putImageData(new ImageData(flip, 360, 180), 0, 0);
    S.atlasBase = off;
    el.cbarMin.textContent = fmtRes(lo) + ' Å'; el.cbarMax.textContent = fmtRes(hi) + ' Å';
    updateSettingsInfo();
    requestDraw();
  }

  // -------------------------------------------------------------------------------------------- view control
  function lookFrom(d, ms) {
    const n = Math.hypot(d[0], d[1], d[2]) || 1; d = [d[0] / n, d[1] / n, d[2] / n];
    const R = qmat(V.q), c = [R[6], R[7], R[8]];
    if (c[0] * d[0] + c[1] * d[1] + c[2] * d[2] < 0) d = [-d[0], -d[1], -d[2]];      // tFSC(a) == tFSC(-a): take the nearer side
    const a = [R[0] * d[0] + R[1] * d[1] + R[2] * d[2], R[3] * d[0] + R[4] * d[1] + R[5] * d[2], R[6] * d[0] + R[7] * d[1] + R[8] * d[2]];
    const q1 = qnorm(qmul(qfrom2(a, [0, 0, 1]), V.q));
    if (ms === 0) { V.q = q1; requestDraw(); } else { anim = { q0: V.q.slice(), q1, t0: performance.now(), ms: ms || 380 }; schedule(); }
  }
  const dirFromAzEl = (az, e) => [Math.cos(e * DEG) * Math.cos(az * DEG), Math.cos(e * DEG) * Math.sin(az * DEG), Math.sin(e * DEG)];

  function rotateView(axis, ang) { V.q = qnorm(qmul(qaxis(axis, ang), V.q)); requestDraw(true); }

  function ballVec(x, y, w, h) {
    const r = 0.5 * Math.min(w, h) * 1.1, px = (x - w / 2) / r, py = (h / 2 - y) / r, d2 = px * px + py * py;
    const pz = d2 <= 0.5 ? Math.sqrt(1 - d2) : 0.5 / Math.sqrt(d2), n = Math.hypot(px, py, pz);
    return [px / n, py / n, pz / n];
  }

  function bindPointer() {
    // Listen on the stage, not the canvas: the canvas is replaced when the GPU preference changes.
    const cv = el.stage, ptrs = new Map();
    let mode = 'rot';
    cv.addEventListener('pointerdown', (e) => {
      if (e.target !== el.gl) return;
      try { cv.setPointerCapture(e.pointerId); } catch (err) { /* synthetic or already-released pointer: dragging still works without capture */ }
      if (document.activeElement && document.activeElement !== document.body) document.activeElement.blur();
      ptrs.set(e.pointerId, { x: e.clientX, y: e.clientY });
      mode = (e.button === 2 || e.shiftKey) ? 'pan' : (e.button === 1 || e.ctrlKey || e.metaKey) ? 'roll' : 'rot';
      anim = null;
    });
    cv.addEventListener('pointermove', (e) => {
      const p = ptrs.get(e.pointerId);
      if (!p) return;
      const r = cv.getBoundingClientRect(), w = r.width, h = r.height;
      if (ptrs.size === 2) {                                   // pinch to zoom, two-finger drag to pan
        const other = [...ptrs.entries()].find(([id]) => id !== e.pointerId)[1];
        const d0 = Math.hypot(p.x - other.x, p.y - other.y), d1 = Math.hypot(e.clientX - other.x, e.clientY - other.y);
        if (d0 > 0) V.zoom *= d1 / d0;
        V.pan[0] += (e.clientX - p.x) / 2 / V.zoom; V.pan[1] -= (e.clientY - p.y) / 2 / V.zoom;
      } else if (mode === 'pan') {
        V.pan[0] += (e.clientX - p.x) / V.zoom; V.pan[1] -= (e.clientY - p.y) / V.zoom;
      } else if (mode === 'roll') {
        const cx = r.left + w / 2, cy = r.top + h / 2;
        const a0 = Math.atan2(-(p.y - cy), p.x - cx), a1 = Math.atan2(-(e.clientY - cy), e.clientX - cx);
        V.q = qnorm(qmul(qaxis([0, 0, 1], a1 - a0), V.q));
      } else {
        const v0 = ballVec(p.x - r.left, p.y - r.top, w, h), v1 = ballVec(e.clientX - r.left, e.clientY - r.top, w, h);
        V.q = qnorm(qmul(qfrom2(v0, v1), V.q));
      }
      p.x = e.clientX; p.y = e.clientY;
      requestDraw(true);
    });
    const up = (e) => { ptrs.delete(e.pointerId); };
    cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', up);
    cv.addEventListener('contextmenu', (e) => e.preventDefault());
    cv.addEventListener('dblclick', (e) => { if (e.target === el.gl) fitView(); });
    cv.addEventListener('wheel', (e) => {
      e.preventDefault();
      V.zoom = clamp(V.zoom * Math.exp(-e.deltaY * 0.0012), 0.05, 400);
      requestDraw(true);
    }, { passive: false });
    window.addEventListener('keydown', (e) => {
      const t = e.target && e.target.tagName;
      if (t === 'INPUT' || t === 'SELECT' || t === 'TEXTAREA') return;
      const step = (e.shiftKey ? 1 : 5) * DEG, k = e.key;
      if (k === 'ArrowLeft') rotateView([0, 1, 0], -step);
      else if (k === 'ArrowRight') rotateView([0, 1, 0], step);
      else if (k === 'ArrowUp') rotateView([1, 0, 0], -step);
      else if (k === 'ArrowDown') rotateView([1, 0, 0], step);
      else if (k === 'x' || k === 'X') lookFrom(e.shiftKey ? [-1, 0, 0] : [1, 0, 0]);
      else if (k === 'y' || k === 'Y') lookFrom(e.shiftKey ? [0, -1, 0] : [0, 1, 0]);
      else if (k === 'z' || k === 'Z') lookFrom(e.shiftKey ? [0, 0, -1] : [0, 0, 1]);
      else if (k === 'r' || k === 'R') fitView();
      else if ((k === '[' || k === ']') && S.map) { const s = S.map.stats; setLevel(S.level + (k === ']' ? 1 : -1) * (s.max - s.min) * 0.005, true); }
      else return;
      e.preventDefault();
    });
  }

  // -------------------------------------------------------------------------------------------- 2D template
  const T = { result: null, working: false, apixAuto: NaN, apixEdited: false, cache: {} };

  function tplStatus(text, isErr) {
    el.tplStatus.textContent = text;
    el.tplStatus.className = 'tpl-status ' + (isErr ? 'msg err' : 'info');
  }

  /** A new map: the old projection, its mask and a hand-typed pixel size no longer apply. */
  function resetTemplate() {
    T.result = null; T.cache = {}; T.apixEdited = false;
    el.tplCanvas.getContext('2d').clearRect(0, 0, el.tplCanvas.width, el.tplCanvas.height);
    el.tplEmpty.hidden = false;
    el.tplBox.placeholder = 'map box: ' + Projection.nativeBox(S.map.nx, S.map.ny, S.map.nz);
    tplStatus('Rotate the map to the view you want, then make a projection.');
    syncTemplateApix();
    updateTemplateControls();
  }

  /** Pixel size of the map: its own header, else the FSC voxel size when the two boxes match. */
  function syncTemplateApix() {
    if (!T.apixEdited) {
      const sameBox = S.map && S.fsc && S.map.nx === S.fsc.nx;
      T.apixAuto = !S.map ? NaN : S.map.apixValid ? S.map.apix : sameBox && (S.apixEdited || S.fsc.apixValid) ? S.fscApix : NaN;
      el.tplApix.value = T.apixAuto > 0 ? String(+T.apixAuto.toFixed(4)) : '';
    }
    updateTemplateStale();
  }

  function templateSettings() {
    const num = (input) => Math.max(0, parseFloat(input.value) || 0);
    return {
      R: qmat(V.q), apix: T.apixEdited ? parseFloat(el.tplApix.value) : T.apixAuto, density: el.tplDensity.value,
      level: S.level, sign: el.invert.checked ? -1 : 1, marginA: num(el.tplMargin), lowpassA: num(el.tplLowpass),
      box: num(el.tplBox), invert: el.tplInvert.checked,
    };
  }
  /** Changes whenever the projection would. Pan and zoom are not in it: the template is centred on the box. */
  function templateKey(o) {
    const contour = o.density === 'contour';
    return [o.R.map((v) => Math.round(v * 1e5)), o.apix, o.density, contour ? o.level : '', contour ? o.marginA : '', o.sign, o.lowpassA, o.box, o.invert].join('|');
  }

  function updateTemplateStale() {
    const stale = !!T.result && T.result.key !== templateKey(templateSettings());
    el.tplStale.hidden = !stale;
    el.tplCanvas.classList.toggle('stale', stale);
  }
  function updateTemplateControls() {
    el.tplMake.disabled = el.tplSave.disabled = !S.map || T.working;
    el.tplMargin.disabled = el.tplDensity.value !== 'contour';
  }

  async function makeTemplate() {
    if (!S.map || T.working) return null;
    const o = templateSettings();
    if (!(o.apix > 0)) { tplStatus('Enter the map pixel size first: cryoSPARC needs it to scale the template.', true); el.tplApix.focus(); return null; }
    const map = S.map, key = templateKey(o), d = [o.R[6], o.R[7], o.R[8]];
    const view = { d, az: Math.atan2(d[1], d[0]) / DEG, el: Math.asin(clamp(d[2], -1, 1)) / DEG, tfsc: null };
    if (S.evaluate && S.summary) {
      const curve = new Float32Array(S.bins.S);
      S.evaluate(d[0], d[1], d[2], S.sinPhi, curve);
      view.tfsc = TFSC.findCrossing(curve, 0, S.bins.S, S.cutoff, S.fsc.nx, S.fscApix);
    }
    T.working = true; updateTemplateControls(); tplStatus('Projecting…');
    try {
      const out = await Projection.make(map, o.R, Object.assign({}, o, {
        cache: T.cache, cancelled: () => S.map !== map,
        onProgress: (label, f) => tplStatus(label + '… ' + Math.round(f * 100) + '%'),
      }));
      if (!out || S.map !== map) return null;
      T.result = Object.assign(out, { key, view, lowpassA: o.lowpassA, boxAsked: o.box });
      drawTemplate(T.result);
      tplStatus(describeTemplate(T.result));
      return T.result;
    } catch (e) { tplStatus(e.message, true); console.error(e); return null; }
    finally { T.working = false; updateTemplateControls(); updateTemplateStale(); }
  }

  const filtered = (t) => t.lowpassA > 2 * t.apix;           // a finer low-pass than Nyquist does nothing

  function describeTemplate(t) {
    const v = t.view, parts = [t.size + ' px box', t.apix.toFixed(3) + ' Å/px (' + Math.round(t.size * t.apix) + ' Å)',
      filtered(t) ? 'low-pass ' + t.lowpassA + ' Å' : 'detail to ' + fmtRes(2 * t.apix) + ' Å (Nyquist)',
      'from az ' + sgn(v.az, 1) + '°, el ' + sgn(v.el, 1) + '°'];
    if (v.tfsc) parts.push('tFSC ' + (v.tfsc.status === 1 ? '≤ ' : '') + fmtRes(v.tfsc.res) + ' Å');
    let text = parts.join(' · ') + '.';
    if (t.boxAsked && t.boxAsked !== t.size) text += ' Box changed from ' + t.boxAsked + ': it must be even, at least 16 and no larger than ' + t.mapBox + '.';
    if (filtered(t) && t.lowpassA > t.size * t.apix / 4) text += ' This low-pass is very coarse for the box.';
    return text;
  }

  function drawTemplate(t) {
    const M = t.size, cv = el.tplCanvas, ctx = cv.getContext('2d');
    let lo = Infinity, hi = -Infinity;
    for (const v of t.data) { if (v < lo) lo = v; if (v > hi) hi = v; }
    const span = hi - lo || 1, img = new ImageData(M, M);
    for (let j = 0; j < M; j++) for (let i = 0; i < M; i++) {
      const g = (t.data[(M - 1 - j) * M + i] - lo) / span * 255, p = 4 * (j * M + i);   // data row 0 is the bottom of the view
      img.data[p] = img.data[p + 1] = img.data[p + 2] = g; img.data[p + 3] = 255;
    }
    const tmp = document.createElement('canvas'); tmp.width = tmp.height = M;
    tmp.getContext('2d').putImageData(img, 0, 0);
    ctx.imageSmoothingEnabled = true; ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(tmp, 0, 0, cv.width, cv.height);
    // scale bar
    const boxA = M * t.apix, bar = [1000, 500, 200, 100, 50, 20, 10, 5, 2, 1].find((v) => v <= boxA / 3) || 1, len = bar / boxA * cv.width;
    ctx.font = '600 22px system-ui, "Segoe UI", sans-serif'; ctx.textBaseline = 'alphabetic';
    ctx.fillStyle = 'rgba(0,0,0,0.6)'; ctx.fillRect(12, cv.height - 62, Math.max(len, ctx.measureText(bar + ' Å').width) + 20, 50);
    ctx.fillStyle = '#ffffff'; ctx.fillText(bar + ' Å', 22, cv.height - 34); ctx.fillRect(22, cv.height - 25, len, 5);
    el.tplEmpty.hidden = true;
  }

  /** Export always matches the current view and settings: an out-of-date preview is recomputed first. */
  async function exportTemplate() {
    let t = T.result;
    if (!t || t.key !== templateKey(templateSettings())) t = await makeTemplate();
    if (!t) return;
    const v = t.view;
    const label = 'tFSC viewer view ' + v.d.map((x) => x.toFixed(3)).join(',') + (v.tfsc ? ' tFSC ' + fmtRes(v.tfsc.res) + 'A' : '') + (filtered(t) ? ' LP ' + t.lowpassA + 'A' : '');
    const name = 'template_az' + Math.round(v.az) + '_el' + Math.round(v.el) + '_' + t.size + 'px_' + t.apix.toFixed(3) + 'Apx.mrc';
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([MRC.writeImage(t.data, t.size, t.size, t.apix, label)], { type: 'application/octet-stream' }));
    a.download = name;
    a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    tplStatus('Saved ' + name + ' · ' + describeTemplate(t));
  }

  function bindTemplate() {
    el.tplMake.addEventListener('click', makeTemplate);
    el.tplSave.addEventListener('click', exportTemplate);
    el.tplApix.addEventListener('input', () => { T.apixEdited = true; updateTemplateStale(); });
    el.tplApix.addEventListener('change', () => { if (el.tplApix.value === '') { T.apixEdited = false; syncTemplateApix(); } });
    for (const id of ['tplDensity', 'tplMargin', 'tplLowpass', 'tplBox', 'tplInvert']) el[id].addEventListener('input', () => { updateTemplateControls(); updateTemplateStale(); });
    updateTemplateControls();
  }

  // --------------------------------------------------------------------------------------- atlas + chart UI
  function bindAtlas() {
    const cv = el.atlas;
    cv.addEventListener('pointermove', (e) => {
      const h = Plots.atlasHit(cv, e);
      if (!h || !S.latlong) { el.atlasTip.hidden = true; return; }
      const j = clamp(Math.floor(h.az + 180), 0, 359), i = clamp(Math.floor(h.el + 90), 0, 179);
      const r = S.latlong[i * 360 + j], rect = cv.getBoundingClientRect();
      el.atlasTip.textContent = '';
      const b = document.createElement('b'); b.textContent = fmtRes(r) + ' Å';
      el.atlasTip.append(b, ' at az ' + sgn(h.az, 0) + '°, el ' + sgn(h.el, 0) + '°');
      el.atlasTip.hidden = false;
      const tw = el.atlasTip.offsetWidth;
      el.atlasTip.style.left = clamp(e.clientX - rect.left - tw / 2, 0, rect.width - tw) + 'px';
      el.atlasTip.style.top = Math.max(0, e.clientY - rect.top - 34) + 'px';
    });
    cv.addEventListener('pointerleave', () => { el.atlasTip.hidden = true; });
    cv.addEventListener('click', (e) => { const h = Plots.atlasHit(cv, e); if (h && S.summary) lookFrom(dirFromAzEl(h.az, h.el)); });
    el.bestBtn.addEventListener('click', () => { if (S.summary) lookFrom([...S.axes.subarray(3 * S.summary.bestIdx, 3 * S.summary.bestIdx + 3)]); });
    el.worstBtn.addEventListener('click', () => { if (S.summary) lookFrom([...S.axes.subarray(3 * S.summary.worstIdx, 3 * S.summary.worstIdx + 3)]); });

    const cc = el.curve;
    cc.addEventListener('pointermove', (e) => {
      if (!S.summary || !S.live) return;
      const s = Plots.curveHit(cc, e, S.bins.S);
      if (!s) { S.hover = 0; el.curveTip.hidden = true; drawCurve(); return; }
      S.hover = s; drawCurve();
      const d = curveData(), rect = cc.getBoundingClientRect();
      el.curveTip.textContent = '';
      const head = document.createElement('div'); head.textContent = 'Shell ' + s + ' · ' + (d.N * d.apix / s).toFixed(2) + ' Å';
      el.curveTip.appendChild(head);
      for (const [name, color, arr] of [['This view', Plots.C.cur, d.current], ['Best view', Plots.C.best, d.best], ['Worst view', Plots.C.worst, d.worst]]) {
        const row = document.createElement('div'), k = document.createElement('span'), v = document.createElement('b');
        k.className = 'k'; k.style.borderColor = color; v.textContent = arr[s - 1] !== arr[s - 1] ? '—' : arr[s - 1].toFixed(3);
        row.append(k, v, ' ' + name); el.curveTip.appendChild(row);
      }
      el.curveTip.hidden = false;
      const tw = el.curveTip.offsetWidth;
      const x = e.clientX - rect.left;
      el.curveTip.style.left = (x + 14 + tw > rect.width ? x - 14 - tw : x + 14) + 'px';
      el.curveTip.style.top = '8px';
    });
    cc.addEventListener('pointerleave', () => { S.hover = 0; el.curveTip.hidden = true; if (S.summary) drawCurve(); });

    el.legend.textContent = '';
    for (const [name, color, w] of [['This view', Plots.C.cur, 2], ['Best view', Plots.C.best, 2], ['Worst view', Plots.C.worst, 2], ['All views', Plots.C.ink2, 1]]) {
      const s = document.createElement('span'), i = document.createElement('i');
      i.style.borderColor = color; i.style.borderTopWidth = w + 'px'; if (name === 'All views') i.style.opacity = 0.5;
      s.append(i, name); el.legend.appendChild(s);
    }
    el.tableBody.closest('details').addEventListener('toggle', updateTable);
  }

  // ----------------------------------------------------------------------------------------------- settings
  function debounce(fn, ms) { let t = 0; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; }

  function bindSettings() {
    el.level.addEventListener('input', () => { if (!S.map) return; const s = S.map.stats; setLevel(s.min + (s.max - s.min) * el.level.value / 1000, false); });
    el.levelNum.addEventListener('input', () => { const v = parseFloat(el.levelNum.value); if (S.map && isFinite(v)) setLevel(v, true); });
    el.cutoff.addEventListener('input', debounce(() => {
      const v = parseFloat(el.cutoff.value);
      if (v > 0 && v < 1) { S.cutoff = v; updateResolutions(); requestDraw(); }
    }, 200));
    el.theta.addEventListener('input', debounce(() => {
      const v = parseFloat(el.theta.value);
      if (v >= 1 && v <= 80) { S.theta = v; updateSettingsInfo(); S.curves = null; runAnalysis({}); }
    }, 450));
    el.nDirs.addEventListener('change', () => { S.nDirs = parseInt(el.nDirs.value, 10); S.curves = null; runAnalysis({}); });
    el.layout.addEventListener('change', () => { S.layoutChoice = el.layout.value; runAnalysis({ rebin: true }); });
    el.fscApix.addEventListener('input', debounce(() => {
      const v = parseFloat(el.fscApix.value);
      if (v > 0) { S.fscApix = v; S.apixEdited = true; S.apixSource = 'entered by hand'; syncTemplateApix(); updateSettingsInfo(); updateResolutions(); }
    }, 250));
    for (const id of ['shellMode', 'shellAlpha', 'proj', 'surfColor', 'invert', 'quality']) el[id].addEventListener('input', () => requestDraw());
    el.resetBtn.addEventListener('click', fitView);
    el.shotBtn.addEventListener('click', () => {
      drawScene(1);
      el.gl.toBlob((b) => { const a = document.createElement('a'); a.href = URL.createObjectURL(b); a.download = 'tfsc_view.png'; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000); });
    });
    el.exportBtn.addEventListener('click', exportCsv);
  }

  async function loadOne(file, kind) {
    // explicit pickers decide the role; the filename heuristic in loadFiles() is only for drops
    try { if (kind === 'map') setMap(await readFile(file)); else await setFsc(await readFile(file)); } catch (e) { message(e.message, true); console.error(e); }
  }

  function exportCsv() {
    if (!S.summary) return;
    const rows = ['index,x,y,z,azimuth_deg,elevation_deg,resolution_A,status'];
    for (let a = 0; a < S.res.length; a++) {
      const x = S.axes[3 * a], y = S.axes[3 * a + 1], z = S.axes[3 * a + 2];
      rows.push([a, x.toFixed(5), y.toFixed(5), z.toFixed(5), (Math.atan2(y, x) / DEG).toFixed(3), (Math.asin(z) / DEG).toFixed(3), S.res[a].toFixed(4), S.status[a]].join(','));
    }
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([rows.join('\n') + '\n'], { type: 'text/csv' }));
    a.download = 'tfsc_directions_cutoff' + S.cutoff + '_theta' + S.theta + '.csv';
    a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }

  function bindDrop() {
    let depth = 0;
    const has = (e) => e.dataTransfer && Array.from(e.dataTransfer.types || []).includes('Files');
    window.addEventListener('dragenter', (e) => { if (has(e)) { depth++; el.dropOverlay.hidden = false; e.preventDefault(); } });
    window.addEventListener('dragleave', (e) => { if (has(e) && --depth <= 0) { depth = 0; el.dropOverlay.hidden = true; } });
    window.addEventListener('dragover', (e) => { if (has(e)) e.preventDefault(); });
    window.addEventListener('drop', (e) => { if (!has(e)) return; e.preventDefault(); depth = 0; el.dropOverlay.hidden = true; loadFiles(e.dataTransfer.files); });
  }

  // ------------------------------------------------------------------------------------------ GPU choice
  // powerPreference is only read when a WebGL context is created, so a change builds a fresh canvas and
  // context and re-uploads the map. It is a hint: the browser / OS may keep another GPU, which is why the
  // GPU really in use is reported.
  const GPU_ALIASES = { default: 'default', high: 'high-performance', dedicated: 'high-performance', 'high-performance': 'high-performance', low: 'low-power', integrated: 'low-power', 'low-power': 'low-power' };
  const GPU_STORE = 'tfsc.gpu';

  function initialGpuPref() {
    const q = new URLSearchParams(location.search).get('gpu');
    if (q && GPU_ALIASES[q]) return GPU_ALIASES[q];
    try { const s = localStorage.getItem(GPU_STORE); if (s && GPU_ALIASES[s]) return GPU_ALIASES[s]; } catch (e) { /* storage blocked */ }
    return 'default';
  }

  function updateGpuInfo() {
    el.gpuInfo.textContent = '';
    const name = renderer ? renderer.gpuName : '';
    if (!name) return;
    const b = document.createElement('b'); b.textContent = name;
    el.gpuInfo.append('Rendering on ', b);
    const software = /SwiftShader|llvmpipe|Basic Render|Software/i.test(name);
    const integrated = /Intel.*(UHD|HD Graphics|Iris)|Radeon\(TM\) Graphics$|Radeon Graphics$/i.test(name);
    let warn = '';
    if (software) warn = 'This is software rendering, which is very slow. Turn on hardware acceleration in the browser settings.';
    else if (S.gpuPref === 'high-performance' && integrated) {
      warn = 'The browser kept the integrated GPU. On Windows, open Settings › System › Display › Graphics, add your browser, choose High performance, then restart it.';
    }
    if (warn) { const w = document.createElement('div'); w.className = 'warn'; w.textContent = warn; el.gpuInfo.appendChild(w); }
  }

  /** Create a renderer on a new canvas with the given power preference and swap it in. Throws (changing nothing) if that fails. */
  function attachRenderer(pref) {
    const cv = document.createElement('canvas');
    cv.id = 'gl'; cv.tabIndex = 0; cv.setAttribute('aria-label', 'Density map. Drag to rotate.');
    const next = new Renderer(cv, { powerPreference: pref });
    const old = el.gl;
    if (old && old.parentNode) old.parentNode.replaceChild(cv, old);
    el.gl = cv;
    if (renderer) { try { const x = renderer.gl.getExtension('WEBGL_lose_context'); if (x) x.loseContext(); } catch (e) { /* already gone */ } }
    renderer = next; S.gpuPref = pref;
    cv.addEventListener('webglcontextlost', onContextLost);
    if (S.map) renderer.setVolume(S.map.data, S.map.nx, S.map.ny, S.map.nz, S.map.stats);
    if (S.shellRGBA) renderer.setShell(S.shellRGBA, 360, 180);
    el.gpu.value = pref;
    updateGpuInfo();
    requestDraw();
  }

  let contextRebuilds = 0;
  function onContextLost(e) {
    e.preventDefault();
    if (e.target !== el.gl || contextRebuilds >= 3) return;      // ignore the canvas we retired ourselves
    contextRebuilds++;
    setTimeout(() => { try { attachRenderer(S.gpuPref); } catch (err) { message('The 3D view was lost and could not be restarted: ' + err.message, true); } }, 250);
  }

  // ------------------------------------------------------------------------------------------------- boot
  function boot() {
    S.gpuPref = initialGpuPref();
    try { attachRenderer(S.gpuPref); } catch (e) {
      el.empty.hidden = false; el.empty.textContent = '';
      const p = document.createElement('p'); p.textContent = e.message + ' The viewer needs a browser with WebGL2 (recent Chrome, Edge or Firefox).'; el.empty.appendChild(p);
      return;
    }
    el.gpu.addEventListener('change', () => {
      const prev = S.gpuPref, pref = el.gpu.value;
      try {
        attachRenderer(pref);
        try { localStorage.setItem(GPU_STORE, pref); } catch (e) { /* storage blocked: the choice just is not remembered */ }
        message('');
      } catch (e) {
        el.gpu.value = prev; S.gpuPref = prev;
        message('Could not start the 3D view with that GPU setting (' + e.message + '). Kept the previous one.', true);
      }
    });
    bindPointer(); bindAtlas(); bindSettings(); bindTemplate(); bindDrop();
    el.mapFile.onchange = () => { if (el.mapFile.files[0]) loadOne(el.mapFile.files[0], 'map'); el.mapFile.value = ''; };
    el.fscFile.onchange = () => { if (el.fscFile.files[0]) loadOne(el.fscFile.files[0], 'fsc'); el.fscFile.value = ''; };
    el.demoBtn.onclick = el.demoBtn2.onclick = loadDemo;
    new ResizeObserver(() => requestDraw()).observe(el.stage);
    new ResizeObserver(() => { if (S.summary) drawCurve(); drawAtlas(Math.atan2(S.liveDir[1], S.liveDir[0]) / DEG, Math.asin(clamp(S.liveDir[2], -1, 1)) / DEG); if (S.map) Plots.drawHistogram(el.hist, S.hist, S.map.stats.min, S.map.stats.max, S.level); }).observe(el.atlas);
    updateSettingsInfo(); fitView();

    const q = new URLSearchParams(location.search);
    if (q.get('demo')) loadDemo();
    else if (q.get('map') || q.get('fsc')) loadUrl(q.get('map'), q.get('fsc'));
  }

  window.tfscViewer = { S, V, T, lookFrom, setLevel, fitView, requestDraw, qmat, loadDemo, loadUrl, loadFiles, loadOne, updateReadout, drawScene, frame, attachRenderer, makeTemplate, exportTemplate, templateSettings, get anim() { return anim; }, TFSC, get renderer() { return renderer; } };
  boot();
})();
