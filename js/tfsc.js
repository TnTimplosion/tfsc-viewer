/* Toroidal FSC (tFSC) from a 3D FSC volume.
 *
 * Definitions follow cryoSPARC Orientation Diagnostics:
 *  - A view along axis a samples the Fourier central slice perpendicular to a.
 *  - The toroidal section for a is the set of Fourier voxels within angle phi of that plane,
 *    i.e. |khat . a| <= sin(phi).
 *  - phi follows from the conical-FSC half-angle theta by volume matching: sin(phi) = 1 - cos(theta)
 *    (theta = 20 deg gives phi = 3.46 deg).
 *  - tFSC_a(s) is the mean 3D FSC over the voxels of Fourier shell s inside that section.
 *  - The resolution is where tFSC_a first drops below the cutoff: d = N * apix / s*.
 *
 * Making this interactive: every Fourier voxel is first binned once by (direction, shell) on a fine
 * grid over the half-sphere (3 gnomonic cube faces, Friedel-folded). A tFSC curve is then just a sum over
 * the direction bins inside the band, which costs well under a millisecond, so the curve for the
 * exact camera axis can be evaluated every frame.
 */
(function (global) {
  'use strict';

  const yieldToUI = () => new Promise((r) => setTimeout(r, 0));

  /** Half-width of the toroidal band (radians) that matches the volume of a cone of half-angle theta. */
  function phiFromTheta(thetaDeg) {
    return Math.asin(Math.min(1, 1 - Math.cos(thetaDeg * Math.PI / 180)));
  }

  /** n roughly equal-area unit vectors on the z >= 0 half-sphere (Fibonacci lattice). */
  function fibonacciHemisphere(n) {
    const out = new Float32Array(3 * n), ga = Math.PI * (3 - Math.sqrt(5));
    for (let i = 0; i < n; i++) {
      const z = 1 - (i + 0.5) / n, r = Math.sqrt(Math.max(0, 1 - z * z)), a = i * ga;
      out[3 * i] = r * Math.cos(a); out[3 * i + 1] = r * Math.sin(a); out[3 * i + 2] = z;
    }
    return out;
  }

  /** Signed frequency index of each array index for a centred or corner (unshifted FFT) layout. */
  function freqIndex(N, layout) {
    const k = new Int32Array(N), c = N >> 1;
    for (let i = 0; i < N; i++) k[i] = layout === 'corner' ? (i <= c ? i : i - N) : i - c;
    return k;
  }

  /** The DC region of an FSC volume is ~1 and the far corners are low; use that to find the origin. */
  function detectLayout(vol, N) {
    const r = 2, c = N >> 1;
    const meanAround = (cx) => {
      let s = 0, n = 0;
      for (let dz = -r; dz <= r; dz++) for (let dy = -r; dy <= r; dy++) for (let dx = -r; dx <= r; dx++) {
        const x = (cx + dx + N) % N, y = (cx + dy + N) % N, z = (cx + dz + N) % N;
        const v = vol[(z * N + y) * N + x];
        if (v === v) { s += v; n++; }
      }
      return n ? s / n : 0;
    };
    return meanAround(c) >= meanAround(0) ? 'center' : 'corner';
  }

  /**
   * Bin every Fourier voxel by (direction bin, shell). Direction bins are the cells of a m x m grid
   * on each of the 3 cube faces (dominant axis x, y or z), so khat and -khat share a bin.
   */
  async function buildBins(vol, N, layout, opts) {
    opts = opts || {};
    const m = opts.m || 96, S = N >> 1, m2 = m * m, nBins = 3 * m2, halfM = m / 2;
    const sums = new Float32Array(nBins * S), counts = new Float32Array(nBins * S);
    const k = freqIndex(N, layout), r2max = (S + 0.5) * (S + 0.5);
    let tLast = performance.now();

    for (let z = 0; z < N; z++) {
      const kz = k[z], kz2 = kz * kz, akz = Math.abs(kz);
      for (let y = 0; y < N; y++) {
        const ky = k[y], ky2 = ky * ky + kz2, aky = Math.abs(ky);
        let idx = (z * N + y) * N;
        for (let x = 0; x < N; x++, idx++) {
          const kx = k[x], r2 = kx * kx + ky2;
          if (r2 > r2max || r2 === 0) continue;
          const v = vol[idx];
          if (v !== v) continue;
          const s = (Math.sqrt(r2) + 0.5) | 0;
          if (s < 1 || s > S) continue;
          const akx = Math.abs(kx);
          let face, u, w;
          if (akx >= aky && akx >= akz) { face = 0; u = ky / kx; w = kz / kx; }
          else if (aky >= akz) { face = 1; u = kx / ky; w = kz / ky; }
          else { face = 2; u = kx / kz; w = ky / kz; }
          let iu = ((u + 1) * halfM) | 0, iw = ((w + 1) * halfM) | 0;
          if (iu >= m) iu = m - 1;
          if (iw >= m) iw = m - 1;
          const cell = (face * m2 + iu * m + iw) * S + (s - 1);
          sums[cell] += v; counts[cell] += 1;
        }
      }
      if ((z & 3) === 3 && performance.now() - tLast > 30) {
        if (opts.onProgress) opts.onProgress((z + 1) / N);
        if (opts.cancelled && opts.cancelled()) return null;
        await yieldToUI();
        tLast = performance.now();
      }
    }

    const binDirs = new Float32Array(3 * nBins);
    for (let face = 0; face < 3; face++) for (let iu = 0; iu < m; iu++) for (let iw = 0; iw < m; iw++) {
      const uc = -1 + (iu + 0.5) / halfM, wc = -1 + (iw + 0.5) / halfM;
      const d = face === 0 ? [1, uc, wc] : face === 1 ? [uc, 1, wc] : [uc, wc, 1];
      const inv = 1 / Math.hypot(d[0], d[1], d[2]), b = 3 * (face * m2 + iu * m + iw);
      binDirs[b] = d[0] * inv; binDirs[b + 1] = d[1] * inv; binDirs[b + 2] = d[2] * inv;
    }
    return { N, S, m, nBins, sums, counts, binDirs, layout };
  }

  /** Returns evaluate(ax, ay, az, sinPhi, out) -> number of voxels used; out[s-1] = tFSC at shell s (NaN if empty). */
  function makeEvaluator(bins) {
    const { S, nBins, sums, counts, binDirs } = bins;
    const num = new Float64Array(S), den = new Float64Array(S);
    return function evaluate(ax, ay, az, sinPhi, out) {
      num.fill(0); den.fill(0);
      for (let b = 0; b < nBins; b++) {
        const d = binDirs[3 * b] * ax + binDirs[3 * b + 1] * ay + binDirs[3 * b + 2] * az;
        if (d > sinPhi || d < -sinPhi) continue;
        const off = b * S;
        for (let s = 0; s < S; s++) { num[s] += sums[off + s]; den[s] += counts[off + s]; }
      }
      let used = 0;
      for (let s = 0; s < S; s++) { out[s] = den[s] > 0 ? num[s] / den[s] : NaN; used += den[s]; }
      return used;
    };
  }

  /** tFSC curves for every axis. curves[a * S + (s - 1)]. */
  async function computeCurves(bins, axes, sinPhi, opts) {
    opts = opts || {};
    const nAx = axes.length / 3, S = bins.S, curves = new Float32Array(nAx * S);
    const evaluate = makeEvaluator(bins), tmp = new Float32Array(S);
    let tLast = performance.now();
    for (let a = 0; a < nAx; a++) {
      evaluate(axes[3 * a], axes[3 * a + 1], axes[3 * a + 2], sinPhi, tmp);
      curves.set(tmp, a * S);
      if (performance.now() - tLast > 30) {
        if (opts.onProgress) opts.onProgress((a + 1) / nAx);
        if (opts.cancelled && opts.cancelled()) return null;
        await yieldToUI();
        tLast = performance.now();
      }
    }
    return curves;
  }

  /**
   * First downward crossing of `cutoff` along shells 1..S (NaN shells are skipped), linearly interpolated.
   * status: 0 ok, 1 never crosses (limited by Nyquist), 2 already below the cutoff at the first shell.
   */
  function findCrossing(curve, off, S, cutoff, N, apix) {
    let prevS = -1, prevV = 0;
    for (let i = 0; i < S; i++) {
      const v = curve[off + i];
      if (v !== v) continue;
      if (prevS < 0) {
        if (v < cutoff) return { shell: i + 1, res: N * apix / (i + 1), status: 2 };
      } else if (v < cutoff) {
        const s = prevS + (prevV - cutoff) / (prevV - v) * ((i + 1) - prevS);
        return { shell: s, res: N * apix / s, status: 0 };
      }
      prevS = i + 1; prevV = v;
    }
    return { shell: S, res: N * apix / S, status: 1 };
  }

  function resolutions(curves, nAx, S, cutoff, N, apix) {
    const res = new Float32Array(nAx), status = new Uint8Array(nAx);
    for (let a = 0; a < nAx; a++) {
      const r = findCrossing(curves, a * S, S, cutoff, N, apix);
      res[a] = r.res; status[a] = r.status;
    }
    return { res, status };
  }

  /**
   * Resolution on a regular azimuth/elevation grid (azimuth -180..180, elevation -90..90; row 0 is
   * elevation -90), interpolated from the lattice by inverse-distance weighting of the 6 nearest axes.
   * The half-sphere lattice is mirrored through the origin because tFSC(a) == tFSC(-a).
   */
  function buildLatLong(axes, res, nAz, nEl) {
    const nAx = res.length, out = new Float32Array(nAz * nEl), K = 6;
    const bd = new Float64Array(K), bi = new Int32Array(K);
    const deg = Math.PI / 180;

    function sample(dx, dy, dz) {
      bd.fill(-1); bi.fill(-1);
      for (let a = 0; a < nAx; a++) {
        let d = axes[3 * a] * dx + axes[3 * a + 1] * dy + axes[3 * a + 2] * dz;
        if (d < 0) d = -d;
        if (d <= bd[K - 1]) continue;
        let j = K - 1;
        while (j > 0 && bd[j - 1] < d) { bd[j] = bd[j - 1]; bi[j] = bi[j - 1]; j--; }
        bd[j] = d; bi[j] = a;
      }
      let wsum = 0, vsum = 0;
      for (let j = 0; j < K; j++) {
        const ang = Math.acos(Math.min(1, bd[j]));
        if (ang < 1e-4) return res[bi[j]];
        const w = 1 / (ang * ang + 4e-4);
        wsum += w; vsum += w * res[bi[j]];
      }
      return vsum / wsum;
    }

    for (let i = nEl >> 1; i < nEl; i++) {            // northern half, then mirror
      const el = (-90 + (i + 0.5) * 180 / nEl) * deg, ce = Math.cos(el), se = Math.sin(el);
      for (let j = 0; j < nAz; j++) {
        const az = (-180 + (j + 0.5) * 360 / nAz) * deg;
        const v = sample(ce * Math.cos(az), ce * Math.sin(az), se);
        out[i * nAz + j] = v;
        out[(nEl - 1 - i) * nAz + (j + (nAz >> 1)) % nAz] = v;
      }
    }
    return out;
  }

  function summarize(res) {
    const sorted = Float32Array.from(res).sort();
    let best = 0, worst = 0;
    for (let i = 1; i < res.length; i++) { if (res[i] < res[best]) best = i; if (res[i] > res[worst]) worst = i; }
    return { best: res[best], worst: res[worst], bestIdx: best, worstIdx: worst, median: sorted[sorted.length >> 1], sorted };
  }

  /** Fraction of viewing directions with a resolution at least as good (lower) as r. */
  function fractionBetterThan(sorted, r) {
    let lo = 0, hi = sorted.length;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (sorted[mid] < r) lo = mid + 1; else hi = mid; }
    return lo / sorted.length;
  }

  global.TFSC = {
    phiFromTheta, fibonacciHemisphere, detectLayout, buildBins, makeEvaluator, computeCurves,
    findCrossing, resolutions, buildLatLong, summarize, fractionBetterThan,
  };
})(typeof window !== 'undefined' ? window : globalThis);
