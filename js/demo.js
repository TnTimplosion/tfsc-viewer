/* Synthetic demo data (mirrors make_demo / make_demo_fsc in tools/tfsc_reference.py).
 *
 * The density is a rod with a ring and a few lumps, so its orientation is easy to recognise. The 3D FSC
 * mimics a severe preferred orientation along PREFERRED_AXIS: only a thin slab of Fourier space
 * perpendicular to that axis reaches high resolution, so looking down PREFERRED_AXIS gives the best tFSC
 * and looking perpendicular to it gives the worst.
 */
(function (global) {
  'use strict';

  const PREFERRED_AXIS = (() => { const v = [0.3, -0.2, 0.93], n = Math.hypot(...v); return v.map((x) => x / n); })();

  function mulberry32(seed) {
    return function () {
      seed |= 0; seed = (seed + 0x6D2B79F5) | 0;
      let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function makeMap(n) {
    const rnd = mulberry32(7), data = new Float32Array(n * n * n), c = (n - 1) / 2;
    const blobs = [];
    for (let i = 0; i < 15; i++) blobs.push([(-0.36 + 0.72 * i / 14) * n, 0, 0, 0.05 * n, 1.0]);
    for (let i = 0; i < 14; i++) {
      const a = 2 * Math.PI * i / 14;
      blobs.push([0.24 * n, 0.17 * n * Math.cos(a), 0.17 * n * Math.sin(a), 0.04 * n, 0.9]);
    }
    blobs.push([-0.30 * n, 0.12 * n, 0, 0.065 * n, 1.1], [-0.10 * n, -0.11 * n, 0.09 * n, 0.05 * n, 0.8], [0.02 * n, 0, -0.13 * n, 0.045 * n, 0.8]);
    for (const [bx, by, bz, s, amp] of blobs) {
      const r = Math.ceil(4 * s), inv = 1 / (2 * s * s);
      const x0 = Math.max(0, Math.floor(c + bx - r)), x1 = Math.min(n - 1, Math.ceil(c + bx + r));
      const y0 = Math.max(0, Math.floor(c + by - r)), y1 = Math.min(n - 1, Math.ceil(c + by + r));
      const z0 = Math.max(0, Math.floor(c + bz - r)), z1 = Math.min(n - 1, Math.ceil(c + bz + r));
      for (let z = z0; z <= z1; z++) for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) {
        const dx = x - c - bx, dy = y - c - by, dz = z - c - bz;
        data[(z * n + y) * n + x] += amp * Math.exp(-(dx * dx + dy * dy + dz * dz) * inv);
      }
    }
    let max = 0;
    for (let i = 0; i < data.length; i++) if (data[i] > max) max = data[i];
    for (let i = 0; i < data.length; i++) {
      const u1 = Math.max(rnd(), 1e-12), u2 = rnd();
      data[i] = data[i] / max + 0.02 * Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
    }
    return data;
  }

  function makeFsc(n, floor, slabDeg) {
    const data = new Float32Array(n * n * n), S = n >> 1, c = n >> 1, kHi = 0.72 * S, p = PREFERRED_AXIS;
    for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const kx = x - c, ky = y - c, kz = z - c, r = Math.sqrt(kx * kx + ky * ky + kz * kz);
      let v = 1;
      if (r > 0) {
        const s = Math.min(1, Math.abs((kx * p[0] + ky * p[1] + kz * p[2]) / r));
        const elev = Math.asin(s) * 180 / Math.PI;
        const kc = kHi * (floor + (1 - floor) * Math.exp(-(elev / slabDeg) * (elev / slabDeg)));
        v = 1 / (1 + Math.exp((r - kc) / 2.5));
      }
      data[(z * n + y) * n + x] = v;
    }
    return data;
  }

  function makeDemo(n, apix, opts) {
    n = n || 96; apix = apix || 1.2; opts = opts || {};
    const wrap = (name, data) => ({
      name, nx: n, ny: n, nz: n, mode: 2, data, apix, apixValid: true, apixXYZ: [apix, apix, apix],
      origin: [0, 0, 0], axisOrder: [1, 2, 3], stats: MRC.statistics(data),
    });
    return { map: wrap('demo_map (synthetic)', makeMap(n)), fsc: wrap('demo_3dfsc (synthetic)', makeFsc(n, opts.floor === undefined ? 0.35 : opts.floor, opts.slab || 15)) };
  }

  global.Demo = { make: makeDemo, PREFERRED_AXIS };
})(window);
