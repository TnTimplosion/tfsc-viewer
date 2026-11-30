/* 2D projection of the density map along a viewing direction, for use as a particle-picking template.
 *
 * Geometry (map frame, same view as on screen): unit vectors r (screen right), u (screen up) and c (towards
 * the camera), with r x u = c. Output pixel (i = column, j = row) of the unfiltered N x N image is the line
 * integral
 *
 *     image[j][i] = sum over t of density( o + (i - N/2) r + (j - N/2) u + t c ),     t in 1-voxel steps
 *
 * where o is voxel (nx>>1, ny>>1, nz>>1), the usual cryo-EM box centre. Looking straight down z (r = x,
 * u = y) this is exactly image[y][x] = sum_z map[z][y][x]: the standard projection, with no mirroring.
 * Row 0 is the BOTTOM of the on-screen view. The projection is always parallel, as in a microscope.
 */
(function (global) {
  'use strict';

  const MASK_GRID = 256;      // the contour mask is smooth, so bigger maps build it on a coarser grid
  const SOFT_EDGE_A = 6;      // width of the contour mask's soft edge, in Angstrom
  const LOWPASS_EDGE = 3;     // width of the low-pass filter's soft edge, in Fourier pixels
  const FAR = 1e12;

  const yieldToUI = () => new Promise((r) => setTimeout(r, 0));

  /** Report progress / honour cancellation, giving the UI a turn at most every 50 ms. */
  function pacer(opts) {
    let last = performance.now();
    return async (frac) => {
      if (performance.now() - last < 50) return true;
      if (opts.onProgress) opts.onProgress(frac);
      await yieldToUI();
      last = performance.now();
      return !(opts.cancelled && opts.cancelled());
    };
  }

  /** Side of the unfiltered projection: the longest map side, rounded up to even (the picker needs even boxes). */
  const nativeBox = (nx, ny, nz) => { const n = Math.max(nx, ny, nz); return n + (n & 1); };

  /** Template box actually used for a requested size: even, at least 16, never larger than the map's own box. */
  function chooseBox(native, requested) {
    if (!(requested > 0)) return native;
    const n = Math.ceil(requested);
    return Math.min(native, Math.max(16, n + (n & 1)));
  }

  /** Soft ellipsoid inscribed in the box (a sphere for cubic maps). Without it the corners of a rotated box would show. */
  function envelope(nx, ny, nz) {
    const rad = [nx, ny, nz].map((n) => (n >> 1) - 1);
    const rmin = Math.min(...rad), edge = Math.min(rmin, Math.max(3, Math.round(0.04 * Math.min(nx, ny, nz))));
    return { o: [nx >> 1, ny >> 1, nz >> 1], rad, inner: 1 - edge / rmin };
  }

  /** Solvent level: median of the voxels outside the inscribed ellipsoid (the box corners). */
  function background(vol, nx, ny, nz) {
    const { o, rad } = envelope(nx, ny, nz), step = Math.max(1, Math.floor(Math.max(nx, ny, nz) / 64)), vals = [];      // subsampled: ample for a median
    for (let z = 0; z < nz; z += step) for (let y = 0; y < ny; y += step) for (let x = 0; x < nx; x += step) {
      const a = (x - o[0]) / rad[0], b = (y - o[1]) / rad[1], c = (z - o[2]) / rad[2];
      if (a * a + b * b + c * c <= 1) continue;
      const v = vol[(z * ny + y) * nx + x];
      if (v === v) vals.push(v);
    }
    if (vals.length < 50) return 0;
    const s = Float64Array.from(vals).sort();
    return s[s.length >> 1];
  }

  /** One line of the exact squared Euclidean distance transform (Felzenszwalb & Huttenlocher). */
  function dt1d(f, n, d, v, z) {
    let k = 0;
    v[0] = 0; z[0] = -Infinity; z[1] = Infinity;
    for (let q = 1; q < n; q++) {
      let s = (f[q] + q * q - f[v[k]] - v[k] * v[k]) / (2 * q - 2 * v[k]);
      while (s <= z[k]) { k--; s = (f[q] + q * q - f[v[k]] - v[k] * v[k]) / (2 * q - 2 * v[k]); }
      k++; v[k] = q; z[k] = s; z[k + 1] = Infinity;
    }
    k = 0;
    for (let q = 0; q < n; q++) {
      while (z[k + 1] < q) k++;
      const dx = q - v[k];
      d[q] = dx * dx + f[v[k]];
    }
  }

  /**
   * Soft mask around everything the contour encloses: 1 out to `margin` voxels from it, then a cosine
   * fall-off over `soft` voxels. Returns weights (0..255) on a grid binned by `bin`, or null if cancelled.
   */
  async function contourMask(vol, nx, ny, nz, opts) {
    const { level, sign, margin, soft } = opts;
    const bin = Math.max(1, Math.ceil(Math.max(nx, ny, nz) / MASK_GRID));
    const gx = Math.ceil(nx / bin), gy = Math.ceil(ny / bin), gz = Math.ceil(nz / bin);
    const dist = new Float32Array(gx * gy * gz).fill(FAR);
    const { o, rad } = envelope(nx, ny, nz), pace = pacer(opts);
    let seeds = 0;
    for (let z = 0; z < nz; z++) {
      const cz = ((z - o[2]) / rad[2]) ** 2;
      for (let y = 0; y < ny; y++) {
        const cyz = cz + ((y - o[1]) / rad[1]) ** 2;
        for (let x = 0; x < nx; x++) {
          if (!(sign * (vol[(z * ny + y) * nx + x] - level) >= 0)) continue;
          if (cyz + ((x - o[0]) / rad[0]) ** 2 > 1) continue;                  // specks in the box corners do not count
          const k = (((z / bin) | 0) * gy + ((y / bin) | 0)) * gx + ((x / bin) | 0);
          if (dist[k] !== 0) { dist[k] = 0; seeds++; }
        }
      }
      if (!(await pace(0.3 * (z + 1) / nz))) return null;
    }
    if (!seeds) throw new Error('No density passes the contour level. Move the threshold, or set "Density to project" to Whole map.');

    const longest = Math.max(gx, gy, gz);
    const f = new Float64Array(longest), d = new Float64Array(longest), v = new Int32Array(longest), zz = new Float64Array(longest + 1);
    const passes = [                                          // [line length, stride, lines: (n1, stride1), (n2, stride2)]
      [gx, 1, gy, gx, gz, gx * gy], [gy, gx, gx, 1, gz, gx * gy], [gz, gx * gy, gx, 1, gy, gx]];
    for (let p = 0; p < 3; p++) {
      const [n, stride, n1, s1, n2, s2] = passes[p];
      for (let b = 0; b < n2; b++) {
        for (let a = 0; a < n1; a++) {
          const base = a * s1 + b * s2;
          for (let q = 0; q < n; q++) f[q] = dist[base + q * stride];
          dt1d(f, n, d, v, zz);
          for (let q = 0; q < n; q++) dist[base + q * stride] = d[q];
        }
        if (!(await pace(0.3 + 0.7 * (p + (b + 1) / n2) / 3))) return null;
      }
    }

    const w = new Uint8Array(dist.length);
    for (let k = 0; k < dist.length; k++) {
      const r = Math.sqrt(dist[k]) * bin;
      w[k] = r <= margin ? 255 : r < margin + soft ? Math.round(127.5 * (1 + Math.cos(Math.PI * (r - margin) / soft))) : 0;
    }
    return { w, gx, gy, gz, bin, seeds };
  }

  /** Trilinear lookup of the (possibly binned) mask at map voxel coordinates, 0..1. */
  function maskAt(m, x, y, z) {
    const off = (m.bin - 1) / 2;
    let a = (x - off) / m.bin, b = (y - off) / m.bin, c = (z - off) / m.bin;
    a = a < 0 ? 0 : a > m.gx - 1 ? m.gx - 1 : a;
    b = b < 0 ? 0 : b > m.gy - 1 ? m.gy - 1 : b;
    c = c < 0 ? 0 : c > m.gz - 1 ? m.gz - 1 : c;
    let i = a | 0, j = b | 0, k = c | 0;
    if (i > m.gx - 2) i = m.gx - 2;
    if (j > m.gy - 2) j = m.gy - 2;
    if (k > m.gz - 2) k = m.gz - 2;
    const fx = a - i, fy = b - j, fz = c - k, w = m.w, row = m.gx, slab = m.gx * m.gy, p = k * slab + j * row + i;
    const c00 = w[p] + (w[p + 1] - w[p]) * fx, c10 = w[p + row] + (w[p + row + 1] - w[p + row]) * fx;
    const c01 = w[p + slab] + (w[p + slab + 1] - w[p + slab]) * fx, c11 = w[p + slab + row] + (w[p + slab + row + 1] - w[p + slab + row]) * fx;
    const c0 = c00 + (c10 - c00) * fy, c1 = c01 + (c11 - c01) * fy;
    return (c0 + (c1 - c0) * fz) / 255;
  }

  /** Line integrals through (density - background) x envelope x mask. basis = {r, u, c}. */
  async function project(vol, nx, ny, nz, basis, opts) {
    opts = opts || {};
    const { r, u, c } = basis, bg = opts.background || 0, mask = opts.mask || null;
    const env = envelope(nx, ny, nz), [ox, oy, oz] = env.o, [Rx, Ry, Rz] = env.rad, rIn = env.inner, rIn2 = rIn * rIn;
    const N = nativeBox(nx, ny, nz), half = N / 2, out = new Float32Array(N * N), slab = nx * ny, pace = pacer(opts);
    const ex = c[0] / Rx, ey = c[1] / Ry, ez = c[2] / Rz, A = ex * ex + ey * ey + ez * ez;
    for (let j = 0; j < N; j++) {
      const b = j - half;
      for (let i = 0; i < N; i++) {
        const a = i - half;
        const px = a * r[0] + b * u[0], py = a * r[1] + b * u[1], pz = a * r[2] + b * u[2];
        const qx = px / Rx, qy = py / Ry, qz = pz / Rz;
        const B = qx * ex + qy * ey + qz * ez, C = qx * qx + qy * qy + qz * qz - 1, disc = B * B - A * C;
        if (disc <= 0) continue;                                              // the ray misses the envelope
        const sq = Math.sqrt(disc), last = Math.floor((-B + sq) / A);
        let sum = 0;
        for (let t = Math.ceil((-B - sq) / A); t <= last; t++) {
          const rho2 = (A * t + 2 * B) * t + C + 1;
          let weight = 1;
          if (rho2 > rIn2) {
            const s = (Math.sqrt(rho2) - rIn) / (1 - rIn);
            if (s >= 1) continue;
            weight = 0.5 * (1 + Math.cos(Math.PI * s));
          }
          const x = ox + px + t * c[0], y = oy + py + t * c[1], z = oz + pz + t * c[2];
          if (mask) { weight *= maskAt(mask, x, y, z); if (weight <= 0) continue; }
          let x0 = x | 0, y0 = y | 0, z0 = z | 0;
          if (x0 > nx - 2) x0 = nx - 2;
          if (y0 > ny - 2) y0 = ny - 2;
          if (z0 > nz - 2) z0 = nz - 2;
          const fx = x - x0, fy = y - y0, fz = z - z0, p = z0 * slab + y0 * nx + x0;
          const v00 = vol[p] + (vol[p + 1] - vol[p]) * fx, v10 = vol[p + nx] + (vol[p + nx + 1] - vol[p + nx]) * fx;
          const v01 = vol[p + slab] + (vol[p + slab + 1] - vol[p + slab]) * fx;
          const v11 = vol[p + slab + nx] + (vol[p + slab + nx + 1] - vol[p + slab + nx]) * fx;
          const v0 = v00 + (v10 - v00) * fy, v1 = v01 + (v11 - v01) * fy, val = v0 + (v1 - v0) * fz;
          if (val === val) sum += (val - bg) * weight;                        // NaN voxels count as solvent
        }
        out[j * N + i] = sum;
      }
      if (!(await pace((j + 1) / N))) return null;
    }
    return out;
  }

  /**
   * Radial low-pass and/or Fourier cropping of an N x N image to M x M (M <= N) covering the same field of
   * view, so pixel values and the centre pixel are preserved. fc is the filter's half-amplitude radius in
   * Fourier pixels (0 = no filter). A direct separable DFT: any box size works, and only the frequencies that
   * survive are computed.
   */
  async function filterAndResample(img, N, M, fc, opts) {
    opts = opts || {};
    const lowpass = fc > 0 && isFinite(fc);
    if (M === N && !lowpass) return Float32Array.from(img);
    const edge = lowpass ? Math.min(LOWPASS_EDGE, fc) : 0;
    let kmax = (M - 1) >> 1;                                   // leaves out the unpaired Nyquist frequency
    if (lowpass) kmax = Math.min(kmax, Math.ceil(fc + edge / 2));
    const nh = kmax + 1, nk = 2 * kmax + 1, pace = pacer(opts);
    const table = (n, fn) => { const t = new Float64Array(n); for (let i = 0; i < n; i++) t[i] = fn(2 * Math.PI * i / n); return t; };
    const cosN = table(N, Math.cos), sinN = table(N, Math.sin), cosM = table(M, Math.cos), sinM = table(M, Math.sin);
    const mod = (a, n) => ((a % n) + n) % n;

    const aRe = new Float64Array(N * nh), aIm = new Float64Array(N * nh);            // rows -> kx
    for (let y = 0; y < N; y++) {
      for (let kx = 0; kx < nh; kx++) {
        let re = 0, im = 0, t = 0;
        for (let x = 0; x < N; x++) {
          const v = img[y * N + x];
          re += v * cosN[t]; im -= v * sinN[t];
          t += kx; if (t >= N) t -= N;
        }
        aRe[y * nh + kx] = re; aIm[y * nh + kx] = im;
      }
      if (!(await pace(0.25 * (y + 1) / N))) return null;
    }

    const gRe = new Float64Array(nk * nh), gIm = new Float64Array(nk * nh);          // columns -> ky, then filter
    for (let q = 0; q < nk; q++) {
      const ky = q - kmax, step = mod(ky, N);
      for (let kx = 0; kx < nh; kx++) {
        let gain = 1;
        if (lowpass) {
          const s = (Math.hypot(kx, ky) - (fc - edge / 2)) / edge;
          gain = s <= 0 ? 1 : s >= 1 ? 0 : 0.5 * (1 + Math.cos(Math.PI * s));
          if (gain === 0) continue;
        }
        let re = 0, im = 0, t = 0;
        for (let y = 0; y < N; y++) {
          const p = y * nh + kx;
          re += aRe[p] * cosN[t] + aIm[p] * sinN[t]; im += aIm[p] * cosN[t] - aRe[p] * sinN[t];
          t += step; if (t >= N) t -= N;
        }
        gRe[q * nh + kx] = gain * re; gIm[q * nh + kx] = gain * im;
      }
      if (!(await pace(0.25 + 0.25 * (q + 1) / nk))) return null;
    }

    const hRe = new Float64Array(M * nh), hIm = new Float64Array(M * nh);            // inverse along y
    for (let my = 0; my < M; my++) {
      for (let q = 0; q < nk; q++) {
        const t = mod((q - kmax) * my, M), co = cosM[t], si = sinM[t];
        for (let kx = 0; kx < nh; kx++) {
          const re = gRe[q * nh + kx], im = gIm[q * nh + kx];
          hRe[my * nh + kx] += re * co - im * si; hIm[my * nh + kx] += re * si + im * co;
        }
      }
      if (!(await pace(0.5 + 0.25 * (my + 1) / M))) return null;
    }

    const out = new Float32Array(M * M), norm = 1 / (N * N);                          // inverse along x (real output)
    for (let my = 0; my < M; my++) {
      for (let mx = 0; mx < M; mx++) {
        let sum = hRe[my * nh], t = 0;
        for (let kx = 1; kx < nh; kx++) {
          t += mx; if (t >= M) t -= M;
          sum += 2 * (hRe[my * nh + kx] * cosM[t] - hIm[my * nh + kx] * sinM[t]);
        }
        out[my * M + mx] = sum * norm;
      }
      if (!(await pace(0.75 + 0.25 * (my + 1) / M))) return null;
    }
    return out;
  }

  /** Right / up / towards-camera unit vectors in the map frame, from the viewer's row-major model-to-view matrix. */
  const basisFromView = (R) => ({ r: [R[0], R[1], R[2]], u: [R[3], R[4], R[5]], c: [R[6], R[7], R[8]] });

  /**
   * The whole template pipeline. map = {data, nx, ny, nz}; R = view matrix.
   * o: { apix (map, A/voxel), density 'contour'|'all', level, sign (+1 surface encloses high values),
   *      marginA, lowpassA (0 = off), box (0 = map box), invert, cache {}, onProgress(label, frac), cancelled() }
   * The density the contour encloses comes out bright unless `invert` is set.
   * Returns {data, size, apix, mapBox, background, maskBin} or null if cancelled.
   */
  async function makeTemplate(map, R, o) {
    const { data: vol, nx, ny, nz } = map;
    if (Math.min(nx, ny, nz) < 8) throw new Error('The map is too small to project.');
    if (!(o.apix > 0)) throw new Error('The map pixel size must be a positive number.');
    const cache = o.cache || {}, sign = o.sign < 0 ? -1 : 1;
    const hooks = (label) => ({ cancelled: o.cancelled, onProgress: o.onProgress ? (f) => o.onProgress(label, f) : null });
    if (cache.volume !== vol) { cache.volume = vol; cache.background = background(vol, nx, ny, nz); cache.maskKey = null; cache.mask = null; }

    let mask = null;
    if (o.density === 'contour') {
      const margin = Math.max(0, o.marginA || 0) / o.apix, soft = Math.max(3, SOFT_EDGE_A / o.apix);
      const key = [o.level, sign, margin, soft].join();
      if (cache.maskKey !== key) {                              // the mask does not depend on the view, so reuse it
        const built = await contourMask(vol, nx, ny, nz, Object.assign({ level: o.level, sign, margin, soft }, hooks('Building the contour mask')));
        if (!built) return null;
        cache.mask = built; cache.maskKey = key;
      }
      mask = cache.mask;
    }

    const native = nativeBox(nx, ny, nz);
    const image = await project(vol, nx, ny, nz, basisFromView(R), Object.assign({ background: cache.background, mask }, hooks('Projecting')));
    if (!image) return null;
    const size = chooseBox(native, o.box);
    const fc = o.lowpassA > 0 ? native * o.apix / o.lowpassA : 0;
    const data = await filterAndResample(image, native, size, fc, hooks('Filtering'));
    if (!data) return null;
    if (sign * (o.invert ? -1 : 1) < 0) for (let i = 0; i < data.length; i++) data[i] = -data[i];
    return { data, size, apix: o.apix * native / size, mapBox: native, background: cache.background, maskBin: mask ? mask.bin : 0 };
  }

  global.Projection = { make: makeTemplate, project, filterAndResample, contourMask, maskAt, background, envelope, nativeBox, chooseBox, basisFromView };
})(typeof window !== 'undefined' ? window : globalThis);
