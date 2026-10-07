/* MRC / CCP4 map reader.
 *
 * Supports modes 0 (int8), 1 (int16), 2 (float32), 6 (uint16) and 12 (float16), either byte order,
 * extended headers, and non-standard axis order. Always returns the volume as a Float32Array with
 * x varying fastest, i.e. data[(z * ny + y) * nx + x].
 */
(function (global) {
  'use strict';

  const MODE_INFO = { 0: 1, 1: 2, 2: 4, 6: 2, 12: 2 };

  function halfToFloat(h) {
    const s = (h & 0x8000) ? -1 : 1, e = (h >> 10) & 0x1f, f = h & 0x3ff;
    if (e === 0) return s * Math.pow(2, -14) * (f / 1024);
    if (e === 31) return f ? NaN : s * Infinity;
    return s * Math.pow(2, e - 15) * (1 + f / 1024);
  }

  function readRaw(buffer, offset, n, mode, le) {
    if (mode === 2 && le && offset % 4 === 0) return new Float32Array(buffer, offset, n); // zero copy
    const dv = new DataView(buffer, offset);
    const out = new Float32Array(n);
    switch (mode) {
      case 0: for (let i = 0; i < n; i++) out[i] = dv.getInt8(i); break;
      case 1: for (let i = 0; i < n; i++) out[i] = dv.getInt16(2 * i, le); break;
      case 2: for (let i = 0; i < n; i++) out[i] = dv.getFloat32(4 * i, le); break;
      case 6: for (let i = 0; i < n; i++) out[i] = dv.getUint16(2 * i, le); break;
      case 12: for (let i = 0; i < n; i++) out[i] = halfToFloat(dv.getUint16(2 * i, le)); break;
    }
    return out;
  }

  /** Reorder file-order data (fastest axis = mapc, then mapr, then maps) to x-fastest. */
  function toXYZ(raw, dimsFile, mapc, mapr, maps) {
    const ax = [mapc - 1, mapr - 1, maps - 1];
    const dims = [0, 0, 0];
    for (let i = 0; i < 3; i++) dims[ax[i]] = dimsFile[i];
    const out = new Float32Array(raw.length);
    const strideOut = [1, dims[0], dims[0] * dims[1]];
    const [n1, n2, n3] = dimsFile;
    const s1 = strideOut[ax[0]], s2 = strideOut[ax[1]], s3 = strideOut[ax[2]];
    let i = 0;
    for (let c = 0; c < n3; c++) for (let b = 0; b < n2; b++) {
      const base = c * s3 + b * s2;
      for (let a = 0; a < n1; a++, i++) out[base + a * s1] = raw[i];
    }
    return { data: out, dims };
  }

  function statistics(data) {
    let min = Infinity, max = -Infinity, sum = 0, sum2 = 0, n = 0, nan = 0;
    for (let i = 0; i < data.length; i++) {
      const v = data[i];
      if (v !== v) { nan++; continue; }
      if (v < min) min = v;
      if (v > max) max = v;
      sum += v; sum2 += v * v; n++;
    }
    const mean = n ? sum / n : 0;
    return { min, max, mean, std: Math.sqrt(Math.max(0, (n ? sum2 / n : 0) - mean * mean)), nan };
  }

  function parseMRC(buffer, name) {
    if (buffer.byteLength < 1024) throw new Error('"' + name + '" is too small to be an MRC map.');
    const dv = new DataView(buffer);

    let le = true;
    const m0 = dv.getUint8(212), m1 = dv.getUint8(213);
    if (m0 === 0x11 && m1 === 0x11) le = false;
    else if (m0 !== 0x44) le = MODE_INFO[dv.getInt32(12, true)] !== undefined || dv.getInt32(12, true) === 3 || dv.getInt32(12, true) === 4;

    const i32 = (o) => dv.getInt32(o, le), f32 = (o) => dv.getFloat32(o, le);
    const nx = i32(0), ny = i32(4), nz = i32(8), mode = i32(12);
    if (!(nx > 0 && ny > 0 && nz > 0 && nx < 16384 && ny < 16384 && nz < 16384)) {
      throw new Error('"' + name + '" does not look like an MRC map (invalid header). Expected a .mrc volume such as the map or 3D FSC from cryoSPARC.');
    }
    if (MODE_INFO[mode] === undefined) {
      throw new Error('"' + name + '": MRC mode ' + mode + ' is not supported (need 0, 1, 2, 6 or 12; complex volumes cannot be used).');
    }

    const mx = i32(28) || nx, my = i32(32) || ny, mz = i32(36) || nz;
    const cell = [f32(40), f32(44), f32(48)];
    let mapc = i32(64), mapr = i32(68), maps = i32(72);
    if ([mapc, mapr, maps].slice().sort().join() !== '1,2,3') { mapc = 1; mapr = 2; maps = 3; }
    const nsymbt = Math.max(0, i32(92));

    const n = nx * ny * nz, offset = 1024 + nsymbt;
    if (buffer.byteLength < offset + n * MODE_INFO[mode]) {
      throw new Error('"' + name + '" is truncated: expected ' + (offset + n * MODE_INFO[mode]) + ' bytes, found ' + buffer.byteLength + '.');
    }

    let data = readRaw(buffer, offset, n, mode, le);
    let dims = [nx, ny, nz];
    if (mapc !== 1 || mapr !== 2 || maps !== 3) {
      const r = toXYZ(data, [nx, ny, nz], mapc, mapr, maps);
      data = r.data; dims = r.dims;
    }

    const apixRaw = cell[0] > 0 && isFinite(cell[0]) ? cell[0] / mx : NaN;
    const apixValid = isFinite(apixRaw) && apixRaw > 0;
    return {
      name, nx: dims[0], ny: dims[1], nz: dims[2], mode, data,
      apix: apixValid ? apixRaw : 1, apixValid,
      apixXYZ: [cell[0] / mx, cell[1] / my, cell[2] / mz],
      origin: [f32(196), f32(200), f32(204)],
      axisOrder: [mapc, mapr, maps],
      stats: statistics(data),
    };
  }

  global.MRC = { parse: parseMRC, statistics };
})(typeof window !== 'undefined' ? window : globalThis);
