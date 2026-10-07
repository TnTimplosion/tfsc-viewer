/* WebGL2 isosurface renderer.
 *
 * The density map lives in a 3D texture and every pixel marches a ray through it on the GPU, so the
 * threshold is just a uniform and rotating / re-contouring is real-time at any box size. An optional
 * translucent "orientation sphere" around the map is coloured by tFSC resolution: the point of the
 * sphere in direction u shows the tFSC of views along u.
 *
 * Conventions: model space is in voxel units centred on the box; R (row-major 3x3) rotates model to
 * view space; the camera sits on the +z side of the view and looks down -z.
 */
(function (global) {
  'use strict';

  const MAX_STEPS = 2048;

  const VERT = `#version 300 es
void main() {
  vec2 p = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
  gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
}`;

  const FRAG = `#version 300 es
precision highp float;
precision highp int;
precision highp sampler3D;
precision highp sampler2D;

uniform sampler3D uVol;
uniform sampler2D uShell;
uniform vec3  uHalf;        // half box size, model units
uniform vec3  uTexel;       // one texel in normalised texture coordinates
uniform mat3  uRotT;        // view -> model
uniform vec2  uViewport;
uniform float uInvZoom;     // model units per pixel at the centre plane
uniform vec2  uPan;
uniform float uDist;
uniform float uPersp;
uniform float uLevel;       // scaled like the texture
uniform float uSign;        // +1 surface encloses high density, -1 encloses low
uniform float uStep;
uniform int   uMaxSteps;
uniform vec3  uSurf;
uniform vec3  uBg;
uniform int   uShellMode;   // 0 off, 1 back half, 2 both halves
uniform float uShellAlpha;
uniform float uShellRadius;
uniform float uHasVol;

out vec4 fragColor;
const float PI = 3.14159265359;

float vol(vec3 p) { return textureLod(uVol, (p + uHalf) / (2.0 * uHalf), 0.0).r; }
float inside(vec3 p) { return uSign * (vol(p) - uLevel); }

vec3 shellColor(vec3 p) {
  vec3 d = normalize(p);
  vec2 uv = vec2(atan(d.y, d.x) / (2.0 * PI) + 0.5, asin(clamp(d.z, -1.0, 1.0)) / PI + 0.5);
  return textureLod(uShell, uv, 0.0).rgb;
}

vec3 shade(vec3 pm, vec3 dm, float depth) {
  vec3 tc = (pm + uHalf) / (2.0 * uHalf);
  vec3 g = vec3(
    textureLod(uVol, tc + vec3(uTexel.x, 0.0, 0.0), 0.0).r - textureLod(uVol, tc - vec3(uTexel.x, 0.0, 0.0), 0.0).r,
    textureLod(uVol, tc + vec3(0.0, uTexel.y, 0.0), 0.0).r - textureLod(uVol, tc - vec3(0.0, uTexel.y, 0.0), 0.0).r,
    textureLod(uVol, tc + vec3(0.0, 0.0, uTexel.z), 0.0).r - textureLod(uVol, tc - vec3(0.0, 0.0, uTexel.z), 0.0).r);
  vec3 nm = -g * uSign;                       // outward normal
  float gl = length(nm);
  nm = gl > 1e-12 ? nm / gl : -dm;
  vec3 n = nm * uRotT;                        // model -> view
  vec3 V = vec3(0.0, 0.0, 1.0);
  vec3 L1 = normalize(vec3(-0.45, 0.6, 0.75)), L2 = normalize(vec3(0.6, -0.3, 0.5));
  float d1 = max(dot(n, L1), 0.0), d2 = 0.35 * max(dot(n, L2), 0.0);
  float sp = pow(max(dot(n, normalize(L1 + V)), 0.0), 48.0);
  float rim = pow(1.0 - max(dot(n, V), 0.0), 3.0);
  vec3 c = uSurf * (0.20 + 0.74 * d1 + d2) + vec3(0.14) * sp + uSurf * 0.10 * rim;
  return c * mix(1.0, 0.72, depth);           // gentle depth cue
}

void main() {
  vec2 q = (gl_FragCoord.xy - 0.5 * uViewport) * uInvZoom - uPan;
  vec3 o, d;
  if (uPersp > 0.5) { o = vec3(0.0, 0.0, uDist); d = normalize(vec3(q, -uDist)); }
  else              { o = vec3(q, uDist);        d = vec3(0.0, 0.0, -1.0); }
  vec3 om = uRotT * o, dm = uRotT * d;

  vec3 col = uBg;

  // orientation sphere, far side
  float b = dot(om, dm), c = dot(om, om) - uShellRadius * uShellRadius, disc = b * b - c;
  bool sh = uShellMode > 0 && disc > 0.0;
  float tNear = 0.0, tFar = 0.0;
  if (sh) {
    float sq = sqrt(disc); tNear = -b - sq; tFar = -b + sq;
    col = mix(col, shellColor(om + tFar * dm), uShellAlpha);
  }

  if (uHasVol > 0.5) {
    vec3 dd = vec3(abs(dm.x) < 1e-6 ? 1e-6 : dm.x, abs(dm.y) < 1e-6 ? 1e-6 : dm.y, abs(dm.z) < 1e-6 ? 1e-6 : dm.z);
    vec3 t0 = (-uHalf - om) / dd, t1 = (uHalf - om) / dd;
    vec3 tmin = min(t0, t1), tmax = max(t0, t1);
    float tn = max(max(tmin.x, tmin.y), tmin.z), tf = min(min(tmax.x, tmax.y), tmax.z);
    if (tf > max(tn, 0.0)) {
      tn = max(tn, 0.0);
      float prevT = tn, prevV = inside(om + dm * tn), tHit = tn;
      bool hit = prevV >= 0.0;
      if (!hit) {
        for (int i = 0; i < ${MAX_STEPS}; i++) {
          if (i >= uMaxSteps) break;
          float t = min(prevT + uStep, tf);
          float v = inside(om + dm * t);
          if (v >= 0.0) {
            float a = prevT, bb = t, va = prevV, vb = v;
            for (int k = 0; k < 5; k++) {
              float tm = 0.5 * (a + bb), vm = inside(om + dm * tm);
              if (vm >= 0.0) { bb = tm; vb = vm; } else { a = tm; va = vm; }
            }
            tHit = mix(a, bb, clamp(-va / max(vb - va, 1e-9), 0.0, 1.0));
            hit = true;
            break;
          }
          prevV = v; prevT = t;
          if (t >= tf) break;
        }
      }
      if (hit) col = shade(om + dm * tHit, dm, clamp((tHit - tn) / max(tf - tn, 1e-3), 0.0, 1.0));
    }
  }

  // orientation sphere, near side
  if (sh && uShellMode == 2) col = mix(col, shellColor(om + tNear * dm), uShellAlpha * 0.6);

  fragColor = vec4(col, 1.0);
}`;

  function compile(gl, type, src) {
    const s = gl.createShader(type);
    gl.shaderSource(s, src); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error('Shader error: ' + gl.getShaderInfoLog(s));
    return s;
  }

  /** Human-readable name of the GPU the context really runs on, e.g. "NVIDIA GeForce RTX 3060". */
  function describeGpu(gl) {
    const ext = gl.getExtension('WEBGL_debug_renderer_info');
    const raw = String(ext ? gl.getParameter(ext.UNMASKED_RENDERER_WEBGL) : gl.getParameter(gl.RENDERER));
    if (!raw.startsWith('ANGLE (')) return raw;
    const parts = raw.slice(7).split(', ');                       // ANGLE (vendor, device (0xID) Direct3D11 ..., backend)
    return (parts[1] || parts[0]).replace(/\s*\(0x[0-9A-Fa-f]+\)/, '').replace(/\s*(Direct3D|OpenGL|Vulkan|Metal).*$/, '').replace(/\)$/, '').trim();
  }

  class Renderer {
    /** opts.powerPreference: 'default' | 'high-performance' (dedicated GPU) | 'low-power' (integrated GPU). A hint the browser may ignore. */
    constructor(canvas, opts) {
      const powerPreference = (opts && opts.powerPreference) || 'default';
      const gl = canvas.getContext('webgl2', { antialias: false, alpha: false, preserveDrawingBuffer: true, powerPreference });
      if (!gl) throw new Error('WebGL2 is not available in this browser.');
      this.gl = gl; this.canvas = canvas; this.powerPreference = powerPreference;
      this.gpuName = describeGpu(gl);
      const prog = gl.createProgram();
      gl.attachShader(prog, compile(gl, gl.VERTEX_SHADER, VERT));
      gl.attachShader(prog, compile(gl, gl.FRAGMENT_SHADER, FRAG));
      gl.linkProgram(prog);
      if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw new Error('Program link error: ' + gl.getProgramInfoLog(prog));
      this.prog = prog;
      this.u = {};
      for (const n of ['uVol', 'uShell', 'uHalf', 'uTexel', 'uRotT', 'uViewport', 'uInvZoom', 'uPan', 'uDist', 'uPersp', 'uLevel',
        'uSign', 'uStep', 'uMaxSteps', 'uSurf', 'uBg', 'uShellMode', 'uShellAlpha', 'uShellRadius', 'uHasVol']) {
        this.u[n] = gl.getUniformLocation(prog, n);
      }
      this.vao = gl.createVertexArray();
      this.volTex = null; this.shellTex = null;
      this.dims = [1, 1, 1]; this.texScale = 1; this.voxelsPerTexel = 1; this.hasVol = false;

      // 1x1 placeholder so the sampler is always complete
      this.shellTex = gl.createTexture();
      gl.bindTexture(gl.TEXTURE_2D, this.shellTex);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array([0, 0, 0, 255]));
      this.volTex = gl.createTexture();
      gl.bindTexture(gl.TEXTURE_3D, this.volTex);
      gl.texImage3D(gl.TEXTURE_3D, 0, gl.R16F, 1, 1, 1, 0, gl.RED, gl.FLOAT, new Float32Array(1));
      this.maxTex3D = gl.getParameter(gl.MAX_3D_TEXTURE_SIZE);
    }

    /** Upload a density map (x fastest). Maps larger than 400 voxels are averaged 2x2x2 to keep the ray march fast. */
    setVolume(data, nx, ny, nz, stats) {
      const gl = this.gl;
      const maxAbs = Math.max(Math.abs(stats.min), Math.abs(stats.max), 1e-30);
      const scale = 1 / maxAbs;
      let tex = data, tx = nx, ty = ny, tz = nz, f = 1;
      if (Math.max(nx, ny, nz) > 400) {
        f = 2; tx = nx >> 1; ty = ny >> 1; tz = nz >> 1;
        tex = new Float32Array(tx * ty * tz);
        for (let z = 0; z < tz; z++) for (let y = 0; y < ty; y++) for (let x = 0; x < tx; x++) {
          let s = 0;
          for (let dz = 0; dz < 2; dz++) for (let dy = 0; dy < 2; dy++) for (let dx = 0; dx < 2; dx++) {
            s += data[((2 * z + dz) * ny + 2 * y + dy) * nx + 2 * x + dx];
          }
          tex[(z * ty + y) * tx + x] = s * 0.125 * scale;
        }
      } else {
        tex = new Float32Array(data.length);
        for (let i = 0; i < data.length; i++) tex[i] = data[i] * scale;
      }
      if (Math.max(tx, ty, tz) > this.maxTex3D) throw new Error('Map is larger than this GPU supports (' + this.maxTex3D + ' voxels).');
      gl.bindTexture(gl.TEXTURE_3D, this.volTex);
      gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
      gl.texImage3D(gl.TEXTURE_3D, 0, gl.R16F, tx, ty, tz, 0, gl.RED, gl.FLOAT, tex);
      for (const [p, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR],
        [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_R, gl.CLAMP_TO_EDGE]]) {
        gl.texParameteri(gl.TEXTURE_3D, p, v);
      }
      this.dims = [nx, ny, nz]; this.texDims = [tx, ty, tz];
      this.texScale = scale; this.voxelsPerTexel = f; this.hasVol = true; this.downsampled = f > 1;
      this.boundRadius = 0.5 * Math.hypot(nx, ny, nz);
    }

    /** RGBA8 equirectangular colour map: u = azimuth (-180..180), v = elevation (-90..90). */
    setShell(rgba, w, h) {
      const gl = this.gl;
      gl.bindTexture(gl.TEXTURE_2D, this.shellTex);
      gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, w, h, 0, gl.RGBA, gl.UNSIGNED_BYTE, rgba);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.REPEAT);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    }

    /**
     * p: { R (row-major 3x3), zoom (css px per model unit), pan [x,y] (model units), persp, level, invert, step (x texel),
     *      surf [r,g,b] 0..1, bg [r,g,b], shellMode, shellAlpha, scale (render scale 0..1) }
     */
    draw(p) {
      const gl = this.gl, cv = this.canvas, dpr = window.devicePixelRatio || 1, rs = p.scale || 1;
      const w = Math.max(1, Math.round(cv.clientWidth * dpr * rs)), h = Math.max(1, Math.round(cv.clientHeight * dpr * rs));
      if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
      gl.viewport(0, 0, w, h);
      gl.useProgram(this.prog);
      gl.bindVertexArray(this.vao);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_3D, this.volTex);
      gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.shellTex);
      const u = this.u, [nx, ny, nz] = this.dims, [tx, ty, tz] = this.texDims || [1, 1, 1];
      const rad = this.hasVol ? this.boundRadius : 50;
      gl.uniform1i(u.uVol, 0); gl.uniform1i(u.uShell, 1);
      gl.uniform3f(u.uHalf, nx / 2, ny / 2, nz / 2);
      gl.uniform3f(u.uTexel, 1 / tx, 1 / ty, 1 / tz);
      gl.uniformMatrix3fv(u.uRotT, false, new Float32Array(p.R));
      gl.uniform2f(u.uViewport, w, h);
      gl.uniform1f(u.uInvZoom, 1 / (p.zoom * dpr * rs));
      gl.uniform2f(u.uPan, p.pan[0], p.pan[1]);
      gl.uniform1f(u.uDist, 3 * rad);
      gl.uniform1f(u.uPersp, p.persp ? 1 : 0);
      gl.uniform1f(u.uLevel, p.level * this.texScale);
      gl.uniform1f(u.uSign, p.invert ? -1 : 1);
      gl.uniform1f(u.uStep, Math.max(0.05, p.step) * this.voxelsPerTexel);
      gl.uniform1i(u.uMaxSteps, MAX_STEPS);
      gl.uniform3fv(u.uSurf, p.surf); gl.uniform3fv(u.uBg, p.bg);
      gl.uniform1i(u.uShellMode, p.shellMode);
      gl.uniform1f(u.uShellAlpha, p.shellAlpha);
      gl.uniform1f(u.uShellRadius, rad * 1.02);
      gl.uniform1f(u.uHasVol, this.hasVol ? 1 : 0);
      gl.drawArrays(gl.TRIANGLES, 0, 3);
    }
  }

  global.Renderer = Renderer;
})(window);
