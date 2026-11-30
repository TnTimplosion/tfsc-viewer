# tFSC viewer

Interactive viewer that maps the **toroidal FSC (tFSC)** from cryoSPARC Orientation Diagnostics onto the
**viewing direction** of your density map. Rotate the map, change the contour level, and the tool shows the
tFSC resolution (at FSC 0.143) for the direction you are looking along, updated live.

Runs entirely in the browser (WebGL2). Nothing is uploaded and nothing needs installing.

## Start

1. Open `index.html` (or the single-file build `dist/tfsc_viewer.html`) in Chrome, Edge or Firefox.
2. Drop your two `.mrc` files onto the window, or use the buttons in the panel:
   - **Density map**: the real-space map you want to look at (e.g. the refined map).
   - **3D FSC volume**: the 3DFSC volume written by the Orientation Diagnostics job.
3. No data at hand? Click **Load demo data**: a synthetic map with a strong preferred orientation.

## What you see

| Element | Meaning |
|---|---|
| Big number (top left) | tFSC resolution at the FSC cutoff for the **current view axis** (the axis the camera looks along) |
| Coloured sphere behind the map | The same quantity for every viewing direction. The point of the sphere in direction **u** is the tFSC for views along **u**. Dark = better resolution, light = worse |
| Atlas (panel) | The sphere as an azimuth/elevation chart. Filled dot: current view. Hollow dot: its opposite (identical tFSC). Click anywhere to look from that direction |
| Curve chart | tFSC curve for the current view against the best and worst views and all others, with the crossing marked. Hover for values. A table view is below it |
| Best / Worst view | Jump to the extreme directions. **Export CSV** writes all directions (x, y, z, azimuth, elevation, resolution) |

Controls: drag = rotate, shift-drag or right-drag = pan, ctrl-drag = roll, wheel = zoom, double-click or `R` = reset,
arrow keys = rotate (shift = fine), `X` `Y` `Z` = look down that axis (shift = opposite side), `[` `]` = threshold.

## How the tFSC is computed

Follows the cryoSPARC definition of a toroidal section:

- A view along axis **a** samples the Fourier plane perpendicular to **a**. The toroidal section for **a** is the set of
  Fourier voxels within angle **φ** of that plane: `|k̂ · a| ≤ sin φ`.
- φ is set from the conical half-angle θ by equating volumes, `sin φ = 1 − cos θ`. The default θ = 20° gives
  φ = 3.46° (cryoSPARC quotes ≈ 3.5°). Both are editable in the panel.
- `tFSC_a(s)` is the mean 3D FSC over the voxels of Fourier shell *s* that lie in the section.
- The resolution is where the curve first falls below the cutoff (default 0.143), linearly interpolated:
  `d = N · pixel size / s*`. If the curve never crosses, the value is shown as `≤ Nyquist` with a warning.
- Directions use a Fibonacci lattice (3072 over the sphere, as in cryoSPARC; 1536 independent because
  tFSC(**a**) = tFSC(**−a**)). The readout for the exact camera axis is evaluated on the fly, not interpolated.

**Geometry / conventions.** Axes are the map's own x, y, z (x fastest in the file). The "view direction" is the
direction the camera sits in, `az = atan2(y, x)`, `el = asin(z)`. Because tFSC(**a**) = tFSC(**−a**), looking from the
front or the back of the map gives the same value.

## Things to know

- **The tFSC is derived from the 3D FSC volume**, as requested, which cryoSPARC builds by interpolating conical FSCs.
  cryoSPARC's own tFSC/Relative Signal are computed from the half-maps, so expect similar trends, not identical numbers.
  The per-voxel 3D FSC is averaged (not recomputed as a correlation).
- **The 0.143 crossing is ill-conditioned when a tFSC curve sits on a plateau near 0.143**, which happens for strongly
  under-sampled views. Neighbouring directions can then differ by several percent even with exact arithmetic
  (see the orange "worst view" curve in the demo). Use the curve chart to judge such values.
- The 3D FSC volume must be cubic. Its Fourier origin is auto-detected (box centre or corner) and can be forced.
  The voxel size is taken from the map header if the boxes match, otherwise from the FSC header, and can be edited.
- Maps larger than 400 voxels are averaged 2×2×2 for display (the tFSC always uses the full FSC volume).
- **Choosing the GPU** (Display › Graphics processor): *Browser default*, *Dedicated GPU* or *Integrated GPU*. This is
  a request the browser makes to the operating system when the 3D view is created, so changing it restarts the 3D view
  (your map and view stay). The panel shows which GPU is really in use, and the choice is remembered. You can also
  start with `index.html?gpu=high` (or `low`, `default`). The browser is free to ignore the request: on Windows laptops
  with two GPUs, open *Settings › System › Display › Graphics*, add your browser, choose *High performance* and restart
  it. A desktop PC with a single graphics card has nothing to switch to. The viewer rebuilds itself automatically if the
  GPU driver resets.
- Needs WebGL2. Tested in Chromium with an Intel integrated GPU: a 256³ map renders in ≈7 ms per frame; all
  1536 directions for a 256³ FSC volume take ≈2 s; the live readout for one view takes ≈1 ms.
- Not yet validated against real cryoSPARC output (none was available): the file conventions above follow the
  3DFSC convention and the cryoSPARC documentation. If your volume looks wrong, check **Fourier origin** and **FSC voxel size**.

## Files

```
index.html, css/, js/       the app (js/tfsc.js = tFSC maths, js/render.js = GPU isosurface, js/mrc.js = MRC reader)
dist/tfsc_viewer.html       single-file build (python tools/build_single_file.py)
demo/                       synthetic 96^3 map + 3D FSC (python tools/tfsc_reference.py demo demo)
tools/tfsc_reference.py     demo-data generator + brute-force per-voxel tFSC reference (numpy only)
tests/                      browser tests (see below)
```

## Tests

The tests use `fetch`, so serve the folder first, then open the pages:

```
python -m http.server 8765
```

- `http://localhost:8765/tests/data_test.html`: MRC modes, byte order, axis order, extended headers, error handling,
  origin detection, odd box sizes, analytic isotropic-FSC checks (39 checks).
- `http://localhost:8765/tests/accuracy_test.html`: the binned implementation against the exact per-voxel reference for
  all 1536 directions (median error 0.5 %, 90th percentile 2.5 %).
- `http://localhost:8765/tests/core_test.html`: spot checks and timings.

Regenerate the reference table with `python tools/tfsc_reference.py table demo/demo_3dfsc.mrc tests/ref_table.csv`.

## License

[MIT](LICENSE) © 2026 TnTimplosion
