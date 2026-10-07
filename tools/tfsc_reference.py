#!/usr/bin/env python3
"""Demo-data generator and brute-force tFSC reference for the tFSC viewer (needs numpy only).

  python tfsc_reference.py demo  OUT_DIR [--box 96] [--apix 1.2]
      Write demo_map.mrc and demo_3dfsc.mrc. The demo 3D FSC has a "missing cone" around a tilted
      preferred axis, so views along that axis have the best tFSC and views perpendicular to it the worst.

  python tfsc_reference.py axes  FSC.mrc  x y z [x y z ...] [--theta 20] [--cutoff 0.143] [--apix A]
      Exact tFSC resolution for the given viewing axes (every voxel tested directly, no binning).

  python tfsc_reference.py table FSC.mrc OUT.csv [--directions 3072] [--theta 20] [--cutoff 0.143]
      Exact tFSC resolution for a Fibonacci set of viewing directions, written as CSV.
"""
import argparse
import math
import sys

import numpy as np


# ----------------------------------------------------------------------------------------------- MRC
def read_mrc(path):
    with open(path, 'rb') as f:
        head = f.read(1024)
        nx, ny, nz, mode = np.frombuffer(head[:16], '<i4')
        mx = np.frombuffer(head[28:32], '<i4')[0] or nx
        cell = np.frombuffer(head[40:52], '<f4')
        nsym = np.frombuffer(head[92:96], '<i4')[0]
        f.seek(1024 + nsym)
        if mode != 2:
            raise SystemExit('only float32 (mode 2) maps are supported by this tool')
        data = np.fromfile(f, '<f4', nx * ny * nz).reshape(nz, ny, nx)
    return data, float(cell[0] / mx) if cell[0] > 0 else 1.0


def write_mrc(path, vol, apix):
    nz, ny, nx = vol.shape
    head = bytearray(1024)
    head[0:16] = np.array([nx, ny, nz, 2], '<i4').tobytes()
    head[28:40] = np.array([nx, ny, nz], '<i4').tobytes()
    head[40:52] = np.array([nx * apix, ny * apix, nz * apix], '<f4').tobytes()
    head[52:64] = np.array([90, 90, 90], '<f4').tobytes()
    head[64:76] = np.array([1, 2, 3], '<i4').tobytes()
    head[76:88] = np.array([vol.min(), vol.max(), vol.mean()], '<f4').tobytes()
    head[208:212] = b'MAP '
    head[212:216] = bytes([0x44, 0x44, 0, 0])
    with open(path, 'wb') as f:
        f.write(head)
        f.write(np.ascontiguousarray(vol, '<f4').tobytes())


# ------------------------------------------------------------------------------------------ geometry
def fibonacci_hemisphere(n):
    i = np.arange(n)
    z = 1 - (i + 0.5) / n
    r = np.sqrt(np.maximum(0, 1 - z * z))
    a = i * math.pi * (3 - math.sqrt(5))
    return np.stack([r * np.cos(a), r * np.sin(a), z], 1)


def phi_from_theta(theta_deg):
    return math.asin(1 - math.cos(math.radians(theta_deg)))


def fourier_grid(n):
    """Centred layout: index = k + n/2. Returns kx, ky, kz (arrays shaped [z, y, x]) and shell index."""
    k = np.arange(n) - n // 2
    kz, ky, kx = np.meshgrid(k, k, k, indexing='ij')
    r = np.sqrt(kx * kx + ky * ky + kz * kz)
    return kx, ky, kz, r


def crossing(curve, cutoff, n, apix):
    """First downward crossing; curve[i] belongs to shell i+1. Mirrors TFSC.findCrossing in js/tfsc.js."""
    prev_s, prev_v = None, None
    for i, v in enumerate(curve):
        if np.isnan(v):
            continue
        if prev_s is None:
            if v < cutoff:
                return n * apix / (i + 1), 2
        elif v < cutoff:
            s = prev_s + (prev_v - cutoff) / (prev_v - v) * ((i + 1) - prev_s)
            return n * apix / s, 0
        prev_s, prev_v = i + 1, v
    return n * apix / len(curve), 1


def tfsc_exact(vol, axes, theta, cutoff, apix):
    n = vol.shape[0]
    s_max = n // 2
    kx, ky, kz, r = fourier_grid(n)
    valid = (r > 0) & (r <= s_max + 0.5)
    shell = np.floor(r + 0.5).astype(int)
    shell = np.where(valid, shell, 0)
    inv = np.where(r > 0, 1 / np.where(r > 0, r, 1), 0)
    ux, uy, uz = (kx * inv).ravel(), (ky * inv).ravel(), (kz * inv).ravel()
    shell_f, vol_f, valid_f = shell.ravel(), vol.ravel().astype(np.float64), valid.ravel()
    sin_phi = 1 - math.cos(math.radians(theta))
    out = []
    for a in axes:
        a = np.asarray(a, float) / np.linalg.norm(a)
        band = valid_f & (np.abs(ux * a[0] + uy * a[1] + uz * a[2]) <= sin_phi)
        num = np.bincount(shell_f[band], vol_f[band], minlength=s_max + 1)[1:s_max + 1]
        cnt = np.bincount(shell_f[band], minlength=s_max + 1)[1:s_max + 1]
        curve = np.where(cnt > 0, num / np.maximum(cnt, 1), np.nan)
        res, status = crossing(curve, cutoff, n, apix)
        out.append((res, status, curve))
    return out


# --------------------------------------------------------------------------------------------- demo
def make_demo(n, apix, seed=7):
    rng = np.random.default_rng(seed)
    c = (n - 1) / 2
    g = np.arange(n) - c
    z, y, x = np.meshgrid(g, g, g, indexing='ij')
    blobs = []
    for t in np.linspace(-0.36, 0.36, 15):                       # rod along x
        blobs.append((t * n, 0.0, 0.0, 0.050 * n, 1.0))
    for a in np.linspace(0, 2 * math.pi, 14, endpoint=False):    # ring in the y-z plane at +x end
        blobs.append((0.24 * n, 0.17 * n * math.cos(a), 0.17 * n * math.sin(a), 0.040 * n, 0.9))
    blobs += [(-0.30 * n, 0.12 * n, 0.0, 0.065 * n, 1.1),        # lumps that break the symmetry
              (-0.10 * n, -0.11 * n, 0.09 * n, 0.050 * n, 0.8),
              (0.02 * n, 0.0, -0.13 * n, 0.045 * n, 0.8)]
    vol = np.zeros((n, n, n))
    for bx, by, bz, s, amp in blobs:
        vol += amp * np.exp(-((x - bx) ** 2 + (y - by) ** 2 + (z - bz) ** 2) / (2 * s * s))
    vol = vol / vol.max() + 0.02 * rng.standard_normal(vol.shape)
    return vol.astype(np.float32)


PREFERRED_AXIS = np.array([0.3, -0.2, 0.93]) / np.linalg.norm([0.3, -0.2, 0.93])


def make_demo_fsc(n, floor=0.35, slab_deg=15.0):
    """Sigmoid FSC for a severe preferred orientation: only a thin slab of Fourier space perpendicular to
    PREFERRED_AXIS reaches high frequency (cutoff kc = 0.72 * Nyquist); everywhere else kc drops to
    `floor` of that. Mirrors makeDemo() in js/demo.js."""
    kx, ky, kz, r = fourier_grid(n)
    s_max = n // 2
    inv = np.where(r > 0, 1 / np.where(r > 0, r, 1), 0)
    cosang = np.abs(kx * inv * PREFERRED_AXIS[0] + ky * inv * PREFERRED_AXIS[1] + kz * inv * PREFERRED_AXIS[2])
    elev = np.degrees(np.arcsin(np.clip(cosang, 0, 1)))      # angle of khat out of the slab (0 = in the slab)
    kc = 0.72 * s_max * (floor + (1 - floor) * np.exp(-(elev / slab_deg) ** 2))
    fsc = 1 / (1 + np.exp((r - kc) / 2.5))
    fsc[n // 2, n // 2, n // 2] = 1.0
    return fsc.astype(np.float32)


# ---------------------------------------------------------------------------------------------- CLI
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)

    d = sub.add_parser('demo'); d.add_argument('out_dir'); d.add_argument('--box', type=int, default=96)
    d.add_argument('--apix', type=float, default=1.2)

    a = sub.add_parser('axes'); a.add_argument('fsc'); a.add_argument('xyz', type=float, nargs='+')
    t = sub.add_parser('table'); t.add_argument('fsc'); t.add_argument('out_csv')
    t.add_argument('--directions', type=int, default=3072)
    for q in (a, t):
        q.add_argument('--theta', type=float, default=20.0); q.add_argument('--cutoff', type=float, default=0.143)
        q.add_argument('--apix', type=float, default=None)

    args = p.parse_args()
    if args.cmd == 'demo':
        import os
        os.makedirs(args.out_dir, exist_ok=True)
        write_mrc(os.path.join(args.out_dir, 'demo_map.mrc'), make_demo(args.box, args.apix), args.apix)
        write_mrc(os.path.join(args.out_dir, 'demo_3dfsc.mrc'), make_demo_fsc(args.box), args.apix)
        print('wrote demo_map.mrc and demo_3dfsc.mrc to', args.out_dir)
        print('preferred axis (best tFSC when viewed along it):', np.round(PREFERRED_AXIS, 4))
        return

    vol, apix = read_mrc(args.fsc)
    apix = args.apix or apix
    if args.cmd == 'axes':
        if len(args.xyz) % 3:
            sys.exit('need x y z triples')
        axes = np.array(args.xyz).reshape(-1, 3)
        for ax, (res, status, _) in zip(axes, tfsc_exact(vol, axes, args.theta, args.cutoff, apix)):
            print('axis % .4f % .4f % .4f  ->  %.4f A  (status %d)' % (*ax / np.linalg.norm(ax), res, status))
    else:
        axes = fibonacci_hemisphere(args.directions // 2)
        rows = tfsc_exact(vol, axes, args.theta, args.cutoff, apix)
        with open(args.out_csv, 'w') as f:
            f.write('index,x,y,z,azimuth_deg,elevation_deg,resolution_A,status\n')
            for i, (ax, (res, status, _)) in enumerate(zip(axes, rows)):
                f.write('%d,%.5f,%.5f,%.5f,%.3f,%.3f,%.4f,%d\n' % (
                    i, *ax, math.degrees(math.atan2(ax[1], ax[0])), math.degrees(math.asin(ax[2])), res, status))
        print('wrote', args.out_csv)


if __name__ == '__main__':
    main()
