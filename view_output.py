#!/usr/bin/env python3
"""
View MHD simulation output from the Global BHL solver.

Usage:
    python view_output.py               # plot the latest snapshot
    python view_output.py 100           # plot step 100
    python view_output.py --list        # list available snapshots
    python view_output.py --save fig.png
    python view_output.py --out /path/to/out/
"""

import argparse
import glob
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors

# --- Must match mhd_constants.f90 ---
Nr, Ntheta, Nphi = 128, 64, 128

I_RHO, I_V1, I_V2, I_V3 = 0, 1, 2, 3
I_B1,  I_B2, I_B3, I_ENG = 4, 5, 6, 7


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def load_grid(out_dir):
    try:
        r     = np.loadtxt(os.path.join(out_dir, 'grid_r.dat'))
        theta = np.loadtxt(os.path.join(out_dir, 'grid_theta.dat'))
        phi   = np.loadtxt(os.path.join(out_dir, 'grid_phi.dat'))
    except OSError as e:
        sys.exit(f"Cannot read grid file: {e}\n"
                 "Run the simulation first to generate grid_r/theta/phi.dat")
    return r, theta, phi


def load_snapshot(step, out_dir):
    path = os.path.join(out_dir, f'mhd_step_{step:06d}.dat')
    if not os.path.exists(path):
        sys.exit(f"Snapshot not found: {path}")
    # Fortran writes in column-major order; order='F' restores U[i, k, n, comp]
    U = np.fromfile(path, dtype='<f8').reshape((Nr, Ntheta, Nphi, 8), order='F')
    return U


def list_snapshots(out_dir):
    files = sorted(glob.glob(os.path.join(out_dir, 'mhd_step_*.dat')))
    return [int(os.path.basename(f).split('_')[2].split('.')[0]) for f in files]


# ---------------------------------------------------------------------------
# Normalisation helpers
# ---------------------------------------------------------------------------

def log_norm(data):
    pos = data[data > 0]
    lo = float(pos.min()) if pos.size else 1e-30
    hi = float(data.max()) if data.max() > 0 else lo * 1e3
    return colors.LogNorm(vmin=lo, vmax=hi)


def sym_norm(data):
    lim = max(float(np.abs(data).max()), 1.0)
    return colors.Normalize(vmin=-lim, vmax=lim)


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_snapshot(U, r, theta, phi, step):
    # Equatorial slice (closest theta to pi/2) and meridional slice (phi index 0)
    k_eq  = int(np.argmin(np.abs(theta - np.pi / 2)))
    n_mer = 0

    # Build 2-D coordinate grids in the two planes
    R_eq,  PHI_eq    = np.meshgrid(r, phi,  indexing='ij')   # (Nr, Nphi)
    R_mer, THETA_mer = np.meshgrid(r, theta, indexing='ij')  # (Nr, Ntheta)

    X_eq  = R_eq  * np.cos(PHI_eq)
    Y_eq  = R_eq  * np.sin(PHI_eq)
    X_mer = R_mer * np.sin(THETA_mer)
    Z_mer = R_mer * np.cos(THETA_mer)

    # Scalar / vector fields to display
    rho_eq   = U[:, k_eq, :,    I_RHO]
    rho_mer  = U[:, :,    n_mer, I_RHO]
    vr_mer   = U[:, :,    n_mer, I_V1]
    Br_mer   = U[:, :,    n_mer, I_B1]
    Bmag_mer = np.sqrt(U[:, :, n_mer, I_B1]**2 +
                       U[:, :, n_mer, I_B2]**2 +
                       U[:, :, n_mer, I_B3]**2)
    eng_eq   = U[:, k_eq, :,    I_ENG]

    panels = [
        # (X, Y, data, title, cmap, norm, xlabel, ylabel)
        (X_eq,  Y_eq,  rho_eq,   'Density  —  equatorial  (θ ≈ π/2)', 'plasma',  log_norm(rho_eq),   'x', 'y'),
        (X_mer, Z_mer, rho_mer,  'Density  —  meridional  (φ = 0)',    'plasma',  log_norm(rho_mer),  'x', 'z'),
        (X_mer, Z_mer, Bmag_mer, '|B|  —  meridional  (φ = 0)',        'inferno', log_norm(Bmag_mer), 'x', 'z'),
        (X_mer, Z_mer, vr_mer,   'v_r  —  meridional  (φ = 0)',        'RdBu_r',  sym_norm(vr_mer),   'x', 'z'),
        (X_mer, Z_mer, Br_mer,   'B_r  —  meridional  (φ = 0)',        'RdBu_r',  sym_norm(Br_mer),   'x', 'z'),
        (X_eq,  Y_eq,  eng_eq,   'Energy  —  equatorial  (θ ≈ π/2)',   'magma',   log_norm(eng_eq),   'x', 'y'),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    fig.suptitle(f'MHD State  —  Step {step}', fontsize=14, y=1.01)

    for ax, (X, Y, data, title, cmap, norm, xl, yl) in zip(axes.flat, panels):
        mesh = ax.pcolormesh(X, Y, data, cmap=cmap, norm=norm, shading='auto')
        plt.colorbar(mesh, ax=ax, fraction=0.046, pad=0.04)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.set_aspect('equal')

    plt.tight_layout()
    return fig


def print_summary(U, step):
    Bmag = np.sqrt(U[..., I_B1]**2 + U[..., I_B2]**2 + U[..., I_B3]**2)
    print(f"Step {step:6d}"
          f"  |  rho [{U[..., I_RHO].min():.3e}, {U[..., I_RHO].max():.3e}]"
          f"  |  |B| max {Bmag.max():.3e}"
          f"  |  vr  [{U[..., I_V1].min():.3e}, {U[..., I_V1].max():.3e}]"
          f"  |  eng [{U[..., I_ENG].min():.3e}, {U[..., I_ENG].max():.3e}]")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='View Global BHL MHD .dat output files with matplotlib.')
    parser.add_argument('step', nargs='?', type=int,
                        help='Snapshot step number (default: latest)')
    parser.add_argument('--list',  action='store_true',
                        help='List available snapshots and exit')
    parser.add_argument('--out',   default='out', metavar='DIR',
                        help='Output directory (default: out)')
    parser.add_argument('--save',  metavar='FILE',
                        help='Save figure to FILE instead of displaying it')
    args = parser.parse_args()

    steps = list_snapshots(args.out)

    if args.list:
        if not steps:
            print(f"No snapshots found in {args.out}/")
        else:
            print(f"Snapshots in {args.out}/: {steps}")
        return

    if not steps:
        sys.exit(f"No snapshots found in {args.out}/ — run the simulation first.")

    step = args.step if args.step is not None else steps[-1]
    if step not in steps:
        sys.exit(f"Step {step} not found. Available: {steps}")

    r, theta, phi = load_grid(args.out)
    U = load_snapshot(step, args.out)
    print_summary(U, step)

    fig = plot_snapshot(U, r, theta, phi, step)

    if args.save:
        fig.savefig(args.save, dpi=150, bbox_inches='tight')
        print(f"Saved to {args.save}")
    else:
        plt.show()


if __name__ == '__main__':
    main()
