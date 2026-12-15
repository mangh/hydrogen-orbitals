"""Plots planar slices of a hydrogen orbital saved by orbitals.exe (see Mesh::save).

The data directory holds the mesh coordinates r, theta, phi and the complex wave function
psi[r, theta, phi] as NumPy arrays; any plane and quantity can be cut out of it here.

Examples:
    python visualize2d.py results/n4_l3_m1
    python visualize2d.py results/n4_l3_m1 --quantity real
    python visualize2d.py results/n4_l3_m1 --quantity real --plane xy
    python visualize2d.py results/n4_l3_m1 --plane xz --angle 45
    python visualize2d.py results/n3_l2_m-2_real --quantity real --plane xy
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

QUANTITIES = {
    "density": (lambda psi: np.abs(psi) ** 2, "|Ψ|²"),
    "real": (lambda psi: psi.real, "Re Ψ"),
    "imag": (lambda psi: psi.imag, "Im Ψ"),
}


def load(directory):
    """Mesh saved by orbitals.exe: r, theta, phi, psi[r, theta, phi], and a description of the state.

    The description is the orbital name with (n, l, m), e.g. "3d_xy (n=3, l=2, m=-2)", taken from info.json;
    for older output directories without it, only "n=3, l=2, m=-2" (from qn.npy).
    """
    r, theta, phi, psi = (np.load(directory / f"{name}.npy") for name in ("r", "theta", "phi", "psi"))
    n, l, m = (int(q) for q in np.load(directory / "qn.npy"))
    state = f"n={n}, l={l}, m={m}"
    info = directory / "info.json"
    if info.exists():
        state = f"{json.loads(info.read_text())['orbital']} ({state})"
    return r, theta, phi, psi, state


def nearest(grid, angle):
    """Index of the grid node closest to the given angle (mod 2π)."""
    diff = np.angle(np.exp(1j * (grid - angle)))
    return int(np.argmin(np.abs(diff)))


def cut(plane, angle, r, theta, phi, f):
    """Slice f[r, θ, ϕ] along a plane: grid X, Y, values F, axis labels and a short description of where the cut is.

    plane "xz": vertical plane through the Z axis at azimuth `angle` (degrees, default 0);
    plane "xy": cone of constant polar angle `angle` (degrees, default 90, i.e. the XY-plane).
    """
    if plane == "xz":
        # Two opposite half-planes ϕ0 and ϕ0 + π, joined along θ into one full turn
        # (angle measured from +Z: 0..π on the ϕ0 side, π..2π on the opposite side).
        phi0 = np.radians(angle if angle is not None else 0.0)
        i0, i1 = nearest(phi, phi0), nearest(phi, phi0 + np.pi)
        turn = np.concatenate([theta, 2 * np.pi - theta[::-1]])
        F = np.concatenate([f[:, :, i0], f[:, ::-1, i1]], axis=1)
        R, A = np.meshgrid(r, turn, indexing="ij")
        X, Y = R * np.sin(A), R * np.cos(A)
        xlabel, ylabel = ("X" if i0 == 0 else f"horizontal axis at ϕ = {np.degrees(phi[i0]):.0f}°"), "Z"
        where = f"ϕ = {np.degrees(phi[i0]):.0f}°"
    else:
        theta0 = np.radians(angle if angle is not None else 90.0)
        j = int(np.argmin(np.abs(theta - theta0)))
        if np.sin(theta[j]) < 1e-9:
            # ASCII: the console may not print Greek letters
            raise ValueError(f"--angle {angle}: the cone theta = {np.degrees(theta[j]):.0f} deg degenerates to the Z axis")
        F = f[:, j, :]
        # For θ ≠ 90° the nodes lie on a cone; it is drawn as its projection onto the XY-plane (radius r·sinθ).
        R, P = np.meshgrid(r * np.sin(theta[j]), phi, indexing="ij")
        X, Y = R * np.cos(P), R * np.sin(P)
        flat = np.isclose(theta[j], np.pi / 2)
        xlabel, ylabel = ("X", "Y") if flat else ("X (projection of the cone)", "Y (projection of the cone)")
        where = f"θ = {np.degrees(theta[j]):.0f}°"
    return X, Y, F, xlabel, ylabel, where


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data", type=Path, help="directory written by orbitals.exe")
    parser.add_argument("--quantity", choices=QUANTITIES, default="density")
    parser.add_argument("--plane", choices=["xz", "xy", "both"], default="both",
                        help="xz: vertical plane through the Z axis; xy: plane (or cone) of constant theta; "
                             "both (default): XZ (phi = 0) and XY (theta = 90) side by side, on one colour scale")
    parser.add_argument("--angle", type=float,
                        help="xz: azimuth phi of the plane in degrees (default 0); xy: polar angle theta in degrees (default 90)")
    parser.add_argument("--levels", type=int, default=100, help="number of contour levels")
    args = parser.parse_args()
    if args.plane == "both" and args.angle is not None:
        parser.error("--angle applies to a single plane: add --plane xz or --plane xy")

    r, theta, phi, psi, state = load(args.data)

    func, label = QUANTITIES[args.quantity]
    f = func(psi)  # shape (r, θ, ϕ)
    if not f.any():
        sys.exit(f"{args.quantity} is zero everywhere for {state}, nothing to draw")  # e.g. imag for a real orbital

    planes = ["xz", "xy"] if args.plane == "both" else [args.plane]
    try:
        cuts = [(plane, *cut(plane, args.angle, r, theta, phi, f)) for plane in planes]
    except ValueError as e:
        parser.error(str(e))

    # One colour scale for all panels, so that equal colours mean equal values.
    vmax = max(np.abs(F).max() for _, _, _, F, *_ in cuts) or 1.0
    if args.quantity == "density":
        levels, cmap = np.linspace(0, vmax, args.levels), "inferno"
    else:
        levels, cmap = np.linspace(-vmax, vmax, args.levels), "RdBu_r"

    fig, axes = plt.subplots(1, len(cuts), figsize=(6 * len(cuts), 5), layout="constrained", squeeze=False)
    axes = axes[0]
    for ax, (plane, X, Y, F, xlabel, ylabel, where) in zip(axes, cuts):
        cont = ax.contourf(X, Y, F, levels=levels, cmap=cmap)
        ax.set_aspect("equal")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(f"{plane.upper()}, {where}" if len(cuts) > 1 else f"{label}   {state}   ({plane.upper()}, {where})")
    if len(cuts) > 1:
        fig.suptitle(f"{label}   {state}")
    fig.colorbar(cont, ax=axes, label=label)
    plt.show()


if __name__ == "__main__":
    main()
