"""Draw the tellurium example figures from the outputs of run.sh.

    python3 examples/te/plot.py <run.sh output directory> <figure directory>

Writes te_bands.png (mode 1, with the Weyl points and their chirality from mode 15),
te_wilson.png (mode 15), te_0001_loop.png (modes 8 and 1 along a closed loop around Gamma-bar) and
te_0001_3.95THz.png (mode 12). Style helpers come from examples/graphene/plot.py.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "graphene"))
import plot as G  # noqa: E402

plt, INK, MUTED, GRID, LINE = G.plt, G.INK, G.MUTED, G.GRID, G.LINE
POS, NEG = "#c2410c", "#1d4ed8"       # chirality +1 / -1 (always with a text label as well)
VLIM = (0.0, 7.0)                     # colour range of ln rho_surf
FLOOP = (3.4, 4.2)                    # frequency window of the loop spectrum (THz)
B2 = np.array([[1 / 3, 1 / 3]])       # K-bar in units of the in-plane reciprocal vectors


def rot(a):
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


def surface_b(run):
    """In-plane reciprocal vectors b1, b2 (rows, 1/Angstrom, without 2 pi), as TPHONON prints them."""
    lines = (run / "loop" / "run.log").read_text().splitlines()
    i = next(n for n, l in enumerate(lines) if "surface b in" in l)
    return np.array([[float(v) for v in lines[i + j].split()] for j in (1, 2)])


def hexagon(b, t):
    """Corners of the hexagon with corners at t * K-bar, counterclockwise, closed."""
    kbar = (B2 @ b)[0]
    return np.array([t * rot(np.pi / 3 * n) @ kbar for n in range(7)])


def signed(n):
    return f"{n:+d}".replace("-", "\u2212")


def winding(wc):
    """Chirality: net winding of the lower band's Wannier centre from pole to pole."""
    d = np.diff(wc[:, 1])
    return int(round(((d + 0.5) % 1 - 0.5).sum()))


def weyl_points(run):
    pts = [l.split() for l in (run / "wilson" / "xpt.dat").read_text().splitlines() if l.strip()]
    out = []
    for n, p in enumerate(pts, start=1):
        name = "K" if float(p[4]) == 0.0 else "H"
        out.append((n, name, float(p[1]), int(p[5]),
                    winding(np.loadtxt(run / "wilson" / f"wc_{n}.dat"))))
    return out


def bands(run, out):
    d = run / "bands"
    nkpt, nline, names = G.kpath(d / "KPATH3D")
    x, w = G.band_file(d / "bands.dat", nkpt, nline)
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    for band in w:
        ax.plot(x, band, color=LINE, lw=1.1)
    G.path_axis(ax, x, nkpt, nline, names)
    ax.set_ylim(0, 4.5)
    ticks = [x[l * nkpt] for l in range(nline)] + [x[-1]]
    where = {"K": ticks[2], "H": ticks[6]}
    for _, name, f, _, chi in weyl_points(run):
        c = POS if chi > 0 else NEG
        ax.plot(where[name], f, "o", ms=6.5, mfc=c, mec="white", mew=1.0, zorder=3)
        ax.annotate(signed(chi), (where[name], f), xytext=(5, 3), textcoords="offset points",
                    color=c, fontsize=8, fontweight="bold")
    ax.set_ylabel("Frequency (THz)")
    ax.set_title("Bulk phonon bands; Weyl points at K and H with their chirality", color=INK,
                 fontsize=10, loc="left")
    fig.savefig(out / "te_bands.png", bbox_inches="tight")
    plt.close(fig)


def wilson(run, out):
    picks = {2: "K, 2.371 THz", 6: "H, 3.800 THz"}
    pts = {p[0]: p for p in weyl_points(run)}
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(6.6, 3.0), gridspec_kw={"wspace": 0.08})
    for a, (n, title) in zip(axes, picks.items()):
        wc = np.loadtxt(run / "wilson" / f"wc_{n}.dat")
        lo, chi = pts[n][3], pts[n][4]
        a.plot(wc[:, 0], np.mod(wc[:, 1], 1.0), "o", ms=2.6, color=LINE, label=f"band {lo}")
        a.plot(wc[:, 0], np.mod(wc[:, 2], 1.0), "o", ms=2.6, color=POS, label=f"band {lo + 1}")
        a.set_xlim(0, 1)
        a.set_ylim(0, 1)
        a.set_xlabel("θ / π")
        a.set_title(f"{title}: chirality {signed(chi)}", color=INK, fontsize=10, loc="left")
        a.tick_params(length=3)
    axes[0].set_ylabel("Wannier charge centre")
    axes[0].legend(frameon=False, fontsize=8, loc="center left")
    fig.savefig(out / "te_wilson.png", bbox_inches="tight")
    plt.close(fig)


def loop(run, out):
    d = run / "loop"
    nkpt, nline, _ = G.kpath(d / "KPATH2D", surface=True)
    ne = int((d / "surf.in").read_text().split()[2])
    s = np.genfromtxt(d / "surf.dat", delimiter=[12] * 5)
    s = s[~np.isnan(s[:, 0])].reshape(nkpt * nline, ne, 5)
    x, f, rho = s[:, 0, 0], s[0, :, 1], s[:, :, 2]
    w = np.loadtxt(run / "loop_bulk" / "bands.dat")[:, 1].reshape(w_bands(run), 21, -1)
    lo, hi = w.min(axis=1), w.max(axis=1)                  # bulk bands projected along k_z

    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    m = ax.pcolormesh(x, f, rho.T, cmap="magma", vmin=VLIM[0], vmax=VLIM[1], shading="auto",
                      rasterized=True)
    for band in range(6, 9):
        for e in (lo[band], hi[band]):
            ax.plot(x, e, color="white", lw=0.6, ls=(0, (2, 2)), alpha=0.6)
    ax.set_xlim(x[0], x[-1])
    ax.set_xticks([])
    ax.set_ylim(*FLOOP)
    ax.set_xlabel("along the closed loop around $\\bar{\\Gamma}$")
    ax.set_ylabel("Frequency (THz)")
    ax.tick_params(length=3)
    ax.set_title("(0001) surface along a loop (mode 8)", color=INK, fontsize=10, loc="left")
    fig.colorbar(m, ax=ax, pad=0.02).set_label("ln ρ$_{\\mathrm{surf}}$ (outermost unit layer)")
    fig.savefig(out / "te_0001_loop.png", bbox_inches="tight")
    plt.close(fig)


def w_bands(run):
    return 3 * int((run / "bands" / "POSCAR").read_text().splitlines()[6].split()[0])


def iso(run, out, freq=3.95):
    b = surface_b(run)
    a = np.loadtxt(run / "iso" / "surfe.dat")
    n = int(round(np.sqrt(len(a))))
    a = a.reshape(n, n, 5)                                 # [j (k_y), i (k_x), column]
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    m = ax.pcolormesh(a[0, :, 0], a[:, 0, 1], a[:, :, 2], cmap="magma", vmin=VLIM[0],
                      vmax=VLIM[1], shading="auto", rasterized=True)
    bz = hexagon(b, 1.0)
    lim = 1.15 * np.abs(bz).max(axis=0)
    ax.set_xlim(-lim[0], lim[0])
    ax.set_ylim(-lim[1], lim[1])
    ax.set_aspect("equal")
    ax.set_xlabel("k$_x$ (1/Å)")
    ax.set_ylabel("k$_y$ (1/Å)")
    ax.tick_params(length=3)
    ax.set_title("(0001) surface at one frequency (mode 12)", color=INK, fontsize=10, loc="left")
    fig.colorbar(m, ax=ax, pad=0.02, shrink=0.9).set_label("ln ρ$_{\\mathrm{surf}}$")
    fig.savefig(out / "te_0001_3.95THz.png", bbox_inches="tight")
    plt.close(fig)


def main():
    run, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    bands(run, out)
    wilson(run, out)
    loop(run, out)
    iso(run, out)
    for n, name, f, lo, chi in weyl_points(run):
        print(f"Weyl point {n}: {name} {f:.3f} THz, bands {lo}/{lo + 1}, chirality {chi:+d}")
    print(f"figures in {out}")


if __name__ == "__main__":
    main()
