"""Draw the monolayer-graphene example figures from the outputs of run.sh.

    python3 examples/graphene/plot.py <run.sh output directory> <figure directory>

Writes graphene_bands_dos.png (mode 3), graphene_zigzag_edge.png and graphene_bearded_edge.png
(ribbon and semi-infinite edge, modes 9 and 8, for the two terminations of the same edge).
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

INK, MUTED, GRID = "#1f2328", "#57606a", "#d0d7de"
LINE = "#0b5cad"
FMAX = 50.0  # THz, top of every frequency axis
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "savefig.dpi": 200})


def kpath(path, surface=False):
    """Points per segment, number of segments and the tick labels of a KPATH file
    (surface Brillouin-zone labels carry a bar)."""
    rows = [r.split() for r in Path(path).read_text().splitlines()]
    nkpt = int(rows[1][0])
    labels = [r[0] for r in rows[2:] if r]
    nline = len(labels) // 2
    names = [labels[0]] + [labels[2 * l + 1] for l in range(nline)]
    names = ["\\Gamma" if n in ("G", "Gamma") else f"\\mathrm{{{n}}}" for n in names]
    return nkpt, nline, [f"$\\bar{{{n}}}$" if surface else f"${n}$" for n in names]


def band_file(path, nkpt, nline):
    """x along the path and the bands, shape (nbands, nkpt*nline)."""
    d = np.loadtxt(path)
    n = nkpt * nline
    return d[:n, 0], d[:, 1].reshape(-1, n)


def path_axis(ax, x, nkpt, nline, names):
    ticks = [x[l * nkpt] for l in range(nline)] + [x[-1]]
    ax.set_xticks(ticks, names)
    for t in ticks[1:-1]:
        ax.axvline(t, color=GRID, lw=0.8, zorder=0)
    ax.set_xlim(ticks[0], ticks[-1])
    ax.set_ylim(0, FMAX)
    ax.tick_params(length=3)
    return ticks


def bands_dos(run, out):
    nkpt, nline, names = kpath(run / "KPATH3D")
    x, w = band_file(run / "bands.dat", nkpt, nline)
    dos = np.loadtxt(run / "dos.dat")
    fig, (ax, ad) = plt.subplots(1, 2, sharey=True, figsize=(7.2, 4.0),
                                 gridspec_kw={"width_ratios": [3, 1], "wspace": 0.06})
    for band in w:
        ax.plot(x, band, color=LINE, lw=1.3)
    ticks = path_axis(ax, x, nkpt, nline, names)
    k = nkpt - 1                      # end of Γ–K: the K point
    wd = w[3:5, k].mean()             # bands 4 and 5 meet at K
    ax.plot(ticks[1], wd, "o", ms=8, mfc="white", mec=INK, mew=1.2, zorder=3)
    ax.annotate("Dirac point", (ticks[1], wd), xytext=(10, -16), textcoords="offset points",
                color=INK, fontsize=9)
    ax.set_ylabel("Frequency (THz)")
    ax.set_title("Phonon bands", color=INK, fontsize=10, loc="left")
    ad.fill_betweenx(dos[:, 0], 0, dos[:, 1], color=LINE, alpha=0.18, lw=0)
    ad.plot(dos[:, 1], dos[:, 0], color=LINE, lw=1.1)
    ad.set_xlim(0, dos[:, 1].max() * 1.05)
    ad.xaxis.set_major_locator(MaxNLocator(3, prune="lower"))
    ad.set_xlabel("DOS (states/THz)")
    ad.set_title("Phonon DOS", color=INK, fontsize=10, loc="left")
    ad.tick_params(length=3)
    fig.savefig(out / "graphene_bands_dos.png", bbox_inches="tight")
    plt.close(fig)


def kbar_ticks(x, nkpt):
    """Positions of K bar (k = 1/3 of the edge reciprocal vector) on the two path segments."""
    seg1, seg2 = x[:nkpt], x[nkpt:2 * nkpt]
    return [seg1[0] + (1 / 3) / 0.5 * (seg1[-1] - seg1[0]),
            seg2[0] + (0.5 - 1 / 3) / 0.5 * (seg2[-1] - seg2[0])]


def slab_edge(slab, edge, out, filename, edge_name, kbar_on_path):
    nkpt, nline, names = kpath(slab / "KPATH2D", surface=True)
    x, w = band_file(slab / "surfband.dat", nkpt, nline)
    nke, nle, _ = kpath(edge / "KPATH2D", surface=True)
    ne = int((edge / "surf.in").read_text().split()[2])
    # fixed-width columns: a value of -1000 or below can run into the previous column
    s = np.genfromtxt(edge / "surf.dat", delimiter=[12] * 5)
    s = s[~np.isnan(s[:, 0])].reshape(nke * nle, ne, 5)
    xs, ws, ln_edge = s[:, 0, 0], s[0, :, 1], s[:, :, 2]

    fig, (ax, ae) = plt.subplots(1, 2, sharey=True, figsize=(8.4, 4.0),
                                 gridspec_kw={"wspace": 0.06})
    for band in w:
        ax.plot(x, band, color=LINE, lw=0.6)
    path_axis(ax, x, nkpt, nline, names)
    ax.set_ylabel("Frequency (THz)")
    ax.set_title(f"{edge_name} ribbon, 20 unit layers (mode 9)", color=INK, fontsize=10,
                 loc="left")
    m = ae.pcolormesh(xs, ws, ln_edge.T, cmap="magma", vmin=-4, vmax=4, shading="auto",
                      rasterized=True)
    path_axis(ae, xs, nke, nle, names)
    ae.set_title(f"Semi-infinite {edge_name.lower()} edge (mode 8)", color=INK, fontsize=10,
                 loc="left")
    cb = fig.colorbar(m, ax=ae, pad=0.02)
    cb.set_label("ln ρ$_{\\mathrm{edge}}$ (outermost unit layer)")
    # Along this edge direction the bulk K points project to K bar.
    for a, xx, nk, nl in ((ax, x, nkpt, nline), (ae, xs, nke, nle)):
        ticks = [xx[l * nk] for l in range(nl)] + [xx[-1]]
        kbar = kbar_ticks(xx, nk) if kbar_on_path else []
        a.set_xticks(ticks + kbar, names + ["$\\bar{\\mathrm{K}}$"] * len(kbar))
        for kb in kbar:
            a.axvline(kb, color=MUTED if a is ax else "white", lw=0.8, ls=(0, (4, 3)), zorder=2)
    fig.savefig(out / filename, bbox_inches="tight")
    plt.close(fig)


def main():
    run, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    bands_dos(run / "bands_dos", out)
    slab_edge(run / "zigzag_slab", run / "zigzag_edge", out, "graphene_zigzag_edge.png", "Zigzag",
              True)
    slab_edge(run / "bearded_slab", run / "bearded_edge", out, "graphene_bearded_edge.png",
              "Bearded", True)
    print(f"figures in {out}")


if __name__ == "__main__":
    main()
