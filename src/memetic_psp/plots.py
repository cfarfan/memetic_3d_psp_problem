"""Figures: the APL histograms of chapter 4 and the convergence curves of chapter 5.

Colours come from a palette checked for colour-vision deficiency separation, and every series is
labelled directly rather than by colour alone, so the figures survive greyscale printing.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from .apl import APL

# One hue, light to dark, for magnitude; two categorical hues for identity. Light and dark steps
# are separate values from the same ramps, not an inversion of one another.
SEQUENTIAL = [
    "#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1",
    "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be",
    "#1757ac", "#0f4a96", "#0e3d7e",
]  # fmt: skip
# Fixed order, never cycled: a series keeps its hue whichever other series are present.
LIGHT = {
    "series": ("#257de0", "#f47230", "#00b894"),
    "surface": "#ffffff",
    "text": "#191919",
    "muted": "#666666",
}
DARK = {
    "series": ("#338ced", "#e76624", "#00a888"),
    "surface": "#191919",
    "text": "#efefef",
    "muted": "#9c9c9c",
}


def _theme(dark: bool) -> dict[str, Any]:
    return DARK if dark else LIGHT


def _style(ax, theme: dict[str, Any]) -> None:
    """Recede the frame so the data is what the eye lands on."""
    ax.set_facecolor(theme["surface"])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(theme["muted"])
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=theme["muted"], labelsize=8, width=0.8)
    ax.xaxis.label.set_color(theme["text"])
    ax.yaxis.label.set_color(theme["text"])


def ramachandran(
    apl: APL,
    key: str,
    out: Path,
    dark: bool = False,
    coarsen: int = 4,
) -> Path:
    """Draw one APL as a Ramachandran histogram: the figure chapter 4 lost.

    ``coarsen`` bins degrees together for display only; the table itself stays at one degree.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    theme = _theme(dark)
    dense = apl.dense()
    size = dense.shape[0] // coarsen
    grid = dense[: size * coarsen, : size * coarsen].reshape(size, coarsen, size, coarsen)
    grid = grid.sum(axis=(1, 3))

    # Empty cells take the surface colour rather than the ramp's lightest step, so "no
    # observation here" never reads as "a little density here".
    cmap = LinearSegmentedColormap.from_list("apl", SEQUENTIAL).with_extremes(
        under=theme["surface"]
    )

    figure, ax = plt.subplots(figsize=(3.6, 3.2), dpi=300)
    figure.patch.set_facecolor(theme["surface"])
    extent = (-180, 180, -180, 180)
    ax.imshow(
        grid.T,
        origin="lower",
        extent=extent,
        cmap=cmap,
        vmin=np.nextafter(0, 1),
        vmax=grid.max(),
        interpolation="nearest",
        aspect="equal",
    )
    _style(ax, theme)
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_xlabel("phi (degrees)", fontsize=9)
    ax.set_ylabel("psi (degrees)", fontsize=9)
    residue, ss = key.split(":")[1][0], key.split(":")[1][1:]
    ax.set_title(
        f"Backbone torsions of {residue} in state {ss}",
        fontsize=10,
        color=theme["text"],
        pad=6,
    )
    phi, psi = apl.mode()
    ax.annotate(
        f"mode ({phi:.0f}, {psi:.0f})",
        xy=(phi, psi),
        xytext=(6, 6),
        textcoords="offset points",
        fontsize=7,
        color=theme["text"],
    )
    figure.text(
        0.01,
        0.01,
        f"{apl.n_observations:,} observations; {coarsen}-degree display bins",
        fontsize=6,
        color=theme["muted"],
    )
    figure.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, facecolor=theme["surface"])
    plt.close(figure)
    return out


def energy_slice(
    slice_,
    out: Path,
    dark: bool = False,
    apl_mode: tuple[float, float] | None = None,
    note: str | None = None,
) -> Path:
    """Draw one residue's phi/psi energy slice: the force field's own Ramachandran plot.

    Energy is shown on a log scale measured from the slice's own minimum, because a clash is
    worth 1e12 and would otherwise flatten everything else to one colour.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    theme = _theme(dark)
    values = np.log10(slice_.energy - slice_.energy.min() + 1.0)
    # A single clash elsewhere in the chain is worth 1e27, which would put every torsion this
    # slice can reach into one colour. Clipping at a high percentile keeps the accessible region
    # readable; the caveat on the figure says so.
    ceiling = float(np.percentile(values, 92))
    cmap = LinearSegmentedColormap.from_list("energy", list(reversed(SEQUENTIAL)))

    figure, ax = plt.subplots(figsize=(3.9, 3.2), dpi=300)
    figure.patch.set_facecolor(theme["surface"])
    image = ax.imshow(
        values.T,
        origin="lower",
        extent=(-180, 180, -180, 180),
        cmap=cmap,
        interpolation="nearest",
        aspect="equal",
        vmin=0.0,
        vmax=ceiling,
    )
    bar = figure.colorbar(image, ax=ax, fraction=0.046, pad=0.04)
    bar.set_label("log10(energy above the slice minimum)", fontsize=7, color=theme["text"])
    bar.ax.tick_params(colors=theme["muted"], labelsize=7)

    phi, psi, best = slice_.minimum
    ax.plot(
        phi,
        psi,
        "o",
        markersize=8,
        markerfacecolor="none",
        markeredgecolor=theme["series"][1],
        markeredgewidth=1.6,
    )
    ax.annotate(
        "lowest here",
        xy=(phi, psi),
        xytext=(16, -26),
        textcoords="offset points",
        fontsize=7,
        color=theme["text"],
        arrowprops={"arrowstyle": "-", "color": theme["muted"], "lw": 0.6},
    )
    if apl_mode is not None:
        ax.plot(
            apl_mode[0],
            apl_mode[1],
            "s",
            markersize=8,
            markerfacecolor="none",
            markeredgecolor=theme["series"][2],
            markeredgewidth=1.6,
        )
        ax.annotate(
            "APL mode",
            xy=apl_mode,
            xytext=(18, 20),
            textcoords="offset points",
            fontsize=7,
            color=theme["text"],
            arrowprops={"arrowstyle": "-", "color": theme["muted"], "lw": 0.6},
        )

    _style(ax, theme)
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_xlabel("phi (degrees)", fontsize=9)
    ax.set_ylabel("psi (degrees)", fontsize=9)
    ax.set_title(
        f"Energy over residue {slice_.residue}'s torsions", fontsize=10, color=theme["text"], pad=6
    )
    caveat = f"every other torsion fixed; colour clipped at 1e{ceiling:.0f} above the minimum"
    if note:
        caveat = f"{note}; {caveat}"
    figure.text(0.01, 0.015, caveat, fontsize=5.5, color=theme["muted"])
    figure.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, facecolor=theme["surface"])
    plt.close(figure)
    return out


def funnel(scan, out: Path, dark: bool = False, note: str | None = None, log: bool = True) -> Path:
    """Energy against distance from the native structure, one dot per sampled conformation.

    A funnel slopes down to the left: structures closer to the answer score lower. A flat or
    rising cloud means the energy function cannot tell the search which way to go.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    theme = _theme(dark)
    figure, ax = plt.subplots(figsize=(4.3, 3.1), dpi=300)
    figure.patch.set_facecolor(theme["surface"])
    ax.scatter(
        scan.rmsd,
        scan.energy,
        s=26,
        color=theme["series"][0],
        edgecolors=theme["surface"],
        linewidths=1.0,
        alpha=0.9,
    )
    # Failed minimisations sit several orders of magnitude above the converged population and
    # would otherwise flatten it onto the axis. Symlog keeps both visible, negatives included.
    if log:
        ax.set_yscale("symlog", linthresh=100)
    _style(ax, theme)
    ax.grid(axis="y", color=theme["muted"], alpha=0.2, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("CA-RMSD from the native structure (angstrom)", fontsize=9)
    ax.set_ylabel("energy (kcal/mol)", fontsize=9)
    ax.set_title(
        "Does lower energy mean closer to native?", fontsize=10, color=theme["text"], pad=6
    )
    ax.annotate(
        f"rank correlation {scan.correlation():+.2f}",
        xy=(0.02, 0.04),
        xycoords="axes fraction",
        ha="left",
        va="bottom",
        fontsize=8,
        color=theme["text"],
    )
    caveat = "each point a local minimum" if scan.minimised else "each point an APL sample"
    if log:
        caveat = f"{caveat}; symmetric log scale on energy"
    if note:
        caveat = f"{note}; {caveat}"
    figure.text(0.01, 0.01, caveat, fontsize=6, color=theme["muted"])
    figure.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, facecolor=theme["surface"])
    plt.close(figure)
    return out


def read_generations(path: Path) -> list[dict[str, Any]]:
    """Read a run's per-generation log."""
    with path.open() as handle:
        return [json.loads(line) for line in handle if line.strip()]


def convergence(
    records: list[dict[str, Any]],
    out: Path,
    dark: bool = False,
    note: str | None = None,
) -> Path:
    """Plot how the population's energy falls, as chapter 5 did."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    theme = _theme(dark)
    generations = [r["generation"] for r in records]
    best = [r["best_energy"] for r in records]
    pockets = [r["mean_pocket_energy"] for r in records]

    figure, ax = plt.subplots(figsize=(4.2, 3.0), dpi=300)
    figure.patch.set_facecolor(theme["surface"])
    blue, orange = theme["series"][:2]
    # Both series are energies in the same units, so they share one axis.
    ax.plot(generations, pockets, color=orange, linewidth=2.0, solid_capstyle="round")
    ax.plot(generations, best, color=blue, linewidth=2.0, solid_capstyle="round")
    ax.set_yscale("symlog", linthresh=10)
    _style(ax, theme)
    ax.grid(axis="y", color=theme["muted"], alpha=0.2, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("generation", fontsize=9)
    ax.set_ylabel("energy (kcal/mol)", fontsize=9)
    ax.set_title("Population energy over a run", fontsize=10, color=theme["text"], pad=6)

    # Named at their ends rather than in a legend, so identity never rests on colour alone.
    for values, label in ((pockets, "pocket mean"), (best, "best")):
        ax.annotate(
            label,
            xy=(generations[-1], values[-1]),
            xytext=(4, 0),
            textcoords="offset points",
            fontsize=8,
            color=theme["text"],
            va="center",
        )
    ax.margins(x=0.16)
    figure.text(0.01, 0.01, "symmetric log scale on energy", fontsize=6, color=theme["muted"])
    figure.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, facecolor=theme["surface"])
    plt.close(figure)
    return out


def compare(
    runs: list[tuple[str, list[dict[str, Any]]]],
    out: Path,
    dark: bool = False,
    note: str | None = None,
    x: str = "evaluations",
) -> Path:
    """Overlay the best-energy curves of several runs against a common budget axis.

    Runs are compared against evaluations rather than generations by default: a schedule that
    changes how much work a generation does would otherwise be compared against a moving ruler.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(runs) > len(LIGHT["series"]):
        raise ValueError(f"only {len(LIGHT['series'])} series hues are defined, never cycled")

    theme = _theme(dark)
    figure, ax = plt.subplots(figsize=(4.4, 3.0), dpi=300)
    figure.patch.set_facecolor(theme["surface"])

    for (label, records), colour in zip(runs, theme["series"], strict=False):
        horizontal = [r[x] for r in records]
        best = [r["best_energy"] for r in records]
        ax.plot(horizontal, best, color=colour, linewidth=2.0, solid_capstyle="round")
        ax.annotate(
            label,
            xy=(horizontal[-1], best[-1]),
            xytext=(4, 0),
            textcoords="offset points",
            fontsize=8,
            color=theme["text"],
            va="center",
        )

    ax.set_yscale("symlog", linthresh=10)
    _style(ax, theme)
    ax.grid(axis="y", color=theme["muted"], alpha=0.2, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel(x.replace("_", " "), fontsize=9)
    ax.set_ylabel("best energy (kcal/mol)", fontsize=9)
    ax.set_title("Best energy against a fixed budget", fontsize=10, color=theme["text"], pad=6)
    ax.margins(x=0.22)
    caveat = "symmetric log scale on energy"
    if note:
        caveat = f"{caveat}; {note}"
    figure.text(0.01, 0.01, caveat, fontsize=6, color=theme["muted"])
    figure.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, facecolor=theme["surface"])
    plt.close(figure)
    return out


def comparison_table(summaries: list[dict[str, Any]]) -> str:
    """One row per run: what was varied, and what came of it."""
    lines = ["run,jump_factor,best_energy_kcal_mol,ca_rmsd_angstrom,generations,evaluations"]
    for summary in summaries:
        result, config = summary["result"], summary["config"]
        rmsd = result.get("rmsd_ca_angstrom")
        lines.append(
            f"{summary['target']['name']},{config['params']['jump_factor']},"
            f"{result['best_energy']:.2f},"
            f"{'' if rmsd is None else f'{rmsd:.2f}'},"
            f"{result['generations']},{result['evaluations']}"
        )
    return "\n".join(lines)


def generations_table(records: list[dict[str, Any]], every: int = 25) -> str:
    """The same data as text, for readers who cannot use the figure."""
    lines = ["generation,best_energy,mean_pocket_energy,jump_radius,evaluations"]
    for record in records:
        if record["generation"] % every == 0 or record is records[-1]:
            lines.append(
                f"{record['generation']},{record['best_energy']:.2f},"
                f"{record['mean_pocket_energy']:.2f},{record['jump_radius']:.1f},"
                f"{record['evaluations']}"
            )
    return "\n".join(lines)
