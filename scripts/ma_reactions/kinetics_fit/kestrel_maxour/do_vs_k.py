"""Tank-mean dissolved oxygen of the max OUR runs against the sink's constant.

Usage: python -I do_vs_k.py <download root> <output dir> [bound mg/L]

Reads the liquidO2 and tankVolumes monitors of the max OUR runs at the base
point (as downloaded under <download root>/scratch/nwimer/agent/accelerate/
runs), which differ only in the oxygen constant K of the sink,
demand * C / (C + K), and writes do_vs_k.png and do_vs_k.txt. A run with no
monitors is left out and named in the table.

Left: dissolved oxygen against time. Right: its value at 100 s against K,
with the balance of a well-mixed tank,
kLa (C* - C) = demand C / (C + K). The optional third argument shades the
constants at or below it, for an upper bound on K found elsewhere.
"""

import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

root = Path(sys.argv[1]) / "scratch/nwimer/agent/accelerate/runs"
out = Path(sys.argv[2])
bound = float(sys.argv[3]) if len(sys.argv) > 3 else None
out.mkdir(parents=True, exist_ok=True)
CSAT = 8.091  # mg/L, saturated tank mean of the spin-up (spin0, 50-60 s)
DEMAND = 80.0  # mol/m3/h, the uniform our field of the runs
TRANSFER = 64.72  # mol/m3/h, kLa * C* of the spin-up (0.0711 1/s)
C = {
    "aqua1": "#0d6b4a",
    "aqua2": "#1baf7a",
    "aqua3": "#6fd3ae",
    "ink": "#0b0b0b",
    "ink2": "#52514e",
    "muted": "#898781",
    "grid": "#e1e0d9",
    "axis": "#c3c2b7",
    "surface": "#fcfcfb",
}
# case, K in mg/L, colour, line style, width. One hue, darker for a smaller
# constant; the sink of the earlier production runs in grey.
RUNS = [
    ("rx_maxour80_k003", 0.03, C["aqua1"], "-", 2.0),
    ("rx_maxour80", 0.1, C["aqua2"], "-", 2.0),
    ("rx_maxour80_k02", 0.2, C["aqua3"], "-", 2.0),
    ("rx_maxour80_old", 3.6, C["muted"], (0, (7, 2, 1.5, 2)), 1.4),
]


def monitor(case, name):
    """All rows of a monitor, restarts joined in time order."""
    rows = []
    base = root / case / "postProcessing" / name
    if not base.exists():
        return np.empty((0, 2))
    for d in sorted(base.iterdir(), key=lambda p: float(p.name)):
        for f in d.glob("*.dat"):
            for line in f.read_text().splitlines():
                if line and not line.startswith("#"):
                    rows.append([float(x) for x in line.split()])
    a = np.array(rows)
    return (
        a[np.argsort(a[:, 0], kind="stable")] if len(a) else np.empty((0, 2))
    )


def do_series(case):
    """(t, DO % of saturation) up to 100 s."""
    o2, vol = monitor(case, "liquidO2"), monitor(case, "tankVolumes")
    if not len(o2) or not len(vol):
        return np.array([]), np.array([])
    m = o2[:, 0] <= 100.0 + 1e-6
    v = np.interp(o2[m, 0], vol[:, 0], vol[:, 1])
    return o2[m, 0], 100.0 * 1e6 * o2[m, 1] / v / CSAT


def well_mixed(k):
    """Settled DO, % of saturation, of a well-mixed tank; k in mg/L."""
    k = np.asarray(k, dtype=float) / CSAT
    b = DEMAND - TRANSFER + TRANSFER * k
    return (
        100.0 * (np.sqrt(b * b + 4.0 * TRANSFER**2 * k) - b) / (2.0 * TRANSFER)
    )


def settled(t, d):
    """Value an exponential through the last 15 s tends to, or nan."""
    m = t >= 85.0
    if m.sum() < 20 or t[-1] < 99.0:
        return float("nan")
    best = (np.inf, float("nan"))
    for cinf in np.linspace(0.0, d[m].min() - 1e-3, 400):
        y = np.log(d[m] - cinf)
        p = np.polyfit(t[m], y, 1)
        r = float(np.sum((np.exp(np.polyval(p, t[m])) + cinf - d[m]) ** 2))
        if r < best[0]:
            best = (r, float(cinf))
    return best[1]


plt.rcParams.update(
    {
        "figure.facecolor": C["surface"],
        "axes.facecolor": C["surface"],
        "savefig.facecolor": C["surface"],
        "axes.edgecolor": C["axis"],
        "axes.labelcolor": C["ink2"],
        "xtick.color": C["muted"],
        "ytick.color": C["muted"],
        "axes.grid": True,
        "grid.color": C["grid"],
        "grid.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 10,
        "legend.frameon": False,
        "figure.dpi": 120,
    }
)
fig, (ax, bx) = plt.subplots(
    1, 2, figsize=(11.6, 4.7), gridspec_kw={"width_ratios": [1.0, 1.0]}
)

# ------------------------------------------------- DO against time
rows = []
ends = []
for case, k, col, ls, lw in RUNS:
    t, d = do_series(case)
    if not len(t):
        rows.append((case, k, None))
        continue
    ax.plot(t, d, color=col, ls=ls, lw=lw)
    last = (t >= 90.0) & (t <= 100.0 + 1e-6)
    done = t[-1] >= 99.9 and last.sum() > 5
    slope = np.polyfit(t[last], d[last], 1)[0] * 10.0 if done else np.nan
    rows.append(
        (
            case,
            k,
            dict(
                end=d[-1],
                t_end=t[-1],
                mean=d[last].mean() if done else np.nan,
                slope=slope,
                settled=settled(t, d),
                col=col,
            ),
        )
    )
    ends.append((d[-1], t[-1], k))
ax.set_yscale("log")
ax.set_ylim(1, 115)
ax.set_yticks([1, 2, 5, 10, 20, 50, 100])
ax.set_yticklabels(["1", "2", "5", "10", "20", "50", "100"])
ax.minorticks_off()
ax.set_xlim(59, 115)
ax.set_xticks(range(60, 101, 10))
# labels at the end of each line, pushed apart on the log axis
ends.sort()
ypos = []
for v, _, _ in ends:
    ypos.append(v if not ypos else max(v, ypos[-1] * 1.32))
for (v, te, k), y in zip(ends, ypos):
    ax.annotate(
        f"{k:g} mg/L: {v:.1f} %",
        (te, v),
        (101.6, y),
        textcoords="data",
        va="center",
        fontsize=9,
        color=C["ink2"],
        arrowprops=dict(
            arrowstyle="-", color=C["axis"], lw=0.7, shrinkA=0, shrinkB=2
        ),
    )
ax.set_xlabel("time (s); reaction switched on at 60 s")
ax.set_ylabel("tank-mean dissolved O2 (% of saturation, log scale)")
ax.set_title(
    "Against time, by the sink's constant",
    loc="left",
    fontsize=10.5,
    fontweight="bold",
    color=C["ink"],
)

# ---------------------------------------- DO at the end against K
kk = np.geomspace(0.01, 6.0, 300)
if bound is not None:
    bx.axvspan(0.01, bound, color=C["aqua2"], alpha=0.08, lw=0)
    bx.text(
        0.0112,
        55.5,
        f"constants the data allow,\nup to about {bound:g} mg/L",
        fontsize=8.5,
        color=C["ink2"],
        va="top",
    )
bx.plot(kk, well_mixed(kk), color=C["ink2"], lw=1.4, label="well-mixed tank")
first = True
for case, k, r in rows:
    if r is None or r["t_end"] < 99.9:
        continue
    bx.plot(
        [k],
        [r["end"]],
        "o",
        ms=8,
        mfc=r["col"],
        mec=C["surface"],
        mew=1.5,
        zorder=3,
        label="CFD, at 100 s" if first else None,
    )
    first = False
    bx.annotate(
        f"{r['end']:.1f} %",
        (k, r["end"]),
        (-7, 6),
        textcoords="offset points",
        ha="right",
        fontsize=9,
        color=C["ink2"],
    )
bx.set_xscale("log")
bx.set_xlim(0.01, 6.0)
bx.set_xticks([0.01, 0.03, 0.1, 0.3, 1, 3])
bx.set_xticklabels(["0.01", "0.03", "0.1", "0.3", "1", "3"])
bx.minorticks_off()
bx.set_ylim(0, 58)
bx.set_xlabel("oxygen constant K of the sink (mg/L)")
bx.set_ylabel("tank-mean dissolved O2 at 100 s (% of saturation)")
bx.legend(loc="center left", bbox_to_anchor=(0.0, 0.62), fontsize=9)
bx.set_title(
    "At 100 s, against the constant",
    loc="left",
    fontsize=10.5,
    fontweight="bold",
    color=C["ink"],
)
fig.suptitle(
    "Dissolved oxygen at the base point for a demand of 80 mol/m³/h "
    "(1000 L, 166 rpm, 410 SLPM), by the oxygen constant of the sink",
    x=0.008,
    ha="left",
    fontsize=11,
    fontweight="bold",
    color=C["ink"],
)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(out / "do_vs_k.png")
plt.close(fig)

# -------------------------------------------------------------- table
txt = [
    "max OUR runs at the base point: tank-mean dissolved O2, % of "
    "saturation (8.091 mg/L)",
    "sink: demand * C / (C + K), demand 80 mol/m3/h; well-mixed balance "
    "with kLa * C* = 64.72 mol/m3/h",
    "",
    "run".ljust(20)
    + "K mg/L   at end   mean 90-100 s   per 10 s   settles at"
    + "   well-mixed",
]
for case, k, r in rows:
    wm = float(well_mixed(k))
    if r is None:
        txt.append(
            case.ljust(20)
            + f"{k:6g}   no monitors downloaded".ljust(56)
            + f"{wm:10.1f}"
        )
        continue
    txt.append(
        case.ljust(20)
        + f"{k:6g} {r['end']:8.1f} {r['mean']:15.1f} {r['slope']:+10.2f}"
        + f" {r['settled']:12.1f} {wm:12.1f}"
        + ("" if r["t_end"] >= 99.9 else f"   (ends at {r['t_end']:.1f} s)")
    )
txt += [
    "",
    "per 10 s: slope of a line through the last 10 s. settles at: the value "
    "an exponential",
    "through 85 to 100 s tends to. well-mixed: the settled value of the "
    "balance",
    "kLa (C* - C) = demand C / (C + K).",
]
(out / "do_vs_k.txt").write_text("\n".join(txt) + "\n")
print("\n".join(txt))
print("\nwrote", out / "do_vs_k.png")
