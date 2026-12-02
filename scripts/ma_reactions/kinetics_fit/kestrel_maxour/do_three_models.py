"""Tank-mean dissolved oxygen of the three reaction models at the base point.

Usage: python -I do_three_models.py <download root> <output dir>

Reads the liquidO2 and tankVolumes monitors of the runs (as downloaded under
<download root>/scratch/nwimer/agent/accelerate/runs) and writes
do_three_models.png and do_three_models.txt. A run with no monitors is left
out and named in the table.
"""

import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

root = Path(sys.argv[1]) / "scratch/nwimer/agent/accelerate/runs"
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
CSAT = 8.091  # mg/L, saturated tank mean of the spin-up (spin0, 50-60 s)
C = {
    "blue": "#2a78d6",
    "orange": "#eb6834",
    "aqua": "#1baf7a",
    "ink": "#0b0b0b",
    "ink2": "#52514e",
    "muted": "#898781",
    "grid": "#e1e0d9",
    "axis": "#c3c2b7",
    "surface": "#fcfcfb",
}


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


def do_series(*cases):
    """(t, DO % of saturation) for cases chained in time."""
    ts, ds = [], []
    for case in cases:
        o2, vol = monitor(case, "liquidO2"), monitor(case, "tankVolumes")
        if not len(o2) or not len(vol):
            continue
        v = np.interp(o2[:, 0], vol[:, 0], vol[:, 1])
        keep = o2[:, 0] > (ts[-1][-1] if ts else -1.0)
        ts.append(o2[keep, 0])
        ds.append(100.0 * 1e6 * o2[keep, 1] / v[keep] / CSAT)
    if not ts:
        return np.array([]), np.array([])
    return np.concatenate(ts), np.concatenate(ds)


def old_meml():
    # rx_meml (no O2 floor) only supplies 60-60.2 s; rx_meml_k01 has the floor from 60.2 s
    t0, d0 = do_series("rx_meml")
    t1, d1 = do_series("rx_meml_k01")
    m = t0 <= 60.2
    return np.concatenate([t0[m], t1]), np.concatenate([d0[m], d1])


# label, colour, line style, width, series
LINES = [
    ("EMM, refit (set G)", C["blue"], "-", 2.0, do_series("rx_emm_setG")),
    ("MEML, refit (set F)", C["orange"], "-", 2.0, do_series("rx_meml_setF")),
    ("Max OUR, 80 mol/m³/h", C["aqua"], "-", 2.0, do_series("rx_maxour80")),
    (
        "EMM, older kinetics",
        C["muted"],
        (0, (5, 2)),
        1.4,
        do_series("rx_emm", "rx_emm_k01"),
    ),
    ("MEML, older kinetics", C["muted"], (0, (1.5, 1.5)), 1.4, old_meml()),
]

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
fig, ax = plt.subplots(figsize=(8.6, 4.6))
ends = []
# the max OUR line lies on the MEML line: dash it so both show, and zoom on the end
zoom = ax.inset_axes([0.27, 0.56, 0.28, 0.36])
for label, col, ls, lw, (t, d) in LINES:
    if not len(t):
        continue
    m = t <= 100.0 + 1e-6
    main_ls = (0, (4, 2.5)) if label.startswith("Max OUR") else ls
    ax.plot(t[m], d[m], color=col, ls=main_ls, lw=lw, label=label)
    ends.append([d[m][-1], label.split(",")[0]])
    if col != C["muted"]:
        z = m & (t >= 88.0)
        zoom.plot(t[z], d[z], color=col, lw=1.8)
zy = []
for v, _ in sorted(e for e in ends if e[0] < 9.0):
    zy.append(v if not zy else max(v, zy[-1] + 0.36))
    zoom.annotate(
        f"{v:.1f}",
        (100.0, zy[-1]),
        (4, 0),
        textcoords="offset points",
        va="center",
        fontsize=8,
        color=C["ink2"],
        annotation_clip=False,
    )
zoom.set_xlim(88, 100)
zoom.set_ylim(5, 9)
zoom.set_xticks([88, 92, 96, 100])
zoom.set_yticks([5, 6, 7, 8, 9])
zoom.tick_params(labelsize=8, length=2)
zoom.set_title(
    "last 12 s, %", fontsize=8.5, color=C["ink2"], loc="left", pad=3
)
# value labels at 100 s, pushed apart where the lines end close together
ends.sort()
ypos = []
for v, _ in ends:
    ypos.append(v if not ypos else max(v, ypos[-1] + 4.6))
for (v, name), y in zip(ends, ypos):
    ax.annotate(
        f"{name} {v:.1f} %",
        (100.0, v),
        (102.6, y),
        textcoords="data",
        va="center",
        fontsize=9,
        color=C["ink2"],
        arrowprops=dict(
            arrowstyle="-", color=C["axis"], lw=0.7, shrinkA=0, shrinkB=2
        ),
    )
ax.set_xlim(59, 113)
ax.set_xticks(range(60, 101, 10))
ax.set_ylim(0, 105)
ax.set_xlabel("time (s); reaction switched on at 60 s")
ax.set_ylabel("tank-mean dissolved O2 (% of saturation)")
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.0))
ax.text(
    102.6,
    40.5,
    "older kinetics: still\nfalling at 100 s",
    fontsize=8.5,
    color=C["muted"],
    va="bottom",
    ha="left",
)
ax.set_title(
    "Dissolved oxygen at the base point, by reaction model (1000 L, 166 rpm, 410 SLPM)",
    loc="left",
    fontsize=11,
    fontweight="bold",
    color=C["ink"],
)
fig.tight_layout()
fig.savefig(out / "do_three_models.png")
plt.close(fig)

times = [60.2, 65, 70, 75, 80, 85, 90, 95, 100]
txt = [
    "tank-mean dissolved O2, % of saturation (8.091 mg/L)",
    "",
    "run".ljust(26) + "".join(f"{x:>8g}" for x in times) + "   mean 90-100 s",
]
for label, _, _, _, (t, d) in LINES:
    name = label.replace("³", "3")
    if not len(t):
        txt.append(name.ljust(26) + "  no monitors downloaded")
        continue
    cells = [
        (
            f"{np.interp(x, t, d):8.1f}"
            if t[0] <= x <= t[-1] + 0.05
            else "       -"
        )
        for x in times
    ]
    m = (t >= 90.0) & (t <= 100.0 + 1e-6)
    txt.append(
        name.ljust(26)
        + "".join(cells)
        + (f"   {d[m].mean():.1f}" if m.sum() > 5 else "   -")
    )
txt.append("")
txt.append(
    "Older kinetics: both runs were still falling at 100 s. Their settled values, from the"
)
txt.append(
    "continuation to 140 s, are 26.0 % (EMM) and 19.0 % (MEML). The older EMM run had no O2"
)
txt.append(
    "floor on its sink before 100 s (rx_emm), then the floor from 100 s (rx_emm_k01)."
)
(out / "do_three_models.txt").write_text("\n".join(txt) + "\n")
print("\n".join(txt))
print("\nwrote", out / "do_three_models.png")
