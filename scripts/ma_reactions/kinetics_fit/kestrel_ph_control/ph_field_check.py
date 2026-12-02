"""pH field check of a live pH control run, from the reconstructed fields.

    python3 ph_field_check.py NAME TIMES [SAVE]

NAME is a case under runs/ and TIMES is the list given to reconstructPar
(alpha.liquid, pH, NH3.liquid, NH4.liquid and Hcell at each; C and V at the
last). SAVE is the list of times whose full fields are kept (65, 80 and the
last if not given). The set point, the probe point and the base point are
read from the case's constant/microbeUpdateProperties.

The pH field is the solver's own: set at every pH update in each cell with
liquid (alpha.liquid >= 1e-6) and left at 7.0 elsewhere; cells below that
liquid fraction are left out here. Statistics are by liquid volume
(alpha.liquid x cell volume); the extremes are over cells that are mostly
liquid (alpha.liquid > 0.5). pH differences are printed in mpH (0.001 pH)
from the set point. Total ammonia N = NH3 + NH4 in mol/m3 at rho 1000.
y is up. The full fields at the SAVE times go to ph_fields_<t>.npz and the
cell centres and volumes to ph_mesh.npz, for plotting.
"""

import os
import re
import sys

import numpy as np

ROOT = os.environ.get("PH_RUNS", "/scratch/nwimer/agent/accelerate/runs")
NAME = sys.argv[1]
TIMES = sys.argv[2].split(",")
CASE = os.path.join(ROOT, NAME)
SAVE = (
    set(sys.argv[3].split(","))
    if len(sys.argv) > 3
    else {"65", "80", TIMES[-1]}
)
SHELLS = [0.0, 0.03, 0.06, 0.10, 0.20, 0.40, 9.9]


def entry(text, key, default=None):
    m = re.search(r"^\s*%s\s+([^;]+);" % re.escape(key), text, re.M)
    return m.group(1).strip() if m else default


def point(s):
    return np.array(s.strip("() ").split(), float)


def read_internal(path, n=None):
    with open(path) as fh:
        txt = fh.read()
    m = re.search(
        r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt
    )
    if not m:
        u = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
        if u and n is not None:
            return np.full(n, float(u.group(1)))
        raise ValueError(f"{path}: internalField is not a list")
    k = int(m.group(2))
    body = txt[m.end() : txt.index("\n)", m.end())]
    if m.group(1) == "vector":
        return np.array(
            body.replace("(", " ").replace(")", " ").split(), float
        ).reshape(k, 3)
    a = np.array(body.split(), float)
    assert a.size == k, (path, a.size, k)
    return a


def wq(x, w, qs):
    """Quantiles of x by weight w."""
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    cw = cw / cw[-1]
    return [x[o][min(int(np.searchsorted(cw, q)), len(x) - 1)] for q in qs]


def wm(x, w, m):
    """Mean of x over mask m by weight w; nan with no liquid there."""
    return (w[m] * x[m]).sum() / w[m].sum() if w[m].sum() > 0 else float("nan")


def at(i):
    return f"({C[i, 0]:+.3f} {C[i, 1]:+.3f} {C[i, 2]:+.3f})"


with open(os.path.join(CASE, "constant", "microbeUpdateProperties")) as fh:
    props = fh.read()
SET = float(entry(props, "pH_hold"))
PROBE = point(entry(props, "pH_probe"))
BASE = point(entry(props, "base_point"))
RADIUS = float(entry(props, "base_radius", "0.03"))

C = read_internal(os.path.join(CASE, TIMES[-1], "C"))
V = read_internal(os.path.join(CASE, TIMES[-1], "V"))
n = len(V)
rad = np.hypot(C[:, 0], C[:, 2])
d_base = np.linalg.norm(C - BASE, axis=1)
d_probe = np.linalg.norm(C - PROBE, axis=1)
ip = int(np.argmin(d_probe))
in_base = d_base <= RADIUS
ball = d_probe <= 0.025
np.savez_compressed(
    os.path.join(CASE, "ph_mesh.npz"), C=C.astype("f4"), V=V.astype("f4")
)

print(f"case {NAME}: {n} cells, set point {SET:g}")
print(
    f"probe point ({PROBE[0]:g} {PROBE[1]:g} {PROBE[2]:g}): nearest cell centre {at(ip)}, "
    f"{1e3 * d_probe[ip]:.1f} mm away; {int(ball.sum())} cells within 25 mm"
)
print(
    f"base point ({BASE[0]:g} {BASE[1]:g} {BASE[2]:g}): {int(in_base.sum())} cells within "
    f"{1e3 * RADIUS:.0f} mm, {1e6 * V[in_base].sum():.1f} mL; probe to base point "
    f"{np.linalg.norm(PROBE - BASE):.3f} m"
)

A, B, P, S = [], [], [], []
for tn in TIMES:
    d = os.path.join(CASE, tn)
    al = read_internal(os.path.join(d, "alpha.liquid"), n)
    ph = read_internal(os.path.join(d, "pH"), n)
    N = 1e6 * (
        read_internal(os.path.join(d, "NH3.liquid"), n) / 17.031
        + read_internal(os.path.join(d, "NH4.liquid"), n) / 18.039
    )
    hc = read_internal(os.path.join(d, "Hcell"), n)
    w = np.where(al >= 1e-6, np.clip(al, 0.0, 1.0) * V, 0.0)
    W = w.sum()
    liq = al > 0.5
    dev = 1e3 * (ph - SET)
    mean = (w * dev).sum() / W
    sd = np.sqrt((w * (dev - mean) ** 2).sum() / W)
    q = wq(dev, w, [0.001, 0.01, 0.5, 0.99, 0.999])
    lo = int(np.argmin(np.where(liq, dev, np.inf)))
    hi = int(np.argmax(np.where(liq, dev, -np.inf)))
    out = [100 * w[np.abs(dev) > th].sum() / W for th in (1, 5, 10, 20)]
    A.append(
        f"{tn:>5s} {mean:+7.2f} {sd:6.2f} "
        + " ".join(f"{v:+7.2f}" for v in q)
        + f" | {dev[lo]:+8.2f} {at(lo)} {d_base[lo]:.2f} | {dev[hi]:+8.2f} {at(hi)} "
        + f"{d_base[hi]:.2f} | "
        + " ".join(f"{v:6.2f}" for v in out)
    )

    nmean = (w * N).sum() / W
    row = (
        f"{tn:>5s} {wm(dev, w, in_base):+7.2f} {dev[in_base].max():+7.2f} "
        f"{wm(N, w, in_base) - nmean:+7.3f} {wm(al, V, in_base):5.2f} |"
    )
    for a, b in zip(SHELLS[:-1], SHELLS[1:]):
        m = (d_base >= a) & (d_base < b)
        ml = m & liq
        row += f" {wm(dev, w, m):+7.2f}/{dev[ml].max() if ml.any() else float('nan'):+7.2f}"
    B.append(row)

    P.append(
        f"{tn:>5s} {ph[ip]:.5f} {al[ip]:5.2f} {wm(ph, w, ball):.5f} "
        f"{SET + mean / 1e3:.5f}"
    )

    nq, hq = wq(N, w, [0.01, 0.99]), wq(hc, w, [0.01, 0.99])
    S.append(
        f"{tn:>5s} {nmean:9.3f} {nq[0]:9.3f} {nq[1]:9.3f} {N[liq].min():9.3f} "
        f"{N[liq].max():9.3f} | {(w * hc).sum() / W:9.3f} {hq[0]:9.3f} {hq[1]:9.3f} "
        f"{hc[liq].min():9.3f} {hc[liq].max():9.3f} | {W:.6f}"
    )

    if tn in SAVE:
        np.savez_compressed(
            os.path.join(CASE, f"ph_fields_{tn}.npz"),
            alpha=al.astype("f4"),
            pH=ph,
            N=N.astype("f4"),
            Hcell=hc.astype("f4"),
        )

print("\npH by liquid volume, mpH from the set point")
print(
    "    t    mean     sd    p0.1      p1     p50     p99   p99.9 |  lowest (al>0.5) at (x y z), "
    "m from base | highest (al>0.5) at (x y z), m from base | % liquid beyond 1, 5, 10, 20 mpH"
)
print("\n".join(A))
print(
    "\nnear the base point: mpH from the set point; N above the tank mean, mol/m3"
)
print(
    "    t  base cells: mean, max, N excess, liquid fraction | mean/max (al>0.5) in shells "
    + ", ".join(
        f"{100 * a:.0f}-{100 * b:.0f}"
        for a, b in zip(SHELLS[:-2], SHELLS[1:-1])
    )
    + f", >{100 * SHELLS[-2]:.0f} cm"
)
print("\n".join(B))
print(
    "\nat the probe: pH of the nearest cell, its liquid fraction, mean within 25 mm, tank mean"
)
print("\n".join(P))
print(
    "\ntotal ammonia N and Hcell, mol/m3: mean, p1, p99, min, max (al>0.5) each | liquid m3"
)
print("\n".join(S))

# where the lowest and the highest 1 % of the liquid sit at the last time
wet = al > 1e-3
ql = wq(dev, w, [0.01, 0.99])
print("")
for label, m in (
    ("lowest 1 %", (dev <= ql[0]) & wet),
    ("highest 1 %", (dev >= ql[1]) & wet),
):
    yq, rq = wq(C[m, 1], w[m], [0.1, 0.9]), wq(rad[m], w[m], [0.1, 0.9])
    print(
        f"{label} of the liquid at {TIMES[-1]} s: pH {SET + wm(dev, w, m) / 1e3:.5f}, height y "
        f"{wm(C[:, 1], w, m):.3f} m (10-90 %: {yq[0]:.3f} to {yq[1]:.3f}), radius "
        f"{wm(rad, w, m):.3f} m (10-90 %: {rq[0]:.3f} to {rq[1]:.3f}), "
        f"{wm(d_base, w, m):.3f} m from the base point"
    )
print(
    f"all liquid: height y {(w * C[:, 1]).sum() / W:.3f} m, radius {(w * rad).sum() / W:.3f} m, "
    f"{(w * d_base).sum() / W:.3f} m from the base point; top of the liquid (al>0.5) y "
    f"{C[liq, 1].max():.3f} m, bottom y {C[liq, 1].min():.3f} m"
)
i0 = int(np.argmin(np.where(wet, dev, np.inf)))
i1 = int(np.argmax(np.where(wet, dev, -np.inf)))
print(
    f"over every cell with al > 0.001 at {TIMES[-1]} s: lowest pH {ph[i0]:.5f} at {at(i0)} "
    f"al {al[i0]:.3f}; highest {ph[i1]:.5f} at {at(i1)} al {al[i1]:.3f}"
)
print(
    f"cells: {int(liq.sum())} with al > 0.5, {int((wet & ~liq).sum())} with 0.001 < al <= 0.5, "
    f"{int((al < 1e-6).sum())} with al < 1e-6 (pH left at 7.0)"
)
