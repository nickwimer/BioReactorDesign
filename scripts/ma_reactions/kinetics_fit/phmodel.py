"""0D copy of putidaFoam's acid-base model and of its base dose.

The solver finds the pH of a cell from a charge balance (``phModel.C``,
``phReact.H``) over three totals, all in mol/L here:

- phosphate (H2PO4- and HPO4 2-), with a spectator cation ``Z`` chosen so
  that the phosphate alone sits at pH 7;
- ammonia (NH3 and NH4+);
- ``Hcell``, the running total of acid the ML kinetics have released. It
  enters as a fully dissociated acid and is used only with ``use_ml``.

The balance has no other anion. Ammonium that is in the medium from the
start therefore has nothing to pair with except ``Hcell``: its starting
value sets the starting pH (see ``hcell_for_ph``).

Base enters at each biology update as ammonia, the same concentration in
every cell. ``fixed_dose`` is the amount the solver adds from
``base_flowrate``. ``ammonia_for_ph`` is the amount it adds with a
``pH_hold`` entry in ``microbeUpdateProperties``: what brings the liquid to
that pH after the acid of the update.

``activity=False`` follows the solver of this branch. ``activity=True``
follows the version with the ionic-strength correction (Davies below 0.5
mol/L, none above), which the reacting 1000 L runs were built with.
"""

import numpy as np

KA_P = 6.2e-8  # H2PO4- <-> HPO4 2-
KA_N = 5.56e-10  # NH4+ <-> NH3
KW = 1.0e-14
CHARGES = np.array([0.0, 1.0, 2.0])
MW_NH3, MW_NH4, MW_H2PO4, MW_HPO4 = 17.031, 18.039, 96.98, 95.98


def _activity(ionic):
    """Activity coefficients for charges 0, 1 and 2 (``activity``)."""
    if ionic > 0.5:
        return np.ones(3)
    root = np.sqrt(ionic)
    return 10.0 ** (-0.51 * CHARGES**2 * (root / (1.0 + root) - 0.3 * ionic))


def _spectators(phosphate, a):
    """Cation that balances the phosphate at pH 7 (``getSpectatorsNonBio``)."""
    h = 1.0e-7
    den = h * a[2] + KA_P * a[1]
    z = (
        h / a[1]
        - phosphate * h * a[2] / den
        - 2.0 * phosphate * KA_P * a[1] / den
        - KW / (h * a[1])
    )
    return -z


def _ionic(h, phosphate, ammonia, z, acid, a):
    den = h * a[2] + KA_P * a[1]
    return 0.5 * (
        h / a[1]
        + ammonia * h / (h + KA_N * a[1])
        + phosphate * h * a[2] / den
        + 4.0 * phosphate * KA_P * a[1] / den
        + KW / (a[1] * h)
        + z
        + acid / a[1]
    )


def _charge(h, phosphate, ammonia, z, acid, a):
    den = h * a[2] + KA_P * a[1]
    return (
        h / a[1]
        + ammonia * h / (h + KA_N * a[1])
        - phosphate * h * a[2] / den
        - 2.0 * phosphate * KA_P * a[1] / den
        - KW / (h * a[1])
        + z
        - acid
    )


def _solve_h(phosphate, ammonia, z, acid, a):
    """Root of the charge balance; the charge rises with h."""
    lo, hi = -14.0, 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _charge(10.0**mid, phosphate, ammonia, z, acid, a) > 0.0:
            hi = mid
        else:
            lo = mid
    return 10.0 ** (0.5 * (lo + hi))


def ph_of_totals(phosphate, ammonia, hcell=0.0, use_ml=True, activity=False):
    """pH of a liquid from its totals in mol/L, as ``phReact.H`` finds it.

    Without ``use_ml`` the solver leaves ``Hcell`` out of the balance.
    """
    acid = hcell if use_ml else 0.0
    one = np.ones(3)
    if not activity:
        z = _spectators(phosphate, one)
        return -np.log10(_solve_h(phosphate, ammonia, z, acid, one))
    # spectator cation with activities found for the phosphate alone
    a, z, z_new, n = one, _spectators(phosphate, one), 1.0, 0
    while abs(z - z_new) >= 1e-6 and n <= 10:
        if n > 0:
            z = z_new
        a = _activity(_ionic(1e-7, phosphate, 0.0, z, 0.0, a))
        z_new = _spectators(phosphate, a)
        n += 1
    z, a = z_new, one
    h_old, h, n = 1e-15, 1.0, 0
    while abs(np.log10(h_old) - np.log10(h)) >= 1e-8 and n <= 10:
        if n > 0:
            h_old = h
        h_old = max(h_old, 1e-14)
        a = _activity(_ionic(h_old, phosphate, ammonia, z, acid, a))
        h = _solve_h(phosphate, ammonia, z, acid, a)
        n += 1
    return -np.log10(h)


def ammonia_for_ph(
    ph_set, phosphate, ammonia, hcell=0.0, use_ml=True, activity=False
):
    """Ammonia (mol/L) to add so that the liquid reaches ``ph_set``.

    This is the base dose of a ``pH_hold`` entry (``ammoniaForPH``). Zero
    if the liquid is already at or above ``ph_set``; ``nan`` if no amount of
    ammonia gets there.
    """

    def ph(extra):
        return ph_of_totals(
            phosphate, ammonia + extra, hcell, use_ml, activity
        )

    if ph(0.0) >= ph_set:
        return 0.0
    lo, hi = 0.0, 1.0e-3
    while ph(hi) < ph_set:
        lo, hi = hi, 2.0 * hi
        if hi > 100.0:
            return float("nan")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if ph(mid) < ph_set:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def hcell_for_ph(ph, phosphate, ammonia, activity=False):
    """``Hcell`` (mol/L) at which a liquid with these totals is at ``ph``.

    Use it for the starting ``Hcell`` of a case: it is the anion that the
    ammonium of the starting medium needs, plus or minus what moves the
    phosphate from pH 7 to ``ph``. ``nan`` if ``ph`` is above what the
    ammonia alone gives (no acid can be negative).
    """

    def f(hcell):
        return ph_of_totals(phosphate, ammonia, hcell, True, activity)

    if f(0.0) < ph:
        return float("nan")
    lo, hi = 0.0, ammonia + 3.0 * phosphate + 1.0  # pH falls with Hcell
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) > ph:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def fixed_dose(base_flowrate, hours, molarity, volume):
    """Ammonia (mol/L) one update adds from ``base_flowrate`` (m3/s).

    ``molarity`` of the base in mol/L, liquid ``volume`` in m3
    (``bioReact.H``: flow * 1000 * hours * 3600 * molarity / volume / 1000).
    """
    return base_flowrate * hours * 3600.0 * molarity / volume


def flow_for_dose(dose, hours, molarity, volume):
    """Base flow (m3/s) that delivers ``dose`` (mol/L) over ``hours``."""
    return dose * volume / molarity / (hours * 3600.0)


def base_fraction(ph_read, ph_set, band=0.05, bias=0.0):
    """Share of the full base flow for a pH reading (``baseFraction``).

    The controller of the live pH control (``pH_probe`` with ``pH_hold``):
    ``bias`` at the set point, one more full flow for every ``band`` below
    it and less above it, kept between 0 and 1. The solver sets the bias to
    the flow that balances the acid being released, as a share of
    ``base_flowrate``, so the controller rests at the set point.
    ``band <= 0`` is an on/off controller.
    """
    if band <= 0.0:
        return 1.0 if ph_read < ph_set else 0.0
    return min(max(bias + (ph_set - ph_read) / band, 0.0), 1.0)


def live_control_0d(
    acid_rate,
    base_flowrate,
    molarity,
    volume,
    ph_set,
    phosphate,
    ammonia,
    hcell,
    band=0.05,
    use_bias=True,
    seconds=600.0,
    dt=0.1,
    activity=False,
):
    """Well-mixed picture of the live pH control of the flow solve.

    Acid is released at ``acid_rate`` (mol/L/s) and base enters at
    ``base_flowrate`` (m3/s, the full flow) times ``base_fraction`` of the
    pH, reset every ``dt`` seconds as at the solver's pH updates. With no
    mixing delay the probe reads the pH of the whole liquid, so this shows
    the controller alone: where it rests and how fast it gets there. In the
    flow solve the reading also depends on where the probe and the base
    point are.

    Returns the times, the pH and the share of the full flow.
    """
    full = base_flowrate * molarity / volume  # mol/L/s at the full flow
    bias = acid_rate / full if use_bias and full > 0.0 else 0.0
    n = int(round(seconds / dt))
    t, ph, share = np.zeros(n + 1), np.zeros(n + 1), np.zeros(n + 1)
    for i in range(n + 1):
        t[i] = i * dt
        ph[i] = ph_of_totals(phosphate, ammonia, hcell, True, activity)
        share[i] = base_fraction(ph[i], ph_set, band, bias)
        hcell += acid_rate * dt
        ammonia += share[i] * full * dt
    return t, ph, share
