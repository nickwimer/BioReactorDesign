import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from phmodel import (
    ammonia_for_ph,
    base_fraction,
    fixed_dose,
    flow_for_dose,
    hcell_for_ph,
    live_control_0d,
    ph_of_totals,
)

HERE = Path(__file__).resolve().parent.parent
SOLVER = HERE.parents[2] / "OFsolvers/birdmultiphaseEulerFoam/putidaFoam"
BOTH = pytest.mark.parametrize("activity", [False, True])
# (phosphate, ammonia, Hcell) in mol/L: made-up liquids around neutral
LIQUIDS = [
    (0.14, 0.45, 0.47),
    (0.14, 0.45, 0.70),
    (0.05, 0.30, 0.31),
    (0.20, 0.60, 0.50),
]


@BOTH
def test_phosphate_alone_is_neutral(activity):
    """The spectator cation is defined by this."""
    assert ph_of_totals(0.14, 0.0, 0.0, activity=activity) == pytest.approx(
        7.0, abs=1e-6 if activity else 1e-9
    )


@BOTH
def test_ammonia_raises_and_hcell_lowers_ph(activity):
    base = ph_of_totals(0.14, 0.45, 0.45, activity=activity)
    assert ph_of_totals(0.14, 0.50, 0.45, activity=activity) > base
    assert ph_of_totals(0.14, 0.45, 0.50, activity=activity) < base


def test_hcell_only_counts_with_ml():
    """putidaFoam leaves Hcell out of the balance when use_ml is false."""
    with_ml = ph_of_totals(0.14, 0.45, 0.45, use_ml=True)
    without = ph_of_totals(0.14, 0.45, 0.45, use_ml=False)
    assert without == ph_of_totals(0.14, 0.45, 0.0, use_ml=True)
    assert without > with_ml + 2.0


def test_starting_ammonium_needs_its_anion():
    """Ammonia with no Hcell is strongly basic; an equal Hcell is ~neutral."""
    assert ph_of_totals(0.14, 0.45, 0.0) > 9.5
    assert ph_of_totals(0.14, 0.45, 0.45) == pytest.approx(7.0, abs=0.5)


@BOTH
@pytest.mark.parametrize("liquid", LIQUIDS)
@pytest.mark.parametrize("ph_set", [6.5, 7.3])
def test_dose_reaches_the_set_point(activity, liquid, ph_set):
    phosphate, ammonia, hcell = liquid
    before = ph_of_totals(phosphate, ammonia, hcell, activity=activity)
    dose = ammonia_for_ph(ph_set, phosphate, ammonia, hcell, activity=activity)
    after = ph_of_totals(phosphate, ammonia + dose, hcell, activity=activity)
    if before >= ph_set:
        assert dose == 0.0  # base cannot lower the pH
    else:
        assert dose > 0.0
        assert after == pytest.approx(ph_set, abs=1e-8)


def test_dose_follows_the_acid():
    """Near neutral nearly all added ammonia ends up as ammonium."""
    args = (7.0, 0.14, 0.45)
    more = ammonia_for_ph(*args, 0.60) - ammonia_for_ph(*args, 0.50)
    assert more == pytest.approx(0.10, rel=0.02)


def test_unreachable_set_point():
    assert np.isnan(ammonia_for_ph(13.5, 0.14, 0.45, 0.45))


@BOTH
@pytest.mark.parametrize("ph", [6.5, 7.0, 7.3])
def test_hcell_for_ph_round_trip(activity, ph):
    hcell = hcell_for_ph(ph, 0.14, 0.45, activity=activity)
    assert ph_of_totals(0.14, 0.45, hcell, activity=activity) == pytest.approx(
        ph, abs=1e-8
    )
    # close to the ammonium it has to pair with
    assert hcell == pytest.approx(0.45, rel=0.2)


def test_hcell_for_ph_out_of_reach():
    assert np.isnan(hcell_for_ph(12.0, 0.14, 0.45))


def test_fixed_dose_and_flow():
    # 1 mL/s of 7 mol/L base for 4 h into 1 m3: 100.8 mol/m3
    dose = fixed_dose(1.0e-6, 4.0, 7.0, 1.0)
    assert dose == pytest.approx(0.1008)
    assert flow_for_dose(dose, 4.0, 7.0, 1.0) == pytest.approx(1.0e-6)
    assert fixed_dose(1.0e-6, 4.0, 7.0, 2.0) == pytest.approx(0.0504)


@pytest.fixture(scope="module")
def ph_driver(tmp_path_factory):
    """putidaFoam's phModel.C built with a small driver, no OpenFOAM."""
    cxx = shutil.which(os.environ.get("CXX", "c++"))
    if cxx is None:
        pytest.skip("no C++ compiler")
    work = tmp_path_factory.mktemp("ph")
    # phModel.H includes OpenFOAM's scalar.H and uses nothing from it.
    (work / "scalar.H").write_text("\n")
    cmd = [
        cxx,
        "-std=c++17",
        "-O1",
        f"-I{work}",
        f"-I{SOLVER}",
        str(HERE / "tests" / "ph_driver.cpp"),
        str(SOLVER / "phModel.C"),
        "-o",
        str(work / "driver"),
    ]
    built = subprocess.run(cmd, capture_output=True, text=True)
    assert built.returncode == 0, built.stderr[-4000:]
    return work / "driver"


@pytest.mark.parametrize("use_ml", [1, 0])
@pytest.mark.parametrize("liquid", LIQUIDS + [(0.14, 0.45, 0.0)])
@pytest.mark.parametrize("ph_set", [6.5, 7.3])
def test_compiled_ph_model_matches_python(ph_driver, use_ml, liquid, ph_set):
    """The solver's pHOfTotals and ammoniaForPH against the Python copy."""
    phosphate, ammonia, hcell = liquid
    out = subprocess.run(
        [str(ph_driver), str(use_ml)]
        + [repr(float(v)) for v in (phosphate, ammonia, hcell, ph_set)],
        capture_output=True,
        text=True,
        check=True,
    )
    ph, dose, ph_after = (float(v) for v in out.stdout.split())
    ml = bool(use_ml)
    assert ph == pytest.approx(
        ph_of_totals(phosphate, ammonia, hcell, use_ml=ml), abs=1e-8
    )
    expected = ammonia_for_ph(ph_set, phosphate, ammonia, hcell, use_ml=ml)
    assert dose == pytest.approx(expected, rel=1e-6, abs=1e-9)
    if dose > 0.0:
        assert ph_after == pytest.approx(ph_set, abs=1e-7)


# -------------------------------------------------------- live pH control
def test_base_fraction_by_hand():
    # rests at the bias on the set point
    assert base_fraction(7.0, 7.0, 0.05, 0.4) == pytest.approx(0.4)
    # one more full flow for every band below, less above
    assert base_fraction(6.99, 7.0, 0.05, 0.4) == pytest.approx(0.6)
    assert base_fraction(7.01, 7.0, 0.05, 0.4) == pytest.approx(0.2)
    # kept between nothing and the full flow
    assert base_fraction(6.9, 7.0, 0.05, 0.4) == 1.0
    assert base_fraction(7.1, 7.0, 0.05, 0.4) == 0.0
    # no band: on below the set point, off at and above it
    assert base_fraction(6.999, 7.0, 0.0, 0.4) == 1.0
    assert base_fraction(7.0, 7.0, 0.0, 0.4) == 0.0


@pytest.mark.parametrize("ph_read", [6.4, 6.48, 6.5, 6.51, 6.6])
@pytest.mark.parametrize("band, bias", [(0.05, 0.0), (0.05, 0.4), (0.0, 0.4)])
def test_compiled_base_fraction_matches_python(ph_driver, ph_read, band, bias):
    out = subprocess.run(
        [str(ph_driver), "fraction"]
        + [repr(float(v)) for v in (ph_read, 6.5, band, bias)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert float(out.stdout) == pytest.approx(
        base_fraction(ph_read, 6.5, band, bias), abs=1e-12
    )


# A made-up liquid on its set point, acid at 1e-5 mol/L/s and a pump whose
# full flow carries 2.5e-5 mol/L/s: the acid needs 40 % of the pump.
LIVE = dict(molarity=7.0, volume=1.0, ph_set=7.0, phosphate=0.14, hcell=0.6)
LIVE["ammonia"] = 0.45 + ammonia_for_ph(7.0, 0.14, 0.45, 0.6)
PUMP = 2.5e-5 / 7.0  # m3/s


def test_live_control_rests_on_the_set_point():
    t, ph, share = live_control_0d(1e-5, PUMP, seconds=300.0, dt=1.0, **LIVE)
    assert ph == pytest.approx(7.0, abs=1e-3)
    assert share == pytest.approx(0.4, abs=0.02)


def test_live_control_without_bias_settles_below():
    """A plain proportional controller is left a band-share short."""
    t, ph, share = live_control_0d(
        1e-5, PUMP, use_bias=False, seconds=4000.0, dt=2.0, band=0.05, **LIVE
    )
    assert share[0] == pytest.approx(0.0, abs=1e-6)
    assert share[-1] == pytest.approx(0.4, abs=0.01)
    assert ph[-1] == pytest.approx(7.0 - 0.05 * 0.4, abs=1e-3)
    assert np.all(np.diff(ph) <= 1e-9)  # it gets there without overshoot


def test_live_control_with_too_small_a_pump():
    """Acid beyond the full flow: the pump stays on and the pH falls."""
    t, ph, share = live_control_0d(
        1e-5, 0.5e-5 / 7.0, seconds=600.0, dt=2.0, **LIVE
    )
    assert share[-1] == 1.0
    assert ph[-1] < 7.0 - 0.02
    assert np.all(np.diff(ph) < 0.0)
