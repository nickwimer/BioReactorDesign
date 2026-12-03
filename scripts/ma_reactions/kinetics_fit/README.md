# Fitting the putidaFoam kinetics

One 0D model and one fit tool for both kinetics variants of `putidaFoam`:

- **EMM**: Michaelis-Menten uptake with yield coefficients and a logistic
  biomass cap (`get_rhs` in
  `OFsolvers/birdmultiphaseEulerFoam/putidaFoam/microbeModel.C`).
- **MEML**: the same uptake, with growth, H+ and muconate rates from the
  ME-model surrogate (`get_rhs_ml`).

The parameters are the ones in a case's `constant/microbeUpdateProperties`:
`q_max`, `K_o`, `K_s`, `y_xs`, `y_ms`, `y_os`, `x_max`.

putidaFoam also reads one optional entry, `cap_n`, the sharpness of the
biomass cap on growth, `1 - (X / x_max)^cap_n`:

- It is a plain number (`cap_n 5;`), not a dimensioned entry. 1 is the
  logistic cap, a larger value leaves early growth alone and stops it more
  abruptly near `x_max`, and 0 switches the cap off.
- Without the entry nothing changes: EMM keeps its logistic cap (1) and
  MEML has no cap (0).
- In the fit tool `cap_n` is fixed at 1 unless a fit frees it
  (`--free ... cap_n`). `--model meml` is MEML without a cap and
  `--model meml_cap` MEML with it.

A second optional entry, `o2_limits_glucose`, changes what low oxygen does
to the glucose uptake of MEML:

- Without it (or with `o2_limits_glucose true;`) low oxygen slows glucose
  and oxygen uptake by the same factor, `O2 / (O2 + K_o)`, in both models.
  MEML then always asks the surrogate for `y_os` oxygen per glucose: of its
  two inputs it only ever sees one ratio.
- With `o2_limits_glucose false;` the factor acts on the oxygen uptake
  alone. Glucose is taken up as fast as glucose allows, so the surrogate is
  asked for less oxygen per glucose where oxygen is short, and growth, H+
  and muconate follow what it returns there.
- Where that pair leaves the surrogate's training range, the glucose uptake
  is cut back to the largest value the range holds for that oxygen uptake.
  Where it holds none, the usual coupling applies and the surrogate returns
  zeros, as it does there today.
- The oxygen uptake is the same either way, so the oxygen sink and the
  dissolved oxygen of a run do not change. What changes is glucose use,
  growth, acid and muconate in liquid that is short of oxygen.
- It is for MEML only. EMM has fixed yields, so glucose taken up without
  oxygen would still make biomass and muconate; the solver refuses the
  entry without `use_ml`.
- In the 0D tool it is the argument `o2_limits_glucose=False` of `rates`,
  `advance_solver`, `simulate`, `Params.to_foam` and `Problem`, and the
  flag `--no-o2-limits-glucose` of the fit tool. A parameter set fitted
  with one coupling does not carry over to the other: the two differ
  already at the oxygen levels of the lab runs, so refit before using it.
- Which coupling the organism follows is not something the lab runs here
  can settle. Treat the entry as a sensitivity case.

A third optional entry, `pH_hold`, changes how much base a biology update
adds:

- Without it the update adds a fixed amount of ammonia, `base_flowrate`
  times the update time, whatever acid the cells made. The pH that follows
  is then the balance of four inputs: the starting `Hcell`, the starting
  ammonia, `base_flowrate` and the acid of the kinetics.
- With it (`pH_hold 7.0;`, a plain number between 3 and 10) the update adds
  the ammonia that brings the liquid-mean composition to that pH, as a pH
  controller would. The log gives the amount and the base flow it equals,
  to compare with a measured base addition and to set the injected flow of
  the case. Base cannot lower the pH: nothing is added while the liquid is
  above the set point.
- `Hcell` is the running total of acid from the ML kinetics, not a
  hydrogen-ion concentration. The charge balance has no other anion, so
  the starting `Hcell` is what the ammonium of the starting medium pairs
  with, and it sets the starting pH. `phmodel.hcell_for_ph` gives the value
  for a chosen starting pH.
- Without `use_ml` the solver leaves `Hcell` out of the balance, so EMM
  has no acid and `pH_hold` adds nothing there.

`pH_hold` alone acts once per biology update and on the tank mean. Two
points switch on a live control in the flow solve as well:

```
pH_hold     7.0;
pH_probe    (0.45 0.02 0);   // where the pH is read
base_point  (-0.42 0 0);     // where the base enters
```

- The acid of the ML kinetics is then released in flow time, at the rate
  of the last biology update, the way the oxygen sink takes up oxygen.
  Without this there is nothing for a controller to work against between
  updates.
- Base enters the cells within `base_radius` (default 0.03 m) of
  `base_point`, as ammonia only (no liquid volume or momentum).
- At every pH update (`ph_update_time`) the base flow is reset from the pH
  of the cell that holds `pH_probe`: the flow that balances the acid when
  the probe reads `pH_hold`, more below it and less above it, one full
  `base_flowrate` for every `pH_band` (default 0.05; 0 for an on/off
  pump), between zero and `base_flowrate`. `base_flowrate` is then the
  largest flow of the base pump.
- The log gives the probe reading, the base flow, the flow that balances
  the acid and the ammonia added so far.
- Take the fixed base source out of `constant/fvModels` when using this, or
  base enters twice.
- `phmodel.base_fraction` is the controller and `phmodel.live_control_0d`
  a well-mixed picture of it. With the pump of the 1000 L cases the
  controller needs minutes to pull a deviation back, longer than a flow
  window, which is why it starts from the balancing flow and not from
  zero.

## Files

| File | Purpose |
|---|---|
| `kinetics0d.py` | The model: rates, surrogate, 0D integration, a literal copy of the solver's `advance`, electron balance, dataset loader |
| `fit_kinetics.py` | Least-squares fit, multi-start, profiles, the old loss for comparison; command line |
| `phmodel.py` | 0D copy of the solver's acid-base model: pH from the totals, the fixed and the pH-holding base dose, the starting `Hcell` for a chosen pH |
| `exp17.py` | Extraction of the Exp 17 workbooks and the off-gas analysis (oxygen yield, RQ, kLa against stir rate) |
| `make_report.py` | Runs the whole fit matrix and writes `out/REPORT.md` with figures and candidate parameter sets |
| `datasets.yaml` | The runs: fixed-stir BR1-BR3 and Exp 17 reactors 49, 50, 52, 54 |
| `tests/` | Checks against solver output, the stored fits and the data |

The earlier scripts and the fit behind the production parameters are kept in
`../0dWillComp/`.

## What is not in the repository

The surrogate files, the Exp 17 workbooks and anything derived from them are
unpublished and stay local. Copy `local.example.yaml` to `local.yaml` and
point it at your copies. `local.yaml`, `local/` and `out/` are git-ignored.
Numbers that come from those inputs, such as the values some tests expect,
go in an `expected:` block of `local.yaml` and not into the code.

Extract Exp 17 once (needs pandas and openpyxl; everything else needs only
numpy, scipy, matplotlib, ruamel.yaml and, for MEML, torch):

```bash
python exp17.py extract --xlsx-dir "<Exp17 folder>" --out-dir local/exp17
```

## Use

```bash
python fit_kinetics.py --datasets fixedstir1 fixedstir2 fixedstir3 --free q_max K_o K_s y_xs y_ms x_max theta --fix y_os=2.4
```

```bash
python make_report.py
```

```bash
python -m pytest tests
```

The tests are not part of the repository's CI because torch is not a
dependency of `bird`. Tests that need the local files are skipped when those
are missing.

## How the fit works

- **Dissolved O2.** In the fixed-stir runs O2 is quasi-steady:
  `kLa (o2sat - O2) = y_os qs X`. The data then only determine
  `theta = y_os / kLa`, so `theta` is the fitted parameter and any kLa or
  `y_os` assumption follows by division. In Exp 17 the DO log is prescribed
  and the measured oxygen uptake is fitted, which determines `y_os` without
  a kLa.
- **Weights.** Each quantity is scaled by its scatter across replicates
  (`noise_levels`), so chi2 near the number of residuals means the model
  fits as well as the replicates agree with each other.
- **Search.** Least squares in log-parameters from several starting points.
  `profile` refits the other parameters along a grid of one, which shows
  what the data do and do not determine.
- **MEML.** The surrogate returns zeros outside the convex hull of its
  training inputs, as in the solver. Fits penalise leaving the hull and
  report the time spent outside.
- **Solver parity.** `advance_solver` copies `microbemodel::advance` step
  for step and reproduces a `wellmixed.dat` written by putidaFoam. One test
  also compiles the solver's `microbeModel.C` with a small driver
  (`tests/solver_driver.cpp`, no OpenFOAM needed) and compares it with the
  Python model update by update, with and without the biomass cap.
