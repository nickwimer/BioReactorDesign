# Kestrel build and runs of the pH control

The scripts that put the pH-holding base dose and the live pH control into
the putidaFoam of the Kestrel workspace, built it and ran it, as they were
used on 2026-12-01. They are a record of those runs more than a general
tool: paths are those of the agent workspace on Kestrel
(`/scratch/nwimer/agent/accelerate`), where they live in `ph-control/`.

## Why a port

The putidaFoam of that workspace is not the one of this branch. It differs
in three places the pH change touches:

- its pH model has the ionic-strength correction;
- its base dose reads the strength of the base from `NH4OH_conc`;
- its biology update skips cells without liquid.

`port_ph.py` makes the same change as the two solver commits of this branch
on that source, by exact-text edits. The ported source is the code behind
the runs. Its Python copy is `phmodel.py` with `activity=True`.

## What the scripts depend on

Files of the workspace that are not in this repository:

- `runs/env.sh`: the OpenFOAM 9 environment and the run libraries
  (`build/two-phase-reset/lib`);
- `capn-check/src`, `capn-check/cases/F` and `capn-check/cases/mesh104`: the
  source with the `cap_n` change and a case made by `../kestrel_check`;
- `runs/rx_variant.sh`: copies a reacting case at a written time and puts
  the oxygen floor on the sink;
- `runs/stage1.sh` and each case's `Allrun`: run a case on one node;
- the reacting case `runs/rx_meml` at 60 s, and `runs/rx_meml_setF`, made by
  `../kestrel_check/new_case.sh`.

Results are not kept here.

One thing differs from the scripts as they ran: on Kestrel the probe point
was written into `new_run.sh`; here it is an argument.

## Scripts

| Script | What it does |
|---|---|
| `port_ph.py DIR` | Edits a copy of the workspace's putidaFoam source in `DIR`: the pH functions in `phModel`, the new entries in `createFields.H`, the dose in `bioReact.H`, the call in `putidaFoam.C`, and the new `pHControl.H`. Stops if a piece of text is not found exactly once. |
| `build.sh` | Copies `capn-check/src`, applies `port_ph.py` and builds putidaFoam into `ph-control/bin`, leaving the workspace checkout and the other builds alone. |
| `setup_case.sh NAME MODE` | Copies `runs/rx_meml` at 60 s into `ph-control/cases/NAME` with the biology of `runs/rx_meml_setF` and `pH_hold 7.3`. `hold` keeps the fixed base source; `live` adds a probe point and a base point and takes the fixed base source out. |
| `run_case.sh NAME [END]` | Runs such a case for a few steps with the new build and prints the dose of the biology update and the controller lines. |
| `new_run.sh NAME PROBE [SETPOINT] [BAND]` | Makes a standard reacting MEML run with live pH control in `runs/NAME`, as `runs/rx_meml_setF` but with `pH_hold`, `pH_probe` at `PROBE` ("x y z"), the case's base point, and the fixed base source taken out. `BAND` is written as `pH_band`; 0 makes the base on/off. |
| `run_batch.sh NAME END` | Batch script: runs `runs/NAME` to `END` on one node with the new build. |
| `collect.sh NAME` | Pulls the controller history out of the solver log into `runs/NAME/ph_control.txt`: one row per pH update with the probe reading, the base flow, the flow that balances the acid and the base added. |
| `ph_fields.sh NAME [TIMES] [SAVE]` | Reconstructs the pH, ammonia and liquid-fraction fields of `runs/NAME` at `TIMES` and runs `ph_field_check.py`. |
| `ph_field_check.py NAME TIMES [SAVE]` | Tables of the pH field by liquid volume: spread and extremes, shells around the base point, the probe cell against the tank mean. Keeps the full fields at the `SAVE` times for plotting. |

## Order of use

1. `build.sh`
2. `setup_case.sh hold hold` and `setup_case.sh live live`, then
   `run_case.sh` for each: the dose and the controller, compared with
   `phmodel.ammonia_for_ph` and `phmodel.base_fraction`.
3. `new_run.sh rx_meml_setF_pH "X Y Z"`, `run_batch.sh rx_meml_setF_pH 100`
   and `collect.sh rx_meml_setF_pH`: a full flow window with the default
   proportional band.
4. `new_run.sh rx_meml_setF_pH_onoff "X Y Z" 7.3 0`, then `run_batch.sh` to
   70 s and `collect.sh`: the on/off test.
5. `ph_fields.sh` on each run.
