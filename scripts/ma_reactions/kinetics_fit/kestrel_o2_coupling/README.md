# Kestrel build and check of the oxygen coupling option

The scripts that put the `o2_limits_glucose` option into the putidaFoam of
the Kestrel workspace, built it and ran one biology update with it, as they
were used on 2026-12-03. They are a record of that check more than a
general tool: paths are those of the agent workspace on Kestrel
(`/scratch/nwimer/agent/accelerate`), where they live in `o2-coupling/`.

## Why a port

The putidaFoam of that workspace is not the one of this branch (see
`../kestrel_ph_control`). The lines this option touches are the same in
both, so `port_o2.py` makes the change of this branch there by exact-text
edits. The ported `microbeModel.C` equals this branch's except for the
indentation of three lines that the option does not touch.

## What the scripts depend on

Files of the workspace that are not in this repository:

- `runs/env.sh`: the OpenFOAM 9 environment and the run libraries
  (`build/two-phase-reset/lib`);
- `ph-control/src`: the source with the `cap_n` and pH changes, made by
  `../kestrel_ph_control`;
- `capn-check/cases/F` and `capn-check/cases/mesh104`, made by
  `../kestrel_check`;
- the reacting runs `runs/rx_meml` at 60 s and `runs/rx_meml_setF` at 60
  and 100 s.

Results are not kept here.

## Scripts

| Script | What it does |
|---|---|
| `port_o2.py DIR` | Edits a copy of the workspace's putidaFoam source in `DIR`: the rate function and two helpers in `microbeModel.C`, the new entry in `createFields.H`, and the parameter vector in `bioReact.H` and `wellMixed.H`. Stops if a piece of text is not found exactly once. |
| `build.sh` | Copies `ph-control/src`, applies `port_o2.py` and builds putidaFoam into `o2-coupling/bin`, leaving the workspace checkout and the other builds alone. |
| `setup_case.sh NAME STATE BIO` | Makes `o2-coupling/cases/NAME`, a reacting MEML case one step before a biology update. `STATE sat` is `runs/rx_meml` at 60 s (tank saturated); `low` is `runs/rx_meml_setF` at 100 s (tank short of oxygen, oxygen not uniform). `BIO` is `F` (set F, no entry), `Ftrue`, `Ffalse` (set F with the entry true or false) or `H` (the set refitted with the option, entry false). |
| `run_case.sh NAME [STEP_TIME]` | Runs such a case for some 25 steps with the new build and prints what the solver read and the liquid means after the update. |
| `check_all.sh` | Sets up and runs the six cases `sat_F`, `sat_Ftrue`, `sat_H`, `low_F`, `low_Ffalse`, `low_H`. |

## Order of use

1. `build.sh`
2. `check_all.sh`, and the liquid means it prints compared with
   `kinetics0d.advance_solver` (`sat` cases) and with every cell of the
   100 s oxygen field advanced by `kinetics0d.rates` (`low` cases).

## What the check covers

- `sat_F` against the earlier builds: nothing changes without the entry.
- `sat_Ftrue` against `sat_F`: the entry set to true is the same as no
  entry.
- `low_Ffalse` and `low_H`: the option where it matters, including the
  liquid in which the glucose uptake is cut back to the edge of the
  surrogate's training range.
