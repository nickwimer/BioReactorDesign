# Kestrel run of the max OUR model

The scripts that set up and checked the max OUR reaction model at the base
point on Kestrel, as they were used on 2026-12-01, and the script that plots
it beside the EMM and MEML runs. They are a record of that run more than a
general tool: paths are those of the agent workspace on Kestrel
(`/scratch/nwimer/agent/accelerate`), where the two shell scripts live in
`maxour/`.

## The model

A fixed oxygen demand everywhere in the liquid, limited only by the local
dissolved oxygen `C`, with no biology update:

    uptake = OUR * C / (C + K)

The oxygen sink of the EMM and MEML cases is used unchanged. It takes its
demand from the `our` field, which the solver reads at the start and changes
only in a biology update. So the case is an EMM case with a uniform `our`
field written into the start time and the biology update put out of reach
(`fluid_update_time 1e9`). `K` is the 0.1 mg/L oxygen limit of the EMM and
MEML runs, so the three models differ only in the demand.

## What the scripts depend on

Files of the workspace that are not in this repository:

- `runs/env.sh`: the OpenFOAM 9 environment and the run libraries
  (`build/two-phase-reset/lib`);
- `runs/rx_setup.sh`: makes a reacting case from the non-reacting spin-up
  `runs/spin0` at 60 s, with the species, the base feed and the oxygen sink;
- `runs/rx_fields.sh` and `runs/rx_check.py`: the end-of-run check of a
  reacting case;
- `runs/stage1.sh` and each case's `Allrun`: run a case on one node;
- `capn-check/run_new_batch.sh` and the build it uses, made by
  `../kestrel_check`;
- the cases `runs/rx_emm` and `runs/rx_emm_setG`, which the new case is
  compared with after it is set up.

Results are not kept here.

## Scripts

| Script | What it does |
|---|---|
| `new_case.sh NAME OUR [KO2] [SINK]` | Batch script: makes `runs/NAME` with `rx_setup.sh`, writes a uniform demand of `OUR` mol/m3/h into `60/our` and switches the biology update off. `KO2` is the oxygen limit of the sink in mol/m3 (default 3.125e-3 = 0.1 mg/L). `SINK monod` switches the sink to the form of the earlier max OUR production runs, an explicit `our_max * C / (C + ko)` with both numbers written in the sink's code; `OUR` and `KO2` must then be those numbers (80 and 0.113 mol/m3 = 3.6 mg/L). Then prints what differs from `runs/rx_emm_setG` (dictionaries and sink) and from `runs/rx_emm` (mesh and starting fields). |
| `check_batch.sh CASE [TIMES]` | Batch script: runs `rx_fields.sh` on `runs/CASE`, which writes `runs/rx_check_CASE.txt` (window means of the monitors, dissolved oxygen at the end, applied uptake, share of the liquid at low oxygen). |
| `do_three_models.py DOWNLOADS OUT` | Reads the `liquidO2` and `tankVolumes` monitors of the EMM, MEML and max OUR runs, and of the two runs with the older kinetics, as downloaded from Kestrel, and writes the tank-mean dissolved oxygen against time as a plot and a table. |
| `do_vs_k.py DOWNLOADS OUT [BOUND]` | Reads the same monitors of the max OUR runs that differ only in the sink's oxygen constant (`rx_maxour80_k003`, `rx_maxour80`, `rx_maxour80_k02`, `rx_maxour80_old`: 0.03, 0.1, 0.2 and 3.6 mg/L) and writes the tank-mean dissolved oxygen against time and, at 100 s, against the constant, beside the balance of a well-mixed tank. `BOUND` shades the constants up to that value in mg/L. |

## Order of use

1. `new_case.sh rx_maxour80 80`
2. `../kestrel_check/run_new_batch.sh rx_maxour80 100`
3. `check_batch.sh rx_maxour80`, queued to start when the run has succeeded.
4. `do_three_models.py` on the downloaded monitors.

The same three steps with `new_case.sh rx_maxour80_old 80 0.113 monod` make
the run with the sink of the earlier production runs (2026-12-02): the same
demand in the same tank, with only the sink's oxygen constant changed.
