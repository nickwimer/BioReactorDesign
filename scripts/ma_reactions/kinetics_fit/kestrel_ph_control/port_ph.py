"""Port the pH-holding base dose and the live pH control to this checkout.

    python3 port_ph.py <putidaFoam source directory>

The same change as the two solver commits of this branch ("Add an optional
pH-holding base dose to putidaFoam" and "Add live pH control to putidaFoam's
flow solve"), adapted to the putidaFoam of the Kestrel workspace: its pH
model has the ionic-strength correction, its base dose reads NH4OH_conc, and
its biology update skips cells without liquid.
Exact-text edits; stops if a piece of text is not found exactly once.
"""

import sys
from pathlib import Path

d = Path(sys.argv[1])


def replace(name, old, new):
    path = d / name
    text = path.read_text()
    if text.count(old) != 1:
        sys.exit(
            f"{name}: expected one match, found {text.count(old)}:\n{old}"
        )
    path.write_text(text.replace(old, new))
    print("edited", name)


# ------------------------------------------------------------- phModel.H
replace(
    "phModel.H",
    "}\n\n#endif",
    "    double pHOfTotals(double phosphate, double ammonia, double hcell, bool do_ml = false);\n"
    "    double ammoniaForPH(double pH_set, double phosphate, double ammonia, double hcell, bool do_ml = false);\n"
    "    double baseFraction(double pH_reading, double pH_set, double band, double bias);\n"
    "}\n\n#endif",
)

# ------------------------------------------------------------- phModel.C
replace(
    "phModel.C",
    '#include "phModel.H"\n',
    '#include "phModel.H"\n#include <algorithm>\n',
)
replace(
    "phModel.C",
    "    return H_now;\n  }\n}",
    r"""    return H_now;
  }

  // pH of a liquid from its totals in mol/L: phosphate, ammonia and the ML
  // proton source (Hcell). These are the steps phReact.H takes for one cell;
  // keep the two in step.
  double pHOfTotals(double phosphate, double ammonia, double hcell, bool do_ml)
  {
    std::vector<double> totalConc(nvars/2 + 2, 0.0);
    std::vector<double> ZConc(nvars/2 + 2, 0.0);
    std::vector<double> a(3, 1.0);
    totalConc[PhosphateBuffer] = phosphate;
    totalConc[AmmoniaBase] = ammonia;

    // spectator ions, with activities found for the phosphate alone
    ZConc[PhosphateBuffer] = phosphate;
    ZConc[nvars/2] = getSpectatorsNonBio(totalConc, a);
    double Z_hold = 1.0;
    int Z_count = 0;
    double Is = 0.0;
    while ((std::abs(ZConc[nvars/2] - Z_hold) >= 1.0E-06) && (Z_count <= 10))
      {
        if (Z_count > 0)
          {
            ZConc[nvars/2] = Z_hold;
          }
        Is = ionicStrength(std::pow(10, -7.0), ZConc, a, do_ml);
        activity(Is, a);
        Z_hold = getSpectatorsNonBio(ZConc, a);
        Z_count++;
      }
    for (int i = 0; i < 3; i++)
      {
        a[i] = 1.0;
      }
    totalConc[nvars/2] = Z_hold;
    totalConc[nvars/2 + 1] = do_ml ? hcell : 0.0;

    double aH_init = 1.0E-15;
    double aH_update = 1.0;
    double pH_init = -std::log10(aH_init);
    double pH_update = -std::log10(aH_update);
    int H_counter = 0;
    while ((std::abs(pH_init - pH_update) >= 1.0E-08) && (H_counter <= 10))
      {
        if (H_counter > 0)
          {
            aH_init = aH_update;
            pH_init = pH_update;
          }
        if (aH_init < 1.0E-15)
          {
            aH_init = 1.0E-14;
            pH_init = -std::log10(aH_init);
          }
        Is = ionicStrength(aH_init, totalConc, a, do_ml);
        activity(Is, a);
        aH_update = NewtonRaphson(aH_init, totalConc, a, do_ml);
        pH_update = -std::log10(aH_update);
        H_counter++;
      }
    return pH_update;
  }

  // Ammonia (mol/L) to add to a liquid with the given totals so that its pH
  // becomes pH_set. Zero if the liquid is already at or above pH_set (base
  // cannot lower the pH). Negative if no amount of ammonia reaches pH_set.
  double ammoniaForPH(double pH_set, double phosphate, double ammonia, double hcell, bool do_ml)
  {
    if (pHOfTotals(phosphate, ammonia, hcell, do_ml) >= pH_set)
      {
        return 0.0;
      }
    // pH rises with the ammonia added: bracket the dose, then bisect
    double lo = 0.0;
    double hi = 1.0E-3;
    while (pHOfTotals(phosphate, ammonia + hi, hcell, do_ml) < pH_set)
      {
        lo = hi;
        hi *= 2.0;
        if (hi > 100.0)
          {
            return -1.0;
          }
      }
    for (int i = 0; i < 60; i++)
      {
        const double mid = 0.5*(lo + hi);
        if (pHOfTotals(phosphate, ammonia + mid, hcell, do_ml) < pH_set)
          {
            lo = mid;
          }
        else
          {
            hi = mid;
          }
      }
    return 0.5*(lo + hi);
  }

  // Base controller of the live pH control: the fraction of the full base
  // flow for a pH reading. Proportional with a bias: bias at pH_set, one
  // more full flow for every band below it, less above it, kept between 0
  // and 1. With the bias equal to the flow that balances the acid the
  // controller rests at pH_set. band <= 0 is an on/off controller.
  double baseFraction(double pH_reading, double pH_set, double band, double bias)
  {
    if (band <= 0.0)
      {
        return pH_reading < pH_set ? 1.0 : 0.0;
      }
    const double fraction = bias + (pH_set - pH_reading)/band;
    return std::min(std::max(fraction, 0.0), 1.0);
  }
}""",
)

# ---------------------------------------------------------- createFields.H
replace(
    "createFields.H",
    'scalar cap_n(bool(use_ml) ? 0.0 : 1.0);\nreaction_props.readIfPresent("cap_n", cap_n);\n',
    r"""scalar cap_n(bool(use_ml) ? 0.0 : 1.0);
reaction_props.readIfPresent("cap_n", cap_n);
// pH set point for the base added at each biology update. Optional, a plain
// number: "pH_hold 7.0;". With it the update adds the ammonia that brings the
// liquid-mean composition to this pH after the update's acid, as a pH
// controller would, in place of the fixed amount base_flowrate gives. Without
// the entry (or with 0) the fixed amount is added, as before the entry
// existed.
scalar pH_hold(0.0);
reaction_props.readIfPresent("pH_hold", pH_hold);
if (pH_hold != 0.0 && (pH_hold < 3.0 || pH_hold > 10.0))
{
    FatalErrorInFunction
        << "pH_hold " << pH_hold << " is outside 3 to 10" << nl
        << exit(FatalError);
}
// Live pH control in the flow solve. Optional; needs pH_hold and two points:
//     pH_probe   (x y z);   where the pH is read
//     base_point (x y z);   where the base enters
// With them the acid of the ML kinetics is released in flow time at the rate
// of the last biology update, and base enters the cells within base_radius
// (default 0.03 m) of base_point. Its flow is reset at each pH update from
// the pH at the probe: the flow that balances the acid at pH_hold, more
// below it and less above it, a full base_flowrate for every pH_band
// (default 0.05), between 0 and base_flowrate. base_flowrate is then the
// largest flow of the base pump. Take the fixed base source out of
// constant/fvModels when using this.
const bool pH_live(reaction_props.found("pH_probe"));
point pH_probe(Zero);
point base_point(Zero);
scalar base_radius(reaction_props.lookupOrDefault<scalar>("base_radius", 0.03));
scalar pH_band(reaction_props.lookupOrDefault<scalar>("pH_band", 0.05));
label pH_probe_cell(-1);
DynamicList<label> base_cells;
if (pH_live)
{
    if (pH_hold <= 0.0)
    {
        FatalErrorInFunction
            << "pH_probe needs a pH_hold set point" << nl
            << exit(FatalError);
    }
    pH_probe = reaction_props.lookup<point>("pH_probe");
    base_point = reaction_props.lookup<point>("base_point");
    // the probe cell is on one processor and -1 on the others
    pH_probe_cell = mesh.findCell(pH_probe);
    label nProbe = pH_probe_cell >= 0 ? 1 : 0;
    reduce(nProbe, sumOp<label>());
    if (nProbe == 0)
    {
        FatalErrorInFunction
            << "pH_probe " << pH_probe << " is not inside the mesh" << nl
            << exit(FatalError);
    }
    const vectorField& cellCentres = mesh.cellCentres();
    forAll(cellCentres, celli)
    {
        if (mag(cellCentres[celli] - base_point) <= base_radius)
        {
            base_cells.append(celli);
        }
    }
    label nBase = base_cells.size();
    reduce(nBase, sumOp<label>());
    if (nBase == 0)
    {
        FatalErrorInFunction
            << "no cell centre within base_radius " << base_radius
            << " of base_point " << base_point << nl
            << exit(FatalError);
    }
    Info<< "Live pH control: set point " << pH_hold << ", probe at "
        << pH_probe << ", base into " << nBase << " cell(s) around "
        << base_point << nl << endl;
}
// Acid release rate of the ML kinetics in flow time (mol/m3/s), set at each
// biology update. Written only with live pH control.
volScalarField hRate
(
 IOobject
 (
  "hRate",
  runTime.timeName(),
  mesh,
  IOobject::READ_IF_PRESENT,
  pH_live ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
 ),
 mesh,
 dimensionedScalar("hRate", dimMoles/dimVolume/dimTime, 0)
);
""",
)

# -------------------------------------------------------------- bioReact.H
replace(
    "bioReact.H",
    "            our[i] = 0.0;\n            continue;\n",
    "            our[i] = 0.0;\n            hRate[i] = 0.0;\n            continue;\n",
)
replace(
    "bioReact.H",
    "        // Update H+ concentration for ML model\n"
    "        Hcell[i] = solnvec[microbemodel::H]; // mol/m3\n",
    "        // acid release rate in flow time for the live pH control, mol/m3/s\n"
    "        hRate[i] = (solnvec[microbemodel::H] - Hcell[i])\n"
    "            /(reaction_update_time.value()*3600);\n"
    "        // Update H+ concentration for ML model\n"
    "        Hcell[i] = solnvec[microbemodel::H]; // mol/m3\n",
)
replace(
    "bioReact.H",
    "        // TODO: Remove hard code\n"
    "        Y[NH3id][i] = new_concentration*17.031/rho[i]; \n"
    "    }\n"
    "\n"
    "    our_avg=fvc::domainIntegrate(alpha2*our).value()/liqvol;\n",
    r"""        // TODO: Remove hard code
        // With a pH set point the base is added after this loop instead.
        if (pH_hold <= 0.0)
        {
            Y[NH3id][i] = new_concentration*17.031/rho[i];
        }
    }

    // pH-holding base dose (pH_hold in microbeUpdateProperties): in place of
    // the fixed amount above, add the ammonia that brings the liquid-mean
    // composition to pH_hold after the acid of this update, as a pH
    // controller would over the reaction time. Added to every cell with
    // liquid as the same concentration, like the fixed amount.
    if (pH_hold > 0.0)
    {
        int PAid = -1;
        int PBid = -1;
        forAll(Y, speciesi)
        {
            if (Y[speciesi].name() == "H2PO4.liquid")
            {
                PAid = speciesi;
            }
            if (Y[speciesi].name() == "HPO4.liquid")
            {
                PBid = speciesi;
            }
        }
        if (NH3id < 0 || NH4id < 0 || PAid < 0 || PBid < 0)
        {
            FatalErrorInFunction
                << "pH_hold needs NH3, NH4, H2PO4 and HPO4 in the liquid" << nl
                << exit(FatalError);
        }
        // liquid means in mol/L (rho*Y is g/L), molar masses as phReact.H
        const double N_avg = fvc::domainIntegrate
        (
            alpha2*rho*(Y[NH3id]/17.031 + Y[NH4id]/18.039)
        ).value()/liqvol;
        const double P_avg = fvc::domainIntegrate
        (
            alpha2*rho*(Y[PAid]/96.98 + Y[PBid]/95.98)
        ).value()/liqvol;
        const double H_avg = fvc::domainIntegrate(alpha2*Hcell).value()/liqvol/1000;
        const double pH_before = acidbasemodel::pHOfTotals(P_avg, N_avg, H_avg, do_ml);
        const double dose = acidbasemodel::ammoniaForPH(pH_hold, P_avg, N_avg, H_avg, do_ml);
        if (dose < 0.0)
        {
            FatalErrorInFunction
                << "no amount of ammonia brings the liquid to pH_hold " << pH_hold << nl
                << exit(FatalError);
        }
        forAll(C, celli)
        {
            if (alpha2[celli] > phase.residualAlpha().value())
            {
                Y[NH3id][celli] += dose*17.031/rho[celli];
            }
        }
        // the base flow that would deliver this dose over the reaction time
        const double dose_flow = dose*liqvol
            /molarity_NH4OH/(reaction_update_time.value()*3600);
        Info<< "\n pH-holding base dose: set point " << pH_hold
            << ", pH before the dose " << pH_before
            << ", ammonia added " << 1000*dose << " mol/m3"
            << " (fixed feed would add " << 1000*total_new_concentration << ")"
            << ", equivalent base flow " << dose_flow << " m3/s"
            << ", liquid means N " << N_avg << " P " << P_avg << " Hcell " << H_avg
            << " mol/L\n\n";
    }

    our_avg=fvc::domainIntegrate(alpha2*our).value()/liqvol;
""",
)

# ------------------------------------------------------------ putidaFoam.C
replace(
    "putidaFoam.C",
    "    double reaction_time=0.0;\n",
    "    double reaction_time=0.0;\n"
    "    // live pH control (pHControl.H): share of base_flowrate now, and the\n"
    "    // ammonia added so far (mol)\n"
    "    scalar base_fraction = 0.0;\n"
    "    scalar base_moles = 0.0;\n",
)
replace(
    "putidaFoam.C",
    "\tif((time-prvs_ph_update_time) >= ph_update_time.value())\n"
    "        {\n"
    '             #include "phReact.H"\n'
    "             prvs_ph_update_time=time;\n"
    "        }\n",
    "\tbool pH_updated = false;\n"
    "\tif((time-prvs_ph_update_time) >= ph_update_time.value())\n"
    "        {\n"
    '             #include "phReact.H"\n'
    "             prvs_ph_update_time=time;\n"
    "             pH_updated = true;\n"
    "        }\n"
    '        #include "pHControl.H"\n',
)

# ------------------------------------------------------------- pHControl.H
(d / "pHControl.H").write_text(
    r"""// Live pH control in the flow solve (pH_probe and base_point with pH_hold in
// constant/microbeUpdateProperties; see createFields.H).
//
// Every time step the acid of the ML kinetics is released at the rate of the
// last biology update, and base enters the cells around base_point. At each
// pH update the base flow is reset from the pH at the probe. The base is
// added as ammonia only: no liquid volume or momentum comes with it.
if (pH_live)
{
    const scalar dtLive = runTime.deltaTValue();
    const scalar molarity_NH4OH = NH4OH_conc.value(); // mol/L, as bioReact.H
    UPtrList<volScalarField>& Ylive = phase.YActiveRef();
    const volScalarField& alphaLive = phase;
    const scalarField& Vlive = mesh.V();

    // acid, mol/m3
    forAll(Hcell, celli)
    {
        Hcell[celli] += hRate[celli]*dtLive;
    }
    Hcell.correctBoundaryConditions();

    if (pH_updated)
    {
        // pH at the probe: the cell is on one processor only
        scalar pH_read = -1.0e30;
        if (pH_probe_cell >= 0)
        {
            pH_read = pH[pH_probe_cell];
        }
        reduce(pH_read, maxOp<scalar>());

        // base flow that balances the acid being released, m3/s
        const scalar acidRate = fvc::domainIntegrate(alphaLive*hRate).value(); // mol/s
        const scalar balanceFlow = acidRate/(1000*molarity_NH4OH);
        base_fraction = 0.0;
        if (base_flowrate.value() > 0.0)
        {
            base_fraction = acidbasemodel::baseFraction
            (
                pH_read,
                pH_hold,
                pH_band,
                balanceFlow/base_flowrate.value()
            );
        }
        Info<< "Live pH control: pH at the probe " << pH_read
            << ", base flow " << base_fraction*base_flowrate.value()
            << " m3/s (" << 100*base_fraction << " % of base_flowrate)"
            << ", flow that balances the acid " << balanceFlow << " m3/s"
            << ", base added so far " << base_moles << " mol" << nl;
    }

    if (base_fraction > 0.0)
    {
        int NH3live = -1;
        forAll(Ylive, speciesi)
        {
            if (Ylive[speciesi].name() == "NH3.liquid")
            {
                NH3live = speciesi;
            }
        }
        // liquid in the base cells, m3 (all processors)
        scalar baseLiquid = 0.0;
        forAll(base_cells, k)
        {
            baseLiquid += alphaLive[base_cells[k]]*Vlive[base_cells[k]];
        }
        reduce(baseLiquid, sumOp<scalar>());
        if (NH3live >= 0 && baseLiquid > 1.0e-12)
        {
            // mol added in this step, and the rise it gives the base cells, mol/L
            const scalar moles = base_fraction*base_flowrate.value()
                *1000*molarity_NH4OH*dtLive;
            const scalar rise = moles/(1000*baseLiquid);
            forAll(base_cells, k)
            {
                const label celli = base_cells[k];
                Ylive[NH3live][celli] += rise*17.031/rho[celli];
            }
            base_moles += moles;
        }
    }
}
"""
)
print("wrote pHControl.H")
