// Live pH control in the flow solve (pH_probe and base_point with pH_hold in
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
