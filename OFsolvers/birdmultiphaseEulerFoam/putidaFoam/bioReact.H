
{
    const vectorField& C = mesh.C();
    std::vector<double> solnvec(microbemodel::nvars);
    std::vector<double> mwt(microbemodel::nvars);
    std::vector<int> species_id(microbemodel::nvars);
    std::vector<double> conc(microbemodel::nvars);
    // int O2id=0;
    int NH3id=-1;
    int NH4id=-1;
    int id=0;
    int i=0;
    double liqvol;
    double dt_react=0.01; //hours (need to have it as an input)
    // double mwt_O2=32.0;
    double molarity_NH4OH = NH4OH_conc.value(); // mol/L, from constant/microbeUpdateProperties
    const scalar baseFlowRate = base_flowrate.value(); // m3/s, from constant/microbeUpdateProperties
    std::vector<double> MM_params(11); // parameters of the Monod Michaelis Menten kinetics
    MM_params[microbemodel::MM_param_keys["y_xs"]] = y_xs.value();
    MM_params[microbemodel::MM_param_keys["y_ms"]] = y_ms.value();
    MM_params[microbemodel::MM_param_keys["y_os"]] = y_os.value();
    MM_params[microbemodel::MM_param_keys["x_max"]] = x_max.value();
    MM_params[microbemodel::MM_param_keys["q_max"]] = q_max.value();
    MM_params[microbemodel::MM_param_keys["o2_max"]] = o2_max.value();
    MM_params[microbemodel::MM_param_keys["K_o"]] = K_o.value();
    MM_params[microbemodel::MM_param_keys["K_s"]] = K_s.value();
    MM_params[microbemodel::MM_param_keys["kLa"]] = kLa.value();
    MM_params[microbemodel::MM_param_keys["cap_n"]] = cap_n;
    MM_params[microbemodel::MM_param_keys["o2_limits_glucose"]] =
        bool(o2_limits_glucose) ? 1.0 : 0.0;
    bool do_ml = bool(use_ml);

    double our_avg;
    double NH3_avg;
    double NH3_avg_hold;
    double NH4_avg;
    double NH4_avg_hold;
    double delNH3;
    double delNH4;
    double NH3_conc;
    double NH4_conc;

    double total_moles_added;
    double total_new_concentration;
    double new_concentration;
    
    mwt[0] = 663.43; // g/mol putida
    mwt[1] = 31.9988; // g/mol O2
    mwt[2] = 180.156; //g/mol glucose
    mwt[3] = 140.09; // g/mol muconate
    // mwt[3] = 142.11; // g/mol muconic acid
    // mwt[4] = 44.00995; // g/mol CO2

    
    // phase, thermo, and rho are set in createFieldRefs.H
    UPtrList<volScalarField>& Y = phase.YActiveRef();
    const volScalarField& alpha2 = phase;

    
    forAll(Y,i)
    {
        Info<<"species name:\t"<<Y[i].name()<<"\n";
        microbemodel::get_sp_id(Y[i].name(), species_id, i);
        Info<<"OpenFOAM id is:\t"<<i<<"\n";
            if(Y[i].name()=="NH3.liquid")
            {
                NH3id=i;
            }
        if(Y[i].name()=="NH4.liquid")
            {
                NH4id=i;
            }
    }

    for(i=0; i<microbemodel::nvars; i++)
      {
        Info << "species foam_id = " << species_id[i] << "\n";
        Info << "which indicates foam species: " << Y[species_id[i]].name() << "\n";
        Info << "this foam species should reflect the microbe model species matching the call order of this loop \n";
        Info << "Loop index: " << i << "\t microbe index: " << microbemodel::sp_keys[Y[species_id[i]].name()] << "\n\n";
      }
    
    Info << "Starting bioreaction update..\n";

    //get averaged values as mixing time scales are small compared to reactions
    liqvol = fvc::domainIntegrate(alpha2).value();
    microbemodel::X_avg  = fvc::domainIntegrate(alpha2*rho*Y[species_id[microbemodel::X]]).value()/liqvol;
    microbemodel::G_avg  = fvc::domainIntegrate(alpha2*1000*rho*Y[species_id[microbemodel::G]]/mwt[microbemodel::G]).value()/liqvol;
    microbemodel::M_avg  = fvc::domainIntegrate(alpha2*1000*rho*Y[species_id[microbemodel::M]]/mwt[microbemodel::M]).value()/liqvol;
    microbemodel::O2_avg  = fvc::domainIntegrate(alpha2*1000*rho*Y[species_id[microbemodel::O2]]/mwt[microbemodel::O2]).value()/liqvol;
  
    NH3_avg = fvc::domainIntegrate(alpha2*rho*1000*Y[NH3id]/17.031).value()/liqvol/1000; // avg mol/L 

    // get total amount of NH3 added over reaction update time: m3/s * 1000L/m3 * reaction h * 3600s/h * moles/L = moles 
    total_moles_added = baseFlowRate * 1000 * reaction_update_time.value() * 3600 * molarity_NH4OH;
    total_new_concentration = total_moles_added / liqvol / 1000; //mol/L 
  
    Info<<"\n Base flow rate (m3/s) is: "<<base_flowrate<<"\n";
    Info<<"\n Use ML for bio kinetics? "<<do_ml<<"\n";
    Info<<"\n MM parameters are: \n";
    for (const auto& param : microbemodel::MM_param_keys) {
        Info << "\t" << param.first << ": " << MM_params[param.second] << "\n";
    }
    Info<<"\n Avg quantities before and after mixing window: "<<NH3_avg<<"\t"<<total_new_concentration<< "\n\n";
    
    //find initial OUR and advance solution
    forAll(C,i)
      {
        // Do not advance chemistry in cells where the liquid phase is absent.
        // This also prevents zero-liquid-volume divisions in the base update.
        if (alpha2[i] <= phase.residualAlpha().value())
        {
            our[i] = 0.0;
            hRate[i] = 0.0;
            continue;
        }

        // liquid density * species massFrac * kg -> g * / g/mol weight
        solnvec[microbemodel::X] = rho[i]*Y[species_id[microbemodel::X]][i]; // kg/m3
        solnvec[microbemodel::O2] = rho[i]*Y[species_id[microbemodel::O2]][i]*1000/mwt[microbemodel::O2]; //mol/m3
        solnvec[microbemodel::G] = rho[i]*Y[species_id[microbemodel::G]][i]*1000/mwt[microbemodel::G]; //mol/m3
        solnvec[microbemodel::M] = rho[i]*Y[species_id[microbemodel::M]][i]*1000/mwt[microbemodel::M]; //mol/m3
        // Update H+ concentration in solnvec for use in ML model
        solnvec[microbemodel::H] = Hcell[i]; // mol/m3
        // Get half OUR before advance
        our[i]=0.5*microbemodel::get_our(solnvec,microbemodel::nvars, MM_params);
        microbemodel::advance(solnvec,microbemodel::nvars,0.0,reaction_update_time.value(),dt_react, MM_params, do_ml);
        // Update solution vector with new values
        Y[species_id[microbemodel::X]][i] = solnvec[microbemodel::X]/rho[i];
        Y[species_id[microbemodel::O2]][i] = solnvec[microbemodel::O2]/rho[i]/1000*mwt[microbemodel::O2];
        Y[species_id[microbemodel::G]][i] = solnvec[microbemodel::G]/rho[i]/1000*mwt[microbemodel::G];
        Y[species_id[microbemodel::M]][i] = solnvec[microbemodel::M]/rho[i]/1000*mwt[microbemodel::M];
        // acid release rate in flow time for the live pH control, mol/m3/s
        hRate[i] = (solnvec[microbemodel::H] - Hcell[i])
            /(reaction_update_time.value()*3600);
        // Update H+ concentration for ML model
        Hcell[i] = solnvec[microbemodel::H]; // mol/m3
        // Update OUR with second half after advance
        our[i] += 0.5*microbemodel::get_our(solnvec,microbemodel::nvars, MM_params);
	
        // Get NH3 concentration to scale up over temporal disparity btwn reaction time and mixing time
        NH3_conc = rho[i]*Y[NH3id][i]/17.031; // mol/L
        // NH4_conc = rho[i]*Y[NH4id][i]/18.04;  // mol/L

        // The mixing-window base addition is a concentration increment.
        // Avoid forming and dividing by the local liquid volume, which is
        // singular when alpha.liquid approaches zero.
        new_concentration = NH3_conc + total_new_concentration; // mol/L
	
        //delNH3 = NH3_conc - NH3_hold[i];
        //delNH4 = NH4_conc - NH4_hold[i];

        // NH3_hold[i] = NH3_moles + 3600/fluid_update_time.value()*reaction_update_time.value()*delNH3;
        // NH4_hold[i] = NH4_avg + 3600/fluid_update_time.value()*reaction_update_time.value()*delNH4;

        // TODO: Remove hard code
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

    if(Pstream::master())
    {
        //this our is the old our that is printed                                                                                                        
        os_timehist << reaction_time <<" " << microbemodel::O2_avg <<
        " " << microbemodel::X_avg <<
        " " << microbemodel::G_avg <<
        " " << microbemodel::M_avg;
	os_timehist.flush();
    }

    //check average values after reaction
    liqvol = fvc::domainIntegrate(alpha2).value();
    microbemodel::X_avg  = fvc::domainIntegrate(alpha2*rho*Y[species_id[microbemodel::X]]).value()/liqvol;
    microbemodel::G_avg  = fvc::domainIntegrate(alpha2*1000*rho*Y[species_id[microbemodel::G]]/mwt[microbemodel::G]).value()/liqvol;
    microbemodel::M_avg  = fvc::domainIntegrate(alpha2*1000*rho*Y[species_id[microbemodel::M]]/mwt[microbemodel::M]).value()/liqvol;
    microbemodel::O2_avg  = fvc::domainIntegrate(alpha2*1000*rho*Y[species_id[microbemodel::O2]]/mwt[microbemodel::O2]).value()/liqvol;
    our_avg=fvc::domainIntegrate(alpha2*our).value()/liqvol;
    
    Info<<"Avg quantities after reaction:"<<microbemodel::X_avg<<"\t"<<microbemodel::O2_avg<<"\t"<<microbemodel::G_avg<<"\t"<<
    microbemodel::M_avg<<"\t"<<our_avg<<"\n";
    //exit(0);
}
