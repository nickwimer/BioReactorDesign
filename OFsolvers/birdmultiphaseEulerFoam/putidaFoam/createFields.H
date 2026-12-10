#include "createRDeltaT.H"
#include "readGravitationalAcceleration.H"
#include "readhRef.H"

Info<< "Creating phaseSystem\n" << endl;

autoPtr<phaseSystem> fluidPtr
(
    phaseSystem::New(mesh)
);
phaseSystem& fluid = fluidPtr();
phaseSystem::phaseModelList& phases = fluid.phases();

#include "gh.H"

volScalarField& p = phases[0].thermoRef().p();

Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

if (fluid.found("pMin"))
  {
    IOWarningInFunction(fluid)
      << "Pressure limits, pMin and pMax, are now read from "
      << pimple.dict().name() << endl;
  }

pressureReference pressureReference
(
    p,
    p_rgh,
    pimple.dict(),
    fluid.incompressible()
);

if (fluid.incompressible())
  {
    p = p_rgh + fluid.rho()*gh;
  }

if (p_rgh.needReference() && fluid.incompressible())
{
    p += dimensionedScalar
    (
        "p",
	p.dimensions(),
        pressureReference.refValue()
      - getRefCellValue(p, pressureReference.refCell())
    );
}

p_rgh = p - fluid.rho()*gh;

mesh.setFluxRequired(p_rgh.name());

PtrList<volScalarField> rAUs;
PtrList<surfaceScalarField> rAUfs;

//Read microbe update properties============================
IOdictionary reaction_props
(
 IOobject
 (
  "microbeUpdateProperties",
  runTime.constant(),
  mesh,
  IOobject::MUST_READ_IF_MODIFIED,
  IOobject::NO_WRITE
 )
);

/*
IOdictionary microbe_props
(
 IOobject
 (
  "globalTransport",
  runTime.constant(),
  mesh,
  IOobject::MUST_READ_IF_MODIFIED,
  IOobject::NO_WRITE
 )
);
*/

dimensionedScalar reaction_update_time
(   "reaction_update_time",
     dimTime,
     reaction_props.lookup("reaction_update_time"));

dimensionedScalar fluid_update_time
(   "fluid_update_time",
     dimTime,
     reaction_props.lookup("fluid_update_time"));

dimensionedScalar ph_update_time
(   "ph_update_time",
     dimTime,
     reaction_props.lookup("ph_update_time"));

// base flow rate into reactor (m3/s)
dimensionedScalar base_flowrate
(   "base_flowrate",
     dimVolume/dimTime,
     reaction_props.lookup("base_flowrate"));

// base concentration in reactor (mol/L)                                                                                                                                                           
dimensionedScalar NH4OH_conc
(   "NH4OH_conc",
     dimMoles/dimVolume,
     reaction_props.lookup("NH4OH_conc"));

// boolean for whether to use ML model for reaction updates or not
Switch use_ml(false);
reaction_props.readIfPresent("use_ml", use_ml);
// MM parameters to pass into microbe model
dimensionedScalar y_xs
(   "y_xs",
     dimless,
     reaction_props.lookup("y_xs"));
dimensionedScalar y_ms
(   "y_ms",
     dimless,
     reaction_props.lookup("y_ms"));
dimensionedScalar y_os
(   "y_os",
     dimless,     
     reaction_props.lookup("y_os"));
dimensionedScalar x_max
(   "x_max",
     dimMoles/dimMass,
     reaction_props.lookup("x_max"));
dimensionedScalar q_max
(   "q_max",
     dimMoles/dimMass/dimTime,
     reaction_props.lookup("q_max"));
dimensionedScalar o2_max
(   "o2_max",
     dimMoles/dimVolume,
     reaction_props.lookup("o2_max"));
dimensionedScalar K_o
(   "K_o",
     dimMoles/dimVolume,
     reaction_props.lookup("K_o"));
dimensionedScalar K_s
(   "K_s",
     dimMoles/dimVolume,
     reaction_props.lookup("K_s"));
dimensionedScalar kLa
(   "kLa",
     dimless/dimTime,
     reaction_props.lookup("kLa"));
// Sharpness of the biomass cap on growth, 1 - (X/x_max)^cap_n. Optional,
// a plain number: "cap_n 5;". 0 means no cap. Without the entry the MM model
// keeps its logistic cap (1) and the ML model has no cap (0), as before the
// entry existed.
scalar cap_n(bool(use_ml) ? 0.0 : 1.0);
reaction_props.readIfPresent("cap_n", cap_n);
// Whether low oxygen slows the glucose uptake of the ML model. Optional, a
// switch: "o2_limits_glucose false;". Without the entry (or with true) the
// glucose uptake carries the oxygen factor O2/(O2 + K_o), like the oxygen
// uptake, as before the entry existed. With false only the oxygen uptake
// carries it: glucose is taken up as fast as glucose allows, so the ML model
// is asked for less oxygen per glucose where oxygen is short, and where that
// leaves its training range the glucose uptake is cut back to the edge of
// the range. The oxygen uptake, and with it the oxygen sink, is the same
// either way. The MM model has fixed yields and does not take the entry.
Switch o2_limits_glucose(true);
reaction_props.readIfPresent("o2_limits_glucose", o2_limits_glucose);
if (!bool(o2_limits_glucose) && !bool(use_ml))
{
    FatalErrorInFunction
        << "o2_limits_glucose false needs use_ml true" << nl
        << exit(FatalError);
}
// pH set point for the base added at each biology update. Optional, a plain
// number: "pH_hold 6.3;". With it the update adds the ammonia that brings the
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


/*
scalar initial_microbe_conc = microbe_props.lookup<scalar>("putidaLiquid");

scalar initial_glucose = microbe_props.lookup<scalar>("glLiquid");

scalar initial_muconate = microbe_props.lookup<scalar>("maLiquid");
*/
/*
dimensionedScalar init_glucose
(   "initial_glucose",
     dimMoles/dimVolume,
     microbe_props.lookup("glLiquid"));

dimensionedScalar init_muconate
(   "initial_muconate",
    dimMoles/dimVolume,
    microbe_props.lookup("maLiquid"));
*/
//=================================================================
//
//Create volume scalars for bioeractor fields======================
/*
volScalarField pH
(
 IOobject
 (
  "pH",
  runTime.timeName(),
  mesh,
  IOobject::NO_READ,
  IOobject::AUTO_WRITE
 ),
 mesh,
 
 );

volScalarField glucose
(
 IOobject
 (
  "glucose",
  runTime.timeName(),
  mesh,
  IOobject::NO_READ,
  IOobject::AUTO_WRITE
 ),
 mesh,
 initial_glucose
 );

volScalarField muconate
(
 IOobject
 (
  "muconate",
  runTime.timeName(),
  mesh,
  IOobject::NO_READ,
  IOobject::AUTO_WRITE
 ),
 mesh,
 initial_muconate
 );
*/
volScalarField our
(
 IOobject
 (
  "our",
  runTime.timeName(),
  mesh,
  IOobject::READ_IF_PRESENT,
  IOobject::AUTO_WRITE
 ),
 mesh,
 dimensionedScalar("our", dimMoles/dimVolume/dimTime, 0)
);

volScalarField Hcell
(
 IOobject
 (
  "Hcell",
  runTime.timeName(),
  mesh,
  IOobject::READ_IF_PRESENT,
  IOobject::AUTO_WRITE
 ),
 mesh,
 dimensionedScalar("Hcell", dimMoles/dimVolume, 0)
);

IOdictionary HcellProperties
(
    IOobject
    (
        "HcellProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

dimensionedScalar DHcell
(
    "DHcell",
    dimArea/dimTime,
    HcellProperties.lookup("DHcell")
);

volScalarField pH
(
 IOobject
 (
  "pH",
  runTime.timeName(),
  mesh,
  IOobject::READ_IF_PRESENT,
  IOobject::AUTO_WRITE
 ),
 mesh,
 7.0
 );

volScalarField NH3_hold
(
 IOobject
 (
  "NH3_hold",
  runTime.timeName(),
  mesh,
  IOobject::READ_IF_PRESENT,
  IOobject::AUTO_WRITE
 ),
 mesh,
 0.0
 );

volScalarField NH4_hold
(
 IOobject
 (
  "NH4_hold",
  runTime.timeName(),
  mesh,
  IOobject::READ_IF_PRESENT,
  IOobject::AUTO_WRITE
 ),
 mesh,
 0.0
);

/*double liqvol = fvc::domainIntegrate(alpha2).value();
microbemodel::X_avg  = fvc::domainIntegrate(alpha2*microbe_conc).value()/liqvol;
microbemodel::G_avg  = fvc::domainIntegrate(alpha2*glucose).value()/liqvol;
microbemodel::M_avg  = fvc::domainIntegrate(alpha2*muconate).value()/liqvol;*/

//=================================================================
