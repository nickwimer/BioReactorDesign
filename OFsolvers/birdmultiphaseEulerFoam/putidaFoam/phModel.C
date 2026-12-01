#include "phModel.H"
#include <algorithm>
#include <map>
#include <vector>
#include <string>
#include <cmath>

namespace acidbasemodel
{
  // PB=HPO4, PA=H2PO4, NB=NH3, NA=NH4, MB=C6H4O4
  const int PB = 0; // HPO4
  const int PA = 1; // H2PO4
  const int NB = 2; // NH3
  const int NA = 3; // NH4
  const int MB = 4; // C6H4O4
  // const int MA = 5;
  
  const int PhosphateBuffer = 0;
  const int AmmoniaBase = 1;
  const int MuconicAcid = 2;
  const int nvars = 6;

  std::vector<double> Ka = {6.2E-8, 5.56E-10, 0.0};
  //Ka[0] = 6.2E-8;
  //Ka[AmmoniaBase] = 5.56E-10;
  //Ka[MuconicAcid] = 0.0;
  const double Kw = 1.0E-14;
  
  double pH_avg = 0.0;
  
  std::map<std::string, int> system_keys = {{"HPO4.liquid", 0},
					    {"H2PO4.liquid", 1},
					    {"NH3.liquid", 2},
					    {"NH4.liquid", 3},
					    {"C6H4O4.liquid", 4}};
					    // {"C6H6O4.liquid", 5}};
  
  void getSystemID(std::string name, std::vector<int>& id_map, int foam_id)
  {
    auto it = system_keys.find(name);
    if(it != system_keys.end())
      {
	id_map[it->second] = foam_id;
      }
  }

  void getTotalConc(std::vector<double>& abSystem, std::vector<double>& totalConc)
  {
    for(int i = 0; i<nvars/2 - 1; i++)
      {
	totalConc[i] = abSystem[2*i] + abSystem[2*i+1];
      }
    totalConc[MuconicAcid] = abSystem[MB];
  }

  void getSpectatorsNonBio(std::vector<double>& totalConc)
  {
    double H_set = 1.0E-07;
    double Z = H_set - H_set*totalConc[PhosphateBuffer]/(H_set + Ka[PhosphateBuffer])
      - 2.0 * totalConc[PhosphateBuffer] * Ka[PhosphateBuffer]/(H_set + Ka[PhosphateBuffer])
      - Kw/H_set;
      
    totalConc[nvars/2] = -Z;
  }

  double charge(double H, std::vector<double>& totalConc, bool do_ml)
  {
    double muc_ratio = do_ml ? 0.0 : 2.0;
    double meml_ratio = do_ml ? 1.0 : 0.0;
    double ch = H // H = +totalConc[nvars/2 + 1] when ch = 0
      + totalConc[AmmoniaBase] * H / (H + Ka[AmmoniaBase])
      - totalConc[PhosphateBuffer] * H / (H + Ka[PhosphateBuffer])
      - 2.0 * totalConc[PhosphateBuffer] * Ka[PhosphateBuffer] / (H + Ka[PhosphateBuffer])
      - Kw / H
      + totalConc[nvars/2]
      // TODO: track each of these terms
      - meml_ratio * totalConc[nvars/2 + 1] // TODO: Check sign (+? -?)
      - muc_ratio * totalConc[MuconicAcid];

    return ch;
  }
  
  double dchargedH(double H, std::vector<double>& totalConc)
  {
    double dchdH = 1.0
      + Ka[AmmoniaBase] * totalConc[AmmoniaBase] / ((Ka[AmmoniaBase] + H) * (Ka[AmmoniaBase] + H))
      - Ka[PhosphateBuffer] * totalConc[PhosphateBuffer] / ((Ka[PhosphateBuffer] + H) * (Ka[PhosphateBuffer] + H))
      + 2.0 * totalConc[PhosphateBuffer] * Ka[PhosphateBuffer] / ((Ka[PhosphateBuffer] + H) * (Ka[PhosphateBuffer] + H))
      + Kw/(H*H);
    
    return dchdH;
  }

  double NewtonRaphson(double H_init, std::vector<double>& totalConc, bool do_ml)
  {
    double tol = 1.0E-14;
    const double H_floor = 1.0E-14;
    double H_seed = H_init > H_floor ? H_init : H_floor;
    double test = charge(H_seed, totalConc, do_ml);
    // std::cout << "Initialized Charge is: " << test << "\n";
    double H_next = 0.0;
    double H_now = H_seed;
    int iter = 0;
    while(std::abs(test) > tol && iter<100)
    { 
        double chargeCurrent = charge(H_now, totalConc, do_ml);
        double dchargedHCurrent = dchargedH(H_now, totalConc);
        H_next =  H_now - charge(H_now, totalConc, do_ml)/dchargedH(H_now, totalConc);
        if (!(H_next > H_floor))
          {
            H_next = H_floor;
          }
        test = charge(H_next, totalConc, do_ml);
        H_now = H_next;
        iter += 1;
    }
    return H_now;
  }

  // pH of a liquid from its totals in mol/L: phosphate, ammonia and the ML
  // proton source (Hcell). These are the steps phReact.H takes for one cell;
  // keep the two in step.
  double pHOfTotals(double phosphate, double ammonia, double hcell, bool do_ml)
  {
    std::vector<double> totalConc(nvars/2 + 2, 0.0);
    totalConc[PhosphateBuffer] = phosphate;
    totalConc[AmmoniaBase] = ammonia;
    getSpectatorsNonBio(totalConc);
    totalConc[nvars/2 + 1] = do_ml ? hcell : 0.0;
    double H = NewtonRaphson(1.0E-15, totalConc, do_ml);
    if (H < 1.0E-14)
      {
        H = 1.0E-14;
      }
    return -std::log10(H);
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
}
