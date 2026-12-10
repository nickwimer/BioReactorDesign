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
  std::vector<double> charges = {0.0, 1.0, 2.0};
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

  double getSpectatorsNonBio(std::vector<double>& totalConc,  std::vector<double>& a)
  {
    double H_set = std::pow(10, -7.0);
    double Z = H_set/a[1] - H_set*totalConc[PhosphateBuffer] * a[2]/(H_set * a[2] + Ka[PhosphateBuffer] * a[1]) \
      - 2.0 * totalConc[PhosphateBuffer] * Ka[PhosphateBuffer] * a[1]/(H_set * a[2] + Ka[PhosphateBuffer] * a[1]) \
      - Kw/(H_set * a[1]);
      
    return -Z;
  }

  double ionicStrength(double a_H, std::vector<double>& totalConc, std::vector<double>& a,  bool do_ml)
  {

    double mm_ratio = do_ml ? 0.0 : 1.0;
    double meml_ratio = do_ml ? 1.0 : 0.0;
    double Is = 0.5*(a_H/a[1]                                           \
                     + totalConc[AmmoniaBase] * a_H / (a_H + Ka[AmmoniaBase]*a[1]) \
                     + totalConc[PhosphateBuffer] * a_H * a[2] / (a_H * a[2] + Ka[PhosphateBuffer] * a[1]) \
                     + 4.0 * totalConc[PhosphateBuffer] * Ka[PhosphateBuffer] * a[1] / (a_H * a[2] + Ka[PhosphateBuffer] * a[1]) \
                     + Kw /(a[1] * a_H)                                 \
                     + totalConc[nvars/2]
                     + mm_ratio * totalConc[MuconicAcid]        \
                     + meml_ratio * totalConc[nvars/2+1] / a[1]);
    return Is;
  }

  void activity(double Is, std::vector<double>& a)
  {
    if(Is <= 0.5)
      {
        for(int i = 0; i < 3; i++)
          {
            double exponent = -0.51 * charges[i] * charges[i]           \
              * (std::sqrt(Is) / (1.0 + std::sqrt(Is)) - 0.3 * Is);
            a[i] = std::pow(10, exponent);
          }
      }
    else
      {
        for(int i = 0; i < 3; i++)
          {
            a[i] = 1.0;
          }
      }
  }

  double charge(double a_H, std::vector<double>& totalConc, std::vector<double>& a, bool do_ml)
  {
    double muc_ratio = do_ml ? 0.0 : 2.0;
    double meml_ratio = do_ml ? 1.0 : 0.0;
    double ch = a_H/a[1]  // H = +totalConc[nvars/2 + 1] when ch = 0
      + totalConc[AmmoniaBase] * a_H / (a_H + Ka[AmmoniaBase] * a[1])  \
      - totalConc[PhosphateBuffer] * a_H * a[2] / (a_H * a[2] + Ka[PhosphateBuffer] * a[1]) \
      - 2.0 * totalConc[PhosphateBuffer] * Ka[PhosphateBuffer] * a[1] / (a_H * a[2] + Ka[PhosphateBuffer] * a[1]) \
      - Kw / (a_H * a[1]) \
      + totalConc[nvars/2] 
      // TODO: track each of these terms
      - meml_ratio * totalConc[nvars/2 + 1] // TODO: Check sign (+? -?)
      - muc_ratio * totalConc[MuconicAcid];

    return ch;
  }
  
  double dchargedH(double a_H, std::vector<double>& totalConc, std::vector<double>& a)
  {
    double dchdH = 1.0/a[1] \
      + Ka[AmmoniaBase] * totalConc[AmmoniaBase] * a[1] / ((Ka[AmmoniaBase] * a[1] + a_H) * (Ka[AmmoniaBase] * a[1] + a_H))
      - Ka[PhosphateBuffer] * totalConc[PhosphateBuffer] * a[1] * a[2] / ((Ka[PhosphateBuffer] * a[1] + a_H * a[2]) * (Ka[PhosphateBuffer] * a[1] + a_H * a[2]))
      + 2.0 * totalConc[PhosphateBuffer] * Ka[PhosphateBuffer] * a[1] * a[2] / ((Ka[PhosphateBuffer] * a[1] + a_H * a[2]) * (Ka[PhosphateBuffer] * a[1] + a_H * a[2]))
      + Kw/(a_H*a_H * a[1]);
    
    return dchdH;
  }

  double NewtonRaphson(double H_init, std::vector<double>& totalConc, std::vector<double>& a, bool do_ml)
  {
    double tol = 1.0E-14;
    const double H_floor = 1.0E-14;
    double H_seed = H_init > H_floor ? H_init : H_floor;
    double test = charge(H_seed, totalConc, a, do_ml);
    // std::cout << "Initialized Charge is: " << test << "\n";
    double H_next = 0.0;
    double H_now = H_seed;
    int iter = 0;
    while(std::abs(test) > tol && iter<100)
    { 
      double chargeCurrent = charge(H_now, totalConc, a, do_ml);
      double dchargedHCurrent = dchargedH(H_now, totalConc, a);
      H_next =  H_now - charge(H_now, totalConc, a, do_ml)/dchargedH(H_now, totalConc, a);
        if (!(H_next > H_floor))
          {
            H_next = H_floor;
          }
        test = charge(H_next, totalConc, a, do_ml);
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
}
