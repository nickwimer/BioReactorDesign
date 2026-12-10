#ifndef phModel_H
#define phModel_H

#include <vector>
#include <string>
#include <map>
#include <scalar.H>
#include <array>

namespace acidbasemodel
{
    extern const int PB;
    extern const int PA;
    extern const int NB;
    extern const int NA;
    extern const int MB;
    // extern const int MA;
    extern const int PhosphateBuffer;
    extern const int AmmoniaBase;
    extern const int MuconicAcid;
    extern const int nvars;
    extern std::map<std::string, int> system_keys;

    extern const double Kw;
    extern std::vector<double> Ka;
    extern std::vector<double> charges;
    extern double pH_avg;

    void getTotalConc(std::vector<double>& abSystem, std::vector<double>& totalConc);
    void getSystemID(std::string name, std::vector<int>& id_map, int foam_id);
    void activity(double Is, std::vector<double>& a);
    double getSpectatorsNonBio(std::vector<double>& totalConc, std::vector<double>& a);
    double ionicStrength(double a_H, std::vector<double>& totalConc, std::vector<double>& a,  bool do_ml = false);
    double charge(double H, std::vector<double>& totalConc, std::vector<double>& a, bool do_ml = false);
    double dchargedH(double H, std::vector<double>& totalConc, std::vector<double>& a);
    double NewtonRaphson(double H_init, std::vector<double>& totalConc, std::vector<double>& a, bool do_ml = false);  
    double pHOfTotals(double phosphate, double ammonia, double hcell, bool do_ml = false);
    double ammoniaForPH(double pH_set, double phosphate, double ammonia, double hcell, bool do_ml = false);
    double baseFraction(double pH_reading, double pH_set, double band, double bias);
}

#endif
