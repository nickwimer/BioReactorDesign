// Stand-alone driver for putidaFoam's phModel.C, to compare the solver's own
// pH and base-dose functions with the Python copy.
#include "phModel.H"

#include <cstdio>
#include <cstdlib>

int main(int argc, char** argv)
{
    if (argc != 6)
    {
        std::fprintf(
            stderr, "usage: driver do_ml phosphate ammonia hcell pH_set\n");
        return 2;
    }
    using namespace acidbasemodel;
    const bool do_ml = std::atoi(argv[1]) != 0;
    const double phosphate = std::atof(argv[2]);
    const double ammonia = std::atof(argv[3]);
    const double hcell = std::atof(argv[4]);
    const double pH_set = std::atof(argv[5]);
    const double dose = ammoniaForPH(pH_set, phosphate, ammonia, hcell, do_ml);
    std::printf(
        "%.15g %.15g %.15g\n",
        pHOfTotals(phosphate, ammonia, hcell, do_ml),
        dose,
        pHOfTotals(phosphate, ammonia + (dose > 0.0 ? dose : 0.0), hcell, do_ml));
    return 0;
}
