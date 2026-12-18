// Port of CASIM aerosol_routines.f90 (module aerosol_routines): allocate_aerosol, deallocate_aerosol,
// examine_aerosol (without aerosol processing, l_process), abdulrazzakghan2000 and the moment functions it uses
// (moment_logn, upperpartial_moment_logn, invert_partial_moment_betterapprox, normal_quantile).
// NOT ported: abdulrazzakghan2000_dust, invert_partial_moment, invert_partial_moment_approx.
//
// A V1 view carries no extent, so the arrays whose size(...) the Fortran uses are passed as A1 or std::vector
// (overloads), or as pointer + count (the core routines).
#pragma once
#include <vector>

#include "physics/casim/casim_common.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

namespace aerosol_routines {
inline bool l_warned_of_prag_hack = false;
}

// allocate_aerosol (aerosol_routines.f90); initphys / initchem are the optional arguments (nullptr = absent).
// Core: aerophys(1:nphys), aerochem(1:nchem) (size(aerophys), size(aerochem) in the Fortran).
void allocate_aerosol(aerosol_phys* aerophys, int nphys, aerosol_chem* aerochem, int nchem, int nmodes,
                      const aerosol_phys* initphys = nullptr, const aerosol_chem* initchem = nullptr);

// deallocate_aerosol (aerosol_routines.f90)
void deallocate_aerosol(aerosol_phys* aerophys, int nphys, aerosol_chem* aerochem, int nchem);

inline void allocate_aerosol(A1<aerosol_phys>& aerophys, A1<aerosol_chem>& aerochem, int nmodes,
                             const aerosol_phys* initphys = nullptr, const aerosol_chem* initchem = nullptr) {
  allocate_aerosol(aerophys.v.data(), int(aerophys.v.size()), aerochem.v.data(), int(aerochem.v.size()), nmodes,
                   initphys, initchem);
}
inline void allocate_aerosol(std::vector<aerosol_phys>& aerophys, std::vector<aerosol_chem>& aerochem, int nmodes,
                             const aerosol_phys* initphys = nullptr, const aerosol_chem* initchem = nullptr) {
  allocate_aerosol(aerophys.data(), int(aerophys.size()), aerochem.data(), int(aerochem.size()), nmodes, initphys,
                   initchem);
}
inline void deallocate_aerosol(A1<aerosol_phys>& aerophys, A1<aerosol_chem>& aerochem) {
  deallocate_aerosol(aerophys.v.data(), int(aerophys.v.size()), aerochem.v.data(), int(aerochem.v.size()));
}
inline void deallocate_aerosol(std::vector<aerosol_phys>& aerophys, std::vector<aerosol_chem>& aerochem) {
  deallocate_aerosol(aerophys.data(), int(aerophys.size()), aerochem.data(), int(aerochem.size()));
}

// abdulrazzakghan2000 (aerosol_routines.f90): the aerosol activated in each mode (nccn(1:phys.nmodes)) and the peak
// supersaturation; active_phys as the Fortran's optional argument (nullptr = absent).
void abdulrazzakghan2000(double w, double p, double T, const aerosol_phys& phys, const aerosol_chem& chem,
                         V1<double> nccn, double& smax, const aerosol_active* active_phys, double& nccn_active,
                         bool& l_useactive);
double moment_logn(double N, double rm, double sigma, double p);
double upperpartial_moment_logn(double N, double rm, double sigma, double p, double rcrit);
double invert_partial_moment_betterapprox(double mup, double p, double N, double rm, double sigma);
double normal_quantile(double p);

// examine_aerosol (aerosol_routines.f90): the modes' number, mass, radius and hygroscopicity from the aerosol
// fields of one column (aerofields(:,:), qfields(:,:)); icall as the Fortran's optional argument.
void examine_aerosol(V2<double> aerofields, V2<double> qfields, V1<aerosol_phys> aerophys, V1<aerosol_chem> aerochem,
                     V1<aerosol_active> aeroact, V1<aerosol_phys> dustphys, V1<aerosol_chem> dustchem,
                     V1<aerosol_active> dustact, V1<aerosol_active> aeroice, V1<aerosol_active> dustliq, int icall);

}  // namespace lfric::physics::casim
