// Port of CASIM aerosol_routines.f90 (module aerosol_routines). Only allocate_aerosol and deallocate_aerosol
// are ported (aerosol_option = 0). NOT ported: abdulrazzakghan2000, abdulrazzakghan2000_dust, invert_partial_moment,
// invert_partial_moment_approx, invert_partial_moment_betterapprox, upperpartial_moment_logn, examine_aerosol.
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

}  // namespace lfric::physics::casim
