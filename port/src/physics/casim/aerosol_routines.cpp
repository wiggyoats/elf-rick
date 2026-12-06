// Port of CASIM aerosol_routines.f90 (module aerosol_routines): allocate_aerosol, deallocate_aerosol only.
#include "physics/casim/aerosol_routines.hpp"

#include <algorithm>

namespace lfric::physics::casim {

// allocate_aerosol (aerosol_routines.f90)
void allocate_aerosol(aerosol_phys* aerophys, int nphys, aerosol_chem* aerochem, int nchem, int nmodes,
                      const aerosol_phys* initphys, const aerosol_chem* initchem) {
  // First allocate aerophys
  for (int k = 1; k <= nphys; ++k) {
    aerosol_phys& a = aerophys[k - 1];
    a.nmodes = nmodes;
    a.N.allocate(std::max(1, nmodes));
    a.M.allocate(std::max(1, nmodes));
    a.rd.allocate(std::max(1, nmodes));
    a.sigma.allocate(std::max(1, nmodes));
    a.rpart.allocate(std::max(1, nmodes));

    if (initphys != nullptr) a = *initphys;
  }

  // Then allocate aerochem
  for (int k = 1; k <= nchem; ++k) {
    aerosol_chem& c = aerochem[k - 1];
    c.nmodes = nmodes;
    c.vanthoff.allocate(std::max(1, nmodes));
    c.massmole.allocate(std::max(1, nmodes));
    c.density.allocate(std::max(1, nmodes));
    c.epsv.allocate(std::max(1, nmodes));
    c.beta.allocate(std::max(1, nmodes));
    c.bk.allocate(std::max(1, nmodes));

    // Fortran tests present(initphys) here but assigns initchem (looks like a bug: never reached with only one present)
    if (initphys != nullptr) {
      if (initchem == nullptr) throw std::runtime_error("allocate_aerosol: initphys present without initchem");
      c = *initchem;
    }
  }
}

// deallocate_aerosol (aerosol_routines.f90)
void deallocate_aerosol(aerosol_phys* aerophys, int nphys, aerosol_chem* aerochem, int nchem) {
  for (int k = 1; k <= nphys; ++k) {
    aerosol_phys& a = aerophys[k - 1];
    a.N.d = std::vector<double>();
    a.M.d = std::vector<double>();
    a.rd.d = std::vector<double>();
    a.sigma.d = std::vector<double>();
    a.rpart.d = std::vector<double>();
  }
  for (int k = 1; k <= nchem; ++k) {
    aerosol_chem& c = aerochem[k - 1];
    c.vanthoff.d = std::vector<double>();
    c.massmole.d = std::vector<double>();
    c.density.d = std::vector<double>();
    c.epsv.d = std::vector<double>();
    c.beta.d = std::vector<double>();
    c.bk.d = std::vector<double>();
  }
}

}  // namespace lfric::physics::casim
