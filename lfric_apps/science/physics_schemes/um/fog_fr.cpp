// fog_fr (UM atmosphere_service/fog_fr.f90).
#include "science/physics_schemes/um/fog_fr.hpp"

#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/visbty.hpp"

namespace lfric::physics {

// fog_fr_mod: fog_fr
void fog_fr(const double* p_layer, const double* rhcrit, int levels, int pfield, const double* t, const double* aerosol, bool l_murk,
            const double* q, const double* qcl, const double* vis, double* ff, int nvis) {
  std::vector<double> p(pfield), qt(pfield), qs(pfield), qt_thresh(pfield);
  const auto at = [&](int i, int k) { return std::size_t(i) + std::size_t(pfield) * std::size_t(k); };
  for (int k = 0; k < levels; ++k) {
    for (int i = 0; i < pfield; ++i) {
      p[i] = p_layer[at(i, k)];
      qt[i] = q[at(i, k)] + qcl[at(i, k)];
    }
    qsat_wat(qs.data(), &t[at(0, k)], p.data(), pfield);
    for (int j = 0; j < nvis; ++j) {
      vistoqt(&vis[at(0, k) + std::size_t(pfield) * std::size_t(levels) * std::size_t(j)], qs.data(), &aerosol[at(0, k)], l_murk,
              pfield, qt_thresh.data());
      for (int i = 0; i < pfield; ++i) {
        const double bs = (1.0 - rhcrit[k]) * qs[i];
        double& f = ff[at(i, k) + std::size_t(pfield) * std::size_t(levels) * std::size_t(j)];
        if (qt_thresh[i] <= qt[i] - bs) {
          f = 1.0;
        } else if (qt_thresh[i] > qt[i] - bs && qt_thresh[i] <= qt[i]) {
          f = 1.0 - 0.5 * fipow((qt_thresh[i] - qt[i] + bs) / bs, 2);
        } else if (qt_thresh[i] > qt[i] && qt_thresh[i] <= qt[i] + bs) {
          f = 0.5 * fipow((qt[i] + bs - qt_thresh[i]) / bs, 2);
        } else {
          f = 0.0;
        }
      }
    }
  }
}

}  // namespace lfric::physics
