// module process_routines (process_routines.f90)
#include "physics/casim/process_routines.hpp"

namespace lfric::physics::casim {

// allocate_procs (process_routines.f90)
void allocate_procs(int nxy_inner, V3<process_rate> procs, int nz, int nprocs, int ntotalq) {
  for (int ixy = 1; ixy <= nxy_inner; ++ixy) {
    for (int iproc = 1; iproc <= nprocs; ++iproc) {
      for (int iq = 1; iq <= ntotalq; ++iq) {
        procs(iq, iproc, ixy).column_data.allocate(nz);
      }
    }
  }

  for (int ixy = 1; ixy <= nxy_inner; ++ixy) {
    zero_procs(procs, ixy);
  }
}

// zero_procs (process_routines.f90)
void zero_procs(V2<process_rate> procs, int ub2, const V1<process_name>* iprocs, int niprocs) {
  int lb1 = procs.lo1;
  int ub1 = procs.lo1 + procs.n1 - 1;

  if (iprocs != nullptr) {
    int nproc = niprocs;
    for (int i = 1; i <= nproc; ++i) {
      int iproc = (*iprocs)(iprocs->lo + i - 1).id;
      for (int iq = lb1; iq <= ub1; ++iq) {
        procs(iq, iproc).column_data.fill(0.0);
      }
    }
  } else {
    int lb2 = procs.lo2;
    for (int iproc = lb2; iproc <= ub2; ++iproc) {
      for (int iq = lb1; iq <= ub1; ++iq) {
        procs(iq, iproc).column_data.fill(0.0);
      }
    }
  }
}

// zero_procs(procs(:,:,ixy), iprocs)
void zero_procs(V3<process_rate> procs, int ixy, const V1<process_name>* iprocs, int niprocs) {
  zero_procs(slice3(procs, ixy), procs.lo2 + procs.n2 - 1, iprocs, niprocs);
}

// zero_procs(procs(:,:,ixy), (/ iproc /))
void zero_procs(V3<process_rate> procs, int ixy, const process_name& iproc) {
  process_name one = iproc;
  V1<process_name> v{&one, 1, 1};
  zero_procs(slice3(procs, ixy), procs.lo2 + procs.n2 - 1, &v, 1);
}

// deallocate_procs (process_routines.f90)
void deallocate_procs(int nxy_inner, V3<process_rate> procs) {
  for (int ixy = 1; ixy <= nxy_inner; ++ixy) {
    for (int iproc = procs.lo2; iproc <= procs.lo2 + procs.n2 - 1; ++iproc) {
      for (int iq = procs.lo1; iq <= procs.lo1 + procs.n1 - 1; ++iq) {
        std::vector<double>().swap(procs(iq, iproc, ixy).column_data.d);
      }
    }
  }
}

}  // namespace lfric::physics::casim
