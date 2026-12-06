// Small helpers for the physiol family: array sections of a view (what a Fortran call like f(:,n) or
// g(:,:,n) passes).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// a(:,k) of a 2-D view.
template <class T>
inline V1<T> col(V2<T> a, int k) { return V1<T>{&a(a.lo1, k), a.lo1}; }

// a(:,:,k) of a 3-D view.
template <class T>
inline V2<T> slab(V3<T> a, int k) { return V2<T>{&a(a.lo1, a.lo2, k), a.lo1, a.n1, a.lo2}; }

}  // namespace lfric::physics
