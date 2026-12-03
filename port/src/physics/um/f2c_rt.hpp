// Small helpers shared by the routines translated from the UM convection code.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Fortran LOGICAL (arrays of them are plain bytes, not std::vector<bool>).
using lg = unsigned char;

// Address of the first element of an array (what a Fortran actual argument is).
template <class T> inline T* ptr(V1<T> a) { return a.p; }
template <class T> inline T* ptr(V2<T> a) { return a.p; }
template <class T> inline T* ptr(V3<T> a) { return a.p; }
template <class T> inline T* ptr(A1<T>& a) { return a.v.data(); }
template <class T> inline T* ptr(A2<T>& a) { return a.v.data(); }
template <class T> inline T* ptr(A3<T>& a) { return a.v.data(); }

}  // namespace lfric::physics
