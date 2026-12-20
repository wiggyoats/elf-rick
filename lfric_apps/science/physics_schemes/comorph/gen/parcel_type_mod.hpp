// parcel_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void parcel_set_addresses();
void parcel_alloc(lg l_tracer, int n_points, parcel_type& parcel);
void parcel_init_zero(lg l_tracer, parcel_type& parcel);
void parcel_compress(lg l_tracer, parcel_type& parcel);
void parcel_check_bad_values(parcel_type& parcel, int n_fields_tot, int k, std::string where_string);
void parcel_expand(lg l_tracer, int n_points_new, int* index_ic_p, parcel_type& parcel);
void parcel_combine(lg l_tracer, lg l_down, int* index_ic_p, parcel_type& parcel_a, parcel_type& parcel_m);
void parcel_copy(lg l_tracer, parcel_type& parcel, parcel_type& parcel_new, int* index_ic_p);

}  // namespace lfric::physics::cm
