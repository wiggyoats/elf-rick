// res_source_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void res_source_set_addresses();
void res_source_alloc(lg l_tracer, int n_points, res_source_type& res_source);
void res_source_init_zero(lg l_tracer, res_source_type& res_source);
void res_source_check_bad_values(res_source_type& res_source, int n_fields_tot, int k, std::string where_string);
void res_source_expand(lg l_tracer, int n_points_new, int* index_ic_p, res_source_type& res_source);
void res_source_combine(lg l_tracer, int* index_ic_p, res_source_type& res_source_a, res_source_type& res_source_m);
void res_source_dealloc(res_source_type& res_source);
void res_source_compress(int n_fields_tot, int n_points_new, int* index_ic_p, res_source_type& res_source);

}  // namespace lfric::physics::cm
