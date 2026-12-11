// ancil_info (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ancil_info_alloc(int land_pts, int t_i_length, int t_j_length, int nice, int nsoilt, int ntype, ainfo_data_type& ainfo_data);
void ancil_info_assoc(ainfo_type& ainfo, ainfo_data_type& ainfo_data);
void ancil_info_nullify(ainfo_type& ainfo);
void ancil_info_dealloc(ainfo_data_type& ainfo_data);

}  // namespace lfric::physics::uk
