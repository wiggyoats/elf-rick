// cloudfracs_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void cloudfracs_nullify(cloudfracs_type& cloudfracs);
void cloudfracs_set_addresses();
void cloudfracs_list_make(cloudfracs_type& cloudfracs);
void cloudfracs_check_bad_values(cloudfracs_type& cloudfracs, std::string where_string);
void cloudfracs_list_clear(cloudfracs_type& cloudfracs);

}  // namespace lfric::physics::cm
