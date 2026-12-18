// fastjx_data (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_set_data_from_config();
void fastjx_set_limits(int* error_code_ptr, int row_length, int rows, int model_levels, int n_phot, int* chemlev_p, std::string* error_message_p, std::string* error_routine_p);
void fastjx_allocate_memory(int row_length, int rows);
void fastjx_deallocate_memory();
double flint(double tint, double t1, double t2, double t3, double f1, double f2, double f3);

}  // namespace lfric::physics::uk
