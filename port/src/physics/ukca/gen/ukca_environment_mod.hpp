// ukca_environment_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void clear_environment_fields();
void ukca_set_environment_2d_logical(std::string varname, A2<lg>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p);
void ukca_set_environment_0d_real(std::string varname, double field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p);
void ukca_set_environment_2d_integer(std::string varname, A2<int>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p);
void ukca_set_environment_2d_real(std::string varname, A2<double>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p);
void ukca_set_environment_3d_real(std::string varname, A3<double>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p);
void ukca_set_environment_1d_real(std::string varname, A1<double>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p);
void set_field_2d_logical(int i_field, int i1, int i2, int j1, int j2, A2<lg>& field_data, A2<lg>& env_field);
void set_field_0d_real(int i_field, double field_data, double& env_field);
void set_field_2d_integer(int i_field, int i1, int i2, int j1, int j2, A2<int>& field_data, A2<int>& env_field);
void set_field_2d_real(int i_field, int i1, int i2, int j1, int j2, A2<double>& field_data, A2<double>& env_field);
void set_field_2d_real_k(int i_field, int i1, int i2, int j1, int j2, int k1, int k2, int k, A2<double>& field_data, A3<double>& env_field);
void set_field_3d_real(int i_field, int i1, int i2, int j1, int j2, int k1, int k2, A3<double>& field_data, A3<double>& env_field);
void set_field_1d_real(int i_field, int i1, int i2, A1<double>& field_data, A1<double>& env_field);

void ukca_set_environment_4d_real(std::string varname, A4<double>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p);
void set_field_4d_real(int i_field, int i1, int i2, int j1, int j2, int k1, int k2, int n1, int n2, A4<double>& field_data, A4<double>& env_field);
}  // namespace lfric::physics::uk
