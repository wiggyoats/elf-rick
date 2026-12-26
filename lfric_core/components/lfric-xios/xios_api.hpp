// The parts of XIOS's C interface the port calls (src/interface/c and
// c_attr in the XIOS sources). These are the functions XIOS's own Fortran
// interface calls through ISO_C_BINDING; XIOS ships no C header for them.
// Strings are passed with their lengths, Fortran style; communicators as
// Fortran handles.
#pragma once

#include <mpi.h>

namespace lfric::xios {

using Ptr = void*;  // a handle to an XIOS object (context, domain, axis, file, field, ...)

extern "C" {
struct cxios_date {
  int year, month, day, hour, minute, second;
};
struct cxios_duration {
  double year, month, day, hour, minute, second, timestep;
};

void cxios_init_client(const char* client_id, int len, MPI_Fint* f_local_comm, MPI_Fint* f_return_comm);
void cxios_context_initialize(const char* context_id, int len, MPI_Fint* f_comm);
void cxios_context_handle_create(Ptr* ret, const char* id, int len);
void cxios_context_set_current(Ptr context, bool withswap);
void cxios_context_close_definition();
void cxios_context_finalize();
void cxios_finalize();
void cxios_update_calendar(int step);

void cxios_get_current_calendar_wrapper(Ptr* ret);
void cxios_set_calendar_wrapper_type(Ptr hdl, const char* type, int len);
void cxios_set_calendar_wrapper_timestep(Ptr hdl, cxios_duration timestep);
void cxios_update_calendar_timestep(Ptr hdl);
void cxios_create_calendar(Ptr hdl);
void cxios_set_calendar_wrapper_date_start_date(Ptr hdl, cxios_date date);
void cxios_set_calendar_wrapper_date_time_origin(Ptr hdl, cxios_date date);

void cxios_domaingroup_handle_create(Ptr* ret, const char* id, int len);
void cxios_domain_handle_create(Ptr* ret, const char* id, int len);
void cxios_domain_valid_id(bool* ret, const char* id, int len);
void cxios_xml_tree_add_domain(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_set_domain_ni_glo(Ptr hdl, int ni_glo);
void cxios_set_domain_ibegin(Ptr hdl, int ibegin);
void cxios_set_domain_ni(Ptr hdl, int ni);
void cxios_set_domain_type(Ptr hdl, const char* type, int len);
void cxios_set_domain_nvertex(Ptr hdl, int nvertex);
void cxios_set_domain_name(Ptr hdl, const char* name, int len);
void cxios_set_domain_dim_i_name(Ptr hdl, const char* name, int len);
void cxios_set_domain_lonvalue_1d(Ptr hdl, double* values, int* extent);
void cxios_set_domain_latvalue_1d(Ptr hdl, double* values, int* extent);
void cxios_set_domain_bounds_lon_1d(Ptr hdl, double* values, int* extent);
void cxios_set_domain_bounds_lat_1d(Ptr hdl, double* values, int* extent);
void cxios_set_domain_i_index(Ptr hdl, int* values, int* extent);

void cxios_axisgroup_handle_create(Ptr* ret, const char* id, int len);
void cxios_xml_tree_add_axis(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_set_axis_n_glo(Ptr hdl, int n_glo);
void cxios_set_axis_value(Ptr hdl, double* values, int* extent);
void cxios_axis_handle_create(Ptr* ret, const char* id, int len);
void cxios_axis_valid_id(bool* ret, const char* id, int len);
void cxios_zoom_axis_handle_create(Ptr* ret, const char* id, int len);
void cxios_zoom_axis_valid_id(bool* ret, const char* id, int len);
void cxios_set_zoom_axis_begin(Ptr hdl, int begin);
void cxios_set_zoom_axis_n(Ptr hdl, int n);

void cxios_filegroup_handle_create(Ptr* ret, const char* id, int len);
void cxios_set_filegroup_convention(Ptr hdl, const char* value, int len);
void cxios_set_filegroup_convention_str(Ptr hdl, const char* value, int len);
void cxios_set_filegroup_description(Ptr hdl, const char* value, int len);
void cxios_file_handle_create(Ptr* ret, const char* id, int len);
void cxios_file_valid_id(bool* ret, const char* id, int len);
void cxios_set_file_time_counter(Ptr hdl, const char* value, int len);
void cxios_set_file_time_counter_name(Ptr hdl, const char* value, int len);
void cxios_set_file_output_freq(Ptr hdl, cxios_duration freq);

void cxios_xml_tree_add_file(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_xml_tree_add_fieldtofile(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_xml_tree_add_fieldgrouptofile(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_set_file_name(Ptr hdl, const char* value, int len);
void cxios_set_file_type(Ptr hdl, const char* value, int len);
void cxios_set_file_mode(Ptr hdl, const char* value, int len);
void cxios_set_file_convention(Ptr hdl, const char* value, int len);
void cxios_set_file_convention_str(Ptr hdl, const char* value, int len);
void cxios_set_file_enabled(Ptr hdl, bool value);
void cxios_set_fieldgroup_enabled(Ptr hdl, bool value);
void cxios_set_fieldgroup_operation(Ptr hdl, const char* value, int len);
void cxios_set_field_name(Ptr hdl, const char* value, int len);
void cxios_set_field_prec(Ptr hdl, int value);
void cxios_set_field_operation(Ptr hdl, const char* value, int len);
void cxios_set_field_grid_ref(Ptr hdl, const char* value, int len);
void cxios_set_field_domain_ref(Ptr hdl, const char* value, int len);
void cxios_set_field_axis_ref(Ptr hdl, const char* value, int len);
void cxios_set_field_enabled(Ptr hdl, bool value);
void cxios_get_field_name(Ptr hdl, char* value, int len);
void cxios_get_field_grid_ref(Ptr hdl, char* value, int len);
void cxios_get_field_domain_ref(Ptr hdl, char* value, int len);
void cxios_get_field_axis_ref(Ptr hdl, char* value, int len);
void cxios_get_field_prec(Ptr hdl, int* value);
bool cxios_is_defined_field_prec(Ptr hdl);
bool cxios_is_defined_field_grid_ref(Ptr hdl);
bool cxios_is_defined_field_domain_ref(Ptr hdl);
bool cxios_is_defined_field_axis_ref(Ptr hdl);
bool cxios_is_defined_file_output_freq(Ptr hdl);
bool cxios_is_defined_file_convention(Ptr hdl);
bool cxios_is_defined_file_name(Ptr hdl);
bool cxios_is_defined_fieldgroup_prec(Ptr hdl);
void cxios_get_fieldgroup_prec(Ptr hdl, int* value);

void cxios_fieldgroup_handle_create(Ptr* ret, const char* id, int len);
void cxios_fieldgroup_valid_id(bool* ret, const char* id, int len);
void cxios_set_fieldgroup_default_value(Ptr hdl, double value);
void cxios_set_fieldgroup_check_if_active(Ptr hdl, bool value);
void cxios_field_handle_create(Ptr* ret, const char* id, int len);
void cxios_field_valid_id(bool* ret, const char* id, int len);
void cxios_field_is_active(Ptr hdl, bool at_current_timestep, bool* ret);
void cxios_write_data_k82(const char* field_id, int len, double* data, int nx, int ny, int tileid);

// Reading (xios_recv_field of a rank-1 array, as lfric_xios_read_mod calls it), and the attributes of read-mode files
// (lfric_xios_file_mod's register_with_context) and of the restart fields (lfric_xios_metafile_mod's add_field).
void cxios_read_data_k81(const char* field_id, int len, double* data, int nx);
void cxios_set_file_read_metadata_par(Ptr hdl, bool value);
void cxios_set_file_record_offset(Ptr hdl, int value);
void cxios_set_file_cyclic(Ptr hdl, bool value);
void cxios_get_file_output_freq(Ptr hdl, cxios_duration* freq);
void cxios_get_file_name(Ptr hdl, char* value, int len);
void cxios_get_file_convention(Ptr hdl, char* value, int len);
void cxios_set_fieldgroup_read_access(Ptr hdl, bool value);
void cxios_set_field_read_access(Ptr hdl, bool value);
void cxios_get_domain_ni(Ptr hdl, int* ni);
void cxios_get_axis_n_glo(Ptr hdl, int* n_glo);
void cxios_get_axis_value(Ptr hdl, double* values, int* extent);
bool cxios_is_defined_axis_value(Ptr hdl);
void cxios_set_variable_data_k8(const char* id, int len, double data, bool* exists);
void cxios_get_current_date(cxios_date* date);
void cxios_gridgroup_handle_create(Ptr* ret, const char* id, int len);
void cxios_grid_valid_id(bool* ret, const char* id, int len);
void cxios_xml_tree_add_grid(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_xml_tree_add_domaintogrid(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_xml_tree_add_axistogrid(Ptr parent, Ptr* child, const char* child_id, int len);
void cxios_set_domain_domain_ref(Ptr hdl, const char* value, int len);
void cxios_set_axis_axis_ref(Ptr hdl, const char* value, int len);
void cxios_xml_tree_add_field(Ptr parent, Ptr* child, const char* child_id, int len);
}

}  // namespace lfric::xios
