// Mirror of science_fixes_mod (UM) with the values um_physics_init_mod sets
// (all the fixes on, unconditionally, in lfric_atm).
#pragma once

namespace lfric::physics::science_fixes_mod {

inline bool l_pc2_homog_turb_q_neg = true;  // um_physics_init_mod (module default .false.)

// Fixes used by the large-scale precipitation; um_physics_init_mod sets them all .true. / second_fix.
constexpr int first_fix = 1, second_fix = 2;
inline int i_fix_mphys_drop_settle = second_fix;
inline bool l_fix_gr_autoc = true, l_fix_incloud_qcf = true, l_fix_mcr_frac_ice = true, l_fix_riming = true;
inline bool l_fix_tidy_rainfracs = true, l_fix_conv_precip_evap = true;


// (added for conv_gr)
inline bool l_fix_ccb_cct = true;  // um_physics_init_mod
inline bool l_fix_pc2_cnv_mix_phase = true;  // um_physics_init_mod
inline bool l_improve_cv_cons = true;  // um_physics_init_mod

}  // namespace lfric::physics::science_fixes_mod
