// Host interface: the UM's UKCA options that RADAER reads (ukca_option_mod). i_ukca_radaer_prescribe_ssa is the
// host's, set by lfric_apps; do_not_prescribe is a copy, checked against the host's at compile time
// (host_module_variables.cpp in lfric_apps).
#pragma once

namespace lfric::physics::ukca_option_mod {
extern int i_ukca_radaer_prescribe_ssa;
}  // namespace lfric::physics::ukca_option_mod

namespace lfric::physics::uk::ukca_option_mod {
using ::lfric::physics::ukca_option_mod::i_ukca_radaer_prescribe_ssa;
inline constexpr int do_not_prescribe = 0;  // option code of i_ukca_radaer_prescribe_ssa
}  // namespace lfric::physics::uk::ukca_option_mod
