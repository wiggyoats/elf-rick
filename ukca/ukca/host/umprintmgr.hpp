// Host interface: the UM print manager's state UKCA uses (umprintmgr). printstatus and the message buffer ummessage
// are the host's (lfric_apps); the print levels are copies, checked against the host's at compile time
// (host_module_variables.cpp in lfric_apps).
#pragma once

#include <string>

namespace lfric::physics::umprintmgr {
extern int printstatus;
extern std::string ummessage;
}  // namespace lfric::physics::umprintmgr

namespace lfric::physics::uk::umprintmgr {
using ::lfric::physics::umprintmgr::printstatus;
using ::lfric::physics::umprintmgr::ummessage;
inline constexpr int prstatus_min = 1;
inline constexpr int prstatus_normal = 2;
inline constexpr int prstatus_oper = 3;
inline constexpr int prstatus_diag = 4;
}  // namespace lfric::physics::uk::umprintmgr
