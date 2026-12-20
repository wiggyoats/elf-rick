// lfric::io without an output library: the port was built without XIOS.
#include <stdexcept>

#include "components/lfric-xios/output.hpp"

namespace lfric::io {

bool have_xios() { return false; }

std::unique_ptr<Output> make_xios_output(const XiosSetup&, const Meshes&, FunctionSpaceCollection&,
                                         const Coordinates&) {
  throw std::runtime_error("use_xios_io = .true., but the port was built without XIOS (set LFRIC_XIOS_DIR)");
}

}  // namespace lfric::io
