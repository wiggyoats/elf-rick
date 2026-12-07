// The physics prognostics lfric_atm carries by transport (the tracer
// collections of the gungho_transport_control algorithm): the "all outer"
// tracers (positive: conv_prog_precip, the PC2 cloud fractions, precfrac;
// general: conv_prog_dtheta / conv_prog_dmv when advected) are transported
// from their value after slow physics in every outer iteration; the "last
// outer" ones (departure_exner_wth) in the final one. The values live in the
// physics store (atm_fields.hpp); transport works on copies in the model's
// Wtheta space and the result is put back for the fast physics.
#pragma once

#include <functional>

#include "apps/gungho_model/gungho_model.hpp"

namespace gungho_model {

// The tracer step of one outer iteration of the semi-implicit stepper, called
// by gungho_transport_control_alg after the potential temperature (with the
// controller's FFSL transport). Empty (nothing to do) without the physics, or
// in a dry run. Throws for a stepper whose tracer transport is not ported
// when there are tracers.
std::function<void(FfslTransport&)> make_tracer_hook(Model& model, int outer, Stepper stepper);

}  // namespace gungho_model
