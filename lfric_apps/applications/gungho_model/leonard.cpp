// Port of leonard_term_alg_mod (lfric_atm): the Leonard term's increments.
#include "applications/gungho_model/leonard.hpp"

#include <stdexcept>

#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/leonard_kernels.hpp"
#include "applications/gungho_model/physics.hpp"
#include "infrastructure/invoke.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "components/science/builtins.hpp"

namespace gungho_model {

using lfric::Field;
using lfric::FsKind;
using lfric::r_def;
namespace builtins = lfric::builtins;
namespace psy = lfric::psy;

void leonard_term(Model& model, const LeonardInputs& in, const Field& mt_inc, const Field& thetal_inc,
                  const Field& u_inc, const r_def leonard_kl, const bool leonard_inc_ice, const int bl_levels,
                  const r_def dt) {
  using namespace leonard;
  constexpr int stencil_depth = 1;
  const bool moist = model.settings.moisture_formulation != "dry";
  const r_def planet_radius = model.settings.planet_radius;
  const Field& height_wth = model.height_wth;
  const Field& height_w3 = model.height_w3;
  PhysicsFields& pf = *model.physics;
  if (!pf.height_w1.is_initialised()) {
    pf.height_w1 = compute_height_continuous(model, FsKind::W1);
    pf.height_w2 = compute_height_continuous(model, FsKind::W2);
  }
  const Field& height_w1 = pf.height_w1;
  const Field& height_w2 = pf.height_w2;
  const Field& panel_id = model.coordinates.panel_id;
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);

  const Field thetal(model.theta.fs_ptr(), "thetal"), mt(model.theta.fs_ptr(), "mt"),
      vel_w2v_inc(model.theta.fs_ptr(), "vel_w2v_inc_leonard"), mr_ice(model.theta.fs_ptr(), "mr_ice");
  const Field klh(model.rho.fs_ptr(), "klh");
  const Field klm_sh_w2h(mesh_fs(model, 1, FsKind::W2H), "klm_sh_w2h");
  if (leonard_inc_ice) builtins::setval_X(mr_ice, *in.mr_s);
  else builtins::setval_c(mr_ice, 0.0);
  if (in.klm_tke) {
    // leonard_tke: the momentum coefficient averaged to the shifted mesh's horizontal faces (leonard_klm_tke, on
    // Wtheta, is W3 of the shifted mesh), and the heat one, both times leonard_kl
    builtins::setval_c(klm_sh_w2h, 0.0);
    w3_to_w2_average(klm_sh_w2h, in.klm_tke->viewed_on(mesh_fs(model, 1, FsKind::W3)), rmultiplicity_w2h(model, 1));
    builtins::inc_a_times_X(leonard_kl, klm_sh_w2h);
    builtins::a_times_X(klh, leonard_kl, *in.klh_tke);
  } else {
    builtins::setval_c(klm_sh_w2h, leonard_kl);
    builtins::setval_c(klh, leonard_kl);
  }

  psy::invoke(leonard_term_kl_kernel{}, klh, psy::stencil(*in.velocity_w2v, stencil_depth), height_wth, dt, bl_levels);
  psy::invoke(leonard_term_th_kernel{}, vel_w2v_inc, psy::stencil(*in.velocity_w2v, stencil_depth),
              psy::stencil(*in.velocity_w2v, stencil_depth), *in.dtrdz_tq_bl, klh, *in.wetrho_in_w3, height_w3,
              planet_radius, bl_levels);
  builtins::setval_c(u_inc, 0.0);
  psy::invoke(leonard_term_u_kernel{}, u_inc, psy::stencil(*in.u, stencil_depth),
              psy::stencil(*in.velocity_w2v, stencil_depth), vel_w2v_inc, klm_sh_w2h, *in.dtrdz_fd2, height_w1,
              height_w2, *in.wetrho_in_w2, psy::stencil(panel_id, stencil_depth),
              psy::read_only(c.face_selector_ew, *c.w3_2d), psy::read_only(c.face_selector_ns, *c.w3_2d),
              planet_radius, dt, bl_levels);
  // the liquid-water potential temperature
  builtins::X_times_Y(thetal, *in.theta, *in.exner_in_wth);
  builtins::inc_X_minus_bY(thetal, lfric::physics::planet_constants_mod::lcrcp, *in.mr_cl);
  builtins::inc_X_minus_bY(thetal, lfric::physics::planet_constants_mod::lsrcp, mr_ice);
  builtins::inc_X_divideby_Y(thetal, *in.exner_in_wth);
  psy::invoke(leonard_term_th_kernel{}, thetal_inc, psy::stencil(thetal, stencil_depth),
              psy::stencil(*in.velocity_w2v, stencil_depth), *in.dtrdz_tq_bl, klh, *in.rho, height_w3,
              planet_radius, bl_levels);
  if (moist) {
    builtins::X_plus_Y(mt, *in.mr_v, *in.mr_cl);
    builtins::inc_X_plus_Y(mt, mr_ice);
    psy::invoke(leonard_term_th_kernel{}, mt_inc, psy::stencil(mt, stencil_depth),
                psy::stencil(*in.velocity_w2v, stencil_depth), *in.dtrdz_tq_bl, klh, *in.rho, height_w3,
                planet_radius, bl_levels);
  }
}

}  // namespace gungho_model
