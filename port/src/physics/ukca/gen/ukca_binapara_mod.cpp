// ukca_binapara_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_binapara_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"

namespace lfric::physics::uk {

// ukca_binapara (ukca_binapara_mod.f90 lines 58-295)
void ukca_binapara(int nbox, double* t_in_p, double* rh_in_p, double* h2so4_in_p, double* jveh_p, double* rc_p) {
  V1<double> t_in{t_in_p, 1};
  V1<double> rh_in{rh_in_p, 1};
  V1<double> h2so4_in{h2so4_in_p, 1};
  V1<double> jveh{jveh_p, 1};
  V1<double> rc{rc_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_BINAPARA";
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] A1<double> t(1, nbox);
  [[maybe_unused]] A1<double> rh(1, nbox);
  [[maybe_unused]] double tdegk = uninit_value<double>();
  [[maybe_unused]] double tdegk2 = uninit_value<double>();
  [[maybe_unused]] double tdegk3 = uninit_value<double>();
  [[maybe_unused]] double logrh = uninit_value<double>();
  [[maybe_unused]] double logrh2 = uninit_value<double>();
  [[maybe_unused]] double logrh3 = uninit_value<double>();
  [[maybe_unused]] double logh2so4 = uninit_value<double>();
  [[maybe_unused]] double logh2so42 = uninit_value<double>();
  [[maybe_unused]] double logh2so43 = uninit_value<double>();
  [[maybe_unused]] A1<double> h2so4(1, nbox);
  [[maybe_unused]] A1<double> termx(1, nbox);
  [[maybe_unused]] A1<double> ntot(1, nbox);
  [[maybe_unused]] A1<double> ntot_out(1, nbox);
  [[maybe_unused]] A1<double> jveh_out(1, nbox);
  [[maybe_unused]] A1<double> rc_out(1, nbox);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] A1<double> logrha(1, nbox);
  [[maybe_unused]] A1<double> logh2so4a(1, nbox);
  for (int _i1 = 1; _i1 <= nbox; ++_i1)
    t(_i1) = t_in(_i1);
  for (int _i2 = 1; _i2 <= nbox; ++_i2)
    rh(_i2) = rh_in(_i2);
  for (int _i3 = 1; _i3 <= nbox; ++_i3)
    h2so4(_i3) = h2so4_in(_i3);
  for (int _i4 = 1; _i4 <= nbox; ++_i4) {
    const bool _m5 = (t(_i4) < 190.15);
    if (_m5) t(_i4) = 190.15;
  }
  for (int _i6 = 1; _i6 <= nbox; ++_i6) {
    const bool _m7 = (t(_i6) > 300.15);
    if (_m7) t(_i6) = 300.15;
  }
  for (int _i8 = 1; _i8 <= nbox; ++_i8) {
    const bool _m9 = (rh(_i8) < 0.0001);
    if (_m9) rh(_i8) = 0.0001;
  }
  for (int _i10 = 1; _i10 <= nbox; ++_i10) {
    const bool _m11 = (rh(_i10) > 1.0);
    if (_m11) rh(_i10) = 1.0;
  }
  for (int _i12 = 1; _i12 <= nbox; ++_i12) {
    const bool _m13 = (h2so4(_i12) < 1.0e4);
    if (_m13) h2so4(_i12) = 1.0e4;
  }
  for (int _i14 = 1; _i14 <= nbox; ++_i14) {
    const bool _m15 = (h2so4(_i14) > 1.0e11);
    if (_m15) h2so4(_i14) = 1.0e11;
  }
  log_v(nbox, ptr(rh), ptr(logrha));
  log_v(nbox, ptr(h2so4), ptr(logh2so4a));
  { const int _e16 = nbox;
  for (jl = 1; jl <= _e16; ++jl) {
    logrh = logrha(jl);
    logrh2 = (logrh * logrh);
    logrh3 = (logrh2 * logrh);
    logh2so4 = logh2so4a(jl);
    logh2so42 = (logh2so4 * logh2so4);
    logh2so43 = (logh2so42 * logh2so4);
    tdegk = t(jl);
    tdegk2 = (tdegk * tdegk);
    tdegk3 = (tdegk2 * tdegk);
    termx(jl) = (((((((((0.7409967177282139 - (0.002663785665140117 * tdegk)) + (0.002010478847383187 * logrh)) - ((0.0001832894131464668 * tdegk) * logrh)) + (0.001574072538464286 * logrh2)) - ((0.00001790589121766952 * tdegk) * logrh2)) + (0.0001844027436573778 * logrh3)) - ((1.503452308794887e-6 * tdegk) * logrh3)) - (0.003499978417957668 * logh2so4)) + ((0.0000504021689382576 * tdegk) * logh2so4));
    jveh(jl) = (((((((((((((((((((((((((((((((((((((((((((((((((0.1430901615568665 + (2.219563673425199 * tdegk)) - (0.02739106114964264 * tdegk2)) + (0.00007228107239317088 * tdegk3)) + (5.91822263375044 / termx(jl))) + (0.1174886643003278 * logrh)) + ((0.4625315047693772 * tdegk) * logrh)) - ((0.01180591129059253 * tdegk2) * logrh)) + ((0.0000404196487152575 * tdegk3) * logrh)) + (((15.79628615047088 * logrh)) / termx(jl))) - (0.215553951893509 * logrh2)) - ((0.0810269192332194 * tdegk) * logrh2)) + ((0.001435808434184642 * tdegk2) * logrh2)) - ((4.775796947178588e-6 * tdegk3) * logrh2)) - (((2.912974063702185 * logrh2)) / termx(jl))) - (3.588557942822751 * logrh3)) + ((0.04950795302831703 * tdegk) * logrh3)) - ((0.0002138195118737068 * tdegk2) * logrh3)) + ((3.108005107949533e-7 * tdegk3) * logrh3)) - (((0.02933332747098296 * logrh3)) / termx(jl))) + (1.145983818561277 * logh2so4)) - ((0.6007956227856778 * tdegk) * logh2so4)) + ((0.00864244733283759 * tdegk2) * logh2so4)) - ((0.00002289467254710888 * tdegk3) * logh2so4)) - (((8.44984513869014 * logh2so4)) / termx(jl))) + ((2.158548369286559 * logrh) * logh2so4)) + (((0.0808121412840917 * tdegk) * logrh) * logh2so4)) - (((0.0004073815255395214 * tdegk2) * logrh) * logh2so4)) - (((4.019572560156515e-7 * tdegk3) * logrh) * logh2so4)) + ((((0.7213255852557236 * logrh) * logh2so4)) / termx(jl))) + ((1.62409850488771 * logrh2) * logh2so4)) - (((0.01601062035325362 * tdegk) * logrh2) * logh2so4)) + (((0.00003771238979714162 * tdegk2) * logrh2) * logh2so4)) + (((3.217942606371182e-8 * tdegk3) * logrh2) * logh2so4)) - ((((0.01132550810022116 * logrh2) * logh2so4)) / termx(jl))) + (9.71681713056504 * logh2so42)) - ((0.1150478558347306 * tdegk) * logh2so42)) + ((0.0001570982486038294 * tdegk2) * logh2so42)) + ((4.009144680125015e-7 * tdegk3) * logh2so42)) + (((0.7118597859976135 * logh2so42)) / termx(jl))) - ((1.056105824379897 * logrh) * logh2so42)) + (((0.00903377584628419 * tdegk) * logrh) * logh2so42)) - (((0.00001984167387090606 * tdegk2) * logrh) * logh2so42)) + (((2.460478196482179e-8 * tdegk3) * logrh) * logh2so42)) - ((((0.05790872906645181 * logrh) * logh2so42)) / termx(jl))) - (0.1487119673397459 * logh2so43)) + ((0.002835082097822667 * tdegk) * logh2so43)) - ((9.24618825471694e-6 * tdegk2) * logh2so43)) + ((5.004267665960894e-9 * tdegk3) * logh2so43)) - (((0.01270805101481648 * logh2so43)) / termx(jl)));
    ntot(jl) = ((((((((((((((((((((((((((((((((((((((((((((((((((-0.002954125078716302) - (0.0976834264241286 * tdegk)) + (0.001024847927067835 * tdegk2)) - (2.186459697726116e-6 * tdegk3)) - (0.1017165718716887 / termx(jl))) - (0.002050640345231486 * logrh)) - ((0.007585041382707174 * tdegk) * logrh)) + ((0.0001926539658089536 * tdegk2) * logrh)) - ((6.70429719683894e-7 * tdegk3) * logrh)) - (((0.2557744774673163 * logrh)) / termx(jl))) + (0.003223076552477191 * logrh2)) + ((0.000852636632240633 * tdegk) * logrh2)) - ((0.00001547571354871789 * tdegk2) * logrh2)) + ((5.666608424980593e-8 * tdegk3) * logrh2)) + (((0.03384437400744206 * logrh2)) / termx(jl))) + (0.04743226764572505 * logrh3)) - ((0.0006251042204583412 * tdegk) * logrh3)) + ((2.650663328519478e-6 * tdegk2) * logrh3)) - ((3.674710848763778e-9 * tdegk3) * logrh3)) - (((0.0002672510825259393 * logrh3)) / termx(jl))) - (0.01252108546759328 * logh2so4)) + ((0.005806550506277202 * tdegk) * logh2so4)) - ((0.0001016735312443444 * tdegk2) * logh2so4)) + ((2.881946187214505e-7 * tdegk3) * logh2so4)) + (((0.0942243379396279 * logh2so4)) / termx(jl))) - ((0.0385459592773097 * logrh) * logh2so4)) - (((0.0006723156277391984 * tdegk) * logrh) * logh2so4)) + (((2.602884877659698e-6 * tdegk2) * logrh) * logh2so4)) + (((1.194163699688297e-8 * tdegk3) * logrh) * logh2so4)) - ((((0.00851515345806281 * logrh) * logh2so4)) / termx(jl))) - ((0.01837488495738111 * logrh2) * logh2so4)) + (((0.0001720723574407498 * tdegk) * logrh2) * logh2so4)) - (((3.717657974086814e-7 * tdegk2) * logrh2) * logh2so4)) - (((5.148746022615196e-10 * tdegk3) * logrh2) * logh2so4)) + ((((0.0002686602132926594 * logrh2) * logh2so4)) / termx(jl))) - (0.06199739728812199 * logh2so42)) + ((0.000906958053583576 * tdegk) * logh2so42)) - ((9.11727926129757e-7 * tdegk2) * logh2so42)) - ((5.367963396508457e-9 * tdegk3) * logh2so42)) - (((0.007742343393937707 * logh2so42)) / termx(jl))) + ((0.0121827103101659 * logrh) * logh2so42)) - (((0.0001066499571188091 * tdegk) * logrh) * logh2so42)) + (((2.534598655067518e-7 * tdegk2) * logrh) * logh2so42)) - (((3.635186504599571e-10 * tdegk3) * logrh) * logh2so42)) + ((((0.0006100650851863252 * logrh) * logh2so42)) / termx(jl))) + (0.0003201836700403512 * logh2so43)) - ((0.0000174761713262546 * tdegk) * logh2so43)) + ((6.065037668052182e-8 * tdegk2) * logh2so43)) - ((1.421771723004557e-11 * tdegk3) * logh2so43)) + (((0.0001357509859501723 * logh2so43)) / termx(jl)));
    rc(jl) = (((-1.6524245) + (0.42316402 * termx(jl))) + (0.33466487 * ntot(jl)));
  } }
  exp_v(nbox, ptr(ntot), ptr(ntot_out));
  exp_v(nbox, ptr(jveh), ptr(jveh_out));
  exp_v(nbox, ptr(rc), ptr(rc_out));
  for (int _i17 = 1; _i17 <= nbox; ++_i17)
    jveh(_i17) = jveh_out(_i17);
  for (int _i18 = 1; _i18 <= nbox; ++_i18)
    rc(_i18) = rc_out(_i18);
  { const int _e19 = nbox;
  for (jl = 1; jl <= _e19; ++jl) {
    if ((ntot_out(jl) < 4.0)) {
      throw std::runtime_error("ukca_binapara: lines 267-275 not ported (not run in the BOMEX reference)");
    }
    if ((jveh(jl) < 1.0e-7)) {
      jveh(jl) = 0.0;
    }
    if ((jveh(jl) > 1.0e10)) {
      jveh(jl) = 1.0e10;
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
