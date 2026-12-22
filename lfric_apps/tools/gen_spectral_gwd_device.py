#!/usr/bin/env python3
"""Generates the device (CUDA) copy of the spectral gravity-wave drag, kernel spectral_gwd (gw_ussp and its single-precision core).

The method and most of the code are tools/gen_orographic_drag_device.py's (generate). The bounds of atm_fields_bounds_mod are
copied as the kernel's run() sets them; gw_ussp takes its horizontal extent from its arguments, so one column is a chunk of one.

usage: gen_spectral_gwd_device.py [<lfric_apps>]
       gen_spectral_gwd_device.py --check          (fails when the committed file differs)
"""
from gen_orographic_drag_device import generate

UM = "science/physics_schemes/um"
KERNEL = "interfaces/physics_schemes_interface/kernel/spectral_gwd.cpp"
OUT = "interfaces/physics_schemes_interface/kernel/spectral_gwd_device_gen.hpp"
FILES = [UM + "/" + f for f in ("p_to_t.cpp", "u_to_p.cpp", "v_to_p.cpp", "gw_ussp_core_mod.cpp", "gw_ussp_mod.cpp")]

PATCHES = [(UM + "/" + f, '  const std::string routinename = "%s";\n' % n, "")
           for f, n in (("p_to_t.cpp", "P_TO_T"), ("u_to_p.cpp", "U_TO_P"), ("v_to_p.cpp", "V_TO_P"), ("gw_ussp_mod.cpp", "GW_USSP"))] + [
    # gw_ussp_prec_mod's thread_local copies, set at the top of each call on the host
    (UM + "/gw_ussp_mod.cpp", "  gw_ussp_prec_set_reals();\n", "  // (gw_ussp_prec_set_reals: the conversions are in the call of gw_ussp_core)\n"),
    (UM + "/gw_ussp_mod.cpp", """gw_ussp_prec_mod::ussp_launch_factor,
                 gw_ussp_prec_mod::wavelstar, gw_ussp_prec_mod::cgw_scale_factor, gw_ussp_prec_mod::two_omega,
""", """static_cast<float>(g_wave_input_mod::ussp_launch_factor),
                 static_cast<float>(g_wave_input_mod::wavelstar), static_cast<float>(g_wave_input_mod::cgw_scale_factor),
                 static_cast<float>(planet_constants_mod::two_omega),
"""),
    (KERNEL, "  double gwspec_ewacc[1] = {0.0}, gwspec_nsacc[1] = {0.0};\n", "  std::vector<double> gwspec_ewacc(1), gwspec_nsacc(1);\n"),
    (KERNEL, "gwspec_ewacc, gwspec_nsacc, eon,", "gwspec_ewacc.data(), gwspec_nsacc.data(), eon,"),
    (KERNEL, "dtemp_on_t.data(), ussp_heating,", "dtemp_on_t.data(), options::ussp_heating,"),
]

if __name__ == "__main__":
    # words: 10 arrays over the levels and 4 fluxes in the kernel, 8 + 9 in gw_ussp and 10 of floats, 1 of floats in the core: 42 (a
    # float takes a word too); the core's short arrays, 56 words, fit in the 64 that column_words adds
    generate("gen_spectral_gwd_device.py", KERNEL, "spectral_gwd_code", FILES, OUT, "gdev", {}, PATCHES, words=46,
             types=("atm_fields_bounds_mod::array_dims",), constants=(("bool", "ussp_heating"),), capacity=256)
