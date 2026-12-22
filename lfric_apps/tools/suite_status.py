#!/usr/bin/env python3
"""What still stops each lfric_atm task of the rose-stem suite in the port, by the port's own refusal rules, without building or running it.

    suite_status.py <suite configurations> <Fortran lfric_apps> [--cases DIR,...] [--markdown] [--task NAME]

<suite configurations>  one directory a task, each with the configuration.nml that reference/scripts/make_rose_stem_atm_case.py makes, and
                        its output beside it as <task>.out (the files the task needs)
<Fortran lfric_apps>    the Met Office source tree
--cases DIR             reference cases with results (a *checksums.txt): the option values that a compared run has used
--markdown              the tables of SUITE_STATUS.md; --task: one task, in full

Four questions, kept apart:

  options      the conditions under which the port's model code stops, written again below (class Rules) and evaluated for the task's namelist;
               for a task that the suite runs in pieces (crun), those of writing and reading a checkpoint too. That none is forgotten is
               checked: every statement of the port's model code that can stop a run has to match a line of SITES, which names the rule
               that covers it or says why it is not about an option. The script fails on one that matches none.
  diagnostics  the fields the task's XML files ask for and the port refuses (the rules of tools/diagnostic_audit.py)
  data         the input files that are not in the public source and that we do not have (HAVE lists what we have)
  not compared option values of the task (logicals, enumerations, integers) that no reference case with results has used, with the scheme they belong
               to switched on. The physics kernels stop on branches that were never run in Fortran; a branch chosen by one option has been run if this
               list does not name the option. It is a list of risks, not of stops.

What it cannot see: a stop that depends on the run's values (kind 'run' in SITES, and the kernels'), on combinations of options inside the physics
kernels, or on an input file; a difference from the Fortran that does not stop; memory; and whether the code builds.
"""
import argparse
import collections
import glob
import os
import re
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import diagnostic_audit as da  # noqa: E402

APP = os.path.join(HERE, "..", "applications", "gungho_model")
CORE = os.path.join(HERE, "..", "..", "lfric_core")


def norm(v):
    return v.strip().rstrip(",").strip()


class Config:
    """A namelist file, read as the port reads it (the last value of a key counts; an indexed group keeps its first instance)."""

    def __init__(self, path):
        self.text = open(path, errors="replace").read()
        self.v, group = {}, None
        for line in self.text.split("\n"):
            s = line.split("!")[0].strip()
            if s.startswith("&"):
                group = s[1:].lower()
            elif s == "/":
                group = None
            elif group and "=" in s:
                k, x = s.split("=", 1)
                self.v.setdefault((group, k.strip().lower()), norm(x))

    def raw(self, g, k):
        return self.v.get((g, k)) or None

    def s(self, g, k, default=""):
        x = self.raw(g, k)
        return x.strip("'\"") if x is not None else default

    def on(self, g, k):
        return self.s(g, k, ".false.").lower() in (".true.", "t", "true")

    def num(self, g, k, default=0.0):
        x = self.raw(g, k)
        return float(x.strip("'").lower().replace("d", "e")) if x is not None else default

    def items(self, g, k):
        out = []
        for part in (self.raw(g, k) or "").split(","):
            rep, star, x = part.strip().rpartition("*")
            if x:
                out += [x.strip("' ")] * (int(rep) if star and rep.isdigit() else 1)
        return out

    def sec(self, k):
        return self.s("section_choice", k, "none")


class Rules:
    """The port's refusals. A method a rule (the names SITES uses); each yields what stops the run."""

    def __init__(self, c, task):
        self.c, self.task = c, task
        self.physics = c.on("formulation", "use_physics")
        self.dynamics = c.on("formulation", "use_wavedynamics")
        self.method = c.s("timestepping", "method")
        self.spherical = c.s("base_mesh", "geometry") == "spherical"
        self.lam = c.on("boundaries", "limited_area")
        self.init = c.s("initialization", "init_option")
        self.ancil = c.s("initialization", "ancil_option", "none")
        self.ancil_on = self.init in ("fd_start_dump", "checkpoint_dump") and self.physics and self.ancil in ("fixed", "updating")
        self.updating = self.ancil_on and self.ancil == "updating"
        self.glomap = c.s("aerosol", "glomap_mode", "climatology")
        self.chem = c.s("chemistry", "chem_scheme", "none")
        self.um = {k: c.sec(k) == "um" for k in ("aerosol", "boundary_layer", "chemistry", "cloud", "convection", "electric", "microphysics",
                                                 "orographic_drag", "spectral_gwd", "stochastic_physics")}
        self.jules, self.socrates = c.sec("surface") == "jules", c.sec("radiation") == "socrates"
        self.casim = c.on("microphysics", "microphysics_casim")
        self.moist = c.s("formulation", "moisture_formulation") != "dry"
        self.cv = c.s("convection", "cv_scheme", "gregory_rowntree")
        self.hoc = self.um["boundary_layer"] and c.s("blayer", "bl_scheme", "Kprof") == "HoC"
        self.lowest = c.num("finite_element", "element_order_h") == 0 and c.num("finite_element", "element_order_v") == 0
        self.um_physics = self.jules or self.socrates or any(self.um.values())

    # --- gungho_model.cpp ---
    def required(self):
        text = open(os.path.join(APP, "gungho_model.cpp")).read()
        table = text[text.index("const RequiredOption required_options[]"):]
        table = table[:table.index("\n};")]
        rows = re.findall(r'\{"(\w+)", "(\w+)",\s*"([^"]*)"\}', table)
        assert len(rows) > 60
        for g, k, when in rows:
            if self.c.raw(g, k) is None and all(self.holds(x) for x in when.split()):
                yield "&%s %s is not set, and is used" % (g, k)

    def holds(self, cond):
        if cond == "physics":
            return self.physics
        if cond == "dynamics":
            return self.dynamics
        m = re.match(r"(\w+):(\w+)(!=|=)(.*)", cond)
        x = self.c.s(m[1], m[2], ".false." if m[4].startswith(".") else "")
        return (x == m[4]) == (m[3] == "=")

    def ignored(self):
        c = self.c
        if c.on("timestepping", "spinup_alpha") and self.method == "semi_implicit" and c.num("timestepping", "spinup_period") > 0:
            yield "spinup_alpha"
        if self.dynamics:
            if c.on("transport", "broken_w2_projection") and not c.on("transport", "native_w2_wind_transport"):
                yield "broken_w2_projection"
            if c.s("transport", "calculate_detj", "upwind") != "upwind":
                yield "calculate_detj"
            if "3" in c.items("transport", "scheme"):
                if c.s("departure_points", "horizontal_method", "ffsl") != "ffsl":
                    yield "departure_points horizontal_method"
                if c.s("departure_points", "vertical_method", "timeaverage") != "timeaverage":
                    yield "departure_points vertical_method"
        if self.init == "fe_start_dump":
            yield "init_option 'fe_start_dump'"
        if self.physics and self.init == "analytic" and self.ancil not in ("none", "idealised"):
            yield "ancil_option '%s' with init_option 'analytic'" % self.ancil
        orog = c.s("orography", "orog_init_option", "none")
        if orog in ("ancil", "start_dump") and c.num("orography", "n_orog_smooth") > 0:
            yield "n_orog_smooth"
        if c.on("formulation", "use_multires_coupling"):
            if c.on("multires_coupling", "coarse_aerosol_transport"):
                yield "coarse_aerosol_transport"
            prime = c.s("base_mesh", "prime_mesh_name", "dynamics")
            if orog != "none" and c.s("multires_coupling", "orography_mesh_name", prime) != prime:
                yield "orography_mesh_name"
            if orog in ("ancil", "start_dump") and c.on("multires_coupling", "coarse_nudging") and c.on("orography", "w0_multigrid_mapping"):
                yield "w0_multigrid_mapping with coarse nudging"
        if self.physics:
            if c.s("time", "calendar_type", "gregorian") != "gregorian":
                yield "calendar_type"
            if c.on("cloud", "mphys_erosion") and self.um["microphysics"] and not self.casim:
                yield "mphys_erosion"
            if c.on("convection", "llcs_first_outer") and self.um["convection"] and self.cv != "lambert_lewis":
                yield "llcs_first_outer"
            if c.on("jules_surface", "l_point_data") and self.jules:
                yield "l_point_data"

    def aerosol_mesh(self):
        c, mr = self.c, "multires_coupling"
        rad = self.um["aerosol"] and c.on(mr, "coarse_rad_aerosol")
        ozone = self.ancil_on and c.on("initialization", "coarse_ozone_ancil")
        aero = self.ancil_on and c.on("initialization", "coarse_aerosol_ancil")
        if not self.physics or not (rad or ozone or aero):
            return
        if not c.on("formulation", "use_multires_coupling"):
            yield "aerosol mesh without use_multires_coupling"
            return
        prime = c.s("base_mesh", "prime_mesh_name", "dynamics")
        if c.s(mr, "aerosol_mesh_name") in ("", prime):
            yield "aerosol_mesh_name is the prime mesh"
        if c.s(mr, "recovery_order") not in ("linear", "constant") or c.s(mr, "reconstruction") != "simple":
            yield "recovery_order or reconstruction"
        if c.s(mr, "orography_mesh_name", prime) != prime or c.on(mr, "coarse_aerosol_transport") or self.lam:
            yield "aerosol mesh with an orography mesh, aerosol transport on it or a limited area"
        if (ozone or aero) and (not ozone or (self.um["aerosol"] and self.glomap in ("climatology", "dust_and_clim") and not aero)):
            yield "one of coarse_ozone_ancil and coarse_aerosol_ancil without the other"
        if rad and (self.glomap not in ("climatology", "dust_and_clim") or self.casim or self.cv == "comorph" or
                    not c.on("physics", "sample_physics_scalars")):
            yield "coarse_rad_aerosol with this glomap_mode, CASIM, CoMorph or unsampled scalars"

    def sections(self):
        c = self.c
        if not self.physics:
            return
        bad = {"aerosol": self.um["aerosol"] and self.glomap not in ("dust_and_clim", "ukca", "climatology"),
               "chemistry": self.um["chemistry"] and not (
                   (self.chem in ("offline_ox", "strattrop") and self.glomap == "ukca") or
                   (self.chem == "flexchem" and c.s("chemistry", "flexchem_opt", "none") in ("bs1999", "none"))),
               "stochastic_physics": self.um["stochastic_physics"] and c.s("physics", "stochastic_physics_placement", "fast") != "fast"}
        for k, x in bad.items():
            if x:
                yield "%s with its scheme or placement" % k
        for k in ("iau_sst", "iau_surf"):
            if c.on("section_choice", k) and not c.on("section_choice", "iau"):
                yield k + " without iau"
        if c.on("section_choice", "external_forcing"):
            t, w, v = (c.s("external_forcing", k, "none") for k in ("theta_forcing", "wind_forcing", "vapour_forcing"))
            if t not in ("none", "held_suarez", "earth_like", "tidally_locked_earth", "shallow_hot_jupiter", "deep_hot_jupiter", "temp_tend", "nudging"):
                yield "theta_forcing '%s'" % t
            if w not in ("none", "held_suarez", "profile", "nudging"):
                yield "wind_forcing '%s'" % w
            if v not in ("none", "profile"):
                yield "vapour_forcing '%s'" % v
            if c.on("external_forcing", "hs_random"):
                yield "hs_random"
            if c.on("external_forcing", "pc2_force_response") and c.sec("cloud") not in ("none", "evap_condense", "um"):
                yield "pc2_force_response"
            if "nudging" in (t, w):
                if (t, w) != ("nudging", "nudging") or c.s("nudging", "nudging_method") not in ("newtonian", "convolution") or \
                        c.s("nudging", "nudging_source") != "ecmwf" or c.num("nudging", "num_ref_data_levels") not in (137, 88):
                    yield "nudging: its method, source or levels"
                if c.on("multires_coupling", "coarse_nudging") and c.on("formulation", "use_multires_coupling") and \
                        c.s("multires_coupling", "nudging_mesh_name") == c.s("base_mesh", "prime_mesh_name", "dynamics"):
                    yield "coarse_nudging with the prime mesh as the nudging mesh"
            if c.on("external_forcing", "vapour_relaxation") and c.s("vapour_relax", "variable") != "mr":
                yield "vapour relaxation of relative humidity"
            if c.on("external_forcing", "wind_relaxation") and c.on("physics", "sample_physics_winds"):
                yield "wind relaxation with sampled physics winds"
            if c.on("external_forcing", "theta_relaxation") and t != "none":
                yield "theta relaxation with a theta forcing"
            if self.um_physics and (t not in ("temp_tend", "none", "nudging") or w not in ("none", "nudging") or v != "none" or
                                    c.on("external_forcing", "wind_relaxation") or c.on("external_forcing", "vapour_relaxation")):
                # (atm_physics.cpp slow_physics; the single columns' other forcings are read, and stop there)
                yield "external forcing with the UM physics: theta '%s', wind '%s', vapour '%s' or a relaxation" % (t, w, v)
        if c.s("energy_correction", "encorr_usage", "none") != "none":
            if c.s("energy_correction", "integral_method", "fd") != "fd" or not self.um_physics or not c.on("physics", "sample_physics_scalars") or \
                    not self.moist or not self.spherical:
                yield "energy correction with this integral_method, physics or mesh"

    def iau(self):
        c = self.c
        if not (self.physics and c.on("section_choice", "iau")):
            return
        mode = c.s("iau", "iau_mode", "instantaneous")
        pert, add, bias, multi = (c.on("iau", k) for k in ("iau_use_pertinc", "iau_use_addinf", "iau_use_bcorr", "iau_ainc_multifile"))
        if mode not in ("instantaneous", "time_window", "time_mixed"):
            yield "iau_mode"
        if c.on("iau", "iau_outerloop") and (mode == "time_window" or (mode == "time_mixed" and pert)):
            yield "iau_outerloop with increments added over the window"
        if (multi or add or bias) and not c.on("io", "multifile_io"):
            yield "IAU files without multifile_io"
        for flag, key in ((pert, "iau_pert_path"), (add, "iau_addinf_path"), (bias, "iau_bcorr_path"),
                          (c.on("section_choice", "iau_surf"), "iau_surf_path"), (c.on("section_choice", "iau_sst"), "iau_sst_path")):
            if flag and not c.s("files", key):
                yield "no " + key
        if mode != "instantaneous" and c.num("iau", "iau_ts_start", 1) != 1:
            yield "iau_ts_start"

    def limited_area(self):
        c = self.c
        if not self.lam:
            return
        lbc, method = c.s("initialization", "lbc_option", "none"), c.s("boundaries", "lbc_method")
        periodic = c.s("base_mesh", "topology") != "non_periodic"
        if method not in ("onion_layer", "coordinate_based") or (method == "onion_layer") == periodic or \
                (method == "coordinate_based" and self.spherical):
            yield "lbc_method '%s' on this mesh" % method
        if not c.on("boundaries", "normal_only"):
            yield "normal_only"
        if c.s("boundaries", "transport_overwrite_freq") not in ("final", "split_step", "all"):
            yield "transport_overwrite_freq"
        if lbc not in ("analytic", "um2lfric_file"):
            yield "lbc_option '%s'" % lbc
        if lbc == "um2lfric_file":
            if c.s("boundaries", "lbc_bal_meth", "keep_rho") != "keep_exner_eos_lev":
                yield "lbc_bal_meth"
            for g, k in (("boundaries", "lbc_sort_theta"), ("aerosol", "murk_lbc"), ("initialization", "regrav_interp")):
                if c.on(g, k):
                    yield k
        if self.method not in ("semi_implicit", "tr_bdf2"):
            yield "a limited area with this timestepping method"

    def smagorinsky(self):
        c = self.c
        if not c.on("mixing", "smagorinsky"):
            return
        if not self.physics:
            yield "smagorinsky without physics"
        if not self.um["boundary_layer"] and not (c.s("physics", "smagorinsky_placement") == "end" and c.on("mixing", "conservative_diffusion") and
                                                  c.on("mixing", "density_weighted") and c.s("mixing", "smag_l_calc") != "use_geo"):
            yield "smagorinsky with this placement, diffusion or length"
        if c.on("cloud", "pc2_turb_horiz") and c.s("physics", "smagorinsky_placement") != "fast":
            yield "pc2_turb_horiz"

    def start(self):
        c = self.c
        if self.init == "fd_start_dump" and not self.physics:
            yield "init_option 'fd_start_dump' without physics"
        if self.init in ("fd_start_dump", "checkpoint_dump") and self.physics and self.ancil not in (
                "none", "fixed", "updating") + (("start_dump",) if self.init == "fd_start_dump" else ()):
            yield "ancil_option '%s'" % self.ancil
        if self.init == "checkpoint_dump" and c.num("time", "timestep_start", 1) != 1 and not c.on("io", "checkpoint_read"):
            yield "checkpoint_dump from a later step"
        if self.init == "fd_start_dump":
            method = c.s("initialization", "init_exner_method")
            if method not in ("hydrostatic", "dump"):
                yield "init_exner_method"
            if not c.on("io", "use_xios_io"):
                yield "a start dump without XIOS"
        orog = c.s("orography", "orog_init_option", "none")
        if orog not in ("none", "analytic", "start_dump") and not (orog == "ancil" and self.ancil_on):
            yield "orog_init_option '%s'" % orog
        if orog in ("ancil", "start_dump"):
            if c.num("orography", "orography_order") != 2 or c.num("finite_element", "coord_order") not in (1, 2):
                yield "orography from a file with this orography_order or coord_order"
            if not self.spherical or c.s("finite_element", "coord_system") != "native":
                yield "orography from a file on this mesh"
            if c.on("formulation", "l_multigrid") and c.on("orography", "w0_multigrid_mapping"):
                yield "orography from a file with a multigrid chain and w0_multigrid_mapping"
        if orog == "analytic" and c.s("orography", "profile") not in ("dcmip200", "bell", "schar", "agnesi"):
            yield "orography profile"

    def analytic_start(self):
        c = self.c
        if self.init != "analytic":
            return
        tests = "gravity_wave const_lapse_rate deep_baroclinic_wave solid_body_rotation_alt isot_atm isot_dry_atm specified_profiles isot_cold_atm " \
                "cold_bubble_x bryan_fritsch grabowski_clark warm_bubble warm_bubble_3d"
        test = c.s("idealised", "test")
        if test not in tests.split():
            yield "idealised test '%s'" % test
        planar_only = ("warm_bubble", "warm_bubble_3d", "grabowski_clark", "bryan_fritsch", "cold_bubble_x", "isot_cold_atm")
        if (test in planar_only and self.spherical) or (test == "isot_dry_atm" and not self.spherical):
            yield "idealised test '%s' on this mesh" % test
        wind = c.s("initial_wind", "profile")
        sampled = c.on("initial_wind", "smp_init_wind")
        if sampled and self.spherical:
            yield "smp_init_wind on the sphere"
        if not self.spherical and not sampled and wind not in ("none", "constant_uv"):
            yield "initial wind '%s' on a plane" % wind
        if c.s("initial_temperature", "perturb", "none") not in ("none", "random"):
            yield "initial_temperature perturb"
        if c.s("initial_pressure", "method") not in ("balanced", "sampled"):
            yield "initial_pressure method"

    def model(self):
        c = self.c
        if c.num("finite_element", "element_order_h") > 1 or c.num("finite_element", "element_order_v") > 1:
            yield "element orders above 1"
        if c.s("formulation", "moisture_formulation") not in ("dry", "traditional"):
            yield "moisture_formulation"
        wind = c.s("initial_wind", "profile")
        if wind not in ("none", "constant_uv", "deep_baroclinic_steady", "deep_baroclinic_perturbed", "solid_body_rotation_alt", "dcmip301") and not (
                wind == "pw_linear" and c.on("initial_wind", "smp_init_wind") and self.init == "analytic"):
            yield "initial wind profile '%s'" % wind
        if self.method not in ("no_timestepping", "rk", "semi_implicit", "tr_bdf2"):
            yield "timestepping method"
        if c.raw("damping_layer", "dl_type") and c.s("damping_layer", "dl_type") not in ("standard", "latitude"):
            yield "damping layer type"
        if c.s("extrusion", "method") not in ("uniform", "dcmip", "specified_values") and not c.s("extrusion", "method").startswith("um_L"):
            yield "extrusion method"
        for g, k, allowed in (("base_mesh", "topology", ("fully_periodic", "channel", "non_periodic")), ("finite_element", "coord_space", ("Wchi", "Wtheta", "W0")),
                              ("finite_element", "coord_system", ("xyz", "native"))):
            if c.s(g, k) not in allowed:
                yield k
        decomposition = self.task.get("panel_decomp") or c.s("partitioning", "panel_decomposition", "auto")
        if decomposition not in ("auto", "row", "auto_nonuniform"):
            yield "panel_decomposition '%s'" % decomposition
        if c.s("time", "calendar", "timestep") != "timestep":
            yield "calendar"

    def transport(self):
        c = self.c
        if not self.dynamics:
            return
        names = c.items("transport", "field_names")
        lists = {k: c.items("transport", k) for k in ("scheme", "splitting", "equation_form", "enforce_min_value", "horizontal_monotone", "vertical_monotone",
                                                      "horizontal_method", "vertical_method", "ffsl_splitting")}
        f = {n: {k: (v[i] if i < len(v) else "") for k, v in lists.items()} for i, n in enumerate(names)}
        edges, ops = c.s("transport", "panel_edge_treatment", "none"), c.s("transport", "operators")
        if c.s("transport", "theta_variable") not in ("dry", "virtual_dry"):
            yield "theta_variable"
        if c.s("transport", "max_vert_cfl_calc") not in ("uniform", "dep_point"):
            yield "max_vert_cfl_calc"
        if f.get("density", {}).get("scheme") == "3":
            if ops != "fv" or c.s("transport", "substep_transport", "off") not in ("off", "adaptive") or edges not in (
                    ("none", "special_edges") if not self.spherical or self.lam else ("special_edges",)):
                yield "operators, substep_transport or panel_edge_treatment with split transport"
            if c.s("departure_points", "horizontal_limit") != "cap" or not c.on("departure_points", "share_stencil_extent"):
                yield "horizontal_limit or share_stencil_extent"
            if edges == "special_edges" and not c.on("transport", "panel_edge_high_order"):
                yield "panel_edge_high_order"
            if f["wind"]["equation_form"] != "2":
                yield "FFSL wind transport that is not advective"
            for n in names:
                if n != "density" and f[n]["equation_form"] not in ("2", "3"):
                    yield "conservative transport of " + n
                if f[n]["scheme"] != "3":
                    yield "%s: a scheme other than the split one beside split density transport" % n
                if f[n]["enforce_min_value"].lower() in (".true.", "t") and f[n]["equation_form"] == "3" and c.s("transport", "min_val_method") != "clipping":
                    yield "min_val_method"
                if f[n]["vertical_method"] not in ("1", "2", "3"):
                    yield "vertical_method of " + n
            if c.on("transport", "cheap_update") and (self.moist or c.on("transport", "consistent_metric")):
                yield "cheap_update of a moist model"
        else:
            if ops not in ("fv", "fem") or edges not in ("none", "extended_mesh") or c.s("transport", "substep_transport", "off") != "off":
                yield "operators, panel_edge_treatment or substep_transport with the method of lines"
            if c.on("transport", "cheap_update"):
                yield "cheap_update with the method of lines"
            if c.on("transport", "native_w2_wind_transport"):
                yield "native_w2_wind_transport with the method of lines"
        if self.method == "tr_bdf2" and c.on("transport", "consistent_metric"):
            yield "consistent_metric with TR-BDF2"
        if c.on("transport", "native_w2_wind_transport") and self.spherical and not self.lam:
            yield "native_w2_wind_transport on the whole sphere"
        for g in "ch4 co co2 n2o h2 nh3 hcn he n2 o2 cs k li na rb tio vo so2 o3".split():
            if self.physics and self.um_physics and c.s("radiative_gases", g + "_rad_opt", "off") == "prognostic":
                yield "transport of the prognostic gas " + g
        if self.um_physics and self.physics:
            if self.chem not in ("none", "offline_ox", "strattrop", "flexchem") or (self.chem == "strattrop" and self.glomap != "ukca"):
                yield "tracers of chem_scheme '%s'" % self.chem
            if c.on("aerosol", "murk_prognostic") and not self.um["aerosol"]:
                yield "murk_prognostic without the aerosol scheme"

    def solver(self):
        c = self.c
        if self.method not in ("semi_implicit", "tr_bdf2"):
            return
        if (self.dynamics and c.on("mixed_solver", "guess_np1")) or c.on("mixed_solver", "limit_cfl") or c.on("timestepping", "limit_cfl"):
            yield "guess_np1 or limit_cfl"
        if not self.dynamics and not self.physics:
            yield "neither dynamics nor physics"
        if not self.dynamics and self.method == "tr_bdf2":
            yield "TR-BDF2 without dynamics"
        if self.lowest and not c.on("mixed_solver", "split_w"):
            yield "split_w"
        n = c.num("timestepping", "outer_iterations")
        for k in (("inner_iterations_si",) if self.method == "semi_implicit" else ("inner_iterations_tr", "inner_iterations_bdf2")):
            if len(c.items("timestepping", k)) < n:
                yield k
        for g, k, allowed in (("mixed_solver", "eliminate_variables", ("discrete", "analytic")), ("mixed_solver", "si_preconditioner", ("pressure",)),
                              ("mixed_solver", "si_method", ("block_gcr", "chebyshev", "prec_only")), ("helmholtz_solver", "method", ("bicgstab", "prec_only")),
                              ("helmholtz_solver", "preconditioner", ("tridiagonal", "multigrid") + (() if self.lowest else ("diagonal",)))):
            if c.s(g, k) not in allowed:
                yield "%s %s '%s'" % (g, k, c.s(g, k))
        if c.s("helmholtz_solver", "preconditioner") == "multigrid" and not c.on("formulation", "l_multigrid"):
            yield "multigrid preconditioner without l_multigrid"
        if c.s("formulation", "eos_method") not in ("sampled", "projected") or (
                c.s("mixed_solver", "eliminate_variables") == "analytic" and c.s("formulation", "eos_method") != "projected"):
            yield "eos_method"

    # --- ancil.cpp, ancil_fill.cpp ---
    def ancillaries(self):
        c = self.c
        if not self.ancil_on:
            return
        source = {k: c.s("initialization", k + "_source", d) for k, d in (("snow", "start_dump"), ("sst", "ancillary"), ("sea_ice", "ancillary"))}
        dump = self.init == "checkpoint_dump"
        if c.on("jules_surface", "l_urban2t"):
            yield "l_urban2t with ancillaries"
        if source["snow"] != "start_dump" and not (source["snow"] == "surf" and dump):
            yield "snow_source '%s'" % source["snow"]
        if source["sst"] not in ("ancillary", "surf", "start_dump") or (source["sst"] == "start_dump" and (dump or self.updating)):
            yield "sst_source '%s'" % source["sst"]
        if source["sea_ice"] not in ("ancillary", "surf"):
            yield "coupling to an ocean and sea ice model (sea_ice_source '%s')" % source["sea_ice"]
        if self.updating and "surf" in source.values():
            yield "sources 'surf' with ancil_option 'updating'"
        if c.on("initialization", "coarse_orography_ancil"):
            yield "coarse_orography_ancil"
        if self.um["aerosol"] and self.glomap == "ukca" and self.updating and c.s("aerosol", "emissions", "GC3") not in ("GC3", "GC5"):
            yield "aerosol emissions"
        if c.s("radiation", "topography", "flat") == "horizon" and c.num("radiation", "n_horiz_layer") != 1:
            yield "n_horiz_layer"

    # --- atm_physics.cpp ---
    def physics_driver(self):
        c = self.c
        if not (self.physics and self.um_physics):
            return
        for k, wanted, used in (("radiation_placement", "slow", self.socrates), ("spectral_gwd_placement", "slow", self.um["spectral_gwd"]),
                                ("orographic_drag_placement", "slow", self.um["orographic_drag"]), ("electric_placement", "slow", self.um["electric"]),
                                ("blayer_placement", "fast", self.um["boundary_layer"]), ("convection_placement", "fast", self.um["convection"])):
            if used and c.s("physics", k, wanted) != wanted:
                yield "%s '%s'" % (k, c.s("physics", k))
        if c.on("physics", "limit_drag_incs") and (self.um["spectral_gwd"] or self.um["orographic_drag"]):
            yield "limit_drag_incs"
        if self.um["cloud"] and c.s("cloud", "scheme") not in ("pc2", "bimodal", "smith"):
            yield "cloud scheme"
        if self.um["cloud"] and c.on("cloud", "cloud_call_b4_conv") and c.s("cloud", "scheme") != "pc2":
            yield "cloud_call_b4_conv"
        if self.um["convection"] and self.cv not in ("gregory_rowntree", "lambert_lewis", "comorph"):
            yield "cv_scheme"
        if self.um["convection"] and self.cv == "comorph" and (self.hoc or c.s("cloud", "scheme") != "pc2"):
            yield "CoMorph with HoC or without PC2"
        if self.jules and c.s("jules_surface", "formdrag") not in ("dist_drag", "none"):
            yield "formdrag"
        if self.socrates and c.on("cosp", "l_cosp") and c.num("cosp", "n_cosp_step", 1) != 1:
            yield "n_cosp_step"
        if c.on("mixing", "leonard_term") and (c.on("mixing", "leonard_inc_with_bl") or (c.on("mixing", "leonard_tke") and not self.hoc)):
            yield "leonard_inc_with_bl or leonard_tke"
        if c.on("radiation", "l_planet_grey_surface") and not self.socrates:
            yield "l_planet_grey_surface without radiation"
        if self.um["chemistry"] and self.chem == "strattrop" and c.s("chemistry", "photol_scheme", "off") not in ("off", "fastjx"):
            yield "photol_scheme"
        if self.casim and self.um["microphysics"] and c.s("microphysics", "casim_activation") not in ("fixed", "none") and self.glomap != "ukca" and \
                c.s("microphysics", "casim_cdnc_opt", "") != "fixed":
            yield "CASIM activation from aerosol without glomap_mode 'ukca'"
        if c.on("physics", "sample_physics_winds_correction") and self.spherical and not self.um_physics:
            yield "sample_physics_winds_correction"

    def stochastic(self):
        c, g = self.c, "stochastic_physics"
        if not (self.physics and self.um[g]):
            return
        if c.on(g, "use_random_parameters") and (c.on("jules_surface", "l_urban2t") or c.on(g, "rp_cycle_in") or c.on(g, "rp_cycle_out") or
                                                 not c.on("microphysics", "droplet_tpr")):
            yield "random parameters with l_urban2t, rp_cycle or without droplet_tpr"
        if c.on(g, "use_skeb"):
            for k in ("skeb_numerical_dissipation", "skeb_rot_du", "skeb_div_du"):
                if c.s(g, k) not in ("fd", "fe"):
                    yield k
        if c.s(g, "blpert_type", "off") not in ("off", "theta_mag", "theta_star", "theta_and_moist"):
            yield "blpert_type"

    # --- checkpoint.cpp ---
    def checkpoint(self):
        """For a task the suite runs in pieces: the fields of the checkpoints."""
        c = self.c
        if not (int(self.task.get("crun", 0)) > 1 or c.on("io", "checkpoint_write") or self.init == "checkpoint_dump"):
            return
        if self.lam and c.s("initialization", "lbc_option", "none") not in ("analytic", "um2lfric_file"):
            yield "a checkpoint of these LBCs"
        if not (self.physics and self.um_physics):
            return
        if self.um["stochastic_physics"]:
            g = "stochastic_physics"
            if not c.on(g, "use_random_parameters") and not c.on(g, "use_spt") and not c.on(g, "use_skeb") and c.s(g, "blpert_type", "off") == "off":
                yield "a checkpoint of the random seed alone"
        if c.on("jules_surface", "l_urban2t"):
            yield "a checkpoint with l_urban2t"
        if self.chem == "offline_ox" and not (self.um["aerosol"] and self.glomap == "ukca"):
            yield "a checkpoint of offline oxidants without glomap_mode 'ukca'"
        if c.s("radiative_gases", "o3_rad_opt", "off") == "prognostic":
            yield "a checkpoint of the prognostic ozone"

    # --- the XIOS layer ---
    def io(self):
        c = self.c
        if not c.on("io", "use_xios_io"):
            return
        if not self.spherical and c.s("finite_element", "coord_space") != "Wtheta":
            yield "output on a planar mesh without coord_space 'Wtheta'"
        if self.spherical and c.on("base_mesh", "stretched"):
            yield "output on a stretched mesh"


# The statements that can stop a run, by file: (regular expression on the statement, rule or kind). The first match counts.
#   a name of Rules     covered by that rule
#   option:<why>        an option the suite cannot reach, with the reason
#   run                 depends on the values of the run (a limit of the port, or a check of the Fortran's own)
#   input               depends on an input file, a date, the mesh or the XML
#   size                a fixed size of the port's kernels
#   internal            a consistency check of the program
# An empty expression at the end of a file's list is the kind of the rest of its statements. Those are listed one by one in
# suite_status_sites.txt: a statement that is not there is an error, so that a new one has to be read by someone.
SITES = [
    ("gungho_model.cpp", [
        (r"aerosol mesh: |coarse_rad_aerosol|aerosol_mesh_name|recovery_order=|reconstruction=|an orography mesh other|coarse_aerosol_transport|\"a limited area\"|"
         r"one of coarse_ozone", "aerosol_mesh"),
        (r"namelist does not set", "required"),
        (r"\[\]\(const std::string& what\)|^throw std::runtime_error\(\"gungho_model port: \" \+ what|refuse\(\"(spinup_alpha|broken_w2|calculate_detj|departure_points|init_option='fe|ancil_option='|n_orog|orography_mesh|w0_multi|"
         r"calendar_type|mphys_erosion|llcs|l_point)", "ignored"),
        (r"iau: |iau_mode=|iau_outerloop|multifile_io|pertinc|additive inflation|iau_surf or iau_sst|iau_ts_start", "iau"),
        (r"unported = std::string\(key\)|unported \+= \" with|theta_forcing='|wind_forcing='|vapour_forcing='|nudging|only theta and the wind|num_ref_data|pc2_force|energy_correction|encorr_usage",
         "sections"),
        (r"damping layer type|timestepping method|element orders|only dry and 'trad|initial wind profiles", "model"),
        (r"chain_mesh_tags than|fewer values|fewer profile values|too few values|seed is zero|must start at the prime", "input"),
        (r"onion-layer|blending_weights longer|transport_overwrite_freq|coordinate-based|lbc_method|normal_only|lbc_bal_meth|lbc_sort|murk_lbc|only analytic and um2|"
         r"limited-area models are ported", "limited_area"),
        (r"theta_variable = ", "transport"),
        (r"[Ss]magorinsky", "smagorinsky"),
        (r"init_option '|ancil_option '|regrav_interp|init_exner_method|orography option|orography profile|orography is ported for native", "start"),
        (r"Sampling initial wind|perturb '|isot_dry_atm is|bubbles? (are|is)|_x is ported|grabowski_clark is|bryan_fritsch is|isot_cold_atm is|unknown initial_|idealised tests|"
         r"initial pressures? (are|is)|equation-of-state method|moist initial states|theta_moist_source|constant_uv wind|moisture start", "analytic_start"),
        (r"stretch", "option:the mesh option stretching of the cubed sphere, in no suite mesh"),
        (r"spherical continuous heights", "option:coord_system 'xyz' on the sphere, in no suite task"),
        (r"iteration failed|not converged", "run"),
        (r"Runge-Kutta method", "option:timestepping 'rk', in no suite task of lfric_atm"),
        (r"remapping panel", "transport"),
        (r"number of ranks", "input"),
        (r"unported = what|unported\.empty", "sections"),
    ]),
    ("gungho_model.hpp", [(r"No transport settings", "input")]),
    ("gungho_model_kernels.hpp", [(r"", "size")]),
    ("aerosol_diags.cpp", [(r"", "option:a diagnostic asked for that is empty in this configuration (not seen by this script)")]),
    ("ancil.cpp", [
        (r"NetCDF error|no path for|cannot open|unexpected dofs|will not have orography|coarser mesh", "input"),
        (r"l_urban2t|emissions|coarse_orography", "ancillaries"),
        (r"needs XIOS", "start"),
        (r"orography from|an orography mesh|w0_multigrid|orography on a stretched", "start"),
    ]),
    ("ancil_fill.cpp", [
        (r"population frequency|several values|XIOS domain|only readable|ndata_first ordering|between meshes|not allocated|differ from the tiles|does not match", "internal"),
        (r"l_urban2t|snow_source|sst_source|sea_ice_source|sources 'surf'|coarse_orography|emissions|n_horiz_layer", "ancillaries"),
        (r"coarse ancillaries without", "aerosol_mesh"),
        (r"glomap_mode", "sections"),
        (r"idealised' needs XIOS", "start"),
    ]),
    ("atm_fields.cpp", [(r"", "internal")]),
    ("atm_physics.cpp", [
        (r"calendar|value '|unknown time_units|not same size|unexpected space|to_stretch|native spherical|not a multiple|outside the outer|is empty|one value per|not a W2|"
         r"gone negative|aerosol condition|condition '", "internal"),
        (r"chem_scheme", "transport"),
        (r"theta forcing|external forcing", "sections"),
        (r"pseudo_photol|l_planet_grey|rad_tile_alg|cloud schemes|placement|n_cosp_step|l_calc_tau|formdrag|limit_drag|leonard|cv_scheme|convection_placement|cloud_call|"
         r"specified surface flux", "physics_driver"),
        (r"flexchem", "sections"),
        (r"pc2_turb_horiz", "smagorinsky"),
    ]),
    ("checkpoint.cpp", [
        (r"not_ported\(\"|not_ported\(std|not_ported\(const", "checkpoint"),
        (r"what \+ \" is not ported", "checkpoint"),
        (r"", "internal"),
    ]),
    ("coarse_aerosol.cpp", [(r"shifted meshes", "option:transport of a moist model builds the shifted mesh"), (r"", "internal")]),
    ("column_physics.cpp", [
        (r"lowest order|planar meshes only|Galerkin|height coordinates|coordinate '", "option:the idealised forcings' own limits; every suite column is planar and lowest order"),
        (r"sample_physics_winds_correction", "physics_driver"),
        (r"relaxation", "sections"),
    ]),
    ("conservation.cpp", [(r"", "option:coord_system 'xyz', in no suite task")]),
    ("diagnostic_requests.cpp", [(r"include one another", "input"), (r"", "diagnostics")]),
    ("diagnostics.cpp", [(r"native coordinates|lowest-order W2|diagnostic is not", "option:coord_system 'xyz' or higher order"), (r"timestep calendar", "model")]),
    ("energy_correction.cpp", [(r"", "sections")]),
    ("ffsl.cpp", [
        (r"substepping|unsafe reference|negative or tiny|too large|too wide|too many|unsupported number", "run"),
        (r"horizontal departure points|share_stencil|panel_edge_high|min_val|minimum value|departure method|order is not ported|SWIFT|outer_order|unity 3D|this split transport|"
         r"vertical semi-L|semi-Lagrangian|Nirvana|equation form|transport is ported for|on the shifted mesh is not|3D FFSL|adjust_vhv|extended-mesh|Invalid monotone", "transport"),
        (r"spherical xyz|native coordinates", "option:coord_system 'xyz' on the sphere"),
        (r"", "internal"),
    ]),
    ("iau.cpp", [(r"", "input")]),
    ("lam.cpp", [(r"planar meshes only", "limited_area"), (r"", "internal")]),
    ("lbc_file.cpp", [(r"", "input")]),
    ("momentum.cpp", [(r"", "size")]),
    ("nudging.cpp", [(r"orography option|the prime mesh as", "sections"), (r"", "input")]),
    ("physics.cpp", [
        (r"p\.unported|physics option not ported", "sections"), (r"require\(p\.cloud|evap_condense", "sections"), (r"sample_physics_scalars", "sections"),
        (r"native coordinates", "option:coord_system 'xyz' on the sphere"), (r"theta relaxation", "sections"), (r"", "internal")]),
    ("semi_implicit.cpp", [
        (r"too many layers|space too large", "size"),
        (r"limited-area masks", "option:the general mixed operator, of element orders above 0"),
        (r"more levels|needs? a value", "input"),
        (r"vorticity_in_w1|SI advective", "option:the vector-invariant momentum equation, in no suite task"),
        (r"", "solver"),
    ]),
    ("si_operators.cpp", [
        (r"native coordinates|lowest order only", "option:coord_system 'xyz' or higher order"), (r"order too high", "size"), (r"", "solver")]),
    ("smagorinsky.cpp", [(r"needs the shifted", "internal"), (r"", "smagorinsky")]),
    ("start_dump.cpp", [(r"needs XIOS", "start"), (r"", "input")]),
    ("stochastic_physics.cpp", [
        (r"l_urban2t|rp_cycle|droplet_tpr|must be 'fd'|blpert_type", "stochastic"),
        (r"cannot read|needs three|is short|must be above|unset in the Fortran|not a coarser mesh|divisible|outside the domain", "input"),
        (r"native spherical", "option:coord_system 'xyz' on the sphere"),
        (r"", "internal"),
    ]),
    ("time_axis.cpp", [(r"", "input")]),
    ("tracer_transport.cpp", [(r"", "transport")]),
    ("transport.cpp", [
        (r"substepping|unsafe reference", "run"),
        (r"xyz|stretched|too high|Extended coordinates|native coordinates", "option:coord_system 'xyz' on the sphere, a stretched mesh or a higher order"),
        (r"needs the shifted|needs the mixing|no total reference|Wtheta flux|not the prime or shifted|unknown (equation|transport)|not a split step|rho_d_n_start", "internal"),
        (r"", "transport"),
    ]),
    ("config.cpp", [(r"", "model")]),
    ("xios_output.cpp", [
        (r"planar meshes", "io"), (r"stretched", "io"), (r"Gregorian", "ignored"),
        (r"", "input"),
    ]),
    ("input.cpp", [(r"", "internal")]),
]


def stop_statements():
    """(file, line, statement) of everything in the model code that can stop a run."""
    paths = sorted(glob.glob(APP + "/*.?pp")) + [CORE + "/infrastructure/config.cpp", CORE + "/components/lfric-xios/xios_output.cpp",
                                                 CORE + "/components/lfric-xios/input.cpp"]
    for p in paths:
        lines = open(p).read().split("\n")
        for i, l in enumerate(lines):
            if l.strip().startswith("//"):
                continue
            for m in re.finditer(r"throw std::runtime_error|\brefuse\(|\bnot_ported\(|unported \+?= |\brequire\(|\bunsupported\(", l):
                text = l[m.start():]
                j = i
                while ";" not in text and j + 1 < min(len(lines), i + 5):
                    j += 1
                    text += " " + lines[j].strip()
                yield os.path.basename(p), i + 1, text


LISTED = os.path.join(HERE, "suite_status_sites.txt")


def signature(text):
    """What a stop statement is known by in suite_status_sites.txt: its message's literal parts, or the statement itself without any."""
    parts = re.findall(r'"((?:[^"\\]|\\.)*)"', text.split(";")[0])
    return re.sub(r"\s+", " ", " ... ".join(p.strip() for p in parts if p.strip()) or text).strip()[:200]


def check_sites():
    """Every stop statement must be classified; a rule that SITES names must exist. Returns the counts by kind."""
    table, kinds, unknown = dict(SITES), collections.Counter(), []
    listed = {l.rstrip("\n") for l in open(LISTED) if l.strip() and not l.startswith("#")}
    for f, n, text in stop_statements():
        rule, kind = next(((r, k) for r, k in table.get(f, []) if re.search(r, text)), (None, None))
        if rule == "" and "%s | %s" % (f, signature(text)) not in listed:
            unknown.append("%s:%d: read it, then give it a rule in SITES or, if it is of the kind '%s', add this line to %s:\n%s | %s" % (
                f, n, kind, os.path.basename(LISTED), f, signature(text)))
        elif kind is None:
            unknown.append("%s:%d: %s" % (f, n, text[:150]))
        elif kind not in ("run", "input", "size", "internal", "diagnostics") and not kind.startswith("option:") and not hasattr(Rules, kind):
            sys.exit("SITES names no rule: " + kind)
        else:
            kinds["rule" if hasattr(Rules, kind) else kind.split(":")[0]] += 1
    if unknown:
        sys.exit("stop statements that SITES does not classify:\n" + "\n".join(unknown))
    return kinds


RULES = ["required", "ignored", "aerosol_mesh", "sections", "iau", "limited_area", "smagorinsky", "start", "analytic_start", "model", "transport", "solver",
         "ancillaries", "physics_driver", "stochastic", "checkpoint", "io"]


def kernel_stops():
    """The stop statements of the physics kernels and their set-up, which no rule here covers, by library."""
    n = collections.Counter()
    root = os.path.join(HERE, "..", "..")
    for top in ("jules", "casim", "socrates", "ukca", "lfric_apps/interfaces", "lfric_apps/science"):
        for ext in ("cpp", "hpp"):
            for p in glob.glob(os.path.join(root, top) + "/**/*." + ext, recursive=True):
                n[top] += open(p, errors="replace").read().count("throw std::runtime_error")
    return n


def task_settings(source):
    text = open(os.path.join(source, "rose-stem/site/common/lfric_atm/tasks_lfric_atm.cylc")).read()
    out = {}
    for m in re.finditer(r'conf_name == "([^"]+)" %\}(.*?)\{% (?:elif|endif)', text, re.S):
        out[m[1]] = dict(re.findall(r'"(\w+)":\s*"?([^",\n]+)"?', m[2]))
    return out


# ---------------------------------------------------------------- diagnostics

def missing_diagnostics(c, iodef, have):
    if not (c.on("io", "use_xios_io") and c.on("io", "write_diag")):
        return []
    files, made_of = [], {}
    meta = os.path.join(iodef["source"], "applications/lfric_atm/metadata")
    for f in ("field_def_diags.xml", "field_def_initial_diags.xml", "field_def_lbc_diags.xml"):
        made_of.update(da.definitions([os.path.join(meta, f)])[1])
    dt = c.num("timestepping", "dt")
    da.files_of(iodef["path"], dt, files, made_of)
    run = (int(c.num("time", "timestep_end")) - int(c.num("time", "timestep_start", 1)) + 1) * dt
    active = c.items("io", "diag_active_files")
    get = lambda key, default="": next((v for (g, k), v in c.v.items() if k == key), default)  # noqa: E731
    out_sites = da.not_with(get)
    dry = c.s("formulation", "moisture_formulation", "dry") == "dry"
    missing = set()
    for name, period, fields in files:
        if name == "lfric_diag" and name in active:
            period = int(c.num("io", "diagnostic_frequency", 1)) * dt
        if period <= 0 or (name not in active and period > run):
            continue
        for f in fields:
            for i in da.sent_for(f, made_of):
                if (i.startswith("init_") and not c.on("io", "write_initial")) or (re.sub("^init_", "", i) in da.MIXING_RATIOS and dry):
                    continue
                if not [s for s in have.get(i, []) if s not in out_sites]:
                    missing.add(f)
    return sorted(missing)


def unverified_diagnostics(c, iodef, have):
    """Those asked for that the Gregory-Rowntree kernel makes only with LFRIC_UNVERIFIED=1 (unverified_outputs in conv_gr.cpp)."""
    if c.s("section_choice", "convection", "none") != "um" or c.s("convection", "cv_scheme", "gregory_rowntree") != "gregory_rowntree":
        return []
    text = open(os.path.join(HERE, "..", "interfaces", "physics_schemes_interface", "kernel", "conv_gr.cpp")).read()
    behind = set(re.findall(r'"(\w+)_data"', re.search(r"unverified_outputs\[\] = \{(.*?)\};", text, re.S)[1]))
    behind |= {"conv_cloud_base_icao_height", "conv_cloud_top_icao_height", "lowest_conv_cloud_base_icao_height", "lowest_conv_cloud_top_icao_height"}
    without = {i: s for i, s in have.items() if not (i.startswith("convection__") and i[12:] in behind)}
    refused = set(missing_diagnostics(c, iodef, have))
    return [i for i in missing_diagnostics(c, iodef, without) if i not in refused]


# ---------------------------------------------------------------- data

HAVE = {  # what is in the public source, what we were given, and what our scripts make
    "$BIG_DATA_DIR/um_aux/UKCA/radaer/ga7_1", "$BIG_DATA_DIR/um_aux/spectral/ga7_1", "$BIG_DATA_DIR/um_aux/UKCA/fastj",
    "$SOURCE_ROOT/socrates/data/spectra/ga9", "$BIG_DATA_DIR/start_dumps/nwp-gal9/apps1.1/nwp-gal9_N320L70_C12L70",
}


def missing_data(c, out, r):
    need = []
    for m in re.finditer(r"^needs: file:(spec|lut|precalc|fastj) (\S+)", out, re.M):
        used = {"spec": r.socrates and r.physics, "lut": r.um["aerosol"] and c.on("aerosol", "l_radaer") or c.on("aerosol", "easyaerosol_sw"),
                "precalc": r.um["aerosol"] and c.on("aerosol", "l_radaer"), "fastj": True}[m[1]]
        if used and m[2] not in HAVE:
            need.append({"spec": "spectral files"}.get(m[1], m[1]) + " (%s)" % m[2].split("/", 1)[1])
    d, f = c.s("files", "start_dump_directory"), c.s("files", "start_dump_filename")
    if (r.init in ("fd_start_dump", "checkpoint_dump") or c.s("orography", "orog_init_option") == "start_dump") and d + "/" + f not in HAVE:
        need.append(("checkpoint dump " if r.init == "checkpoint_dump" else "start dump ") + f)
    if r.ancil_on or r.ancil == "idealised":
        need.append("ancillaries")
    if r.lam and c.s("initialization", "lbc_option") == "um2lfric_file":
        need.append("boundary file")
    if "nudging" in (c.s("external_forcing", "theta_forcing"), c.s("external_forcing", "wind_forcing")) and c.on("section_choice", "external_forcing"):
        need.append("nudging file")
    if c.on("section_choice", "iau"):
        need.append("IAU increments")
    if "coupling" in " ".join(r.ancillaries()):
        need.append("NEMO, SI3, the river model, their inputs and OASIS")
    return need


# ---------------------------------------------------------------- option values that no reference case has used

def uncompared(suite, cases, source):
    import option_coverage as oc
    import option_defaults as od
    types = od.fortran_options([os.path.join(source, "applications/lfric_atm/working")])
    ref = [f for d in cases for f in glob.glob(d + "/**/configuration.nml", recursive=True) if glob.glob(os.path.dirname(f) + "/*checksums.txt")]
    used, asked, out = oc.collect(ref), oc.collect(suite), collections.defaultdict(list)
    for key in sorted(asked):
        if types.get(key, ("?",))[0] not in ("logical", "enumeration", "integer"):
            continue
        for v, tasks in asked[key].items():
            if v not in used.get(key, {}):
                for t in set(tasks):
                    out[t].append("%s=%s" % (key[1], v[:-2] if v.endswith(".0") else v))
    return out, len(ref)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("configurations")
    a.add_argument("source")
    a.add_argument("--cases", default="")
    a.add_argument("--markdown", action="store_true")
    a.add_argument("--task")
    a.add_argument("--check", action="store_true", help="only evaluate the rules for the reference cases with results: they ran, so none may be refused")
    a = a.parse_args()
    kinds = check_sites()
    if a.check:
        bad = n = 0
        for d in a.cases.split(","):
            for p in sorted(glob.glob(d + "/**/configuration.nml", recursive=True)):
                if not glob.glob(os.path.dirname(p) + "/*checksums.txt"):
                    continue
                n += 1
                r = Rules(Config(p), {})
                stops = ["%s: %s" % (rule, x) for rule in RULES for x in getattr(r, rule)()]
                if stops:
                    bad += 1
                    print("%s: %s" % (os.path.basename(os.path.dirname(p)), "; ".join(stops)))
        print("%d reference cases with results, %d refused by the rules" % (n, bad))
        sys.exit(1 if bad else 0)
    have, settings = da.ported(), task_settings(a.source)
    paths = sorted(glob.glob(os.path.join(a.configurations, "*", "configuration.nml")))
    risks, nref = uncompared(paths, a.cases.split(","), a.source) if a.cases else ({}, 0)
    rows = []
    for p in paths:
        t = os.path.basename(os.path.dirname(p))
        out = open(os.path.join(a.configurations, t + ".out")).read()
        c = Config(p)
        r = Rules(c, settings[t])
        xml = re.search(r"^needs: file:iodef.xml \$ROSE_SUITE_DIR/(\S+)", out, re.M)
        iodef = {"path": os.path.join(a.source, "rose-stem", xml[1]), "source": a.source}
        options = ["%s" % x for rule in RULES for x in getattr(r, rule)()]
        rows.append((t, list(dict.fromkeys(options)), missing_diagnostics(c, iodef, have), missing_data(c, out, r), risks.get(t, []), unverified_diagnostics(c, iodef, have)))
    if a.task:
        rows = [r for r in rows if r[0] == a.task]
    if a.task or not a.markdown:
        for t, o, d, f, u, v in rows:
            print("%s\n  options:      %s\n  diagnostics:  %d%s%s\n  data:         %s\n  not compared: %s" % (
                t, "; ".join(o) or "-", len(d), " (" + ", ".join(d) + ")" if d and a.task else "", "; %d need LFRIC_UNVERIFIED=1" % len(v) if v else "", "; ".join(f) or "-", ", ".join(u) or "-"))
    n = len(rows)
    count = lambda f: sum(1 for r in rows if f(r))  # noqa: E731
    lines = ["%d tasks. %d statements of the model code can stop a run (%s)" % (n, sum(kinds.values()), ", ".join("%s %d" % k for k in sorted(kinds.items()))),
             "options stop %d, diagnostics %d, missing data %d; nothing found for %d" % (
                 count(lambda r: r[1]), count(lambda r: r[2]), count(lambda r: r[3]), count(lambda r: not (r[1] or r[2] or r[3]))),
             "neither options nor missing data stop %d (they could run here, with write_diag off where a diagnostic is refused)" % count(lambda r: not r[1] and not r[3])]
    lines.append("%d tasks ask for convection diagnostics that the port makes only with LFRIC_UNVERIFIED=1 (until they have been compared)" % count(lambda r: r[5]))
    lines.append("not covered: the stop statements of the physics kernels (%s)" % ", ".join("%s %d" % k for k in kernel_stops().items()))
    if a.cases:
        lines.append("compared: %d reference cases with results" % nref)
    if not a.markdown:
        print("\n" + "\n".join(lines))
        return
    print("\n".join("- " + x for x in lines))
    sets = {}
    for r in rows:
        if r[2]:
            sets.setdefault(tuple(r[2]), "D%d" % (len(sets) + 1))
    print("\n| task | option not ported | diagnostics not written | Met Office data missing | option values not compared yet |\n|---|---|---|---|---|")
    for t, o, d, f, u, v in rows:
        print("| %s | %s | %s | %s | %s |" % (t, "; ".join(o) or "-", ("%d (%s)" % (len(d), sets[tuple(d)]) if d else "-") + (" U" if v else ""), "; ".join(f) or "-", ", ".join(u) or "-"))
    print("\n### The sets of diagnostics\n")
    for k, name in sets.items():
        print("- **%s** (%d): %s" % (name, len(k), ", ".join(k)))


if __name__ == "__main__":
    main()
