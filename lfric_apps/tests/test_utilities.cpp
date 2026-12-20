// Random numbers, number formatting and namelist reading. Expected values
// were produced by gfortran 15.2 (see reference/scripts/gen_test_values.f90).
#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <cstring>
#include <fstream>

#include "infrastructure/config.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/gfortran_random.hpp"
#include "infrastructure/namelist.hpp"

static std::uint64_t bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

TEST_CASE("GfortranRandom reproduces gfortran's RANDOM_NUMBER stream") {
  lfric::GfortranRandom rng(123456789);
  const std::uint64_t expected[] = {0x3FE7D62038DB531EULL, 0x3FBC6EDD86B9CED0ULL, 0x3FC521BBD6D2876CULL,
                                    0x3FEE091EF5B225ADULL, 0x3FE9750FA5F1CAB6ULL, 0x3FC00D71A2D5E45CULL};
  for (const auto e : expected) CHECK(bits(rng.next()) == e);
}

TEST_CASE("fortran_e matches the Fortran E16.8 edit descriptor") {
  using lfric::fortran_e;
  CHECK(fortran_e(-565.65478, 16, 8) == " -0.56565478E+03");
  CHECK(fortran_e(280.00149, 16, 8) == "  0.28000149E+03");
  CHECK(fortran_e(0.0, 16, 8) == "  0.00000000E+00");
  CHECK(fortran_e(0.98171038, 16, 8) == "  0.98171038E+00");
  CHECK(fortran_e(1.0e-5, 16, 8) == "  0.10000000E-04");
  CHECK(fortran_e(1.3195497e140, 16, 8) == "  0.13195497+141");
  CHECK(fortran_e(-0.999999996, 16, 8) == " -0.10000000E+01");
  CHECK(fortran_e(99999999.6, 16, 8) == "  0.10000000E+09");
  CHECK(fortran_e(1.0, 16, 8) == "  0.10000000E+01");
}

TEST_CASE("fortran_z16 prints the bit pattern of a double") {
  CHECK(lfric::fortran_z16(1.0) == "3FF0000000000000");
  CHECK(lfric::fortran_z16(-2.0) == "C000000000000000");
  CHECK(lfric::fortran_z16(0.0) == "               0");  // Z16 pads with blanks
  CHECK(lfric::fortran_z16(0.0, true) == "0000000000000000");
}

TEST_CASE("Namelist files are parsed into a typed configuration") {
  const char* path = "test_config.nml";
  {
    std::ofstream out(path);
    out << "! a comment\n"
           "&base_mesh\n file_prefix='mesh_C24',\n geometry='spherical',\n prime_mesh_name='C24',\n"
           " topology='fully_periodic', prepartitioned=.false.\n/\n"
           "&extrusion\n domain_height=1000.0, method='uniform'\n number_of_layers=10\n planet_radius=6371229.0\n/\n"
           "&finite_element\n coord_order=1\n coord_space='Wchi'\n coord_system='xyz'\n element_order_h=0\n"
           " element_order_v=0 ! trailing comment\n/\n"
           "&io\n write_diag = .false.\n/\n"
           "&planet\n scaling_factor=125.0,\n/\n"
           "&time\n timestep_end='10'\n timestep_start='1'\n/\n";
  }
  const lfric::NamelistFile nml(path);
  CHECK(nml.has_group("planet"));
  CHECK_FALSE(nml.has_group("nonexistent"));
  CHECK(nml.get_string("base_mesh", "file_prefix") == "mesh_C24");
  CHECK(nml.get_int("extrusion", "number_of_layers") == 10);
  CHECK_THROWS(nml.get_int("extrusion", "missing"));

  const auto config = lfric::Config::from_file(path);
  CHECK(config.base_mesh.geometry == lfric::Geometry::Spherical);
  CHECK(config.base_mesh.topology == lfric::Topology::Periodic);
  CHECK(config.finite_element.coord_system == lfric::CoordSystem::XYZ);
  CHECK(config.planet.scaled_radius == 6371229.0 / 125.0);
  CHECK(config.time.timestep_end == 10);
  CHECK_FALSE(config.io.write_diag);
}
