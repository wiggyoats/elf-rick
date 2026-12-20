// Port of LFRic's pFUnit test of watkins_kernel_mod (adjust_vhv_wind):
// two columns of ten layers whose vertical winds would give intermediate
// Lipschitz numbers above the threshold, so the first V-H-V half step's
// vertical flux is adjusted away from half the total. Data and answers are
// converted from watkins_kernel_mod_test.pf.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <array>

#include "applications/gungho_model/ffsl.hpp"

using lfric::r_def;

namespace {

constexpr int nlayers = 10;

struct Column {
  // w[face][k]: W S E N (0..3) face winds per layer, B (4) bottom of each level.
  std::array<std::array<r_def, nlayers + 1>, 5> w{};
  std::array<r_def, nlayers + 1> answer{};
};

void check(const Column& c) {
  std::array<r_def, nlayers + 1> fv{};
  const auto w = [&](const int face, const int k) { return c.w[face][k]; };
  const auto dj = [](const int) { return 1000.0; };
  const auto out = [&](const int k) -> r_def& { return fv[k]; };
  gungho_model::watkins_column(nlayers, w, dj, 2.0, out);
  for (int k = 0; k <= nlayers; ++k) {
    INFO("level " << k);
    CHECK(fv[k] == Catch::Approx(c.answer[k]).margin(1.0e-6));
  }
}

}  // namespace
TEST_CASE("watkins_column adjusts the first vertical step: LFRic case 1") {
  Column c;
  c.w[0][0] = 69.4192496;  // W
  c.w[0][2] = 254.28628879;  // W
  c.w[0][3] = 92.45801287;  // W
  c.w[0][5] = 166.08132193;  // W
  c.w[0][6] = -400.53194438;  // W
  c.w[0][8] = -43.46195779;  // W
  c.w[0][9] = -118.63548969;  // W
  c.w[1][1] = 46.8732933;  // S
  c.w[1][2] = -254.28628879;  // S
  c.w[1][4] = 495.30724635;  // S
  c.w[1][5] = -166.08132193;  // S
  c.w[1][7] = 154.47087759;  // S
  c.w[1][8] = 43.46195779;  // S
  c.w[1][9] = 118.63548969;  // S
  c.w[2][0] = -69.4192496;  // E
  c.w[2][2] = -254.28628879;  // E
  c.w[2][3] = -92.45801287;  // E
  c.w[2][5] = -166.08132193;  // E
  c.w[2][6] = 400.53194438;  // E
  c.w[2][8] = 43.46195779;  // E
  c.w[2][9] = 118.63548969;  // E
  c.w[3][1] = -46.8732933;  // N
  c.w[3][2] = 254.28628879;  // N
  c.w[3][4] = -495.30724635;  // N
  c.w[3][5] = 166.08132193;  // N
  c.w[3][7] = -154.47087759;  // N
  c.w[3][8] = -43.46195779;  // N
  c.w[3][9] = -118.63548969;  // N
  c.w[4][1] = 200.07860418;  // B
  c.w[4][2] = 489.36899205;  // B
  c.w[4][3] = 1120.4465996;  // B
  c.w[4][4] = 933.77899507;  // B
  c.w[4][5] = -488.63893994;  // B
  c.w[4][6] = 475.04420876;  // B
  c.w[4][7] = -75.67860415;  // B
  c.w[4][8] = -51.6094259;  // B
  c.w[4][9] = 205.29925097;  // B
  c.answer = {0.0, 100.03930209, 244.68449603, 560.2232998, 466.88949754, -143.1014454, 306.8985546, -44.16533416, -25.80471295, 102.64962548, 0.0};
  check(c);
}

TEST_CASE("watkins_column adjusts the first vertical step: LFRic case 2") {
  Column c;
  c.w[0][0] = 35.98465624;  // W
  c.w[0][2] = -4.99080788;  // W
  c.w[0][3] = 534.61557162;  // W
  c.w[0][5] = 13.93828756;  // W
  c.w[0][6] = 336.84397142;  // W
  c.w[0][8] = -24.56397792;  // W
  c.w[0][9] = 174.24147684;  // W
  c.w[1][1] = -119.60577733;  // S
  c.w[1][2] = 4.99080788;  // S
  c.w[1][4] = 446.22381012;  // S
  c.w[1][5] = -13.93828756;  // S
  c.w[1][7] = 876.66780849;  // S
  c.w[1][8] = 24.56397792;  // S
  c.w[1][9] = -174.24147684;  // S
  c.w[2][0] = -35.98465624;  // E
  c.w[2][2] = 4.99080788;  // E
  c.w[2][3] = -534.61557162;  // E
  c.w[2][5] = -13.93828756;  // E
  c.w[2][6] = -336.84397142;  // E
  c.w[2][8] = 24.56397792;  // E
  c.w[2][9] = -174.24147684;  // E
  c.w[3][1] = 119.60577733;  // N
  c.w[3][2] = -4.99080788;  // N
  c.w[3][4] = -446.22381012;  // N
  c.w[3][5] = 13.93828756;  // N
  c.w[3][7] = -876.66780849;  // N
  c.w[3][8] = -24.56397792;  // N
  c.w[3][9] = 174.24147684;  // N
  c.w[4][1] = 178.18319859;  // B
  c.w[4][2] = 353.2865841;  // B
  c.w[4][3] = 5.25001036;  // B
  c.w[4][4] = 892.93524695;  // B
  c.w[4][5] = 63.45604635;  // B
  c.w[4][6] = 200.99468172;  // B
  c.w[4][7] = 941.57534853;  // B
  c.w[4][8] = -673.87953057;  // B
  c.w[4][9] = -635.24249924;  // B
  c.answer = {0.0, 89.09159929, 176.64329205, 2.62500518, 452.62500518, 10.17738495, 100.49734086, 550.49734086, -752.83827611, -401.09418778, 0.0};
  check(c);
}

