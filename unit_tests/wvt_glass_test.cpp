// Tests of the WVT glass initial conditions (include/wvt_glass.h).
//
// Each test writes a small gridded initial condition, makes its glass and checks what
// must hold exactly: the glass depends on the seed only, every column of a glass row is
// the bi-/tri-linear interpolation of the source (exact for a field linear in each
// coordinate), and the file written by write_glass holds the glass. How good a glass is
// (density noise, the shape of the core) is a physics question with no exact answer and
// is not tested here.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <Kokkos_Core.hpp>

#include "wvt_glass.h"

using ccake::wvt::Glass;
using ccake::wvt::GlassSettings;

namespace {

// Columns of a CCAKE initial condition: x y eta e rhoB rhoS rhoQ.
constexpr int NUMBER_OF_COLUMNS = 7;

// The fields of the source. e drives the placement; the charges are linear (rhoB) or
// bilinear (rhoS) in the coordinates, which the interpolation reproduces exactly.
double energy(double x, double y, double eta) { return std::exp(-(x*x + 0.5*y*y + eta*eta)) + 1e-3; }
double baryon(double x, double y, double eta) { return 0.25 + 0.05*x - 0.02*y + 0.03*eta; }
double strange(double x, double y, double)    { return 0.1*x*y; }
double charge(double, double, double)         { return 0.3; }

/// Writes a 2D source (one slice at eta = 0) on [-2, 2]^2 with spacing 0.1, or a 3D one
/// on [-2, 2]^2 x [-1, 1] with spacings 0.2 and 0.25, in CCAKE's gridded format.
std::string write_source(int dimension)
{
  const std::string path = "wvt_source_" + std::to_string(dimension) + "d.dat";
  std::ofstream out(path);
  out.precision(17);
  const double step = dimension == 3 ? 0.2 : 0.1;
  const double step_eta = 0.25;
  const int n = static_cast<int>(std::lround(4.0/step)) + 1;
  const int n_eta = dimension == 3 ? 9 : 1;
  out << "#0 " << step << " " << step << " " << step_eta << " 0 -2 -2 "
      << (dimension == 3 ? -1.0 : 0.0) << "\n";
  for (int ix = 0; ix < n; ++ix)
    for (int iy = 0; iy < n; ++iy)
      for (int ieta = 0; ieta < n_eta; ++ieta){
        const double x = -2.0 + step*ix, y = -2.0 + step*iy;
        const double eta = dimension == 3 ? -1.0 + step_eta*ieta : 0.0;
        out << x << " " << y << " " << eta << " " << energy(x, y, eta) << " "
            << baryon(x, y, eta) << " " << strange(x, y, eta) << " " << charge(x, y, eta) << "\n";
      }
  return path;
}

GlassSettings small_glass(unsigned seed)
{
  GlassSettings settings;
  settings.number_of_particles = 300;
  settings.iterations = 20;
  settings.seed = seed;
  return settings;
}

} // namespace

TEST(WvtGlass, the_same_seed_gives_the_same_glass)
{
  for (int dimension : {2, 3}){
    SCOPED_TRACE(std::to_string(dimension) + "D");
    const std::string source = write_source(dimension);
    const Glass first = ccake::wvt::make_glass(source, small_glass(7));
    const Glass second = ccake::wvt::make_glass(source, small_glass(7));
    ASSERT_GT(first.number_of_rows(), 0);
    EXPECT_EQ(first.rows, second.rows);
    EXPECT_EQ(first.step_x, second.step_x);
    EXPECT_EQ(first.x_min, second.x_min);
  }
}

TEST(WvtGlass, another_seed_gives_another_glass)
{
  const std::string source = write_source(2);
  const Glass first = ccake::wvt::make_glass(source, small_glass(7));
  const Glass other = ccake::wvt::make_glass(source, small_glass(8));
  EXPECT_NE(first.rows, other.rows);
}

/// Every row has the source's columns; positions lie in the grid; the driving density is
/// positive (particles at zero density are dropped); eta is 0 in 2D.
TEST(WvtGlass, rows_keep_the_layout_of_the_source)
{
  for (int dimension : {2, 3}){
    SCOPED_TRACE(std::to_string(dimension) + "D");
    const Glass glass = ccake::wvt::make_glass(write_source(dimension), small_glass(3));
    EXPECT_EQ(glass.dimension, dimension);
    EXPECT_EQ(glass.number_of_columns, NUMBER_OF_COLUMNS);
    ASSERT_GT(glass.number_of_rows(), 0);
    EXPECT_LE(glass.number_of_rows(), 300);
    double x_min = 1e30, y_min = 1e30;
    for (int i = 0; i < glass.number_of_rows(); ++i){
      const double* row = glass.row(i);
      EXPECT_GE(row[0], -2.0); EXPECT_LE(row[0], 2.0);
      EXPECT_GE(row[1], -2.0); EXPECT_LE(row[1], 2.0);
      if (dimension == 3) { EXPECT_GE(row[2], -1.0); EXPECT_LE(row[2], 1.0); }
      else                  EXPECT_EQ(row[2], 0.0);
      EXPECT_GT(row[3], 0.0);
      x_min = std::min(x_min, row[0]);
      y_min = std::min(y_min, row[1]);
    }
    // header: the glass's own minima, equal transverse steps, the source's eta step
    EXPECT_EQ(glass.x_min, x_min);
    EXPECT_EQ(glass.y_min, y_min);
    EXPECT_GT(glass.step_x, 0.0);
    EXPECT_EQ(glass.step_x, glass.step_y);
    EXPECT_EQ(glass.step_eta, 0.25);
  }
}

/// Bi-/tri-linear interpolation is exact for a field linear in each coordinate, so the
/// charge columns of every glass row equal the source formulas at the particle, to
/// round-off.
TEST(WvtGlass, columns_are_interpolated_exactly_for_linear_fields)
{
  for (int dimension : {2, 3}){
    SCOPED_TRACE(std::to_string(dimension) + "D");
    const Glass glass = ccake::wvt::make_glass(write_source(dimension), small_glass(5));
    ASSERT_GT(glass.number_of_rows(), 0);
    for (int i = 0; i < glass.number_of_rows(); ++i){
      const double* row = glass.row(i);
      const double x = row[0], y = row[1], eta = row[2];
      EXPECT_NEAR(row[4], baryon(x, y, eta), 1e-13) << "row " << i;
      EXPECT_NEAR(row[5], strange(x, y, eta), 1e-13) << "row " << i;
      EXPECT_NEAR(row[6], charge(x, y, eta), 1e-13) << "row " << i;
    }
  }
}

/// write_glass writes the header and every row at 9 significant digits.
TEST(WvtGlass, the_written_file_holds_the_glass)
{
  const Glass glass = ccake::wvt::make_glass(write_source(3), small_glass(11));
  ccake::wvt::write_glass("glass_3d.dat", glass);

  std::ifstream in("glass_3d.dat");
  std::string line;
  ASSERT_TRUE(std::getline(in, line));
  ASSERT_EQ(line.rfind("#0 ", 0), 0u) << line;
  std::istringstream header(line.substr(1));
  double zero, dx, dy, deta, unused, x_min, y_min, eta_min;
  ASSERT_TRUE(header >> zero >> dx >> dy >> deta >> unused >> x_min >> y_min >> eta_min);
  const auto close = [](double a, double b){ return std::fabs(a - b) <= 5e-9*std::max(1.0, std::fabs(b)); };
  EXPECT_TRUE(close(dx, glass.step_x));
  EXPECT_TRUE(close(dy, glass.step_y));
  EXPECT_TRUE(close(deta, glass.step_eta));
  EXPECT_TRUE(close(x_min, glass.x_min));
  EXPECT_TRUE(close(y_min, glass.y_min));
  EXPECT_TRUE(close(eta_min, glass.eta_min));

  int rows = 0;
  while (std::getline(in, line)){
    ASSERT_LT(rows, glass.number_of_rows());
    std::istringstream fields(line);
    std::vector<double> values;
    for (double v; fields >> v; ) values.push_back(v);
    ASSERT_EQ(static_cast<int>(values.size()), glass.number_of_columns) << "line " << rows + 2;
    for (int c = 0; c < glass.number_of_columns; ++c)
      EXPECT_TRUE(close(values[c], glass.row(rows)[c])) << "line " << rows + 2 << ", column " << c;
    ++rows;
  }
  EXPECT_EQ(rows, glass.number_of_rows());
}

/// Writes a glass to $CCAKE_WVT_GLASS_OUT. CTest runs this with 1 and with 4 threads and
/// compares the two files (unit_tests/CMakeLists.txt): the glass must not depend on the
/// number of threads. Skipped when the variable is not set.
TEST(WvtGlassThreads, write_a_glass_for_the_thread_check)
{
  const char* out = std::getenv("CCAKE_WVT_GLASS_OUT");
  if (out == nullptr) GTEST_SKIP() << "CCAKE_WVT_GLASS_OUT is not set";
  GlassSettings settings = small_glass(13);
  settings.number_of_particles = 1000;  // cheap enough for the coverage build (-O0), enough work per thread
  settings.iterations = 20;
  ccake::wvt::write_glass(out, ccake::wvt::make_glass(write_source(3), settings));
}

int main(int argc, char* argv[])
{
  Kokkos::ScopeGuard guard(argc, argv);
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
