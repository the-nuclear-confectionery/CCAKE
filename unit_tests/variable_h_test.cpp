// Tests of the adaptive smoothing length (parameters.smoothing_length_mode: adaptive).
//
// The adaptive machinery (per-particle h_i, the neighbour search sized by h_i or by the
// largest h, h_i = eta_h (nu_i/sigma_i)^(1/D) with its clamps) is checked where the answer
// is exact:
//   - when every h_i equals hT, the adaptive neighbour search must give the densities of
//     constant mode (to round-off: the sums run in another order);
//   - on a regular lattice, particles whose support does not reach the edge see identical
//     neighbourhoods, so the iteration gives all of them the same h;
//   - an isolated particle has sigma = W(0, h) ~ h^-D, so h grows by a fixed factor each
//     pass and stops at the ceiling h_max = 10 hT.
#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include <Kokkos_Core.hpp>

#include "kernel_reference.h"
#include "particle.h"
#include "settings.h"
#include "sph_workstation.h"
#include "system_state.h"

namespace {

struct Configuration {
  std::string mode;      // smoothing_length_mode
  std::string backend;   // neighbor_backend
  bool factorized;
};

std::shared_ptr<Settings> lattice_settings(const Configuration& c)
{
  auto settings = std::make_shared<Settings>();
  settings->xmin = -4;
  settings->ymin = -4;
  settings->etamin = -4;
  settings->hT = 0.5;
  settings->hEta = 0.5;
  settings->smoothing_length_mode = c.mode;
  settings->neighbor_backend = c.backend;
  settings->factorized_kernel = c.factorized;
  return settings;
}

/// Particles on a regular lattice with spacing `step`, `n` points per axis, centred on 0.
template <unsigned D>
std::shared_ptr<ccake::SystemState<D>> lattice(const std::shared_ptr<Settings>& settings, int n, double step)
{
  auto system = std::make_shared<ccake::SystemState<D>>(settings);
  const double first = -0.5*step*(n - 1);
  const int nz = (D == 3) ? n : 1;
  int id = 0;
  for (int ix = 0; ix < n; ++ix)
    for (int iy = 0; iy < n; ++iy)
      for (int iz = 0; iz < nz; ++iz){
        ccake::Particle<D> p;
        p.r(0) = first + step*ix;
        p.r(1) = first + step*iy;
        if constexpr (D == 3) p.r(2) = first + step*iz;
        system->add_particle(p);
        auto& q = system->particles.back();
        q.ID = id++;
        q.hydro.gamma = 1.;
        q.sph_mass.s = 1.;
        q.extensive.s = 1.;
      }
  system->n_particles = id;
  system->t = 1.;
  kernel_reference::seed_smoothing_lengths(*system, *settings);
  return system;
}

/// sigma_lab of every particle of the lattice, with every h_i = hT.
template <unsigned D>
std::vector<double> lattice_sigma(const Configuration& c, int n, double step)
{
  auto settings = lattice_settings(c);
  auto system = lattice<D>(settings, n, step);
  ccake::SPHWorkstation<D, ccake::EoM_default> ws(settings, system);
  system->allocate_cabana_particles();
  system->reset_neighbour_list();
  ws.calculate_intial_sigma(1.);
  system->copy_device_to_host();
  std::vector<double> sigma;
  for (const auto& p : system->particles) sigma.push_back(p.hydro.sigma_lab);
  return sigma;
}

template <unsigned D>
void expect_adaptive_matches_constant(bool factorized)
{
  const int n = (D == 3) ? 9 : 15;
  const double step = 0.3;
  const std::vector<double> constant = lattice_sigma<D>({"constant", "verlet", factorized}, n, step);
  for (const std::string backend : {"verlet", "per_particle"}){
    SCOPED_TRACE(std::to_string(D) + "D, " + backend + (factorized ? ", factorized" : ""));
    const std::vector<double> adaptive = lattice_sigma<D>({"adaptive", backend, factorized}, n, step);
    ASSERT_EQ(adaptive.size(), constant.size());
    int differing = 0;
    for (size_t i = 0; i < constant.size(); ++i)
      if (std::fabs(adaptive[i] - constant[i]) > 1e-13*constant[i]) ++differing;
    EXPECT_EQ(differing, 0) << "particles whose sigma differs from constant mode, of " << constant.size()
                            << " (first particle: " << adaptive[0] << " against " << constant[0] << ")";
  }
}

} // namespace

/// With every h_i = hT, adaptive mode finds the same neighbours as constant mode.
TEST(VariableH, equal_smoothing_lengths_give_the_densities_of_constant_mode)
{
  expect_adaptive_matches_constant<2>(false);
  expect_adaptive_matches_constant<3>(false);
}

/// The same with the factorized 3+1D kernel. Its support is the cylinder
/// r_perp < 2 h, |d eta| < 2 h_eta; constant mode searches the sphere of radius
/// 2 sqrt(h^2 + h_eta^2) that contains it, but adaptive mode searches a sphere of radius
/// 2 max(h, h_eta) (SystemState::max_smoothing_length and the per-particle radii in
/// reset_neighbour_list), which misses the corners of the cylinder: pairs with
/// r_perp, |d eta| both near the support carry W > 0 and are left out of every sum.
TEST(KnownIssue, adaptive_factorized_search_misses_the_cylinder_corners)
{
  expect_adaptive_matches_constant<3>(true);
}

/// Interior particles of a lattice see identical neighbourhoods at every pass of the
/// self-consistent iteration (as in SPHWorkstation::initialize_hydro), so they end with
/// one smoothing length; the edge particles, with fewer neighbours, get a larger one.
TEST(VariableH, the_interior_of_a_lattice_gets_one_smoothing_length)
{
  const int n = 21;
  const double step = 0.25, half_width = 0.5*step*(n - 1);
  auto settings = lattice_settings({"adaptive", "per_particle", false});
  auto system = lattice<2>(settings, n, step);
  ccake::SPHWorkstation<2, ccake::EoM_default> ws(settings, system);
  system->allocate_cabana_particles();
  for (int pass = 0; pass < 12; ++pass){
    system->reset_neighbour_list();
    ws.calculate_intial_sigma(1.);
    ws.update_smoothing_lengths();
  }
  system->copy_device_to_host();

  // h never exceeds hT here (the lattice is denser than hT), so a particle more than
  // 2 hT inside the edge never has the edge in its support
  const double interior = half_width - 2.*settings->hT;
  double h_interior = -1., h_corner = -1.;
  for (const auto& p : system->particles){
    const double x = p.r(0), y = p.r(1);
    EXPECT_LE(p.hydro.h, settings->hT);
    if (std::fabs(x) <= interior + 1e-9 && std::fabs(y) <= interior + 1e-9){
      if (h_interior < 0.) h_interior = p.hydro.h;
      EXPECT_NEAR(p.hydro.h, h_interior, 1e-13*h_interior) << "particle at " << x << ", " << y;
    }
    if (std::fabs(x) > half_width - 1e-9 && std::fabs(y) > half_width - 1e-9) h_corner = p.hydro.h;
  }
  ASSERT_GT(h_interior, 0.);
  EXPECT_GT(h_corner, h_interior);
}

/// An isolated particle: sigma_lab = W(0, h) = C/h^2 (2D cubic spline, C = 10/(7 pi)),
/// so each pass multiplies h by eta_h/sqrt(C) = 1.93; it reaches the ceiling
/// h_max = 10 hT in four passes and stays there. The longitudinal length is not
/// touched while eta_h_eta = 0.
TEST(VariableH, an_isolated_particle_stops_at_the_ceiling)
{
  auto settings = lattice_settings({"adaptive", "verlet", false});
  auto system = lattice<2>(settings, 1, 1.);
  ccake::SPHWorkstation<2, ccake::EoM_default> ws(settings, system);
  system->allocate_cabana_particles();
  for (int pass = 0; pass < 6; ++pass){
    system->reset_neighbour_list();
    ws.calculate_intial_sigma(1.);
    ws.update_smoothing_lengths();
  }
  system->copy_device_to_host();
  EXPECT_EQ(system->particles[0].hydro.h, 10.0*settings->hT);
  EXPECT_EQ(system->particles[0].hydro.h_eta, settings->hEta);
}

/// In constant mode update_smoothing_lengths changes nothing.
TEST(VariableH, constant_mode_keeps_its_smoothing_length)
{
  auto settings = lattice_settings({"constant", "verlet", false});
  auto system = lattice<2>(settings, 5, 0.3);
  ccake::SPHWorkstation<2, ccake::EoM_default> ws(settings, system);
  system->allocate_cabana_particles();
  system->reset_neighbour_list();
  ws.calculate_intial_sigma(1.);
  ws.update_smoothing_lengths();
  system->copy_device_to_host();
  for (const auto& p : system->particles){
    EXPECT_EQ(p.hydro.h, settings->hT);
    EXPECT_EQ(p.hydro.h_eta, settings->hEta);
  }
}

int main(int argc, char* argv[])
{
  Kokkos::ScopeGuard guard(argc, argv);
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
