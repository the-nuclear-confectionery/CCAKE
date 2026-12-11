#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <sstream>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <sstream>

#include "system_state.h"
#include "milne.hpp"
#include "utilities.h"
#ifdef __linux__
#include <malloc.h>   // malloc_trim, mallopt
#endif

using namespace constants;
using namespace ccake;



/// @brief Initializes the system state.
/// @details Time is set to the initial state and smoothing lenght stored from
/// the settings.
/// @tparam D
template<unsigned int D>
void SystemState<D>::initialize()  // formerly called "manualenter"
{
  formatted_output::report("Initializing system");
  number_of_elapsed_timesteps = 0;
  t = settingsPtr->t0;
#ifdef __linux__
  // Route large allocations (> 1 MB) through mmap so they are returned to the
  // OS immediately when freed, preventing glibc heap growth from the per-
  // timestep Cabana VerletList rebuild (~18 MB per call).
  mallopt(M_MMAP_THRESHOLD, 1024 * 1024);   // 1 MB mmap threshold
  mallopt(M_TRIM_THRESHOLD, 1024 * 1024);   // trim heap when 1 MB is free at top
#endif
  return;
}

/// @brief Allocates memory in device for the particles and copies the data.
/// @see copy_host_to_device
template<unsigned int D>
void SystemState<D>::allocate_cabana_particles(){
    formatted_output::detail("Initializing device memory");
    cabana_particles = Cabana::AoSoA<CabanaParticle, DeviceType, VECTOR_LENGTH>("particles",   n_particles);
    particles_h      = Cabana::AoSoA<CabanaParticle, SerialHost,  VECTOR_LENGTH>("particles_h", n_particles);
    copy_host_to_device();
}

/// @brief Copies all the data from the array of particles to the AoSoA in device memory.
/// @tparam D The dimensionality of the simulation
/// @details This function creates an auxiliary AoSoA in host memory space and
/// fills it with the data from the particles array. Then it copies the data to
/// the device memory using a deep copy. Beware that this function is expensive
/// computationally and should be used only if strictly necessary.
template<unsigned int D>
void SystemState<D>::copy_host_to_device(){

  #ifdef DEBUG
  formatted_output::detail("Copying data from host to device");
  #endif
  //Create views to particles
  CREATE_VIEW(host_, particles_h);
  //Fill host arrays
  for (int iparticle=0; iparticle < n_particles; ++iparticle){
    //Copy hydro space matrix
    for (int i=0; i<D; ++i)
    for (int j=0; j<D; ++j){
        host_hydro_space_matrix(iparticle, ccake::hydro_info::gradV, i, j) = particles[iparticle].hydro.gradV(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::M_u, i, j) = particles[iparticle].hydro.M_u(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::R_u, i, j) = particles[iparticle].hydro.R_u(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::R_0i_shear, i, j) = particles[iparticle].hydro.R_0i_shear(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::M_0i_shear, i, j) = particles[iparticle].hydro.M_0i_shear(i, j);
      #ifdef DEBUG_SLOW
      //Couting to check values
      if (iparticle > 998 and iparticle < 1002) {
        std::cout << "gradV: " << particles[iparticle].hydro.gradV(i,j)  << std::endl;
      }
      #endif
    }
    for (int i=0; i<D; ++i)
    for (int j=0; j<3; ++j){
        host_hydro_space_matrix(iparticle, ccake::hydro_info::M_q0_j_a, i, j) = particles[iparticle].hydro.M_q0_j_a(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::grad_alpha_a, i, j) = particles[iparticle].hydro.grad_alpha_a(i, j);
    }
    for (int i=0; i<3; ++i)
    for (int j=0; j<3; ++j){
        host_hydro_space_matrix(iparticle, ccake::hydro_info::R_q0_a_b, i, j) = particles[iparticle].hydro.R_q0_a_b(i, j);
    }
    host_hydro_scalar(iparticle, ccake::hydro_info::t) = particles[iparticle].hydro.t;
    host_hydro_scalar(iparticle, ccake::hydro_info::causality) = particles[iparticle].hydro.causality;
    host_hydro_scalar(iparticle, ccake::hydro_info::bulk) = particles[iparticle].hydro.bulk;
    host_hydro_scalar(iparticle, ccake::hydro_info::extensive_bulk) = particles[iparticle].hydro.extensive_bulk;
    host_hydro_scalar(iparticle, ccake::hydro_info::a) = particles[iparticle].hydro.a;
    host_hydro_scalar(iparticle, ccake::hydro_info::rho_B_ext) = particles[iparticle].hydro.rho_B_ext;
    host_hydro_scalar(iparticle, ccake::hydro_info::rho_S_ext) = particles[iparticle].hydro.rho_S_ext;
    host_hydro_scalar(iparticle, ccake::hydro_info::rho_Q_ext) = particles[iparticle].hydro.rho_Q_ext;
    host_hydro_scalar(iparticle, ccake::hydro_info::tau_Pi) = particles[iparticle].hydro.tau_Pi;
    host_hydro_scalar(iparticle, ccake::hydro_info::tau_pi) = particles[iparticle].hydro.tau_pi;
    host_hydro_scalar(iparticle, ccake::hydro_info::zeta_Pi) = particles[iparticle].hydro.zeta_Pi;
    host_hydro_scalar(iparticle, ccake::hydro_info::sigma_lab) = particles[iparticle].hydro.sigma_lab;
    host_hydro_scalar(iparticle, ccake::hydro_info::sigma) = particles[iparticle].hydro.sigma;
    host_hydro_scalar(iparticle, ccake::hydro_info::h) = particles[iparticle].hydro.h;
    host_hydro_scalar(iparticle, ccake::hydro_info::h_eta) = particles[iparticle].hydro.h_eta;
    host_hydro_scalar(iparticle, ccake::hydro_info::Omega) = particles[iparticle].hydro.Omega;
    host_hydro_scalar(iparticle, ccake::hydro_info::dsigma_dh) = particles[iparticle].hydro.dsigma_dh;
    host_hydro_scalar(iparticle, ccake::hydro_info::shepard_gamma) = particles[iparticle].hydro.shepard_gamma;
    host_hydro_scalar(iparticle, ccake::hydro_info::gamma) = particles[iparticle].hydro.gamma;
    host_hydro_scalar(iparticle, ccake::hydro_info::theta) = particles[iparticle].hydro.theta;
    host_hydro_scalar(iparticle, ccake::hydro_info::delta_PiPi) = particles[iparticle].hydro.delta_PiPi;
    host_hydro_scalar(iparticle, ccake::hydro_info::delta_pipi) = particles[iparticle].hydro.delta_pipi;
    host_hydro_scalar(iparticle, ccake::hydro_info::lambda_Pipi) = particles[iparticle].hydro.lambda_Pipi;
    host_hydro_scalar(iparticle, ccake::hydro_info::phi1) = particles[iparticle].hydro.phi1;
    host_hydro_scalar(iparticle, ccake::hydro_info::phi3) = particles[iparticle].hydro.phi3;
    host_hydro_scalar(iparticle, ccake::hydro_info::phi6) = particles[iparticle].hydro.phi6;
    host_hydro_scalar(iparticle, ccake::hydro_info::phi7) = particles[iparticle].hydro.phi7;
    host_hydro_scalar(iparticle, ccake::hydro_info::eta_pi) = particles[iparticle].hydro.eta_pi;
    host_hydro_scalar(iparticle, ccake::hydro_info::tau_pipi) = particles[iparticle].hydro.tau_pipi;
    host_hydro_scalar(iparticle, ccake::hydro_info::lambda_piPi) = particles[iparticle].hydro.lambda_piPi;
    host_hydro_scalar(iparticle, ccake::hydro_info::tmunu_trace) = particles[iparticle].hydro.tmunu_trace;
    host_hydro_scalar(iparticle, ccake::hydro_info::d_extensive_bulk_dt) = particles[iparticle].hydro.d_extensive_bulk_dt;
    host_hydro_scalar(iparticle, ccake::hydro_info::F_extensive_bulk) = particles[iparticle].hydro.F_extensive_bulk;
    host_hydro_scalar(iparticle, ccake::hydro_info::F_shv_nabla_u) = particles[iparticle].hydro.F_shv_nabla_u;
    host_hydro_scalar(iparticle, ccake::hydro_info::F_extensive_entropy) = particles[iparticle].hydro.F_extensive_entropy;
    host_hydro_scalar(iparticle, ccake::hydro_info::shv_nabla_u) = particles[iparticle].hydro.shv_nabla_u;
    host_hydro_scalar(iparticle, ccake::hydro_info::j0_ext) = particles[iparticle].hydro.j0_ext;
    host_hydro_scalar(iparticle, ccake::hydro_info::shear_knudsen) = particles[iparticle].hydro.shear_knudsen;
    host_hydro_scalar(iparticle, ccake::hydro_info::bulk_knudsen) = particles[iparticle].hydro.bulk_knudsen;
    host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_shear) = particles[iparticle].hydro.inverse_reynolds_shear;
    host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_bulk) = particles[iparticle].hydro.inverse_reynolds_bulk;
    host_hydro_scalar(iparticle, ccake::hydro_info::knudsen_diffusion_B) = particles[iparticle].hydro.knudsen_diffusion_B;
    host_hydro_scalar(iparticle, ccake::hydro_info::knudsen_diffusion_S) = particles[iparticle].hydro.knudsen_diffusion_S;
    host_hydro_scalar(iparticle, ccake::hydro_info::knudsen_diffusion_Q) = particles[iparticle].hydro.knudsen_diffusion_Q;
    host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_diffusion_B) = particles[iparticle].hydro.inverse_reynolds_diffusion_B;
    host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_diffusion_S) = particles[iparticle].hydro.inverse_reynolds_diffusion_S;
    host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_diffusion_Q) = particles[iparticle].hydro.inverse_reynolds_diffusion_Q;

    

    // Copy hydro vector quantities
    for (int i = 0; i < D; ++i) {
        host_hydro_vector(iparticle, ccake::hydro_info::v, i) = particles[iparticle].hydro.v(i);
        host_hydro_vector(iparticle, ccake::hydro_info::u, i) = particles[iparticle].hydro.u(i);
        host_hydro_vector(iparticle, ccake::hydro_info::gradP, i) = particles[iparticle].hydro.gradP(i);
        host_hydro_vector(iparticle, ccake::hydro_info::gradE, i) = particles[iparticle].hydro.gradE(i);
        host_hydro_vector(iparticle, ccake::hydro_info::gradBulk, i) = particles[iparticle].hydro.gradBulk(i);
        host_hydro_vector(iparticle, ccake::hydro_info::divshear, i) = particles[iparticle].hydro.divshear(i);
        host_hydro_vector(iparticle, ccake::hydro_info::gradshear, i) = particles[iparticle].hydro.gradshear(i);
        host_hydro_vector(iparticle, ccake::hydro_info::du_dt, i) = particles[iparticle].hydro.du_dt(i);

        host_hydro_vector(iparticle, ccake::hydro_info::M_extensive_bulk, i) = particles[iparticle].hydro.M_extensive_bulk(i);
        host_hydro_vector(iparticle, ccake::hydro_info::M_shv_nabla_u, i) = particles[iparticle].hydro.M_shv_nabla_u(i);
        host_hydro_vector(iparticle, ccake::hydro_info::M_extensive_entropy, i) = particles[iparticle].hydro.M_extensive_entropy(i);
        host_hydro_vector(iparticle, ccake::hydro_info::F_u, i) = particles[iparticle].hydro.F_u(i);
       
        host_hydro_vector(iparticle, ccake::hydro_info::F_0i_shear, i) = particles[iparticle].hydro.F_0i_shear(i);
        host_hydro_vector(iparticle, ccake::hydro_info::j_ext, i) = particles[iparticle].hydro.j_ext(i);
    
        host_position(iparticle, i) = particles[iparticle].r(i);
    }
    //charges
    for(int i=0; i<3; ++i){
      
      host_hydro_vector(iparticle, ccake::hydro_info::F_extensive_N, i) = particles[iparticle].hydro.F_extensive_N(i);
      host_hydro_vector(iparticle, ccake::hydro_info::R_extensive_entropy, i) = particles[iparticle].hydro.R_extensive_entropy(i);
      host_hydro_vector(iparticle, ccake::hydro_info::R_extensive_bulk, i) = particles[iparticle].hydro.R_extensive_bulk(i);
      host_hydro_vector(iparticle, ccake::hydro_info::F_q0_a, i) = particles[iparticle].hydro.F_q0_a(i);
      host_hydro_vector(iparticle, ccake::hydro_info::div_qa, i) = particles[iparticle].hydro.div_qa(i);
      host_hydro_vector(iparticle, ccake::hydro_info::grad_qa, i) = particles[iparticle].hydro.grad_qa(i);
      for(int j=0; j<3; ++j){
        host_hydro_space_matrix(iparticle, ccake::hydro_info::F_extensive_diffusion_ib, i, j) = particles[iparticle].hydro.F_extensive_diffusion_ib(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::R_extensive_N, i, j) = particles[iparticle].hydro.R_extensive_N(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::tau_q, i, j) = particles[iparticle].hydro.tau_q(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::kappa_q, i, j) = particles[iparticle].hydro.kappa_q(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::delta_qq, i, j) = particles[iparticle].hydro.delta_qq(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::l_qpi, i, j) = particles[iparticle].hydro.l_qpi(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::l_qPi, i, j) = particles[iparticle].hydro.l_qPi(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::tau_qpi, i, j) = particles[iparticle].hydro.tau_qpi(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::tau_qPi, i, j) = particles[iparticle].hydro.tau_qPi(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::lambda_qq, i, j) = particles[iparticle].hydro.lambda_qq(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::lambda_qpi, i, j) = particles[iparticle].hydro.lambda_qpi(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::lambda_qPi, i, j) = particles[iparticle].hydro.lambda_qPi(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::phi_4, i, j) = particles[iparticle].hydro.phi_4(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::phi_5, i, j) = particles[iparticle].hydro.phi_5(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::d_extensive_q_dt, i, j) = particles[iparticle].hydro.d_extensive_q_dt(i, j);
        host_hydro_space_matrix(iparticle, ccake::hydro_info::extensive_diffusion, i, j) = particles[iparticle].hydro.extensive_diffusion(i, j);
      }
      for(int idir=0; idir<D; ++idir){
        host_hydro_space_matrix(iparticle, ccake::hydro_info::M_extensive_N, idir, i) = particles[iparticle].hydro.M_extensive_N(idir, i);
      }
      for(int idir=0; idir<4; ++idir){
        host_hydro_diffusion(iparticle,ccake::hydro_info::diffusion, i, idir) = particles[iparticle].hydro.diffusion(i, idir);
      }
    }

    for (int i=D; i<3; i++) host_position(iparticle, i) = 0;

    host_thermo(iparticle, ccake::thermo_info::T) = particles[iparticle].thermo.T;
    host_thermo(iparticle, ccake::thermo_info::muB) = particles[iparticle].thermo.muB;
    host_thermo(iparticle, ccake::thermo_info::muS) = particles[iparticle].thermo.muS;
    host_thermo(iparticle, ccake::thermo_info::muQ) = particles[iparticle].thermo.muQ;
    host_thermo(iparticle, ccake::thermo_info::e) = particles[iparticle].thermo.e;
    host_thermo(iparticle, ccake::thermo_info::s) = particles[iparticle].thermo.s;
    host_thermo(iparticle, ccake::thermo_info::rhoB) = particles[iparticle].thermo.rhoB;
    host_thermo(iparticle, ccake::thermo_info::rhoS) = particles[iparticle].thermo.rhoS;
    host_thermo(iparticle, ccake::thermo_info::rhoQ) = particles[iparticle].thermo.rhoQ;
    host_thermo(iparticle, ccake::thermo_info::p) = particles[iparticle].thermo.p;
    host_thermo(iparticle, ccake::thermo_info::cs2) = particles[iparticle].thermo.cs2;
    host_thermo(iparticle, ccake::thermo_info::w) = particles[iparticle].thermo.w;
    host_thermo(iparticle, ccake::thermo_info::dwds) = particles[iparticle].thermo.dwds;
    host_thermo(iparticle, ccake::thermo_info::dwdB) = particles[iparticle].thermo.dwdB;
    host_thermo(iparticle, ccake::thermo_info::dwdS) = particles[iparticle].thermo.dwdS;
    host_thermo(iparticle, ccake::thermo_info::dwdQ) = particles[iparticle].thermo.dwdQ;
    host_thermo(iparticle, ccake::thermo_info::dalpha_Bds) = particles[iparticle].thermo.dalpha_Bds;
    host_thermo(iparticle, ccake::thermo_info::dalpha_Sds) = particles[iparticle].thermo.dalpha_Sds;
    host_thermo(iparticle, ccake::thermo_info::dalpha_Qds) = particles[iparticle].thermo.dalpha_Qds;
    host_thermo(iparticle, ccake::thermo_info::dalpha_BdB) = particles[iparticle].thermo.dalpha_BdB;
    host_thermo(iparticle, ccake::thermo_info::dalpha_BdS) = particles[iparticle].thermo.dalpha_BdS;
    host_thermo(iparticle, ccake::thermo_info::dalpha_BdQ) = particles[iparticle].thermo.dalpha_BdQ;
    host_thermo(iparticle, ccake::thermo_info::dalpha_SdB) = particles[iparticle].thermo.dalpha_SdB;
    host_thermo(iparticle, ccake::thermo_info::dalpha_SdS) = particles[iparticle].thermo.dalpha_SdS;
    host_thermo(iparticle, ccake::thermo_info::dalpha_SdQ) = particles[iparticle].thermo.dalpha_SdQ;
    host_thermo(iparticle, ccake::thermo_info::dalpha_QdB) = particles[iparticle].thermo.dalpha_QdB;
    host_thermo(iparticle, ccake::thermo_info::dalpha_QdS) = particles[iparticle].thermo.dalpha_QdS;
    host_thermo(iparticle, ccake::thermo_info::dalpha_QdQ) = particles[iparticle].thermo.dalpha_QdQ;
    host_thermo(iparticle, ccake::thermo_info::chiBB) = particles[iparticle].thermo.chiBB;
    host_thermo(iparticle, ccake::thermo_info::chiBB0) = particles[iparticle].thermo.chiBB0;
    host_thermo(iparticle, ccake::thermo_info::eos_type_is_table) = particles[iparticle].thermo.eos_type_is_table;

    #ifdef DEBUG_SLOW
    //Couting to check values
    if (iparticle > 998 and iparticle < 1002) {
      std::cout << " t " << particles[iparticle].hydro.t << " gamma " << particles[iparticle].hydro.gamma << \
              " sigma_lab " << particles[iparticle].hydro.sigma_lab << " T " << particles[iparticle].thermo.T \
	     << " thermo.e " << particles[iparticle].thermo.e << " thermo.s " << particles[iparticle].thermo.s << std::endl;
    }
    #endif

  // Copy hydro spacetime matrix
    for (int i = 0; i < 4; ++i){
        for (int j = 0; j < 4; ++j){
            host_hydro_spacetime_matrix(iparticle, ccake::hydro_info::shv, i, j) = particles[iparticle].hydro.shv(i, j);
            host_hydro_spacetime_matrix(iparticle, ccake::hydro_info::sigma_tensor, i, j) = particles[iparticle].hydro.sigma_tensor(i, j);
      }
    }

    // Copy hydro shear auxiliary vectors and matrices
    for (int i = 0; i < 2; ++i) {
        for (int j = i; j < 3; ++j) {
            host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::F_extensive_shear, i, j) = particles[iparticle].hydro.F_extensive_shear(i, j);
            host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::F_sigma_tensor, i, j) = particles[iparticle].hydro.F_sigma_tensor(i, j);
            host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::d_extensive_shv_dt, i, j) = particles[iparticle].hydro.d_extensive_shv_dt(i, j);
            host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::extensive_shv, i, j) = particles[iparticle].hydro.extensive_shv(i, j);
            for (int k = 0; k < D; ++k) {
                int linear_index = j * D + k;
                host_hydro_shear_aux_matrix(iparticle, ccake::hydro_info::M_extensive_shear, i, linear_index) = particles[iparticle].hydro.M_extensive_shear(i, linear_index);
                host_hydro_shear_aux_matrix(iparticle, ccake::hydro_info::M_sigma_tensor, i, linear_index) = particles[iparticle].hydro.M_sigma_tensor(i, linear_index);
            }
            for (int k = 0; k < 3; ++k) {
                int linear_index = j * 3 + k;
                host_hydro_shear_aux_matrix(iparticle, ccake::hydro_info::R_extensive_shear, i, linear_index) = particles[iparticle].hydro.R_extensive_shear(i, linear_index);
            }
        }
    }

    //Copy hydro diffusion aux
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; j++) {
            for (int k = 0; k < 3; ++k) {
               int linear_index = j * 3 + k;
                host_hydro_diffusion_aux_matrix(iparticle, ccake::hydro_info::M_extensive_diffusion_ibj, i, linear_index) = particles[iparticle].hydro.M_extensive_diffusion_ibj(i, linear_index);
            }
            for (int k = 0; k < 3; ++k) {
                int linear_index = j * 3 + k;
                host_hydro_diffusion_aux_matrix(iparticle, ccake::hydro_info::R_extensive_diffusion_ibc, i, linear_index) = particles[iparticle].hydro.R_extensive_diffusion_ibc(i, linear_index);
            }
        }
    }

    host_input(iparticle, ccake::densities_info::s) = particles[iparticle].input.s;
    host_input(iparticle, ccake::densities_info::rhoB) = particles[iparticle].input.rhoB;
    host_input(iparticle, ccake::densities_info::rhoS) = particles[iparticle].input.rhoS;
    host_input(iparticle, ccake::densities_info::rhoQ) = particles[iparticle].input.rhoQ;

    host_smoothed(iparticle, ccake::densities_info::s) = particles[iparticle].smoothed.s;
    host_smoothed(iparticle, ccake::densities_info::rhoB) = particles[iparticle].smoothed.rhoB;
    host_smoothed(iparticle, ccake::densities_info::rhoS) = particles[iparticle].smoothed.rhoS;
    host_smoothed(iparticle, ccake::densities_info::rhoQ) = particles[iparticle].smoothed.rhoQ;
    #ifdef DEBUG_SLOW
    //Couting to check values
    if (iparticle > 998 and iparticle < 1002) {
      std::cout << " smoothed.e " << particles[iparticle].smoothed.e << " smoothed.s " << particles[iparticle].smoothed.s << std::endl;
			      }
    #endif

    host_extensive(iparticle, ccake::densities_info::s) = particles[iparticle].extensive.s;
    host_extensive(iparticle, ccake::densities_info::rhoB) = particles[iparticle].extensive.rhoB;
    host_extensive(iparticle, ccake::densities_info::rhoS) = particles[iparticle].extensive.rhoS;
    host_extensive(iparticle, ccake::densities_info::rhoQ) = particles[iparticle].extensive.rhoQ;

    host_d_dt_extensive(iparticle, ccake::densities_info::s) = particles[iparticle].d_dt_extensive.s;
    host_d_dt_extensive(iparticle, ccake::densities_info::rhoB) = particles[iparticle].d_dt_extensive.rhoB;
    host_d_dt_extensive(iparticle, ccake::densities_info::rhoS) = particles[iparticle].d_dt_extensive.rhoS;
    host_d_dt_extensive(iparticle, ccake::densities_info::rhoQ) = particles[iparticle].d_dt_extensive.rhoQ;

    host_sph_mass(iparticle, ccake::densities_info::s) = particles[iparticle].sph_mass.s;
    host_sph_mass(iparticle, ccake::densities_info::rhoB) = particles[iparticle].sph_mass.rhoB;
    host_sph_mass(iparticle, ccake::densities_info::rhoS) = particles[iparticle].sph_mass.rhoS;
    host_sph_mass(iparticle, ccake::densities_info::rhoQ) = particles[iparticle].sph_mass.rhoQ;

    host_efcheck(iparticle) = particles[iparticle].efcheck;
    host_contribution_to_total_E(iparticle)  = particles[iparticle].contribution_to_total_E;
    host_contribution_to_total_dEz(iparticle)  = particles[iparticle].contribution_to_total_dEz;
    host_contribution_to_total_Ez(iparticle)  = particles[iparticle].contribution_to_total_Ez;
    host_id(iparticle)  = particles[iparticle].ID;
    host_btrack(iparticle)  = particles[iparticle].btrack;
    host_freeze(iparticle)  = particles[iparticle].Freeze;
  }
  Cabana::deep_copy( cabana_particles, particles_h );
  Kokkos::fence();

}

/// @brief Takes the data out of the AoSoA in device memory back to particle
/// data structure
/// @details This function creates a temporary AoSoA in host memory space and
/// mirrors the device memory. Just then it populates the particles arrays with
/// the data from the host AoSoA. Beware that this process is expensive and
/// should be used only if strictly necessary.
template<unsigned int D>
void SystemState<D>::copy_device_to_host(){

  #ifdef DEBUG
  formatted_output::detail("Copying data from device to host");
  #endif
  Cabana::deep_copy(particles_h, cabana_particles);
  Kokkos::fence();
  CREATE_VIEW(host_, particles_h);
  for (int iparticle=0; iparticle < n_particles; ++iparticle){
    int id = host_id(iparticle);
    //Copy hydro space matrix
        for (int i=0; i<D; ++i)
    for (int j=0; j<D; ++j){
      particles[id].hydro.gradV(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::gradV, i, j);
      particles[id].hydro.M_u(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::M_u, i, j);
      particles[id].hydro.R_u(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::R_u, i, j);
      particles[id].hydro.R_0i_shear(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::R_0i_shear, i, j);
      particles[id].hydro.M_0i_shear(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::M_0i_shear, i, j);
    }
    for (int i=0; i<D; ++i)
    for (int j=0; j<3; ++j){
      particles[id].hydro.M_q0_j_a(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::M_q0_j_a, i, j);
      particles[id].hydro.grad_alpha_a(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::grad_alpha_a, i, j);
    }

    for (int i=0; i<3; ++i)
    for (int j=0; j<3; ++j){
      particles[id].hydro.R_q0_a_b(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::R_q0_a_b, i, j);
    }

    particles[id].hydro.t = host_hydro_scalar(iparticle, ccake::hydro_info::t);
    particles[id].hydro.causality = host_hydro_scalar(iparticle, ccake::hydro_info::causality);
    particles[id].hydro.bulk = host_hydro_scalar(iparticle, ccake::hydro_info::bulk);
    particles[id].hydro.extensive_bulk = host_hydro_scalar(iparticle, ccake::hydro_info::extensive_bulk);
    particles[id].hydro.a = host_hydro_scalar(iparticle, ccake::hydro_info::a);
    particles[id].hydro.rho_B_ext = host_hydro_scalar(iparticle, ccake::hydro_info::rho_B_ext);
    particles[id].hydro.rho_S_ext = host_hydro_scalar(iparticle, ccake::hydro_info::rho_S_ext);
    particles[id].hydro.rho_Q_ext = host_hydro_scalar(iparticle, ccake::hydro_info::rho_Q_ext);
    particles[id].hydro.tau_Pi = host_hydro_scalar(iparticle, ccake::hydro_info::tau_Pi);
    particles[id].hydro.tau_pi = host_hydro_scalar(iparticle, ccake::hydro_info::tau_pi);
    particles[id].hydro.zeta_Pi = host_hydro_scalar(iparticle, ccake::hydro_info::zeta_Pi);
    particles[id].hydro.sigma_lab = host_hydro_scalar(iparticle, ccake::hydro_info::sigma_lab);
    particles[id].hydro.sigma = host_hydro_scalar(iparticle, ccake::hydro_info::sigma);
    particles[id].hydro.h = host_hydro_scalar(iparticle, ccake::hydro_info::h);
    particles[id].hydro.h_eta = host_hydro_scalar(iparticle, ccake::hydro_info::h_eta);
    particles[id].hydro.Omega = host_hydro_scalar(iparticle, ccake::hydro_info::Omega);
    particles[id].hydro.dsigma_dh = host_hydro_scalar(iparticle, ccake::hydro_info::dsigma_dh);
    particles[id].hydro.shepard_gamma = host_hydro_scalar(iparticle, ccake::hydro_info::shepard_gamma);
    particles[id].hydro.gamma = host_hydro_scalar(iparticle, ccake::hydro_info::gamma);
    particles[id].hydro.theta = host_hydro_scalar(iparticle, ccake::hydro_info::theta);
    particles[id].hydro.delta_PiPi = host_hydro_scalar(iparticle, ccake::hydro_info::delta_PiPi);
    particles[id].hydro.delta_pipi = host_hydro_scalar(iparticle, ccake::hydro_info::delta_pipi);
    particles[id].hydro.lambda_Pipi = host_hydro_scalar(iparticle, ccake::hydro_info::lambda_Pipi);
    particles[id].hydro.phi1 = host_hydro_scalar(iparticle, ccake::hydro_info::phi1);
    particles[id].hydro.phi3 = host_hydro_scalar(iparticle, ccake::hydro_info::phi3);
    particles[id].hydro.phi6 = host_hydro_scalar(iparticle, ccake::hydro_info::phi6);
    particles[id].hydro.phi7 = host_hydro_scalar(iparticle, ccake::hydro_info::phi7);
    particles[id].hydro.eta_pi = host_hydro_scalar(iparticle, ccake::hydro_info::eta_pi);
    particles[id].hydro.tau_pipi = host_hydro_scalar(iparticle, ccake::hydro_info::tau_pipi);
    particles[id].hydro.lambda_piPi = host_hydro_scalar(iparticle, ccake::hydro_info::lambda_piPi);
    particles[id].hydro.tmunu_trace = host_hydro_scalar(iparticle, ccake::hydro_info::tmunu_trace);
    particles[id].hydro.d_extensive_bulk_dt = host_hydro_scalar(iparticle, ccake::hydro_info::d_extensive_bulk_dt);
    particles[id].hydro.F_extensive_bulk = host_hydro_scalar(iparticle, ccake::hydro_info::F_extensive_bulk);
    particles[id].hydro.F_shv_nabla_u = host_hydro_scalar(iparticle, ccake::hydro_info::F_shv_nabla_u);
    particles[id].hydro.F_extensive_entropy = host_hydro_scalar(iparticle, ccake::hydro_info::F_extensive_entropy);
    particles[id].hydro.shv_nabla_u = host_hydro_scalar(iparticle, ccake::hydro_info::shv_nabla_u);
    particles[id].hydro.j0_ext = host_hydro_scalar(iparticle, ccake::hydro_info::j0_ext);
    particles[id].hydro.shear_knudsen = host_hydro_scalar(iparticle, ccake::hydro_info::shear_knudsen);
    particles[id].hydro.bulk_knudsen = host_hydro_scalar(iparticle, ccake::hydro_info::bulk_knudsen);
    particles[id].hydro.inverse_reynolds_shear = host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_shear);
    particles[id].hydro.inverse_reynolds_bulk = host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_bulk);
    particles[id].hydro.knudsen_diffusion_B = host_hydro_scalar(iparticle, ccake::hydro_info::knudsen_diffusion_B);
    particles[id].hydro.knudsen_diffusion_S = host_hydro_scalar(iparticle, ccake::hydro_info::knudsen_diffusion_S);
    particles[id].hydro.knudsen_diffusion_Q = host_hydro_scalar(iparticle, ccake::hydro_info::knudsen_diffusion_Q);
    particles[id].hydro.inverse_reynolds_diffusion_B = host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_diffusion_B);
    particles[id].hydro.inverse_reynolds_diffusion_S = host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_diffusion_S);
    particles[id].hydro.inverse_reynolds_diffusion_Q = host_hydro_scalar(iparticle, ccake::hydro_info::inverse_reynolds_diffusion_Q);

    for (int i=0; i<D; i++){
      particles[id].hydro.v(i) = host_hydro_vector(iparticle, ccake::hydro_info::v,i);
      particles[id].hydro.u(i) = host_hydro_vector(iparticle, ccake::hydro_info::u,i);
      particles[id].hydro.gradP(i) = host_hydro_vector(iparticle, ccake::hydro_info::gradP,i);
      particles[id].hydro.gradE(i) = host_hydro_vector(iparticle, ccake::hydro_info::gradE,i);
      particles[id].hydro.gradBulk(i) = host_hydro_vector(iparticle, ccake::hydro_info::gradBulk,i);
      particles[id].hydro.divshear(i) = host_hydro_vector(iparticle, ccake::hydro_info::divshear,i);
      particles[id].hydro.gradshear(i) = host_hydro_vector(iparticle, ccake::hydro_info::gradshear,i);
      particles[id].hydro.du_dt(i) = host_hydro_vector(iparticle, ccake::hydro_info::du_dt,i);
      particles[id].hydro.M_extensive_bulk(i) = host_hydro_vector(iparticle, ccake::hydro_info::M_extensive_bulk,i);
      particles[id].hydro.M_shv_nabla_u(i) = host_hydro_vector(iparticle, ccake::hydro_info::M_shv_nabla_u,i);
      particles[id].hydro.M_extensive_entropy(i) = host_hydro_vector(iparticle, ccake::hydro_info::M_extensive_entropy,i);
      particles[id].hydro.F_u(i) = host_hydro_vector(iparticle, ccake::hydro_info::F_u,i);
      particles[id].hydro.F_0i_shear(i) = host_hydro_vector(iparticle, ccake::hydro_info::F_0i_shear,i);
      particles[id].hydro.j_ext(i) = host_hydro_vector(iparticle, ccake::hydro_info::j_ext,i);
      particles[id].r(i) = host_position(iparticle, i);
    }
    //charges
    for(int i=0; i<3; ++i){
      particles[id].hydro.F_extensive_N(i) = host_hydro_vector(iparticle, ccake::hydro_info::F_extensive_N,i);
      particles[id].hydro.R_extensive_entropy(i) = host_hydro_vector(iparticle, ccake::hydro_info::R_extensive_entropy,i);
      particles[id].hydro.R_extensive_bulk(i) = host_hydro_vector(iparticle, ccake::hydro_info::R_extensive_bulk,i);
      particles[id].hydro.F_q0_a(i) = host_hydro_vector(iparticle, ccake::hydro_info::F_q0_a,i);
      particles[id].hydro.div_qa(i) = host_hydro_vector(iparticle, ccake::hydro_info::div_qa,i);
      particles[id].hydro.grad_qa(i) = host_hydro_vector(iparticle, ccake::hydro_info::grad_qa,i);
      for(int j=0; j<3; ++j){
        particles[id].hydro.F_extensive_diffusion_ib(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::F_extensive_diffusion_ib, i, j);
        particles[id].hydro.R_extensive_N(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::R_extensive_N,i,j);
        particles[id].hydro.tau_q(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::tau_q,i,j);
        particles[id].hydro.kappa_q(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::kappa_q,i,j);
        particles[id].hydro.delta_qq(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::delta_qq,i,j);
        particles[id].hydro.l_qpi(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::l_qpi,i,j);
        particles[id].hydro.l_qPi(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::l_qPi,i,j);
        particles[id].hydro.tau_qpi(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::tau_qpi,i,j);
        particles[id].hydro.tau_qPi(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::tau_qPi,i,j);
        particles[id].hydro.lambda_qq(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::lambda_qq,i,j);
        particles[id].hydro.lambda_qpi(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::lambda_qpi,i,j);
        particles[id].hydro.lambda_qPi(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::lambda_qPi,i,j);
        particles[id].hydro.phi_4(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::phi_4,i,j);
        particles[id].hydro.phi_5(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::phi_5,i,j);
        particles[id].hydro.d_extensive_q_dt(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::d_extensive_q_dt,i,j);
        particles[id].hydro.extensive_diffusion(i,j) = host_hydro_space_matrix(iparticle, ccake::hydro_info::extensive_diffusion,i,j);
      }
      for(int idir=0; idir<D; idir++){
        particles[id].hydro.M_extensive_N(idir,i) = host_hydro_space_matrix(iparticle, ccake::hydro_info::M_extensive_N,idir,i);
      }
      for(int idir=0; idir<4; idir++){
        particles[id].hydro.diffusion(i,idir) = host_hydro_diffusion(iparticle, ccake::hydro_info::diffusion,i,idir);
      }
    }

    particles[id].thermo.T = host_thermo(iparticle, ccake::thermo_info::T);
    particles[id].thermo.muB = host_thermo(iparticle, ccake::thermo_info::muB);
    particles[id].thermo.muS = host_thermo(iparticle, ccake::thermo_info::muS);
    particles[id].thermo.muQ = host_thermo(iparticle, ccake::thermo_info::muQ);
    particles[id].thermo.e = host_thermo(iparticle, ccake::thermo_info::e);
    particles[id].thermo.s = host_thermo(iparticle, ccake::thermo_info::s);
    particles[id].thermo.rhoB = host_thermo(iparticle, ccake::thermo_info::rhoB);
    particles[id].thermo.rhoS = host_thermo(iparticle, ccake::thermo_info::rhoS);
    particles[id].thermo.rhoQ = host_thermo(iparticle, ccake::thermo_info::rhoQ);
    particles[id].thermo.p = host_thermo(iparticle, ccake::thermo_info::p);
    particles[id].thermo.cs2 = host_thermo(iparticle, ccake::thermo_info::cs2);
    particles[id].thermo.w = host_thermo(iparticle, ccake::thermo_info::w);
    particles[id].thermo.dwds = host_thermo(iparticle, ccake::thermo_info::dwds);
    particles[id].thermo.dwdB = host_thermo(iparticle, ccake::thermo_info::dwdB);
    particles[id].thermo.dwdS = host_thermo(iparticle, ccake::thermo_info::dwdS);
    particles[id].thermo.dwdQ = host_thermo(iparticle, ccake::thermo_info::dwdQ);
    particles[id].thermo.dalpha_Bds = host_thermo(iparticle, ccake::thermo_info::dalpha_Bds);
    particles[id].thermo.dalpha_Sds = host_thermo(iparticle, ccake::thermo_info::dalpha_Sds);
    particles[id].thermo.dalpha_Qds = host_thermo(iparticle, ccake::thermo_info::dalpha_Qds);
    particles[id].thermo.dalpha_BdB = host_thermo(iparticle, ccake::thermo_info::dalpha_BdB);
    particles[id].thermo.dalpha_SdB = host_thermo(iparticle, ccake::thermo_info::dalpha_SdB);
    particles[id].thermo.dalpha_QdB = host_thermo(iparticle, ccake::thermo_info::dalpha_QdB);
    particles[id].thermo.dalpha_BdS = host_thermo(iparticle, ccake::thermo_info::dalpha_BdS);
    particles[id].thermo.dalpha_SdS = host_thermo(iparticle, ccake::thermo_info::dalpha_SdS);
    particles[id].thermo.dalpha_QdS = host_thermo(iparticle, ccake::thermo_info::dalpha_QdS);
    particles[id].thermo.dalpha_BdQ = host_thermo(iparticle, ccake::thermo_info::dalpha_BdQ);
    particles[id].thermo.dalpha_SdQ = host_thermo(iparticle, ccake::thermo_info::dalpha_SdQ);
    particles[id].thermo.dalpha_QdQ = host_thermo(iparticle, ccake::thermo_info::dalpha_QdQ);
    particles[id].thermo.chiBB = host_thermo(iparticle, ccake::thermo_info::chiBB);
    particles[id].thermo.chiBB0 = host_thermo(iparticle, ccake::thermo_info::chiBB0);
    particles[id].thermo.eos_type_is_table = host_thermo(iparticle, ccake::thermo_info::eos_type_is_table);
    for (int i=0; i<4; i++){
    for (int j=0; j<4; j++){
      particles[id].hydro.shv(i,j) = host_hydro_spacetime_matrix(iparticle, ccake::hydro_info::shv, i, j);
      particles[id].hydro.sigma_tensor(i,j) = host_hydro_spacetime_matrix(iparticle, ccake::hydro_info::sigma_tensor, i, j);
    }}
    for (int i=0; i<2; i++){
      for (int j=i; j<3; j++){
        particles[id].hydro.F_extensive_shear(i,j) = host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::F_extensive_shear, i, j);
        particles[id].hydro.F_sigma_tensor(i,j) = host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::F_sigma_tensor, i, j);
        particles[id].hydro.d_extensive_shv_dt(i,j) = host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::d_extensive_shv_dt, i, j);
        particles[id].hydro.extensive_shv(i,j) = host_hydro_shear_aux_vector(iparticle, ccake::hydro_info::extensive_shv, i, j);
        for (int k=0; k<D; k++){
          int linear_index = j * D + k;
          particles[id].hydro.M_sigma_tensor(i,linear_index) = host_hydro_shear_aux_matrix(iparticle, ccake::hydro_info::M_sigma_tensor, i, linear_index);
          particles[id].hydro.M_extensive_shear(i,linear_index) = host_hydro_shear_aux_matrix(iparticle, ccake::hydro_info::M_extensive_shear, i, linear_index);
        }
        for (int k=0; k<3; k++){
          int linear_index = j * 3 + k;
          particles[id].hydro.R_extensive_shear(i,linear_index) = host_hydro_shear_aux_matrix(iparticle, ccake::hydro_info::R_extensive_shear, i, linear_index);
        }
      }
    }
      
    //Copy hydro diffusion aux
    for (int i=0; i<3; i++){
      for (int j=0; j<3; j++){
        for (int k=0; k<3; k++){
          int linear_index = j * 3 + k;
          particles[id].hydro.M_extensive_diffusion_ibj(i,linear_index) = host_hydro_diffusion_aux_matrix(iparticle, ccake::hydro_info::M_extensive_diffusion_ibj, i, linear_index);
        }
        for (int k=0; k<3; k++){
          int linear_index = j * 3 + k;
          particles[id].hydro.R_extensive_diffusion_ibc(i,linear_index) = host_hydro_diffusion_aux_matrix(iparticle, ccake::hydro_info::R_extensive_diffusion_ibc, i, linear_index);
        }
      }
    }

    particles[id].input.s = host_input(iparticle, ccake::densities_info::s);
    particles[id].input.rhoB = host_input(iparticle, ccake::densities_info::rhoB);
    particles[id].input.rhoS = host_input(iparticle, ccake::densities_info::rhoS);
    particles[id].input.rhoQ = host_input(iparticle, ccake::densities_info::rhoQ);

    particles[id].smoothed.s = host_smoothed(iparticle, ccake::densities_info::s);
    particles[id].smoothed.rhoB = host_smoothed(iparticle, ccake::densities_info::rhoB);
    particles[id].smoothed.rhoS = host_smoothed(iparticle, ccake::densities_info::rhoS);
    particles[id].smoothed.rhoQ = host_smoothed(iparticle, ccake::densities_info::rhoQ);

    particles[id].extensive.s = host_extensive(iparticle, ccake::densities_info::s);
    particles[id].extensive.rhoB = host_extensive(iparticle, ccake::densities_info::rhoB);
    particles[id].extensive.rhoS = host_extensive(iparticle, ccake::densities_info::rhoS);
    particles[id].extensive.rhoQ = host_extensive(iparticle, ccake::densities_info::rhoQ);

    particles[id].d_dt_extensive.s = host_d_dt_extensive(iparticle, ccake::densities_info::s);
    particles[id].d_dt_extensive.rhoB = host_d_dt_extensive(iparticle, ccake::densities_info::rhoB);
    particles[id].d_dt_extensive.rhoS = host_d_dt_extensive(iparticle, ccake::densities_info::rhoS);
    particles[id].d_dt_extensive.rhoQ = host_d_dt_extensive(iparticle, ccake::densities_info::rhoQ);

    particles[id].sph_mass.s = host_sph_mass(iparticle, ccake::densities_info::s);
    particles[id].sph_mass.rhoB = host_sph_mass(iparticle, ccake::densities_info::rhoB);
    particles[id].sph_mass.rhoS = host_sph_mass(iparticle, ccake::densities_info::rhoS);
    particles[id].sph_mass.rhoQ = host_sph_mass(iparticle, ccake::densities_info::rhoQ);

    particles[id].efcheck = host_efcheck(iparticle);
    particles[id].contribution_to_total_E = host_contribution_to_total_E(iparticle);
    particles[id].contribution_to_total_dEz = host_contribution_to_total_dEz(iparticle);
    particles[id].contribution_to_total_Ez = host_contribution_to_total_Ez(iparticle);
    particles[id].ID = host_id(iparticle);
    particles[id].btrack = host_btrack(iparticle);
    particles[id].Freeze = host_freeze(iparticle);
  }

}

/// @brief Partial copy device→host for online inverter: only input+thermo fields.
/// Does the full Cabana deep_copy (unavoidable) but only unpacks the fields that
/// locate_phase_diagram_point_sBSQ actually reads: input.{s,rhoB,rhoS,rhoQ} and
/// thermo.{s,rhoB,rhoS,rhoQ,e}.
template<unsigned int D>
void SystemState<D>::copy_thermo_device_to_host(){
  Cabana::deep_copy(particles_h, cabana_particles);
  Kokkos::fence();
  CREATE_VIEW(host_, particles_h);
  for (int iparticle=0; iparticle < n_particles; ++iparticle){
    int id = host_id(iparticle);
    // Input densities (what the inverter inverts from)
    particles[id].input.s    = host_input(iparticle, ccake::densities_info::s);
    particles[id].input.rhoB = host_input(iparticle, ccake::densities_info::rhoB);
    particles[id].input.rhoS = host_input(iparticle, ccake::densities_info::rhoS);
    particles[id].input.rhoQ = host_input(iparticle, ccake::densities_info::rhoQ);
    // Current thermo state (used as seed for rootfinder)
    particles[id].thermo.s    = host_thermo(iparticle, ccake::thermo_info::s);
    particles[id].thermo.rhoB = host_thermo(iparticle, ccake::thermo_info::rhoB);
    particles[id].thermo.rhoS = host_thermo(iparticle, ccake::thermo_info::rhoS);
    particles[id].thermo.rhoQ = host_thermo(iparticle, ccake::thermo_info::rhoQ);
    particles[id].thermo.e    = host_thermo(iparticle, ccake::thermo_info::e);
    particles[id].thermo.T    = host_thermo(iparticle, ccake::thermo_info::T);
    particles[id].thermo.muB  = host_thermo(iparticle, ccake::thermo_info::muB);
    particles[id].thermo.muS  = host_thermo(iparticle, ccake::thermo_info::muS);
    particles[id].thermo.muQ  = host_thermo(iparticle, ccake::thermo_info::muQ);
  }
}

/// @brief Partial copy host→device for online inverter: only thermo output fields.
/// Repacks only the thermo fields written by locate_phase_diagram_point_sBSQ,
/// then does the full Cabana deep_copy back to device.
template<unsigned int D>
void SystemState<D>::copy_thermo_host_to_device(){
  CREATE_VIEW(host_, particles_h);
  for (int iparticle=0; iparticle < n_particles; ++iparticle){
    int id = host_id(iparticle);
    host_thermo(iparticle, ccake::thermo_info::T)    = particles[id].thermo.T;
    host_thermo(iparticle, ccake::thermo_info::muB)  = particles[id].thermo.muB;
    host_thermo(iparticle, ccake::thermo_info::muS)  = particles[id].thermo.muS;
    host_thermo(iparticle, ccake::thermo_info::muQ)  = particles[id].thermo.muQ;
    host_thermo(iparticle, ccake::thermo_info::e)    = particles[id].thermo.e;
    host_thermo(iparticle, ccake::thermo_info::s)    = particles[id].thermo.s;
    host_thermo(iparticle, ccake::thermo_info::rhoB) = particles[id].thermo.rhoB;
    host_thermo(iparticle, ccake::thermo_info::rhoS) = particles[id].thermo.rhoS;
    host_thermo(iparticle, ccake::thermo_info::rhoQ) = particles[id].thermo.rhoQ;
    host_thermo(iparticle, ccake::thermo_info::p)    = particles[id].thermo.p;
    host_thermo(iparticle, ccake::thermo_info::cs2)  = particles[id].thermo.cs2;
    host_thermo(iparticle, ccake::thermo_info::w)    = particles[id].thermo.w;
    host_thermo(iparticle, ccake::thermo_info::dwds) = particles[id].thermo.dwds;
    host_thermo(iparticle, ccake::thermo_info::dwdB) = particles[id].thermo.dwdB;
    host_thermo(iparticle, ccake::thermo_info::dwdS) = particles[id].thermo.dwdS;
    host_thermo(iparticle, ccake::thermo_info::dwdQ) = particles[id].thermo.dwdQ;
    host_thermo(iparticle, ccake::thermo_info::dalpha_Bds)  = particles[id].thermo.dalpha_Bds;
    host_thermo(iparticle, ccake::thermo_info::dalpha_Sds)  = particles[id].thermo.dalpha_Sds;
    host_thermo(iparticle, ccake::thermo_info::dalpha_Qds)  = particles[id].thermo.dalpha_Qds;
    host_thermo(iparticle, ccake::thermo_info::dalpha_BdB)  = particles[id].thermo.dalpha_BdB;
    host_thermo(iparticle, ccake::thermo_info::dalpha_SdB)  = particles[id].thermo.dalpha_SdB;
    host_thermo(iparticle, ccake::thermo_info::dalpha_QdB)  = particles[id].thermo.dalpha_QdB;
    host_thermo(iparticle, ccake::thermo_info::dalpha_BdS)  = particles[id].thermo.dalpha_BdS;
    host_thermo(iparticle, ccake::thermo_info::dalpha_SdS)  = particles[id].thermo.dalpha_SdS;
    host_thermo(iparticle, ccake::thermo_info::dalpha_QdS)  = particles[id].thermo.dalpha_QdS;
    host_thermo(iparticle, ccake::thermo_info::dalpha_BdQ)  = particles[id].thermo.dalpha_BdQ;
    host_thermo(iparticle, ccake::thermo_info::dalpha_SdQ)  = particles[id].thermo.dalpha_SdQ;
    host_thermo(iparticle, ccake::thermo_info::dalpha_QdQ)  = particles[id].thermo.dalpha_QdQ;
    host_thermo(iparticle, ccake::thermo_info::chiBB)       = particles[id].thermo.chiBB;
    host_thermo(iparticle, ccake::thermo_info::chiBB0)      = particles[id].thermo.chiBB0;
    host_thermo(iparticle, ccake::thermo_info::eos_type_is_table) = particles[id].thermo.eos_type_is_table;
  }
  Cabana::deep_copy(cabana_particles, particles_h);
  Kokkos::fence();
}

/// @brief Reset the neighbour list
/// @details This function should be called after the particles have been moved,
/// since neighbour list is based on the position of the particles. Computation
/// of nearest neighbor is done using an auxiliary grid to help find the
/// neighbours. The grid is defined as twice as the initial domain size. If the
/// particles are moved outside this domain, the grid should be updated or
/// a segmentation fault may occur.
///
/// Beware that finding nearest neighbor is an expensive operation and should be
/// be minimized. This makes it also a good candidate for optimization.
/// @todo We need to implement a way to update the grid when the particles are
/// moved outside the initial domain. Notice that the current setup incurs in
/// many empty cells which could cause a performance hit.
/// @todo To get the number of nearest neighbors, we need to use UVM memory.
/// This means an implicit copy from device memory to host memory is happening.
/// I don't know how bad this is affecting performance and should be further
/// investigated. Ideally, I would be happier if we could just get completelly
/// rid of UVM memory, since implicit copies could be introduced in other parts
/// of the code without us noticing.
/// @brief Largest per-particle smoothing length h over all particles.
/// @details Used to size the single-cutoff Verlet grid in adaptive-h mode. This is a
/// parallel max-reduction: conceptually `hmax = max_i h_i`, but spread across threads.
/// Each thread keeps its own running maximum `local_max` (the by-reference accumulator);
/// Kokkos::Max merges the per-thread maxima into `hmax`. Returns 0 if there are no
/// particles / no positive h (caller falls back to hT).
/// @tparam D The dimensionality of the simulation
template<unsigned int D>
double SystemState<D>::max_smoothing_length(){
  CREATE_VIEW(device_, cabana_particles);
  double hmax = 0.0;
  // factorized D=3 has two per-particle lengths (h transverse, h_eta longitudinal); the
  // single-cutoff Verlet grid must cover the larger of the two.
  const bool factorized = (D == 3) && settingsPtr->factorized_kernel;
  Kokkos::parallel_reduce("max_smoothing_length", n_particles,
    KOKKOS_LAMBDA(const int i, double& local_max){
      double h_i = device_hydro_scalar(i, ccake::hydro_info::h);
      if (factorized) {
        double he = device_hydro_scalar(i, ccake::hydro_info::h_eta);
        if (he > h_i) h_i = he;
      }
      if (h_i > local_max) local_max = h_i;
    },
    Kokkos::Max<double>(hmax));
  Kokkos::fence();
  return hmax;
}

/// @tparam D The dimensionality of the simulation
template<unsigned int D>
void SystemState<D>::reset_neighbour_list(){
  //Outfile for cabana particle neighbors
  /*ofstream outfile;
  outfile.open("neighbors.dat")*/

  double min_pos[3], max_pos[3];
  CREATE_VIEW(device_, cabana_particles);
  double h = settingsPtr->hT;
  // kernel support radius (units of h): 2 for cubic/Wendland, 3 for the quintic spline.
  const KernelType kt = static_cast<KernelType>(settingsPtr->kernel_id);
  // adaptive-h (verlet backend): the Verlet list supports a single cutoff, so we
  // size it by the largest per-particle smoothing length. Every particle's 2*h_i
  // kernel support is then covered; pairs beyond an individual 2*h_i simply
  // contribute W=0 to that particle's sums. In constant mode all h_i==hT so this
  // reduces to the original 2*hT cutoff.
  if ( settingsPtr->smoothing_length_mode != "constant" ) {
    double hmax = max_smoothing_length();
    if (hmax > 0.0) h = hmax;
  }
  switch (D)
  {
    case 1:
      min_pos[0] = settingsPtr->etamin;
      min_pos[1] = settingsPtr->xmin;
      min_pos[2] = settingsPtr->ymin;
      break;
    case 2:
      min_pos[0] = settingsPtr->xmin;
      min_pos[1] = settingsPtr->ymin;
      min_pos[2] = settingsPtr->etamin;
      break;
    case 3:
      min_pos[0] = settingsPtr->xmin;
      min_pos[1] = settingsPtr->ymin;
      min_pos[2] = settingsPtr->etamin;
      break;
    default:
      std::cerr << "Error: Dimension not supported" << std::endl;
      exit(1);
  }


  for(int idir=0; idir<3; ++idir)
    min_pos[idir] *= 4.; //Grid must be 100% extensiveger ///TODO: Allow this to be an optional input parameter
  if (settingsPtr->coordinate_system == "cartesian"){
    //extend the grid 
    for(int idir=0; idir<3; ++idir)
      min_pos[idir] *= 3.;
  }
  //Cabana needs a 3D grid. We set the remaining dimensions to be a single cell
  // The factorized kernel (3+1D), W = W_2D(r_perp; h_T) W_1D(|d eta|; h_eta), is
  // nonzero on the cylinder r_perp < s h_T, |d eta| < s h_eta (s = kernel support:
  // 2 for cubic/Wendland, 3 for quintic). With constant h the Verlet list is built on
  // the sphere that contains the cylinder and then reduced to the cylinder (below).
  // With adaptive h the cutoff is s * max h_i, as on variable-h-sph.
  const bool factorized = (D == 3) && settingsPtr->factorized_kernel;
  const bool constant_h = ( settingsPtr->smoothing_length_mode == "constant" );
  const double h_eta = settingsPtr->hEta;
  const double support = SPHkernel<D>::support(kt);
  double neighborhood_radius = (factorized && constant_h) ? support*std::sqrt(h*h + h_eta*h_eta)
                                                          : support*h;
  for(int idir=D; idir<3; ++idir) min_pos[idir] = -0.5*neighborhood_radius; // 1 cell in the unused dims (==-h for cubic)
  for(int idir=0; idir<3; ++idir)
    max_pos[idir] = -min_pos[idir];

  // Cabana's VerletList background grid can silently drop neighbours when the
  // particle lattice aligns with cell boundaries (very visible with adaptive h,
  // where the cutoff varies each step and a regular IC lattice makes whole rows
  // land on cell edges). Make the grid robust: round each extent up to an integer
  // number of cells and pad by one cell on every side, and nudge the origin off
  // the lattice by an irrational fraction of a cell so particles never sit exactly
  // on a boundary. Harmless in constant mode (still a superset grid).
  if ( settingsPtr->smoothing_length_mode != "constant" ) {
    const double off = 0.123456789 * neighborhood_radius; // off-lattice origin shift
    for(int idir=0; idir<3; ++idir) {
      double span = max_pos[idir] - min_pos[idir];
      long ncell = static_cast<long>(std::ceil(span / neighborhood_radius)) + 2; // +1 cell each side
      double mid = 0.5*(max_pos[idir] + min_pos[idir]);
      double half = 0.5*ncell*neighborhood_radius;
      min_pos[idir] = mid - half - off;
      max_pos[idir] = mid + half - off;
    }
  }

  //Enabling change the order of the particles in the AoSoA. This may be a problem.
  //Cabana::permute( cell_list, cabana_particles );
  double cell_ratio = 1.; //neighbour to cell_space ratio
  if ( settingsPtr->neighbor_backend == "per_particle" ) {
    // Per-particle radius neighbour search (Cabana >= 0.8.0): each particle i searches
    // its own 2*h_i instead of the global 2*max(h). The background radius (= 2*max h =
    // neighborhood_radius) sizes the grid so the stencil covers every particle's radius;
    // the per-particle radii then give a tight, exact neighbour set, which is much more
    // efficient than the verlet superset for strongly-variable spacing. Returns the same
    // ListType, so the smoothing loops are unchanged.
    //
    Kokkos::View<double*, MemorySpace> radii(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "nbr_radii"), n_particles);
    const bool factorized_nbr = (D == 3) && settingsPtr->factorized_kernel;
    Kokkos::parallel_for("fill_nbr_radii", Kokkos::RangePolicy<>(0, n_particles),
      KOKKOS_LAMBDA(const int i){
        double hi = device_hydro_scalar(i, ccake::hydro_info::h);
        if (factorized_nbr) { // search radius must also cover the longitudinal support 2*h_eta
          double he = device_hydro_scalar(i, ccake::hydro_info::h_eta);
          if (he > hi) hi = he;
        }
        radii(i) = SPHkernel<D>::support(kt)*hi;
      });
    Kokkos::fence();
    // the per-particle-radius constructor needs the grid bounds as a Kokkos::Array
    Kokkos::Array<double,3> gmin{ min_pos[0], min_pos[1], min_pos[2] };
    Kokkos::Array<double,3> gmax{ max_pos[0], max_pos[1], max_pos[2] };
    if (std::getenv("VARH_DBG")) {
      double rmin=1e30, rmax=-1e30; bool bad=false;
      Kokkos::parallel_reduce("dbg_rmin", n_particles, KOKKOS_LAMBDA(const int i,double&m){ if(radii(i)<m)m=radii(i);}, Kokkos::Min<double>(rmin));
      Kokkos::parallel_reduce("dbg_rmax", n_particles, KOKKOS_LAMBDA(const int i,double&m){ if(radii(i)>m)m=radii(i);}, Kokkos::Max<double>(rmax));
      Kokkos::fence();
      static int call=0; ++call;
      long ncx = std::lround((max_pos[0]-min_pos[0])/neighborhood_radius);
      std::cerr<<"[pp] call="<<call<<" n_particles="<<n_particles<<" size="<<device_position.size()
               <<" bg="<<neighborhood_radius<<" radii=["<<rmin<<","<<rmax<<"]"
               <<" grid_x=["<<min_pos[0]<<","<<max_pos[0]<<"] ncells_x~"<<ncx<<std::endl;
      if (rmin<=0 || rmax>1e3 || rmax!=rmax) std::cerr<<"  !! suspicious radii\n";
    }
    neighbour_list = ListType ( device_position, 0, device_position.size(),
                                neighborhood_radius /*background*/, radii,
                                cell_ratio, gmin, gmax );
  } else {
    neighbour_list = ListType ( device_position, 0, device_position.size(),
                                neighborhood_radius, cell_ratio, min_pos, max_pos );
  }
  Kokkos::fence();

  // Factorized kernel with constant h: keep exactly the pairs inside the cylinder, so
  // that every SPH sum and the neighbour count (btrack) see the pairs the kernel reaches.
  // Each particle's neighbours are compacted in place within its CSR segment
  // (order kept); Cabana reads neighbours(offset + n) for n < count only.
  if (factorized && constant_h)
  {
    auto counts    = neighbour_list._data.counts;
    auto offsets   = neighbour_list._data.offsets;
    auto neighbors = neighbour_list._data.neighbors;
    const double reach_T = support*h, reach_eta = support*h_eta;
    Kokkos::parallel_for("factorized_cylinder", Kokkos::RangePolicy<ExecutionSpace>(0, counts.extent(0)),
      KOKKOS_LAMBDA(const int i){
        const auto start = offsets(i);
        int kept = 0;
        for (int n = 0; n < counts(i); ++n)
        {
          const int j = neighbors(start + n);
          const double dx = device_position(i,0) - device_position(j,0);
          const double dy = device_position(i,1) - device_position(j,1);
          const double de = device_position(i,2) - device_position(j,2);
          if (dx*dx + dy*dy < reach_T*reach_T && Kokkos::fabs(de) < reach_eta)
            neighbors(start + kept++) = j;
        }
        counts(i) = kept;
      });
    Kokkos::fence();
  }
  // Canonicalize the neighbour-row ORDER (adaptive modes only; determinism requirement).
  // With per-particle radii the patched Cabana fill adds cross-neighbours: particle i's
  // pass calls addNeighbor(j,i) when j lies inside r_i but i lies outside r_j, so row j
  // interleaves j's own serial appends with cross-adds arriving from other threads, each
  // slot assigned by atomic_fetch_add. The row's ORDER is therefore thread-scheduling
  // dependent (its membership is not). Downstream the smoothing kernels walk rows serially
  // and FP addition is not associative, so an unsorted row makes every SPH sum
  // run-to-run nondeterministic at >1 thread. Measured: two 16-thread reps produced
  // different neighbour-list fingerprints on the very first build and diverged to the
  // point that 1 rep in 4 blew up before freeze-out; 1-thread reps were bit-identical.
  // Sorting each CSR row ascending makes the list canonical whatever the fill order.
  // Skipped in constant mode to preserve bit-identity with the legacy code path (fixed
  // radius => no cross-adds => stock fill order, which is already deterministic).
  if ( !constant_h )
    sort_neighbor_rows(neighbour_list, n_particles);
#ifdef __linux__
  malloc_trim(0);   // return freed Kokkos/Cabana pages to OS after neighbour list rebuild
#endif


  //Update the number of neighbours
  ///TODO: Requires UVM, which is not good for performance
  /// Maybe this paralle for fix it?
  ///Need a way to call Cabana::NeighborList::numNeighbor directly from GPU
  ///without seg fault
  Kokkos::parallel_for("UpdateNeighbors", Kokkos::RangePolicy<>(0, n_particles), KOKKOS_LAMBDA(int i) {
    device_btrack(i) = (device_btrack(i) == -1) ? -1
                      : Cabana::NeighborList<ListType>::numNeighbor(neighbour_list, i);
  });

  // VARH_HASH diagnostic: order-sensitive fingerprint of the neighbour list.
  // Used to answer "is the neighbour list itself reproducible across runs?" -- run twice at the
  // same thread count and diff the printed streams. The per-particle term mixes in both the slot
  // index n and the neighbour id, so a permuted row changes the hash; the outer combine is
  // unsigned addition, which is associative and commutative mod 2^64, so the *reduction* order
  // cannot itself perturb the result. Any difference is therefore real.
  if ( std::getenv("VARH_HASH") )
  {
    unsigned long long nbr_hash = 0;
    auto nlist = neighbour_list;
    Kokkos::parallel_reduce("varh_nbr_hash", Kokkos::RangePolicy<>(0, n_particles),
      KOKKOS_LAMBDA(const int i, unsigned long long& acc){
        const int nn = Cabana::NeighborList<ListType>::numNeighbor(nlist, i);
        unsigned long long h = 1469598103934665603ULL ^ (unsigned long long)(i+1);
        for (int n = 0; n < nn; ++n) {
          unsigned long long v =
            (unsigned long long)(Cabana::NeighborList<ListType>::getNeighbor(nlist, i, n) + 1)
            * 1099511628211ULL + (unsigned long long)(n + 1);
          h ^= v; h *= 1099511628211ULL; h ^= (h >> 29);
        }
        acc += h;
      }, Kokkos::Sum<unsigned long long>(nbr_hash));
    Kokkos::fence();
    std::cerr << "[hash] t=" << t << " nbr=" << nbr_hash << std::endl;
  }

  #ifdef DEBUG_SLOW
  print_neighbors(0);
  #endif
}

/// @brief Entry point for computing neighbor list. Name kept for compatibility.
/// @details This function is a wrapper for the actual computation of the
/// neighbour list. It is called by the main loop and should be called after the
/// particles have been moved.
/// @see reset_neighbour_list
template<unsigned int D>
void SystemState<D>::initialize_linklist()
{
  formatted_output::report("Initializing linklist");

  reset_neighbour_list();
  return;
}

/// @brief Computes total entropy
/// @tparam D The dimensionality of the simulation
/// @param first_iteration true if it is the first iteration
template<unsigned int D>
void SystemState<D>::conservation_entropy(bool first_iteration)
{

  CREATE_VIEW(device_, cabana_particles);
  S = 0.0;
  auto get_total_entropy = KOKKOS_LAMBDA(const int i, double &local_S)
  {
    local_S += device_extensive(i, ccake::densities_info::s)*device_sph_mass(i, ccake::densities_info::s);
  };
  Kokkos::parallel_reduce("loop_conservation_entropy",n_particles, get_total_entropy, S);
  if (first_iteration) S0 = S;
}

/// @brief Computes total Baryon, Strangeness and Electric charge
/// @tparam D The dimensionality of the simulation
/// @param first_iteration true if it is the first iteration
template<unsigned int D>
void SystemState<D>::conservation_BSQ(bool first_iteration)
{
  // reset
  Btotal = 0.0;
  Stotal = 0.0;
  Qtotal = 0.0;
  bool using_diffusion = settingsPtr->using_diffusion;
  CREATE_VIEW(device_, cabana_particles);
  auto get_total_B = KOKKOS_LAMBDA(const int &i, double &Btotal)
  {
    double gamma = device_hydro_scalar(i, ccake::hydro_info::gamma);
    double sigma = device_hydro_scalar(i, ccake::hydro_info::sigma);
    double qb0 = device_hydro_diffusion(i, ccake::hydro_info::diffusion, 0, 0);
    double rhob = device_thermo(i, ccake::thermo_info::rhoB);
    double extensive_qb0 = qb0 * device_sph_mass(i, ccake::densities_info::rhoB)/ sigma / gamma;
    double extensive_qb02 = 0.0;
    milne::Vector<double, 3> fixed_size_u_cov;
    milne::Vector<double, 3> fixed_size_u;
    milne::Vector<double, D> u;
    for(int idir=0; idir<D; ++idir)
    {
      u(idir) = device_hydro_vector(i, ccake::hydro_info::u, idir);
      fixed_size_u(idir) = device_hydro_vector(i, ccake::hydro_info::u, idir);
    }
    for(int idir=D; idir<3; ++idir){
      fixed_size_u(idir) = 0.0;
    }
    if (D==1) {
      fixed_size_u(2) = u(0);
      fixed_size_u(0) = 0.0;
    }
    fixed_size_u_cov = fixed_size_u;
    fixed_size_u_cov.make_covariant(t*t);


    for(int idir=0; idir<3; ++idir)
    {
      extensive_qb02 += device_hydro_space_matrix(i, ccake::hydro_info::extensive_diffusion, idir, 0) * fixed_size_u_cov(idir)/gamma;
    }

    Btotal += device_extensive(i, ccake::densities_info::rhoB)*device_sph_mass(i, ccake::densities_info::rhoB) + extensive_qb0*device_sph_mass(i, ccake::densities_info::rhoB)/gamma;
  };
  auto get_total_S = KOKKOS_LAMBDA(const int &i, double &Stotal)
  {
    double gamma = device_hydro_scalar(i, ccake::hydro_info::gamma);
    double sigma = device_hydro_scalar(i, ccake::hydro_info::sigma);
    double qs0 = device_hydro_diffusion(i, ccake::hydro_info::diffusion, 1, 0);
    double extensive_qs0 =  qs0 * device_sph_mass(i, ccake::densities_info::s)/ sigma / gamma;
    Stotal += device_extensive(i, ccake::densities_info::rhoS)*device_sph_mass(i, ccake::densities_info::rhoS)
              + (extensive_qs0);
  };
  auto get_total_Q = KOKKOS_LAMBDA(const int &i, double &Qtotal)
  {
    double gamma = device_hydro_scalar(i, ccake::hydro_info::gamma);
    double sigma = device_hydro_scalar(i, ccake::hydro_info::sigma);
    double qQ0 = device_hydro_diffusion(i, ccake::hydro_info::diffusion, 2, 0);
    double extensive_qQ0 =  qQ0 * device_sph_mass(i, ccake::densities_info::s)/ sigma /gamma;
    Qtotal +=device_extensive(i, ccake::densities_info::rhoQ)*device_sph_mass(i, ccake::densities_info::rhoQ)
              + (extensive_qQ0);
  };
  Kokkos::parallel_reduce("loop_conservation_B",n_particles, get_total_B, Kokkos::Sum<double>(Btotal));
  Kokkos::parallel_reduce("loop_conservation_S",n_particles, get_total_S, Kokkos::Sum<double>(Stotal));
  Kokkos::parallel_reduce("loop_conservation_Q",n_particles, get_total_Q, Kokkos::Sum<double>(Qtotal));

  // save initial totals
  if (first_iteration)
  {
    Btotal0 = Btotal;
    Stotal0 = Stotal;
    Qtotal0 = Qtotal;
  }
  return;
}


///////////////////////////////////////
//TODO: Parallelize with Kokkos::parallel_reduce


template<unsigned int D>
void SystemState<D>::conservation_energy(bool first_iteration, double t)
{
  ///////////////////////////////////////////////
  // don't bother checking energy conservation on
  // intermediate RK steps
  // calculate total energy (T^{00})

  CREATE_VIEW(device_, cabana_particles);
  E = 0.0;
  auto get_total_energy = KOKKOS_LAMBDA(const int i, double &local_E)
  {
    double w = device_thermo(i, ccake::thermo_info::w);
    double dE = device_contribution_to_total_E(i);
    double p = device_thermo(i, ccake::thermo_info::p);  
    double sph_mass = device_sph_mass(i, ccake::densities_info::s);
    double sigma_lab = device_hydro_scalar(i, ccake::hydro_info::sigma_lab);
    double bulk = device_hydro_scalar(i, ccake::hydro_info::bulk);
    double shv00 = device_hydro_spacetime_matrix(i, ccake::hydro_info::shv, 0,0);
    double gamma = device_hydro_scalar(i, ccake::hydro_info::gamma);
    double sigma = device_hydro_scalar(i, ccake::hydro_info::sigma);
    double g2 = gamma*gamma;

    double C = w + bulk;

    double sqrt_minusg = 1.0;
    if (settingsPtr->coordinate_system =="hyperbolic")
      sqrt_minusg = t;
    
    local_E += (C * g2 - p - bulk + shv00)* sph_mass * sqrt_minusg / sigma_lab;
  };
  Kokkos::parallel_reduce("loop_conservation_energy",n_particles, get_total_energy, E);
  Kokkos::fence();
  
  if (first_iteration) E0 = E;

  //calculate Ez
  Ez = 0.0;
  auto get_total_Ez = KOKKOS_LAMBDA(const int i, double &local_Ez)
  {
    local_Ez += device_contribution_to_total_Ez(i);
  };
  Kokkos::parallel_reduce("loop_conservation_Ez",n_particles, get_total_Ez, Ez);
  Kokkos::fence();
  std::cout << "Ez: " << Ez << std::endl;
  Etot  = E+Ez;
  std::cout << "Etot: " << Etot << std::endl;
  std::cout << "E: " << E << std::endl;
  std::cout << "E0: " << E0 << std::endl;
  Eloss = ((E0-Etot)/E0)*100;
}

///////////////////////////////////////
template<unsigned int D>
void SystemState<D>::compute_eccentricities()
{
  timesteps.push_back(t);  
  eta_slices = {-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0};
  // Initialize per-slice storage on first call
  if (e_2_P_history_by_slice.empty()) {
    size_t n_slices = eta_slices.size();
    e_2_P_history_by_slice.resize(n_slices);
    count_P_history_by_slice.resize(n_slices);
    e_2_X_history_by_slice.resize(n_slices);
    count_X_history_by_slice.resize(n_slices);
  }

  for (size_t i = 0; i < eta_slices.size(); ++i) {
    double eta_center = eta_slices[i];
    compute_e_2_P(eta_center, i);
    compute_e_2_X(eta_center, i);
  }
}

template<unsigned int D>
void SystemState<D>::compute_e_2_P(double slice, int i)
{

  CREATE_VIEW(device_, cabana_particles);

  Kokkos::View<double, DeviceType> c_sum("e2P_c");
  Kokkos::View<double, DeviceType> s_sum("e2P_s");
  Kokkos::View<double, DeviceType> denominator("e2P_den");
  Kokkos::View<int, DeviceType> count("e2P_count");

  Kokkos::parallel_for("compute_e2P", Kokkos::RangePolicy<ExecutionSpace>(0, cabana_particles.size()),
   KOKKOS_LAMBDA(const int part) {
    double eta = device_position(part, 2);
    // double T = device_thermo(part, thermo_info::T);
    if (abs(eta - slice) <= 1.0) { // && T > settingsPtr->Freeze_Out_Temperature) {
      double p     = device_thermo(part, thermo_info::p);
      double bulk  = device_hydro_scalar(part, hydro_info::bulk);
      double e     = device_thermo(part, thermo_info::e);
      double p_Pi  = p + bulk;
      double e_P_Pi = e + p_Pi;

      milne::Vector<double, D> u;
      for (int idir = 0; idir < D; ++idir)
        u(idir) = device_hydro_vector(part, hydro_info::u, idir);

      milne::Matrix<double, D+1, D+1> shv;
      for (int idir = 0; idir < D+1; ++idir)
        for (int jdir = 0; jdir < D+1; ++jdir)
          shv(idir, jdir) = device_hydro_spacetime_matrix(part, hydro_info::shv, idir, jdir);

      double Txx = e_P_Pi * u(0) * u(0) + p_Pi + shv(1,1);
      double Txy = e_P_Pi * u(0) * u(1) + shv(1,2);
      double Tyy = e_P_Pi * u(1) * u(1) + p_Pi + shv(2,2);

      Kokkos::atomic_add(&c_sum(), Txx - Tyy);
      Kokkos::atomic_add(&s_sum(), 2.0 * Txy);
      Kokkos::atomic_add(&denominator(), Txx + Tyy);
      Kokkos::atomic_add(&count(), 1);
    }
  });

  auto c_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c_sum);
  auto s_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s_sum);
  auto d_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), denominator);
  auto count_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), count);

  double e_2_P = std::sqrt(c_host() * c_host() + s_host() * s_host()) / std::abs(d_host());

  e_2_P_history_by_slice[i].push_back(e_2_P);
  count_P_history_by_slice[i].push_back(count_host());
  // return std::make_pair(e_2_P, count);
}


template<unsigned int D>
void SystemState<D>::compute_e_2_X(double slice, int i)
{

  CREATE_VIEW(device_, cabana_particles);

  Kokkos::View<double, DeviceType> c_sum("e2X_c");
  Kokkos::View<double, DeviceType> s_sum("e2X_s");
  Kokkos::View<double, DeviceType> norm_sum("e2X_norm");
  Kokkos::View<int, DeviceType> count("e2X_count");

  Kokkos::parallel_for("compute_e2X", Kokkos::RangePolicy<ExecutionSpace>(0, cabana_particles.size()),
   KOKKOS_LAMBDA(const int p) {
    double eta = device_position(p, 2);
    // double T = device_thermo(p, thermo_info::T);
    if (abs(eta - slice) <= 1.0) { // && T > settingsPtr->Freeze_Out_Temperature) {
      double x = device_position(p, 0);
      double y = device_position(p, 1);
      double e = device_thermo(p, thermo_info::e);
      double gamma = device_hydro_scalar(p, hydro_info::gamma);
      double weight = gamma * e;

      Kokkos::atomic_add(&c_sum(), weight * (x * x - y * y));
      Kokkos::atomic_add(&s_sum(), weight * (2.0 * x * y));
      Kokkos::atomic_add(&norm_sum(), weight * (x * x + y * y));
      Kokkos::atomic_add(&count(), 1);
    }
  });

  auto c_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c_sum);
  auto s_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s_sum);
  auto norm_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), norm_sum);
  auto count_host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), count);

  double e_2_X = std::sqrt(c_host() * c_host() + s_host() * s_host()) / std::abs(norm_host());
  
  e_2_X_history_by_slice[i].push_back(e_2_X);
  count_X_history_by_slice[i].push_back(count_host());
  // return std::make_pair(e_2_X, count);
}

// Explicit instantiations. They stay after every member definition above: an explicit
// instantiation only instantiates the members that are already defined (GCC defers
// it to the end of the file, Clang does not).
namespace ccake {
template class SystemState<1>;
template class SystemState<2>;
template class SystemState<3>;
}
