#ifndef INPUT_CPP
#define INPUT_CPP

#include <initializer_list>

#include "input.h"

namespace cc = ccake;
namespace consts = constants;
//using namespace ccake;

namespace {
/// @brief True if the configuration holds a value at this key path.
/// @details Indexing below a block that is not in the file throws, so each
/// level is checked before going down. Lookups are const: nothing is added.
bool has_key(const YAML::Node& root, std::initializer_list<const char*> path)
{
  YAML::Node current = root;
  for (const char* key : path)
  {
    if (!current.IsMap()) return false;
    const YAML::Node next = static_cast<const YAML::Node&>(current)[key];
    if (!next) return false;
    current.reset(next);
  }
  return true;
}

/// @brief Stops the run if a setting has a value that no part of CCAKE acts on.
/// @details Without this, a misspelt mode left the run going with whatever the
/// code does when no branch matches (for the transport coefficients, an
/// unset mode number).
void require_known(const char* key, const std::string& value,
                   std::initializer_list<const char*> known)
{
  for (const char* k : known)
    if (value == k) return;
  std::cerr << "ERROR: " << key << " '" << value << "' is not known; use one of:";
  for (const char* k : known) std::cerr << " '" << k << "'";
  std::cerr << " (the names are case-sensitive)." << std::endl;
  abort();
}
}

/// @brief Constructor of the Input class. Parses the input file and sets the
/// values of the settings object.
/// @details This constructor initializes the Input object by creating a
/// shared pointer to a Settings object, checking the command line arguments
/// for validity, loading the settings file, and reporting the input parameters
/// file path and the results directory.
/// @param[in] argc Number of command line arguments
/// @param[in] argv Array of command line arguments
cc::Input::Input( int argc, char** argv)
{
  settingsPtr = std::make_shared<Settings>();
  check_args( argc, argv ); //Will abort execution if arguments are invalid
  load_settings_file();

  formatted_output::report( "Input parameters file: "
                            + settings_file_path.string() );
  formatted_output::report( "All results will be stored in: "
                            + results_directory.string() );
}

/// @brief Checks the command line arguments passed to the program.
/// @details Check if input arguments are valid. If not, print usage and abort.
/// This creates the output directory if it does not exist.
/// @param[in] argc Number of command line arguments
/// @param[in] argv Array of command line arguments
void cc::Input::check_args( int argc, char** argv )
{
  //Check if right number of arguments were fed in. If not, print usage
  ///and abort execution.
  if ( argc != 3 )
  {
    formatted_output::report("Error: Wrong number of arguments!");
    std::cerr << "Usage: " << argv[0] << " <path_to_settings_file> <path_to_results_directory>" << endl;
    std::cerr << "       Please cite all our papers." << std::endl;
    exit(EXIT_FAILURE);
  }

  //Check if settings file exists. If not, print error message and abort execution.
  settings_file_path = argv[1];
  if ( !fs::exists(settings_file_path) )
  {
      std::cout << "Error: " << settings_file_path << " does not exist!" << endl;
      Kokkos::finalize();
      exit(EXIT_FAILURE);
  }

  results_directory = argv[2];
  if ( !fs::exists(results_directory) )
  {
    fs::create_directory(results_directory);
  }
  settingsPtr->results_directory = results_directory;

}


/// @brief Parses the settings file. You need to have checked the input
/// arguments first.
/// @details It reads in the input parameter settings from a YAML file specified
/// by `settings_file_path`. It uses the YAML-CPP library to parse the file and
/// decode the settings. If the settings file cannot be decoded, an error 
/// message is reported and the program exits with failure.
/// @param[in] path_to_settings_file Path to the settings file.
void cc::Input::load_settings_file()
{
  formatted_output::report("Reading in input parameter settings");
  YAML::Node input_file = YAML::LoadFile(settings_file_path.string());
  if ( !decode_settings(input_file) )
  {
    formatted_output::report("Error: Could not decode settings file!");
    exit(EXIT_FAILURE);
  }
  return;
}

/// @brief Decodes the settings file.
/// @details Decodes the settings from a YAML node and updates the corresponding
//// variables in the `settingsPtr` object.
/// @param[in] node YAML root node containing the settings file.
/// @return True if successful, false otherwise.
/// TODO: Maybe its possible to coalesce this into a loop?
bool cc::Input::decode_settings(const YAML::Node& node){

    //--------------------------------------------------------------------------
    //Initial conditions node
    try{
      settingsPtr->IC_type = node["initial_conditions"]["type"].as<std::string>();
    } catch (...){
      formatted_output::detail("ERROR: Could not read initial conditions type!");
      formatted_output::detail("This is a mandatory parameter. Aborting execution.");
      return false;
    }
    // The types BSQHydro::read_in_initial_conditions reads.
    require_known("initial_conditions.type", settingsPtr->IC_type, {"ccake", "ICCING", "freezein"});

    try{
      settingsPtr->IC_file = fs::path(node["initial_conditions"]["file"].as<std::string>());
    } catch (...) {
      formatted_output::detail("ERROR: Could not read initial conditions file!");
      formatted_output::detail("This is a mandatory parameter. Aborting execution.");
      return false;
    }

    try {
      settingsPtr->t0 = node["initial_conditions"]["t0"].as<double>();
    }
    catch (...){
      formatted_output::detail("ERROR: Could not read initial conditions intiyal time t0!");
      formatted_output::detail("This is a mandatory parameter. Aborting execution.");
      return false;
    }

    try {
      settingsPtr->dim = node["initial_conditions"]["dimension"].as<unsigned int>();
    } catch (...) {
      formatted_output::detail("ERROR: Could not read initial conditions dimension!");
      formatted_output::detail("This is a mandatory parameter. Aborting execution.");
      return false;
    }

    try {
      settingsPtr->coordinate_system = node["initial_conditions"]["coordinate_system"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read initial condition coordinate_system!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->coordinate_system = cc::defaults::coordinate_system;
    }

    try {
      settingsPtr->input_as_entropy = node["initial_conditions"]["input_as_entropy"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read initial condition input_as_entropy!");
      formatted_output::report("This is an optional parameter. Setting to false.");
      settingsPtr->input_as_entropy = cc::defaults::input_as_entropy;
    }

    // Freeze-in options (optional; only used when IC_type == "freezein").
    // If freezein.input_file is omitted, the raw T^{mu nu} grid is read from
    // the mandatory initial_conditions.file path instead.
    try {
      settingsPtr->freezein_input_file =
        fs::path(node["initial_conditions"]["freezein"]["input_file"].as<std::string>());
    } catch (...) {
      settingsPtr->freezein_input_file = settingsPtr->IC_file;
    }
    try {
      settingsPtr->freezein_tol = node["initial_conditions"]["freezein"]["tol"].as<double>();
    } catch (...) {}
    try {
      settingsPtr->freezein_max_iter = node["initial_conditions"]["freezein"]["max_iter"].as<int>();
    if ( node["initial_conditions"]["freezein"]["baryon_landau"] )
      settingsPtr->freezein_baryon_landau =
        node["initial_conditions"]["freezein"]["baryon_landau"].as<bool>();
    } catch (...) {}

    // WVT glass (optional): build an adaptive WVT glass from the gridded IC in CCAKE
    // (see include/wvt_glass.h). Unknown keys abort, so a typo cannot silently fall
    // back to a default.
    if ( node["initial_conditions"]["wvt"] )
    {
      const YAML::Node wvt_node = node["initial_conditions"]["wvt"];
      const std::vector<std::string> known_keys = {
        "enabled", "number_of_particles", "iterations", "tolerance", "eta_smooth",
        "eta_stretch", "seed", "mu0", "softening_fraction",
        "max_move", "output_file"};
      for (const auto& entry : wvt_node)
      {
        const std::string key = entry.first.as<std::string>();
        if (std::find(known_keys.begin(), known_keys.end(), key) == known_keys.end())
        {
          formatted_output::detail("ERROR: unknown key initial_conditions.wvt." + key);
          return false;
        }
      }
      ccake::wvt::GlassSettings& glass = settingsPtr->wvt_glass;
      try {
        if (wvt_node["enabled"])             settingsPtr->wvt_enabled  = wvt_node["enabled"].as<bool>();
        if (wvt_node["number_of_particles"]) glass.number_of_particles = wvt_node["number_of_particles"].as<int>();
        if (wvt_node["iterations"])          glass.iterations          = wvt_node["iterations"].as<int>();
        if (wvt_node["tolerance"])           glass.tolerance           = wvt_node["tolerance"].as<double>();
        if (wvt_node["eta_smooth"])          glass.eta_smooth          = wvt_node["eta_smooth"].as<double>();
        glass.eta_stretch = wvt_node["eta_stretch"] ? wvt_node["eta_stretch"].as<double>() : -1.0;
        if (wvt_node["seed"])                glass.seed                = wvt_node["seed"].as<unsigned>();
        if (wvt_node["mu0"])                 glass.mu0                 = wvt_node["mu0"].as<double>();
        if (wvt_node["softening_fraction"])  glass.softening_fraction  = wvt_node["softening_fraction"].as<double>();
        if (wvt_node["max_move"])            glass.max_move            = wvt_node["max_move"].as<double>();
        if (wvt_node["output_file"])         settingsPtr->wvt_output_file = wvt_node["output_file"].as<std::string>();
      } catch (...) {
        formatted_output::detail("ERROR: could not read initial_conditions.wvt (check the value types)");
        return false;
      }
      if (settingsPtr->wvt_enabled)
        formatted_output::report("WVT glass enabled: " + std::to_string(glass.number_of_particles)
                                 + " particles, " + std::to_string(glass.iterations) + " iterations");
    }

    //--------------------------------------------------------------------------
    //Parameters node
    try {
      settingsPtr->dt = node["parameters"]["dt"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read parameters dt!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->dt = cc::defaults::dt;
    }

    try {
      settingsPtr->max_tau = node["parameters"]["max_tau"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read parameters/max_tau");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->max_tau = cc::defaults::max_tau;
    }

    try {
      settingsPtr->hT = node["parameters"]["h_T"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read parameters h_T!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->hT = cc::defaults::hT;
    }

    try {
      settingsPtr->hEta = node["parameters"]["h_eta"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read parameters h_eta!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->hEta = cc::defaults::hEta;
    }

    try {
      settingsPtr->rk_order = node["parameters"]["rk_order"].as<int>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read parameters rk_order!");
      formatted_output::report("This is an optional parameter. Setting to default value of 2.");
      settingsPtr->rk_order = cc::defaults::rk_order;
    }
    
    try {
      settingsPtr->kernel_type = node["parameters"]["kernel_type"].as<std::string>();
    } catch (...){
      formatted_output::report("WARNING: Could not read parameters kernel_type!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->kernel_type = cc::defaults::kernel_type;
    }
    // map kernel_type string -> integer code (settings::kernel_id == ccake::KernelType)
    {
      const std::string& kt = settingsPtr->kernel_type;
      require_known("parameters.kernel_type", kt,
                    {"cubic_spline", "quintic_spline", "wendland_c2", "wendland_c4", "wendland_c6"});
      if      (kt == "cubic_spline")   settingsPtr->kernel_id = 0;
      else if (kt == "quintic_spline") settingsPtr->kernel_id = 1;
      else if (kt == "wendland_c2")    settingsPtr->kernel_id = 2;
      else if (kt == "wendland_c4")    settingsPtr->kernel_id = 3;
      else if (kt == "wendland_c6")    settingsPtr->kernel_id = 4;
    }
    // optional kernel consistency correction: none | shepard (0th-order Shepard density normalization)
    try {
      settingsPtr->kernel_correction = node["parameters"]["kernel_correction"].as<std::string>();
    } catch (...) {
      settingsPtr->kernel_correction = cc::defaults::kernel_correction;
    }
    {
      const std::string& kc = settingsPtr->kernel_correction;
      require_known("parameters.kernel_correction", kc, {"none", "shepard"});
      settingsPtr->use_shepard = (kc == "shepard");
    }

    try {
      settingsPtr->factorized_kernel = node["parameters"]["factorized_kernel"].as<bool>();
    } catch (...) {
      settingsPtr->factorized_kernel = false;
    }

    try {
      settingsPtr->e_cutoff = node["parameters"]["energy_cutoff"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read parameters energy_cutoff!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->e_cutoff = cc::defaults::e_cutoff;
    }

    //--------------------------------------------------------------------------
    // adaptive (variable) smoothing length settings (all optional)
    try {
      settingsPtr->smoothing_length_mode =
          node["parameters"]["smoothing_length_mode"].as<std::string>();
    } catch (...) {
      settingsPtr->smoothing_length_mode = cc::defaults::smoothing_length_mode;
    }
    try {
      settingsPtr->neighbor_backend =
          node["parameters"]["neighbor_backend"].as<std::string>();
    } catch (...) {
      settingsPtr->neighbor_backend = cc::defaults::neighbor_backend;
    }
    try {
      settingsPtr->variable_h_conservation =
          node["parameters"]["variable_h_conservation"].as<std::string>();
    } catch (...) {
      settingsPtr->variable_h_conservation = cc::defaults::variable_h_conservation;
    }
    try {
      settingsPtr->eta_h = node["parameters"]["eta_h"].as<double>();
    } catch (...) {
      settingsPtr->eta_h = cc::defaults::eta_h;
    }
    try {
      settingsPtr->eta_h_eta = node["parameters"]["eta_h_eta"].as<double>();
    } catch (...) {
      settingsPtr->eta_h_eta = cc::defaults::eta_h_eta;
    }
    try {
      settingsPtr->n_neigh_target = node["parameters"]["n_neigh_target"].as<int>();
    } catch (...) {
      settingsPtr->n_neigh_target = cc::defaults::n_neigh_target;
    }
    try {
      settingsPtr->h_min = node["parameters"]["h_min"].as<double>();
    } catch (...) {
      settingsPtr->h_min = cc::defaults::h_min;
    }
    try {
      settingsPtr->h_max = node["parameters"]["h_max"].as<double>();
    } catch (...) {
      settingsPtr->h_max = cc::defaults::h_max;
    }
    // The code tests these against one value each ("constant", "per_particle",
    // "gradh"), so any other spelling would silently select the other branch.
    require_known("parameters.smoothing_length_mode", settingsPtr->smoothing_length_mode,
                  {"constant", "adaptive"});
    require_known("parameters.neighbor_backend", settingsPtr->neighbor_backend,
                  {"verlet", "per_particle"});
    require_known("parameters.variable_h_conservation", settingsPtr->variable_h_conservation,
                  {"symmetric", "gradh"});
    if ( settingsPtr->smoothing_length_mode != "constant" )
      formatted_output::report("Adaptive smoothing length enabled (mode="
        + settingsPtr->smoothing_length_mode + ", backend="
        + settingsPtr->neighbor_backend + ", conservation="
        + settingsPtr->variable_h_conservation + ")");

    //--------------------------------------------------------------------------
    //buffer_particles subnode
    try {
      settingsPtr->buffer_event = node["parameters"]["buffer_particles"]["enabled"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read parameters buffer_particles enabled!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->buffer_event = cc::defaults::buffer_event;
    }

    if (settingsPtr->buffer_event) {
      try {
        settingsPtr->circular_buffer = node["parameters"]["buffer_particles"]["circular"].as<bool>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read parameters buffer_particles circular!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->circular_buffer = cc::defaults::circular_buffer;
      }

      try{
        settingsPtr->padding_thickness = node["parameters"]["buffer_particles"]["padding_thickness"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read parameters buffer_particles padding_thickness!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->padding_thickness = cc::defaults::padding_thickness;
      }
    }

    //--------------------------------------------------------------------------
    //eos node
    try {
      settingsPtr->online_inverter_enabled = node["eos"]["online_inverter_enabled"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not Could not read node eos/online_inverter_enabled!");
      formatted_output::report("Online_inverted_enabled is an optional parameter. Setting to default value.");
      settingsPtr->online_inverter_enabled = cc::defaults::online_inverter_enabled;
    }
    if (!settingsPtr->online_inverter_enabled){
      try{
        cout << node["eos"]["preinverted_eos_path"].as<std::string>() << endl;
        settingsPtr->preinverted_eos_path = fs::path(node["eos"]["preinverted_eos_path"].as<std::string>());

      } catch (...) {
        formatted_output::report("ERROR: Could not read node eos/preinverted_eos_path!");
        formatted_output::report("Preinverted EoS Path is a mandatory parameter for offline inverter. Aborting execution.");
        return false;
      }
    }
    try {
      settingsPtr->eos_type = node["eos"]["type"].as<std::string>();
    } catch (...) {
      formatted_output::detail("ERROR: Could not read eos type!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->eos_type = cc::defaults::eos_type;
    }

    if (settingsPtr->eos_type == "table"){
      try {
        settingsPtr->eos_path = fs::path(node["eos"]["path"].as<std::string>());
      } catch (...) {
        formatted_output::report("ERROR: Could not read eos path!");
        formatted_output::report("This is a mandatory parameter for table eos. Aborting execution,");
        return false;
      }
      try {
        settingsPtr->normalize_by_T = node["eos"]["normalize_by_T"].as<bool>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read eos/normalize_by_T!");
        formatted_output::report("This is an optional parameter. Setting to default value (true).");
        settingsPtr->normalize_by_T = true;
      }
    }
    try {
      settingsPtr->restrict_mu_T_ratios = node["eos"]["restrict_mu_T_ratios"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read eos/restrict_mu_T_ratios!");
      formatted_output::report("This is an optional parameter. Setting to default value (false).");
      settingsPtr->restrict_mu_T_ratios = cc::defaults::restrict_mu_T_ratios;
    }
    try {
      settingsPtr->prohibit_unstable_cs2 = node["eos"]["prohibit_unstable_cs2"].as<bool>();
    } catch (...) {
      settingsPtr->prohibit_unstable_cs2 = cc::defaults::prohibit_unstable_cs2;
    }
    try {
      settingsPtr->prohibit_acausal_cs2 = node["eos"]["prohibit_acausal_cs2"].as<bool>();
    } catch (...) {
      settingsPtr->prohibit_acausal_cs2 = cc::defaults::prohibit_acausal_cs2;
    }
    try {
      settingsPtr->gap_table_path = node["eos"]["gap_table_path"].as<std::string>();
    } catch (...) {
      settingsPtr->gap_table_path = cc::defaults::gap_table_path;
    }
    try {
      settingsPtr->gap_lookup_mode = node["eos"]["gap_lookup_mode"].as<std::string>();
    } catch (...) {
      settingsPtr->gap_lookup_mode = cc::defaults::gap_lookup_mode;
    }
    try {
      settingsPtr->gap_analytic_enabled = node["eos"]["gap_analytic_enabled"].as<bool>();
    } catch (...) {
      settingsPtr->gap_analytic_enabled = cc::defaults::gap_analytic_enabled;
    }
    try {
      settingsPtr->gap_match_tolerance = node["eos"]["gap_match_tolerance"].as<double>();
    } catch (...) {
      settingsPtr->gap_match_tolerance = cc::defaults::gap_match_tolerance;
    }

    //--------------------------------------------------------------------------
    //particlization node
    try {
      settingsPtr->particlization_enabled = node["particlization"]["enabled"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read particlization enabled!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->particlization_enabled = cc::defaults::particlization_enabled;
    }

    if (settingsPtr->particlization_enabled){
      try {
        settingsPtr->Freeze_Out_Temperature = node["particlization"]["T"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read particlization T!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->Freeze_Out_Temperature = cc::defaults::Freeze_Out_Temperature;
      }
      // Freeze-out is always at e <= e(T_fo, mu = 0); the "temperature" (isotherm) criterion was removed.
      if (has_key(node, {"particlization", "criterion"})
          && node["particlization"]["criterion"].as<std::string>() != "energy")
      {
        std::cerr << "ERROR: particlization.criterion was removed; freeze-out is always at constant "
                     "energy density. Delete the key from the config." << std::endl;
        abort();
      }
    }

    //--------------------------------------------------------------------------
    //hydro node
    try {
      settingsPtr->baryon_charge_enabled = node["hydro"]["baryon_charge_enabled"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read hydro baryon_charge_enabled!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->baryon_charge_enabled = cc::defaults::baryon_charge_enabled;
    }

    try {
      settingsPtr->strange_charge_enabled = node["hydro"]["strange_charge_enabled"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read hydro strange_charge_enabled!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->strange_charge_enabled = cc::defaults::strange_charge_enabled;
    }

    try {
      settingsPtr->electric_charge_enabled = node["hydro"]["electric_charge_enabled"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read hydro electric_charge_enabled!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->electric_charge_enabled = cc::defaults::electric_charge_enabled;
    }
    //--------------------------------------------------------------------------
    //viscous_parameters subnode
    //shear subsubnode
    try {
      settingsPtr->etaMode = node["hydro"]["viscous_parameters"]["shear"]["mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->etaMode = cc::defaults::etaMode;
    }
    // The modes setup_parameters (src/transport_coefficients.cpp) acts on, and
    // "disabled"; "holographic" is refused below as removed.
    if (settingsPtr->etaMode != "holographic")
      require_known("hydro.viscous_parameters.shear.mode", settingsPtr->etaMode,
                    {"disabled", "default", "JakiParam", "constant", "LinearMus", "piecewise_muB",
                     "interpolate"});

    if (settingsPtr->etaMode == "disabled"){
      formatted_output::report("Shear evolution is disabled");
      settingsPtr->using_shear = false;
    }

    else if (settingsPtr->etaMode == "constant"){
      try{
        settingsPtr->constant_eta_over_s = node["hydro"]["viscous_parameters"]["shear"]["constant_eta_over_s"].as<double>();
        settingsPtr->using_shear = true;
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters shear constant_eta_over_s!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->constant_eta_over_s = cc::defaults::constant_eta_over_s;
        settingsPtr->using_shear = true;
      }
      if (settingsPtr->constant_eta_over_s <= 1.E-3 ){
        formatted_output::report("Small or negative eta/s value supplied. Disabling shear evolution");
        settingsPtr->using_shear = false;
      }
    }

    else if (settingsPtr->etaMode == "holographic"){
      std::cerr << "ERROR: shear mode 'holographic' was removed." << std::endl;
      abort();
    }

    else if (settingsPtr->etaMode == "piecewise_muB"){
      settingsPtr->using_shear = true;
      try{
        settingsPtr->shear_eta_0 = node["hydro"]["viscous_parameters"]["shear"]["eta_0"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters shear eta_0!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->shear_eta_0 = cc::defaults::shear_eta_0;
      }
      try{
        settingsPtr->shear_eta_2 = node["hydro"]["viscous_parameters"]["shear"]["eta_2"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters shear eta_2!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->shear_eta_2 = cc::defaults::shear_eta_2;
      }
      try{
        settingsPtr->shear_eta_4 = node["hydro"]["viscous_parameters"]["shear"]["eta_4"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters shear eta_4!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->shear_eta_4 = cc::defaults::shear_eta_4;
      }
      formatted_output::report("Shear mode piecewise_muB: eta/s nodes (muB = 0, 0.2, 0.4 GeV) = "
        + std::to_string(settingsPtr->shear_eta_0) + ", "
        + std::to_string(settingsPtr->shear_eta_2) + ", "
        + std::to_string(settingsPtr->shear_eta_4));
    }

    try {
      settingsPtr->shearRelaxMode = node["hydro"]["viscous_parameters"]["shear"]["relaxation_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear relaxation_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->shearRelaxMode = cc::defaults::shearRelaxMode;
    }
    if (settingsPtr->shearRelaxMode == "holographic")
    {
      std::cerr << "ERROR: shear relaxation_mode 'holographic' was removed; use 'default'." << std::endl;
      abort();
    }
    require_known("hydro.viscous_parameters.shear.relaxation_mode", settingsPtr->shearRelaxMode,
                  {"default", "minVal", "Gubser"});
    try {
      settingsPtr->using_vorticity = node["hydro"]["viscous_parameters"]["shear"]["use_vorticity"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear use_vorticity!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->using_vorticity = cc::defaults::use_vorticity;
    } 
    try {
      settingsPtr->delta_pipi_mode = node["hydro"]["viscous_parameters"]["shear"]["delta_pipi_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear delta_pipi_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->delta_pipi_mode = cc::defaults::delta_pipi_mode;
    }
    try {
      settingsPtr->tau_pipi_mode = node["hydro"]["viscous_parameters"]["shear"]["tau_pipi_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear tau_pipi_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->tau_pipi_mode = cc::defaults::tau_pipi_mode;
    }
    try {
      settingsPtr->lambda_piPi_mode = node["hydro"]["viscous_parameters"]["shear"]["lambda_piPi_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear lambda_piPi_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->lambda_piPi_mode = cc::defaults::lambda_piPi_mode;
    }
    try {
      settingsPtr->phi6_mode = node["hydro"]["viscous_parameters"]["shear"]["phi6_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear phi6_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->phi6_mode = cc::defaults::phi6_mode;
    }
    try {
      settingsPtr->phi7_mode = node["hydro"]["viscous_parameters"]["shear"]["phi7_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear phi7_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->phi7_mode = cc::defaults::phi7_mode;
    }
    try {
      settingsPtr->input_initial_shear = node["hydro"]["viscous_parameters"]["shear"]["input_initial_shear"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters shear input_initial_shear!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->input_initial_shear = cc::defaults::input_initial_shear;
    }

    //--------------------------------------------------------------------------


    //bulk subsubnode
    try {
      settingsPtr->bulk_from_trace = node["hydro"]["viscous_parameters"]["bulk"]["bulk_from_trace"].as<bool>();
      std::cout << "bulk_from_trace: " << settingsPtr->bulk_from_trace << std::endl;
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk_from_trace!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->bulk_from_trace = cc::defaults::bulk_from_trace;
    }
    try {
      settingsPtr->zetaMode = node["hydro"]["viscous_parameters"]["bulk"]["mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->zetaMode = cc::defaults::zetaMode;
    }
    if (settingsPtr->zetaMode == "gaussian_muB")
    {
      std::cerr << "ERROR: bulk mode 'gaussian_muB' was removed." << std::endl;
      abort();
    }
    require_known("hydro.viscous_parameters.bulk.mode", settingsPtr->zetaMode,
                  {"default", "constant", "DNMR", "interpolate", "cs2_dependent"});

    if (settingsPtr->zetaMode == "constant"){
      try{
        settingsPtr->constant_zeta_over_s = node["hydro"]["viscous_parameters"]["bulk"]["constant_zeta_over_s"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters bulk constant_zeta_over_s!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->constant_zeta_over_s = cc::defaults::constant_zeta_over_s;
      }
    }
    if (settingsPtr->zetaMode == "cs2_dependent"){
      try {
        settingsPtr->cs2_dependent_zeta_A = node["hydro"]["viscous_parameters"]["bulk"]["cs2_dependent_zeta_A"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters bulk cs2_dependent_zeta_A!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->cs2_dependent_zeta_A = cc::defaults::cs2_dependent_zeta_A;
      }

      try {
        settingsPtr->bulk_tau_pi_coeff = node["hydro"]["viscous_parameters"]["bulk"]["bulk_tau_pi_coeff"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters bulk bulk_tau_pi_coeff!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->bulk_tau_pi_coeff = cc::defaults::bulk_tau_pi_coeff;
      }

      try {
        settingsPtr->cs2_dependent_zeta_p = node["hydro"]["viscous_parameters"]["bulk"]["cs2_dependent_zeta_p"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read viscous_parameters bulk cs2_dependent_zeta_p!");
        formatted_output::report("This is an optional parameter. Setting to default value.");
        settingsPtr->cs2_dependent_zeta_p = cc::defaults::cs2_dependent_zeta_p;
      }
    }

    try{
      settingsPtr->critical_scaling_bulk = node["hydro"]["viscous_parameters"]["bulk"]["critical_scaling_enabled"].as<bool>();
      if ( node["hydro"]["viscous_parameters"]["bulk"]["critical_scaling_local_xi0"] )
        settingsPtr->critical_scaling_local_xi0 =
          node["hydro"]["viscous_parameters"]["bulk"]["critical_scaling_local_xi0"].as<bool>();
      if ( node["hydro"]["viscous_parameters"]["bulk"]["critical_scaling_max"] )
        settingsPtr->critical_scaling_max =
          node["hydro"]["viscous_parameters"]["bulk"]["critical_scaling_max"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk critical_scaling_enabled!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->critical_scaling_bulk = cc::defaults::critical_scaling_bulk;
    }

    try{
      settingsPtr->bulkRelaxMode = node["hydro"]["viscous_parameters"]["bulk"]["relaxation_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk relaxation_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->bulkRelaxMode = cc::defaults::bulkRelaxMode;
    }
    require_known("hydro.viscous_parameters.bulk.relaxation_mode", settingsPtr->bulkRelaxMode,
                  {"default", "DNMR"});

    try{
      settingsPtr->modulate_zeta_with_tanh = node["hydro"]["viscous_parameters"]["bulk"]["modulate_with_tanh"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk modulate_with_tanh!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->modulate_zeta_with_tanh = cc::defaults::modulate_zeta_with_tanh;
    }
    try {
      settingsPtr->delta_PiPi_mode = node["hydro"]["viscous_parameters"]["bulk"]["delta_PiPi_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk delta_PiPi_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->delta_PiPi_mode = cc::defaults::delta_PiPi_mode;
    }
    try {
      settingsPtr->lambda_Pipi_mode = node["hydro"]["viscous_parameters"]["bulk"]["lambda_Pipi_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk lambda_Pipi_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->lambda_Pipi_mode = cc::defaults::lambda_Pipi_mode;
    }
    try {
      settingsPtr->phi1_mode = node["hydro"]["viscous_parameters"]["bulk"]["phi1_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk phi1_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->phi1_mode = cc::defaults::phi1_mode;
    }
    try {
      settingsPtr->phi3_mode = node["hydro"]["viscous_parameters"]["bulk"]["phi3_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters bulk phi3_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->phi3_mode = cc::defaults::phi3_mode;
    }


    //--------------------------------------------------------------------------
    try{
      settingsPtr->diffusionMode = node["hydro"]["viscous_parameters"]["diffusion"]["mode"].as<std::string>();
      
    } catch (...) {
      formatted_output::report("WARNING: Could not read viscous_parameters diffusion relaxation_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->diffusionMode = cc::defaults::diffusionMode;
    }
    if(settingsPtr->diffusionMode == "disabled"){
      settingsPtr->using_diffusion = false;
    }
    else{
      settingsPtr->using_diffusion = true;
    }
    // coth-form baryon diffusion kappa_B (Eq. 16) and the tabulated holographic
    // kappa_B = T*sigma_B(T,muB) are both baryon-only: they populate the (B,B)
    // entry alone, so reject any other charge setup.
    if ( ( settingsPtr->diffusionMode == "kappaB_coth"
           || settingsPtr->diffusionMode == "holographic_table" ) &&
         !( settingsPtr->baryon_charge_enabled
            && !settingsPtr->strange_charge_enabled
            && !settingsPtr->electric_charge_enabled ) )
    {
      formatted_output::report("ERROR: diffusion mode '" + settingsPtr->diffusionMode
        + "' requires a baryon-only charge configuration (baryon_charge_enabled: true, "
        "strange_charge_enabled: false, electric_charge_enabled: false).");
      Kokkos::finalize();
      exit(EXIT_FAILURE);
    }
    try {
      auto mat = node["hydro"]["viscous_parameters"]["diffusion"]["constant_kappa_over_T2"];
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          settingsPtr->constant_kappa_over_T2[i][j] = mat[i][j].as<double>();
        }
      }
    } catch (...) {
      formatted_output::report("WARNING: Could not read hydro/viscous_parameters/constant_kappa_over_T2!");
      formatted_output::report("This is an optional parameter. Setting to identity matrix.");
      settingsPtr->constant_kappa_over_T2 = cc::defaults::constant_kappa_over_T2;
    }
    try{
      settingsPtr->C_B = node["hydro"]["viscous_parameters"]["diffusion"]["C_B"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read hydro/viscous_parameters/diffusion/C_B!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->C_B = cc::defaults::C_B;
    }

    try{
      settingsPtr->b_q = node["hydro"]["viscous_parameters"]["diffusion"]["b_q"].as<double>();
    } catch (...) {
      settingsPtr->b_q = cc::defaults::b_q;
    }

    try{
      settingsPtr->tau_q_causality_floor =
        node["hydro"]["viscous_parameters"]["diffusion"]["causality_floor"].as<bool>();
    } catch (...) {
      settingsPtr->tau_q_causality_floor = cc::defaults::tau_q_causality_floor;
    }
    // The kappa_B edge tapers and the smoothed coth bracket were removed.
    for (const char* removed_key : {"taper_muB_start", "taper_muB_end", "taper_T_min", "bracket_eps"})
      if (has_key(node, {"hydro", "viscous_parameters", "diffusion", removed_key}))
      {
        std::cerr << "ERROR: hydro.viscous_parameters.diffusion." << removed_key
                  << " was removed; delete the key from the config." << std::endl;
        abort();
      }
    // Renamed to constant_kappa_over_T2 (2025-06). Refuse the old key so an old
    // config cannot silently run with the default matrix.
    if ( has_key(node, {"hydro", "viscous_parameters", "diffusion", "kappa_matrix"}) )
    {
      std::cerr << "ERROR: hydro.viscous_parameters.diffusion.kappa_matrix was renamed to "
                   "hydro.viscous_parameters.diffusion.constant_kappa_over_T2; update the config."
                << std::endl;
      abort();
    }
    try{
      settingsPtr->holographic_sigmaB_table_path
        = node["hydro"]["viscous_parameters"]["diffusion"]["sigmaB_table_path"].as<std::string>();
    } catch (...) {
      settingsPtr->holographic_sigmaB_table_path
        = cc::defaults::holographic_sigmaB_table_path;
    }
    try{
      settingsPtr->holographic_diffusion_scale
        = node["hydro"]["viscous_parameters"]["diffusion"]["holographic_scale"].as<double>();
    } catch (...) {
      settingsPtr->holographic_diffusion_scale
        = cc::defaults::holographic_diffusion_scale;
    }
    try{
      settingsPtr->diffusion_wave_speed_sq
        = node["hydro"]["viscous_parameters"]["diffusion"]["wave_speed_sq"].as<double>();
    } catch (...) {
      settingsPtr->diffusion_wave_speed_sq = cc::defaults::diffusion_wave_speed_sq;
    }
    try{
      settingsPtr->tau_q_min_over_T
        = node["hydro"]["viscous_parameters"]["diffusion"]["tau_q_min_over_T"].as<double>();
    } catch (...) {
      settingsPtr->tau_q_min_over_T = cc::defaults::tau_q_min_over_T;
    }
    try{
      settingsPtr->tau_q_max_over_T
        = node["hydro"]["viscous_parameters"]["diffusion"]["tau_q_max_over_T"].as<double>();
    } catch (...) {
      settingsPtr->tau_q_max_over_T = cc::defaults::tau_q_max_over_T;
    }
    if ( settingsPtr->diffusionRelaxMode == "cattaneo"
         || settingsPtr->diffusionRelaxMode == "nernst_einstein" )
      formatted_output::report("diffusion relaxation: tau_q = D_B/v0^2, v0^2 = "
        + ( settingsPtr->diffusion_wave_speed_sq > 0.0
            ? std::to_string(settingsPtr->diffusion_wave_speed_sq)
            : std::string("local cs2") )
        + ", clamped to [" + std::to_string(settingsPtr->tau_q_min_over_T) + ", "
        + std::to_string(settingsPtr->tau_q_max_over_T) + "]/T");
    // The tabulated holographic kappa_B is useless without its table; fail loudly
    // at start-up rather than silently evolving with zero baryon diffusion.
    if ( settingsPtr->diffusionMode == "holographic_table"
         && settingsPtr->holographic_sigmaB_table_path.empty() )
    {
      formatted_output::report("ERROR: diffusion mode 'holographic_table' requires "
        "hydro/viscous_parameters/diffusion/sigmaB_table_path pointing at a tabulated "
        "holographic baryon DC conductivity sigma_B(T, muB).");
      Kokkos::finalize();
      exit(EXIT_FAILURE);
    }
    try{
      settingsPtr->input_initial_diffusion = node["hydro"]["viscous_parameters"]["diffusion"]["input_initial_diffusion"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read hydro/viscous_parameters/input_initial_diffusion!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->input_initial_diffusion = cc::defaults::input_initial_diffusion;
    }
    try{
      settingsPtr->diffusionRelaxMode = node["hydro"]["viscous_parameters"]["diffusion"]["relaxation_mode"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read hydro/viscous_parameters/diffusion relaxation_mode!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->diffusionRelaxMode = cc::defaults::diffusionRelaxMode;
    }
    try {
      settingsPtr->critical_scaling_diffusion = node["hydro"]["viscous_parameters"]["diffusion"]["critical_scaling"].as<bool>();
    } catch (...) {
      settingsPtr->critical_scaling_diffusion = cc::defaults::critical_scaling_diffusion;
    }
    if ( settingsPtr->critical_scaling_diffusion ) {
      try {
        settingsPtr->critical_point_T = node["hydro"]["viscous_parameters"]["diffusion"]["critical_point"]["T"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion critical_point/T! Using default.");
        settingsPtr->critical_point_T = cc::defaults::critical_point_T;
      }
      try {
        settingsPtr->critical_point_muB = node["hydro"]["viscous_parameters"]["diffusion"]["critical_point"]["muB"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion critical_point/muB! Using default.");
        settingsPtr->critical_point_muB = cc::defaults::critical_point_muB;
      }
      try {
        settingsPtr->critical_gaussian_width_T = node["hydro"]["viscous_parameters"]["diffusion"]["critical_gaussian_width"]["T"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion critical_gaussian_width/T! Using default.");
        settingsPtr->critical_gaussian_width_T = cc::defaults::critical_gaussian_width_T;
      }
      try {
        settingsPtr->critical_gaussian_width_muB = node["hydro"]["viscous_parameters"]["diffusion"]["critical_gaussian_width"]["muB"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion critical_gaussian_width/muB! Using default.");
        settingsPtr->critical_gaussian_width_muB = cc::defaults::critical_gaussian_width_muB;
      }
      auto dnode = node["hydro"]["viscous_parameters"]["diffusion"];
      settingsPtr->critical_scaling_diffusion_mode = dnode["critical_scaling_mode"]
        ? dnode["critical_scaling_mode"].as<string>() : cc::defaults::critical_scaling_diffusion_mode;
      settingsPtr->critical_scaling_kappa_power = dnode["critical_scaling_kappa_power"]
        ? dnode["critical_scaling_kappa_power"].as<double>() : cc::defaults::critical_scaling_kappa_power;
      settingsPtr->critical_scaling_tauq_power = dnode["critical_scaling_tauq_power"]
        ? dnode["critical_scaling_tauq_power"].as<double>() : cc::defaults::critical_scaling_tauq_power;
      if ( settingsPtr->critical_scaling_diffusion_mode != "gaussian_suppression"
        && settingsPtr->critical_scaling_diffusion_mode != "xi_power" )
      {
        std::cerr << "ERROR: diffusion critical_scaling_mode '" << settingsPtr->critical_scaling_diffusion_mode
                  << "' is not 'gaussian_suppression' or 'xi_power'." << std::endl;
        abort();
      }
      // xi_power measures xi against the LOCAL non-critical baseline; with the global xi_0 the
      // factor tracks temperature instead of the critical ridge, so refuse that combination.
      if ( settingsPtr->critical_scaling_diffusion_mode == "xi_power"
        && !settingsPtr->critical_scaling_local_xi0 )
      {
        std::cerr << "ERROR: diffusion critical_scaling_mode 'xi_power' requires "
                     "bulk critical_scaling_local_xi0: true (and an EoS table with chiBB_nc)." << std::endl;
        abort();
      }
      formatted_output::detail("diffusion critical scaling: " + settingsPtr->critical_scaling_diffusion_mode
        + ( settingsPtr->critical_scaling_diffusion_mode == "xi_power"
            ? " (kappa_B ~ xi^" + std::to_string(settingsPtr->critical_scaling_kappa_power)
              + ", tau_q ~ xi^" + std::to_string(settingsPtr->critical_scaling_tauq_power)
              + ", factors [1 + (xi/xi_0)^p]/2 capped at " + std::to_string(settingsPtr->critical_scaling_max) + ")" : "" ));
    }
    // -- diffusion regulator (PhysRevC.98.034916, Eqs. C6-C8)
    try {
      settingsPtr->diffusion_regulator_enabled =
          node["hydro"]["viscous_parameters"]["diffusion"]["regulator"]["enabled"].as<bool>();
    } catch (...) {
      settingsPtr->diffusion_regulator_enabled = cc::defaults::diffusion_regulator_enabled;
    }
    if ( settingsPtr->diffusion_regulator_enabled ) {
      try {
        settingsPtr->diffusion_regulator_chi0 =
            node["hydro"]["viscous_parameters"]["diffusion"]["regulator"]["chi0"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion regulator chi0. Using default.");
        settingsPtr->diffusion_regulator_chi0 = cc::defaults::diffusion_regulator_chi0;
      }
      try {
        settingsPtr->diffusion_regulator_e0 =
            node["hydro"]["viscous_parameters"]["diffusion"]["regulator"]["e0"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion regulator e0. Using default.");
        settingsPtr->diffusion_regulator_e0 = cc::defaults::diffusion_regulator_e0;
      }
      try {
        settingsPtr->diffusion_regulator_xi0 =
            node["hydro"]["viscous_parameters"]["diffusion"]["regulator"]["xi0"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion regulator xi0. Using default.");
        settingsPtr->diffusion_regulator_xi0 = cc::defaults::diffusion_regulator_xi0;
      }
      try {
        settingsPtr->diffusion_regulator_rq_max =
            node["hydro"]["viscous_parameters"]["diffusion"]["regulator"]["rq_max"].as<double>();
      } catch (...) {
        formatted_output::report("WARNING: Could not read diffusion regulator rq_max. Using default.");
        settingsPtr->diffusion_regulator_rq_max = cc::defaults::diffusion_regulator_rq_max;
      }
    }

    //source subnode
    try{
      settingsPtr->source_type = node["hydro"]["source"]["type"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not source_type!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->source_type = cc::defaults::source_type;
    }
    try{
      settingsPtr->source_model = node["hydro"]["source"]["model"].as<std::string>();
    }
    catch (...) {
      formatted_output::report("WARNING: Could not read source model!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->source_model = cc::defaults::source_model;
    }
    try{
      settingsPtr->source_normalization = node["hydro"]["source"]["normalization"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source normalization!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->source_normalization = cc::defaults::source_normalization;
    }
    if ( has_key(node, {"hydro", "source", "test_particles"}) )
      settingsPtr->source_test_particles = node["hydro"]["source"]["test_particles"].as<double>();
    try{
      settingsPtr->baryon_source = node["hydro"]["source"]["enable_baryon"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source baryon!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->baryon_source = cc::defaults::baryon_source;
    }
    try{
      settingsPtr->strangeness_source = node["hydro"]["source"]["enable_strangeness"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source strangeness!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->strangeness_source = cc::defaults::strangeness_source;
    }
    try{
      settingsPtr->electric_source = node["hydro"]["source"]["enable_electric"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source electric!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->electric_source = cc::defaults::electric_source;
    }
    try{
      settingsPtr->smearing_radius = node["hydro"]["source"]["smearing_radius"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source smearing_radius!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->smearing_radius = cc::defaults::smearing_radius;
    }
    try{
      settingsPtr->smearing_radius_eta = node["hydro"]["source"]["smearing_radius_eta"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source smearing_radius_eta!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->smearing_radius_eta = cc::defaults::smearing_radius_eta;
    }
    try{
      settingsPtr->source_input_file = fs::path(node["hydro"]["source"]["file"].as<std::string>());
    } catch (...) {
      formatted_output::report("WARNING: Could not read source file!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->source_input_file = cc::defaults::source_input_file;
    }
    try{
      settingsPtr->source_propagate = node["hydro"]["source"]["propagate"].as<bool>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source propagate!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->source_propagate = cc::defaults::source_propagate;
    }
    try{
      settingsPtr->source_loss_coefficient = node["hydro"]["source"]["loss_coefficient"].as<double>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source loss_coefficient!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->source_loss_coefficient = cc::defaults::source_loss_coefficient;
    }
    // Removed source options: refuse them so an old config cannot silently run without them.
    for (const char* removed_key : {"propagate_budget", "fluidization_threshold",
                                    "fluidization_criterion", "fluidization_delay",
                                    "entropy_ref"})
      if (has_key(node, {"hydro", "source", removed_key}))
      {
        std::cerr << "ERROR: hydro.source." << removed_key
                  << " was removed; delete the key from the config." << std::endl;
        abort();
      }
    try{
      settingsPtr->source_deposit_steps = node["hydro"]["source"]["deposit_steps"].as<int>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read source deposit_steps!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->source_deposit_steps = cc::defaults::source_deposit_steps;
    }
    try{
      settingsPtr->source_kernel_renormalize = node["hydro"]["source"]["kernel_renormalize"].as<bool>();
    } catch (...) {
      settingsPtr->source_kernel_renormalize = cc::defaults::source_kernel_renormalize;
    }
    try{
      settingsPtr->source_min_coverage = node["hydro"]["source"]["min_coverage"].as<double>();
    } catch (...) {
      settingsPtr->source_min_coverage = cc::defaults::source_min_coverage;
    }
    // Renamed from max_boost (read as a Lorentz boost). Refuse the old key so an
    // old config cannot silently fall back to the default.
    if ( has_key(node, {"hydro", "source", "max_boost"}) )
    {
      std::cerr << "ERROR: hydro.source.max_boost was renamed to "
                   "hydro.source.max_renormalization_factor; update the config." << std::endl;
      abort();
    }
    try{
      settingsPtr->source_max_renormalization_factor =
          node["hydro"]["source"]["max_renormalization_factor"].as<double>();
    } catch (...) {
      settingsPtr->source_max_renormalization_factor = cc::defaults::source_max_renormalization_factor;
    }
    try{
      settingsPtr->source_deposit_at_rapidity = node["hydro"]["source"]["deposit_at_rapidity"].as<bool>();
    } catch (...) {
      settingsPtr->source_deposit_at_rapidity = cc::defaults::source_deposit_at_rapidity;
    }
    try{
      settingsPtr->source_reheat_frozen_at_birth = node["hydro"]["source"]["reheat_frozen_at_birth"].as<bool>();
    } catch (...) {
      settingsPtr->source_reheat_frozen_at_birth = cc::defaults::source_reheat_frozen_at_birth;
    }

    //jets subnode
    try{
      settingsPtr->jets_type = node["hydro"]["jets"]["type"].as<std::string>();
    } catch (...) {
      formatted_output::report("WARNING: Could not jets_type!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->jets_type = cc::defaults::jets_type;
    }
    // Removed with the 3D jet implementation (2026-06): the jet direction is now
    // set by hydro.jets.phi or sampled (hydro.jets.sampling).
    if ( has_key(node, {"hydro", "jets", "Phi_bins"}) )
    {
      std::cerr << "ERROR: hydro.jets.Phi_bins was removed; delete the key from the config "
                   "(the jet direction is set by hydro.jets.phi or hydro.jets.sampling)." << std::endl;
      abort();
    }
    try{
      settingsPtr->jets_Energy_scaling = node["hydro"]["jets"]["Energy_scaling"].as<int>();
    }
    catch (...) {
      formatted_output::report("WARNING: Could not read jet Energy scale!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->jets_Energy_scaling = cc::defaults::jets_Energy_scaling;
    }
    try{
      settingsPtr->jets_Length_scaling = node["hydro"]["jets"]["Path_Length_scaling"].as<int>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read jet Length scale!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->jets_Length_scaling = cc::defaults::jets_Length_scaling;
    }
    try{
      settingsPtr->jets_Fluctuations = node["hydro"]["jets"]["Fluctuation_parameter"].as<int>();
    } catch (...) {
      formatted_output::report("WARNING: Could not read jet Fluctuations!");
      formatted_output::report("This is an optional parameter. Setting to default value.");
      settingsPtr->jets_Fluctuations = cc::defaults::jets_Fluctuations;
    }
    // 3D jet initialization parameters (all optional)
    try { settingsPtr->jets_input_mode = node["hydro"]["jets"]["input_mode"].as<std::string>(); }
    catch (...) { settingsPtr->jets_input_mode = cc::defaults::jets_input_mode; }
    try { settingsPtr->jets_input_file = node["hydro"]["jets"]["input_file"].as<std::string>(); }
    catch (...) { settingsPtr->jets_input_file = cc::defaults::jets_input_file; }
    try { settingsPtr->jets_auto_partner = node["hydro"]["jets"]["auto_partner"].as<bool>(); }
    catch (...) { settingsPtr->jets_auto_partner = cc::defaults::jets_auto_partner; }
    try { settingsPtr->jets_pT = node["hydro"]["jets"]["pT"].as<double>(); }
    catch (...) { settingsPtr->jets_pT = cc::defaults::jets_pT; }
    try { settingsPtr->jets_phi = node["hydro"]["jets"]["phi"].as<double>(); }
    catch (...) { settingsPtr->jets_phi = cc::defaults::jets_phi; }
    try { settingsPtr->jets_rapidity = node["hydro"]["jets"]["rapidity"].as<double>(); }
    catch (...) { settingsPtr->jets_rapidity = cc::defaults::jets_rapidity; }
    try { settingsPtr->jets_x0 = node["hydro"]["jets"]["x0"].as<double>(); }
    catch (...) { settingsPtr->jets_x0 = cc::defaults::jets_x0; }
    try { settingsPtr->jets_y0 = node["hydro"]["jets"]["y0"].as<double>(); }
    catch (...) { settingsPtr->jets_y0 = cc::defaults::jets_y0; }
    try { settingsPtr->jets_eta0 = node["hydro"]["jets"]["eta0"].as<double>(); }
    catch (...) { settingsPtr->jets_eta0 = cc::defaults::jets_eta0; }
    // Sampling subsection: hydro.jets.sampling.{njet, sample_rapidity, rapidity_max}
    try { settingsPtr->jets_njet = node["hydro"]["jets"]["sampling"]["njet"].as<int>(); }
    catch (...) { settingsPtr->jets_njet = cc::defaults::jets_njet; }
    try { settingsPtr->jets_sample_rapidity = node["hydro"]["jets"]["sampling"]["sample_rapidity"].as<bool>(); }
    catch (...) { settingsPtr->jets_sample_rapidity = cc::defaults::jets_sample_rapidity; }
    try { settingsPtr->jets_rapidity_max = node["hydro"]["jets"]["sampling"]["rapidity_max"].as<double>(); }
    catch (...) { settingsPtr->jets_rapidity_max = cc::defaults::jets_rapidity_max; }


    //Output node
    try{
      settingsPtr->print_conservation_status = node["output"]["print_conservation_state"].as<bool>();
    } catch (...){
      formatted_output::detail("WARNING: Could not read print_conservation_state!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->print_conservation_status = cc::defaults::print_conservation_status;
    }
    try{
      settingsPtr->calculate_observables = node["output"]["calculate_observables"].as<bool>();
    } catch (...){
      formatted_output::detail("WARNING: Could not read output/calculate_observables!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->calculate_observables = cc::defaults::calculate_observables;
    }
    try{
      settingsPtr->get_neighbors = node["output"]["get_neighbors"].as<bool>();
    } catch (...){
      formatted_output::detail("WARNING: Could not read output/get_neighbors!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->get_neighbors = cc::defaults::get_neighbors;
    }
    try{
      settingsPtr->hdf_evolution = node["output"]["hdf_evolution"].as<bool>();
    } catch (...){
      formatted_output::detail("WARNING: Could not read output/hdf_evolution!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->hdf_evolution = cc::defaults::hdf_evolution;
    }
    try{
      settingsPtr->txt_evolution = node["output"]["txt_evolution"].as<bool>();
    } catch (...){
      formatted_output::detail("WARNING: Could not read output/txt_evolution!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->txt_evolution = cc::defaults::txt_evolution;
    }
    try{
      settingsPtr->jet_evolution = node["output"]["jet_evolution"].as<bool>();
    } catch(...){
      formatted_output::detail("WARNING: Could not read output/jet_evolution!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->jet_evolution = cc::defaults::jet_evolution;
    }
    try{
      settingsPtr->check_causality = node["output"]["check_causality"].as<bool>();
    } catch (...){
      formatted_output::detail("WARNING: Could not read output/check_causality!");
      formatted_output::detail("This is an optional parameter. Setting to default value.");
      settingsPtr->check_causality = cc::defaults::check_causality;
    }
    try{
      settingsPtr->evolution_stride = node["output"]["evolution_stride"].as<int>();
    } catch (...){
      settingsPtr->evolution_stride = cc::defaults::evolution_stride;
    }
    if (settingsPtr->evolution_stride < 1) settingsPtr->evolution_stride = 1;
    try{
      settingsPtr->causality_minimal = node["output"]["causality_minimal"].as<bool>();
    } catch (...){
      settingsPtr->causality_minimal = cc::defaults::causality_minimal;
    }
    try{
      settingsPtr->causality_minimal_stride = node["output"]["causality_minimal_stride"].as<int>();
    } catch (...){
      settingsPtr->causality_minimal_stride = cc::defaults::causality_minimal_stride;
    }
    if (settingsPtr->causality_minimal_stride < 1) settingsPtr->causality_minimal_stride = 1;
    // The Theorem-1 causality check (arXiv:2607.05639) was removed.
    for (const char* removed_key : {"causality_theorem1", "causality_theorem1_angles", "causality_zero_baryon"})
      if (has_key(node, {"output", removed_key}))
      {
        std::cerr << "ERROR: output." << removed_key
                  << " was removed; delete the key from the config."
                  << std::endl;
        abort();
      }
    return true;
}

#endif
