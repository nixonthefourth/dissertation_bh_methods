//
// Created by Mykyta Khomiakov on 4/12/2026.
//

#ifndef MAIN_EXPERIMENT_H
#define MAIN_EXPERIMENT_H

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "helpers/Vec3.h++"
#include "io/json.h++"

namespace pipeline {

    /// @brief Error in an experiment file where the message names the file and the offending key
    class ExperimentError : public std::runtime_error {
        public:
            using std::runtime_error::runtime_error;
    };

    /// @brief The time block, with the derived quantities of the frame layout
    struct TimeConfig {
        double duration = 0.0; // length of the run in units of unit
        double unit = 1.0; // time unit in simulation units
        std::string unit_name = "simulation time units"; // name of the unit, for the printout and the axes
        std::size_t n_steps = 0; // total number of timesteps
        std::size_t n_frames = 0; // number of logged frames after the initial state

        // Derived by the loader
        double t_total = 0.0; // duration * unit
        double dt = 0.0; // t_total / n_steps
        std::size_t steps_per_frame = 0; // n_steps / n_frames (exact)
        std::size_t frames_per_segment = 0; // n_frames / number of integrators (exact)
    };

    /// @brief Force routine selection block
    enum class ForceMethod { direct, barnes_hut };

    /// @brief The force block configuration
    struct ForceConfig {
        ForceMethod method = ForceMethod::direct;
        double theta = 0.5; // the opening angle for the BH tree
    };

    /// @brief Kind of initial conditions of the system generation block
    enum class BodiesType { explicit_list, plummer, random_sphere };

    /// @brief One body of an explicit list
    struct BodySpec {
        double m = 0.0;
        Vec3 r, v;
    };

    /// @brief The "bodies" block. Only the fields of the selected type are meaningful.
    struct BodiesConfig {
        BodiesType type = BodiesType::explicit_list;

        // explicit
        std::vector<BodySpec> list;
        bool centre_of_mass_frame = false;

        // plummer and random_sphere
        std::size_t N = 0;
        double M = 1.0;

        // plummer
        std::optional<double> a;
        double r_cut = 10.0;
        bool virialise = true;

        // random_sphere
        double R = 1.2;
        double mass_spread = 0.5;
        double q_virial = 0.5;
    };

    /// @brief The plotter block, selects which plot panels are drawn and how the figures are written
    struct PlotConfig {
        bool enabled = true; // false yields no plotter call at all
        bool orbit_3d = true;
        std::vector<std::string> orbit_2d{"xy"};  // any of "xy", "xz", "yz"
        bool h_rel = true, p_rel = true, l_rel = true;
        std::size_t max_bodies = 10;
        std::optional<std::vector<std::size_t>> highlight; // body numbers counted from 1
        bool log_scale = true;

        std::string format = "png"; // "png", "pdf" or "svg". svg is preferable though for upscaling
        std::size_t dpi = 150;
        bool separate = false; // also save every panel as its own file
        bool show = false; // open an interactive window after saving
        std::optional<std::string> title; // nullopt: generated from the experiment
        double width = 16.0; // figure width in inches
        double row_height = 5.5; // height of each row of panels in inches
    };

    /// @brief The report configuration block
    struct ReportConfig {
        bool closure = false;
    };

    /// @brief The output configuration block. Dictates where the results go and how the plotter is started
    /// @details Relative paths written in the JSON file are resolved against the project root (the folder
    ///          of CMakeLists.txt), so that "results/x.csv" always lands in main/results/, whether the
    ///          program is started from a terminal or from editor's build folder.
    struct OutputConfig {
        std::optional<std::filesystem::path> csv; // nullopt: results/<file stem>/<file stem>.csv
        std::optional<std::filesystem::path> plot_dir; // nullopt: the folder of the CSV file
        std::optional<std::string> python; // nullopt: $NBODY_PYTHON, else the editor default
        std::optional<std::filesystem::path> plotter; // nullopt: scripts/plot_log.py
    };

    /// @brief The complete, checked description of one experiment (the notebook's cfg)
    struct Experiment {
        std::string name;
        std::string description;
        std::filesystem::path source; // the experiment file it was loaded from ("" if built in code)
        std::uint64_t seed = 256;
        double G = 1.0;
        double softening = 0.0;
        std::vector<std::string> schedule; // integrator keys; more than one is a hot-swap routine trigger
        ForceConfig force;
        TimeConfig time;
        BodiesConfig bodies;
        PlotConfig plots;
        ReportConfig report;
        OutputConfig output;
    };

    /// @brief Reads, checks and completes an experiment file
    /// @param path The JSON file itself
    /// @throws ExperimentError Error with a message that names the guilty
    ///         file and the key
    /// @return Returns the experiment with all defaults and derived quantities filled in
    Experiment load_experiment(const std::filesystem::path& path);

    /// @brief Checks and completes an experiment given as a JSON value
    /// @param root The experiment object
    /// @param source Name used in error messages and stored in Experiment::source
    /// @return Returns the experiment with all defaults and derived quantities filled in
    Experiment load_experiment(const json::Value& root, const std::filesystem::path& source = "");

    /// @brief Name of a force method as written in the JSON file
    /// @param method Force method, which is either direct or barnes-hut
    std::string_view force_method_name(ForceMethod method);

    /// @brief System generation types
    /// @param type System generation mechanism, which could be explicit, plummer or random_sphere
    std::string_view bodies_type_name(BodiesType type);

    /// @brief The resolved plot settings as a JSON object
    /// @plots The plots themselves
    json::Value plots_to_json(const PlotConfig& plots);
}

#endif //MAIN_EXPERIMENT_H
