#ifndef MAIN_RUNTIME_H
#define MAIN_RUNTIME_H

#include <filesystem>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

#include "analysis/logger.h++"
#include "helpers/object.h++"
#include "integrators/force.h++"
#include "pipeline/experiment.h++"

namespace pipeline {

    /// @brief Settings of one run that override the experiment file (normally given on the command line)
    struct RunOptions {
        std::optional<std::filesystem::path> csv;           // CSV destination (relative to the working directory)
        std::optional<std::filesystem::path> plot_dir;      // plot folder (relative to the working directory)
        std::optional<bool> plot;                           // overrides plots.enabled
        std::optional<bool> show;                           // overrides plots.show
        std::optional<std::string> python;                  // overrides output.python
    };

    /// @brief Everything a run produced (the notebook's result dictionary)
    struct RunResult {
        Experiment config;                  // the complete, checked experiment description
        data_analysis::Log log;             // the log; one row per frame, see analysis/logger.h++
        Object initial;                     // an independent copy of the initial conditions
        Object bodies;                      // the bodies in their final state
        double runtime = 0.0;               // wall-clock seconds spent inside the integrators
        std::vector<double> closure;        // |r(t_total) - r(0)| of every body (if report.closure)

        // Filled in by save_results / plot_results
        std::filesystem::path csv;          // the results table
        std::filesystem::path meta;         // the run description read by the plotter
        std::filesystem::path plot_dir;     // where the figures go
        bool plotted = false;               // true if the plotter ran successfully
    };

    /// @brief The force routine named in the experiment (the notebook's build_force)
    integrators::Force build_force(const Experiment& cfg);

    /// @brief The initial conditions named in the experiment (the notebook's build_bodies)
    /// @details The shared random generator is re-seeded with cfg.seed first, so a randomised experiment
    ///          produces the same bodies every time, whatever ran before it in the same program.
    Object build_bodies(const Experiment& cfg);

    /// @brief Runs the simulation of an experiment, without writing any file
    /// @param cfg The experiment (from load_experiment)
    /// @param os Stream for the printed header, summary and closure report
    /// @details 1. builds the bodies and the force routine, and keeps a copy of the initial state;
    ///          2. prints a header with everything needed to reproduce the run;
    ///          3. creates the log with the initial state as row 0;
    ///          4. for every integrator of the schedule: marks a segment, then advances the bodies frame by
    ///             frame (steps_per_frame steps each) and logs one row per frame. The time of a row is
    ///             computed from the frame counter, frame * steps_per_frame * dt, never accumulated;
    ///          5. prints the runtime, the conservation summary and, if requested, the closure errors.
    /// @throws ExperimentError if a highlighted body number exceeds N
    /// @return Returns the result, with csv, meta and plot_dir still empty
    RunResult simulate(const Experiment& cfg, std::ostream& os = std::cout);

    /// @brief Writes the CSV table, the segments file and the meta file of a finished run
    /// @param result The result of simulate; its csv, meta and plot_dir are filled in
    /// @param options Command-line overrides of the output paths
    /// @param os Stream for the list of written files
    /// @details The CSV goes to options.csv, else output.csv of the experiment, else
    ///          results/<experiment file stem>/<stem>.csv. Next to it, <stem>_segments.csv and
    ///          <stem>_meta.json are written. The meta file is written even if plotting is disabled, so that
    ///          the figures can be made later by running the plotter on it by hand.
    void save_results(RunResult& result, const RunOptions& options = {}, std::ostream& os = std::cout);

    /// @brief Starts the Python plotter on a saved run, unless plotting is disabled
    /// @return Returns true if figures were made, false if plotting is disabled or failed
    bool plot_results(RunResult& result, const RunOptions& options = {}, std::ostream& os = std::cout);

    /// @brief Simulates, saves and plots one experiment (the notebook's run_experiment)
    RunResult run_experiment(const Experiment& cfg, const RunOptions& options = {}, std::ostream& os = std::cout);

    /// @brief Loads an experiment file, then simulates, saves and plots it
    RunResult run_experiment(const std::filesystem::path& path, const RunOptions& options = {}, std::ostream& os = std::cout);
}

#endif //MAIN_RUNTIME_H
