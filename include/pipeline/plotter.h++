//
// Created by Mykyta Khomiakov on 4/12/2026.
//

#ifndef MAIN_PLOTTER_H
#define MAIN_PLOTTER_H

#include <filesystem>
#include <iostream>
#include <optional>
#include <string>

namespace pipeline {

    /// @brief Everything needed to start the Python plotter on one finished run
    struct PlotterCall {
        std::string python; // interpreter
        std::filesystem::path script; // scripts/plot_log.py
        std::filesystem::path meta; // the run's meta file
        std::optional<bool> show; // --show / --no-show; nullopt: plots.show of the meta file decides
    };

    /// @brief The project root
    /// @details CMake passes it as NBODY_ROOT_DIR. Without it the current working directory is used instead.
    std::filesystem::path project_root();

    /// @brief Resolves a path written in an experiment file, where absolute paths are kept, relative ones are
    ///        taken relative to the project root
    std::filesystem::path resolve_from_root(const std::filesystem::path& p);

    /// @brief The Python interpreter to use
    /// @param requested Interpreter named on the command line or in the experiment file, if any
    std::string python_interpreter(const std::optional<std::string>& requested);

    /// @brief The plotter script to use
    /// @param requested Script named in the experiment file, if any (resolved against the project root)
    std::filesystem::path plotter_script(const std::optional<std::filesystem::path>& requested);

    /// @brief The shell command that runs a PlotterCall, with every argument quoted
    std::string plotter_command(const PlotterCall& call);

    /// @brief Runs the plotter and waits for it to finish
    /// @param call What to run
    /// @param os Stream for the messages of this function (the plotter itself writes to the terminal)
    /// @details Failure to plot never loses data. The CSV and meta files are already on disk, and the exact
    ///          command is printed so that it can be repeated by hand,
    /// @return Returns true if the plotter exited successfully
    bool run_plotter(const PlotterCall& call, std::ostream& os = std::cout);
}

#endif //MAIN_PLOTTER_H
