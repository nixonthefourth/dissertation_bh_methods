#ifndef MAIN_PLOTTER_H
#define MAIN_PLOTTER_H

#include <filesystem>
#include <iostream>
#include <optional>
#include <string>

namespace pipeline {

    /// @brief Everything needed to start the Python plotter on one finished run
    /// @details The plotter is a separate program (scripts/plot_log.py). It is given a single argument, the
    ///          run's meta file (<stem>_meta.json), which names the CSV table, the segments, the output
    ///          folder and the complete plot settings, so the C++ side never has to pass plot options on
    ///          the command line.
    struct PlotterCall {
        std::string python;                 // interpreter, e.g. "python3" or "/opt/homebrew/bin/python3"
        std::filesystem::path script;       // scripts/plot_log.py
        std::filesystem::path meta;         // the run's meta file
        std::optional<bool> show;           // --show / --no-show; nullopt: plots.show of the meta file decides
    };

    /// @brief The project root: the folder of CMakeLists.txt, recorded at configure time
    /// @details CMake passes it as NBODY_ROOT_DIR. Without it (e.g. a hand-written g++ command) the current
    ///          working directory is used instead.
    std::filesystem::path project_root();

    /// @brief Resolves a path written in an experiment file: absolute paths are kept, relative ones are
    ///        taken relative to the project root
    std::filesystem::path resolve_from_root(const std::filesystem::path& p);

    /// @brief The Python interpreter to use
    /// @param requested Interpreter named on the command line or in the experiment file, if any
    /// @details Order of precedence: requested, then the environment variable NBODY_PYTHON, then the
    ///          CMake cache variable NBODY_PYTHON (default "python3").
    std::string python_interpreter(const std::optional<std::string>& requested);

    /// @brief The plotter script to use
    /// @param requested Script named in the experiment file, if any (resolved against the project root)
    /// @return Returns requested, or <project root>/scripts/plot_log.py
    std::filesystem::path plotter_script(const std::optional<std::filesystem::path>& requested);

    /// @brief The shell command that runs a PlotterCall, with every argument quoted
    std::string plotter_command(const PlotterCall& call);

    /// @brief Runs the plotter and waits for it to finish
    /// @param call What to run
    /// @param os Stream for the messages of this function (the plotter itself writes to the terminal)
    /// @details Failure to plot never loses data: the CSV and meta files are already on disk, and the exact
    ///          command is printed so that it can be repeated by hand, e.g. after installing matplotlib.
    /// @return Returns true if the plotter exited successfully
    bool run_plotter(const PlotterCall& call, std::ostream& os = std::cout);
}

#endif //MAIN_PLOTTER_H
