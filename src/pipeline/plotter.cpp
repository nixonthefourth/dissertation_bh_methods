//
// Created by Mykyta Khomiakov on 4/12/2026.
//

#include "pipeline/plotter.h++"

#include <cstdlib>
#include <format>

#if !defined(_WIN32)
#include <sys/wait.h>
#endif

#ifndef NBODY_PYTHON
#define NBODY_PYTHON "python3"
#endif

namespace pipeline {

    /// @brief The project root
    /// @details CMake passes it as NBODY_ROOT_DIR. Without it the current working directory is used instead.
    std::filesystem::path project_root() {
#ifdef NBODY_ROOT_DIR
        return std::filesystem::path(NBODY_ROOT_DIR);
#else
        return std::filesystem::current_path();
#endif
    }

    /// @brief Resolves a path written in an experiment file, where absolute paths are kept, relative ones are
    ///        taken relative to the project root
    std::filesystem::path resolve_from_root(const std::filesystem::path& p) {
        return p.is_absolute() ? p : (project_root() / p).lexically_normal();
    }

    /// @brief The Python interpreter to use
    /// @param requested Interpreter named on the command line or in the experiment file, if any
    std::string python_interpreter(const std::optional<std::string>& requested) {
        if (requested && !requested->empty()) {
            return *requested;
        }
        if (const char* env = std::getenv("NBODY_PYTHON"); env != nullptr && *env != '\0') {
            return env;
        }
        return NBODY_PYTHON;
    }

    /// @brief The plotter script to use
    /// @param requested Script named in the experiment file, if any (resolved against the project root)
    std::filesystem::path plotter_script(const std::optional<std::filesystem::path>& requested) {
        if (requested) {
            return resolve_from_root(*requested);
        }
        return project_root() / "scripts" / "plot_log.py";
    }

    /// @brief Quotes one argument for the shell that std::system starts
    static std::string quote(const std::string& arg) {
#if defined(_WIN32)
        // cmd.exe: double quotes; a double quote inside an argument is doubled
        std::string q = "\"";
        for (const char c : arg) {
            if (c == '"') q += '"';
            q += c;
        }
        return q + "\"";
#else
        // POSIX sh: single quotes keep everything literal; a single quote is written as '\''
        std::string q = "'";
        for (const char c : arg) {
            if (c == '\'') q += "'\\''";
            else q += c;
        }
        return q + "'";
#endif
    }

    /// @brief The shell command that runs a PlotterCall, with every argument quoted
    std::string plotter_command(const PlotterCall& call) {
        std::string cmd = quote(call.python) + " " + quote(call.script.string()) + " " + quote(call.meta.string());
        if (call.show) {
            cmd += *call.show ? " --show" : " --no-show";
        }
#if defined(_WIN32)
        cmd = "\"" + cmd + "\"";    // cmd /c strips one pair of outer quotes
#endif
        return cmd;
    }

    /// @brief Runs the plotter and waits for it to finish
    /// @param call What to run
    /// @param os Stream for the messages of this function (the plotter itself writes to the terminal)
    /// @details Failure to plot never loses data. The CSV and meta files are already on disk, and the exact
    ///          command is printed so that it can be repeated by hand,
    /// @return Returns true if the plotter exited successfully
    bool run_plotter(const PlotterCall& call, std::ostream& os) {
        if (!std::filesystem::exists(call.script)) {
            os << std::format("plotter: script not found: {}\n", call.script.string());
            return false;
        }

        const std::string cmd = plotter_command(call);
        os << std::format("plotter: {}\n", cmd);
        os.flush();
        std::cout.flush();      // keep the order of the C++ and Python output in the terminal

        const int status = std::system(cmd.c_str());
#if defined(_WIN32)
        const int code = status;
#else
        const int code = (status != -1 && WIFEXITED(status)) ? WEXITSTATUS(status) : -1;
#endif
        if (code != 0) {
            os << std::format("plotter: failed (exit code {}). The CSV and meta files are saved; after fixing the "
                              "problem the figures can be made with the command above.\n", code);
            if (code == 127) {
                os << std::format("plotter: the interpreter \"{}\" was not found. Set \"output.python\" in the "
                                  "experiment file, the environment variable NBODY_PYTHON, or -DNBODY_PYTHON=... "
                                  "in CMake.\n", call.python);
            }
            return false;
        }
        return true;
    }
}
