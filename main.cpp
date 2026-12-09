//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#include <algorithm>
#include <exception>
#include <filesystem>
#include <format>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

#include "integrators/registry.h++"
#include "pipeline/experiment.h++"
#include "pipeline/plotter.h++"
#include "pipeline/runtime.h++"

namespace fs = std::filesystem;

namespace {

    void print_usage(std::ostream& os) {
        os << "Usage: main <experiment.json | folder> ... [<results.csv>] [options]\n"
              "\n"
              "Runs JSON experiments: loads and checks each file, simulates it, writes the results table as CSV\n"
              "and starts scripts/plot_log.py to draw the plots selected in the file.\n"
              "\n"
              "Arguments:\n"
              "  experiment.json     an experiment file; a relative path is looked up in the working directory\n"
              "                      first, then in the project root (so experiments/x.json works from the editor)\n"
              "  folder              every *.json file in the folder, in alphabetical order\n"
              "  results.csv         CSV destination (single experiment only); overrides output.csv\n"
              "\n"
              "Options:\n"
              "  --csv <file>        the same as giving results.csv\n"
              "  --plots <dir>       folder for the figures; overrides output.plot_dir\n"
              "  --no-plot           write the CSV and meta files but do not start the plotter\n"
              "  --show, --no-show   open (or do not open) an interactive window after saving the figures\n"
              "  --python <exe>      Python interpreter for the plotter; overrides output.py\n"
              "  --check             only load and check the experiment files\n"
              "  --list              list the available integrators\n"
              "  -h, --help          show this message\n";
    }

    void print_integrators(std::ostream& os) {
        os << "key   order  symplectic  forces/step  scheme\n";
        for (const integrators::IntegratorInfo& info : integrators::registry) {
            os << std::format("{:<5} {:^5}  {:^10}  {:^11}  {}\n", info.key, info.order,
                              info.symplectic ? "yes" : "no", info.force_evaluations, info.label);
        }
    }

    /// @brief An experiment path from the command line: as given if it exists, else relative to the project root
    fs::path find_experiment(const fs::path& p) {
        if (fs::exists(p) || p.is_absolute()) {
            return p;
        }
        const fs::path in_root = pipeline::project_root() / p;
        return fs::exists(in_root) ? in_root : p;
    }

    /// @brief Expands folders into the *.json files they contain
    std::vector<fs::path> expand(const std::vector<fs::path>& inputs) {
        std::vector<fs::path> files;
        for (const fs::path& input : inputs) {
            const fs::path p = find_experiment(input);
            if (fs::is_directory(p)) {
                std::vector<fs::path> found;
                for (const fs::directory_entry& entry : fs::directory_iterator(p)) {
                    if (entry.is_regular_file() && entry.path().extension() == ".json") {
                        found.push_back(entry.path());
                    }
                }
                std::ranges::sort(found);
                if (found.empty()) {
                    std::cerr << std::format("warning: no .json files in {}\n", p.string());
                }
                files.insert(files.end(), found.begin(), found.end());
            } else {
                files.push_back(p);
            }
        }
        return files;
    }
}

int main(int argc, char** argv) {
    std::vector<fs::path> inputs;
    pipeline::RunOptions options;
    bool check_only = false;

    // Command line
    const std::vector<std::string_view> args(argv + 1, argv + argc);
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view a = args[i];
        const auto value = [&](std::string_view option) -> std::string {
            if (i + 1 >= args.size()) {
                std::cerr << std::format("error: {} needs a value\n", option);
                std::exit(2);
            }
            return std::string(args[++i]);
        };

        if (a == "-h" || a == "--help") {
            print_usage(std::cout);
            return 0;
        } else if (a == "--list") {
            print_integrators(std::cout);
            return 0;
        } else if (a == "--csv") {
            options.csv = value(a);
        } else if (a == "--plots") {
            options.plot_dir = value(a);
        } else if (a == "--python") {
            options.python = value(a);
        } else if (a == "--no-plot") {
            options.plot = false;
        } else if (a == "--show") {
            options.show = true;
        } else if (a == "--no-show") {
            options.show = false;
        } else if (a == "--check") {
            check_only = true;
        } else if (a.starts_with("-")) {
            std::cerr << std::format("error: unknown option {}\n\n", a);
            print_usage(std::cerr);
            return 2;
        } else if (a.ends_with(".csv")) {
            if (options.csv) {
                std::cerr << "error: more than one CSV destination given\n";
                return 2;
            }
            options.csv = std::string(a);
        } else {
            inputs.emplace_back(a);
        }
    }

    if (inputs.empty()) {
        print_usage(std::cerr);
        return 2;
    }

    const std::vector<fs::path> files = expand(inputs);
    if (files.empty()) {
        std::cerr << "error: no experiment files to run\n";
        return 2;
    }
    if (files.size() > 1 && (options.csv || options.plot_dir)) {
        std::cerr << "error: a CSV destination or plot folder can only be given for a single experiment "
                     "(use \"output\" in each file instead)\n";
        return 2;
    }

    // Run
    // A failing experiment is reported and the remaining ones still run.
    std::size_t failed = 0, unplotted = 0;
    for (std::size_t k = 0; k < files.size(); ++k) {
        if (k > 0 && !check_only) std::cout << '\n';
        try {
            const pipeline::Experiment cfg = pipeline::load_experiment(files[k]);
            if (check_only) {
                std::cout << std::format("ok: {} ({})\n", files[k].string(), cfg.name);
                continue;
            }
            pipeline::RunResult res = pipeline::simulate(cfg);
            pipeline::save_results(res, options);
            const bool wanted = options.plot.value_or(cfg.plots.enabled);
            if (wanted && !pipeline::plot_results(res, options)) {
                ++unplotted;
            } else if (!wanted) {
                std::cout << "plotter: skipped (plotting disabled)\n";
            }
        } catch (const std::exception& e) {
            std::cout.flush();
            std::cerr << "error: " << e.what() << '\n';
            ++failed;
        }
    }

    if (files.size() > 1) {
        std::cout << std::format("\n{} of {} experiment(s) {}", files.size() - failed, files.size(),
                                 check_only ? "passed the check" : "completed");
        if (unplotted > 0) std::cout << std::format(", {} without plots", unplotted);
        std::cout << '\n';
    }

    if (failed > 0) return 1;
    if (unplotted > 0) return 3;
    return 0;
}
