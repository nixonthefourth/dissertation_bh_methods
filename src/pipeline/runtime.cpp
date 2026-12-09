//
// Created by Mykyta Khomiakov on 04/12/2026.
//

#include "pipeline/runtime.h++"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <format>
#include <limits>

#include "helpers/minimal.h++"
#include "helpers/verificators.h++"
#include "integrators/registry.h++"
#include "io/json.h++"
#include "physics/accelerations.h++"
#include "physics/barnes_hut.h++"
#include "pipeline/plotter.h++"
#include "procgen/plummer.h++"
#include "procgen/virialise.h++"

namespace pipeline {

    // Building blocks

    /// @brief The force routine named in the experiment
    /// @param cfg config
    /// @return Returns the force routine runtime
    integrators::Force build_force(const Experiment& cfg) {
        if (cfg.force.method == ForceMethod::direct) {
            return [](double G, Object& bodies, double e) { physics::acc(G, bodies, e); };
        }
        return physics::acc_bh_theta(cfg.force.theta);
    }

    /// @brief The initial conditions named in the experiment
    /// @param cfg The configuration
    /// @details The shared random generator is re-seeded with cfg.seed first. This allows for consistent and more
    ///          importantly reproducible runs.
    Object build_bodies(const Experiment& cfg) {
        minimal::set_seed(cfg.seed);
        const BodiesConfig& spec = cfg.bodies;
        const double G = cfg.G, e = cfg.softening;

        switch (spec.type) {
            // Explicit list, where every parameter has to be predefined
            case BodiesType::explicit_list: {
                Object bodies(spec.list.size());
                for (const BodySpec& b : spec.list) {
                    bodies.add(b.m, b.r, b.v);
                }
                if (spec.centre_of_mass_frame) {
                    minimal::to_com_frame(bodies);
                }
                return bodies;
            }

            // Plummer sphere
            case BodiesType::plummer: {
                const double a = spec.a ? *spec.a : procgen::plummer_scale_length(G, spec.M);
                Object bodies = procgen::init_plummer(spec.N, G, spec.M, a, spec.r_cut);
                if (spec.virialise) {
                    procgen::virialise(bodies, G, e);
                }
                return bodies;
            }

            // Uniform random sphere with unequal masses (Experiment 3), virialised by the generator itself
            case BodiesType::random_sphere:
                return procgen::init_random_sphere(spec.N, G, spec.M, spec.R, e, spec.mass_spread, spec.q_virial);
        }
        throw ExperimentError("unknown bodies type");
    }


    /// @brief "direct summation" or "Barnes-Hut, theta = 0.5" in outputs
    /// @param force The force routine
    static std::string force_description(const ForceConfig& force) {
        return force.method == ForceMethod::direct ? std::string("direct summation")
                                                   : std::format("Barnes-Hut, theta = {}", force.theta);
    }

    /// @brief "A -> B -> C"
    /// @param schedule Integrators scheduled to run
    /// @return Returns the schedule
    static std::string schedule_description(const std::vector<std::string>& schedule) {
        std::string s;
        for (const std::string& key : schedule) {
            if (!s.empty()) s += " -> ";
            s += key;
        }
        return s;
    }

    /// @brief Plot title
    /// @param cfg config
    static std::string make_title(const Experiment& cfg) {
        if (cfg.plots.title) {
            return *cfg.plots.title;
        }
        const TimeConfig& tm = cfg.time;
        const std::string scheme = cfg.schedule.size() == 1
                                       ? std::string(integrators::get_integrator(cfg.schedule.front()).label)
                                       : "hot-swap " + schedule_description(cfg.schedule);
        return std::format("{}: {} {}, {} steps, dt = {:.2e} ({}, {})", cfg.name, tm.duration, tm.unit_name,
                           tm.n_steps, tm.dt, scheme, force_description(cfg.force));
    }

    // Simulation

    /// @brief Runs the simulation of an experiment, without writing any file yet
    /// @param cfg The loaded experiment
    /// @param os Stream for the printed header, summary and closure report
    /// @details Order of operations:
    ///          1. builds the bodies and the force routine, and keeps a copy of the initial state;
    ///          2. prints a header with everything needed to reproduce the run;
    ///          3. creates the log with the initial state as row 0;
    ///          4. for every integrator of the schedule: marks a segment, then advances the bodies frame by
    ///             frame and logs one row per frame. The time of a row is computed from the frame counter,
    ///             frame * steps_per_frame * dt, never accumulated;
    ///          5. prints the runtime, the conservation summary and the closure errors if added.
    /// @throws ExperimentError if a highlighted body number exceeds N
    /// @return Returns the result, with csv, meta and plot_dir still empty
    RunResult simulate(const Experiment& cfg, std::ostream& os) {
        const TimeConfig& tm = cfg.time;
        const double G = cfg.G, e = cfg.softening;

        RunResult res;
        res.config = cfg;

        // Initial conditions and force routine
        res.bodies = build_bodies(cfg);
        res.initial = minimal::copy_bodies(res.bodies);
        const integrators::Force force = build_force(cfg);
        const std::size_t N = res.bodies.size();

        // The body numbers of the plot selection can only be checked once N is known
        if (cfg.plots.highlight) {
            for (const std::size_t k : *cfg.plots.highlight) {
                if (k < 1 || k > N) {
                    throw ExperimentError(std::format("{}: 'plots.highlight' must list body numbers between 1 and {}, got {}",
                                                      cfg.source.string(), N, k));
                }
            }
        }

        // Everything needed to reproduce the run
        os << std::format("=== {} ({}) ===\n", cfg.name, cfg.source.empty() ? "<json>" : cfg.source.string());
        if (!cfg.description.empty()) {
            os << cfg.description << '\n';
        }
        os << std::format("N = {}, G = {}, softening = {}, force: {}\n", N, G, e, force_description(cfg.force));
        os << std::format("integrator: {}, t_total = {:.4f} ({} {}), n_steps = {}, dt = {:.3e}\n",
                          schedule_description(cfg.schedule), tm.t_total, tm.duration, tm.unit_name, tm.n_steps, tm.dt);
        os << std::format("n_frames = {}, steps_per_frame = {}\n", tm.n_frames, tm.steps_per_frame);

        // Log with the initial state as row 0
        res.log = data_analysis::init_log(G, e, res.bodies, tm.n_frames);

        // Simulation. Every segment advances the SAME bodies in place; each integrator leaves r and v at the
        // same instant, so the hand-over between segments is exact.
        using clock = std::chrono::steady_clock;
        clock::duration in_integrators{};
        std::size_t frame = 0;

        for (const std::string& key : cfg.schedule) {
            const integrators::Run run = integrators::get_integrator(key).run;
            data_analysis::log_segment(res.log, key);

            for (std::size_t f = 0; f < tm.frames_per_segment; ++f) {
                // Only the time spent inside the integrator is measured as the runtime
                const clock::time_point start = clock::now();
                run(res.bodies, G, e, tm.dt, tm.steps_per_frame, force);
                in_integrators += clock::now() - start;

                ++frame;
                const double t = static_cast<double>(frame * tm.steps_per_frame) * tm.dt;
                data_analysis::log_state(res.log, res.bodies, t);
            }
        }
        res.runtime = std::chrono::duration<double>(in_integrators).count();

        // Summary
        os << std::format("runtime = {:.2f} s\n", res.runtime);
        data_analysis::log_summary(res.log, os);

        // Closure check, which checks whether the body is where is started the run
        if (cfg.report.closure) {
            for (std::size_t k = 0; k < N; ++k) {
                const double err = norm(res.bodies.displacement()[k] - res.initial.displacement()[k]);
                res.closure.push_back(err);
                os << std::format("body {}: closure error |r(T) - r(0)| = {:.3e}\n", k + 1, err);
            }
        }

        return res;
    }

    // Files

    /// @brief File-name stem for a run without an explicit CSV path: the experiment file's stem, or a
    ///        lower-case version of the experiment name for experiments built in code
    /// @param cfg configuration file
    static std::string default_stem(const Experiment& cfg) {
        if (!cfg.source.empty()) {
            return cfg.source.stem().string();
        }
        std::string stem;
        for (const char c : cfg.name) {
            const bool keep = (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z');
            if (keep) stem += static_cast<char>(c >= 'A' && c <= 'Z' ? c - 'A' + 'a' : c);
            else if (!stem.empty() && stem.back() != '_') stem += '_';
        }
        while (!stem.empty() && stem.back() == '_') stem.pop_back();
        return stem.empty() ? "experiment" : stem;
    }

    /// @brief target written relative to base or absolute if impossible
    /// @details The meta file names its CSV and plot folder relative to itself, so that a results folder can be
    ///          moved or copied to another machine and plotted there.
    static std::string relative_to(const std::filesystem::path& target, const std::filesystem::path& base) {
        const std::filesystem::path rel = target.lexically_relative(base);
        return rel.empty() ? target.generic_string() : rel.generic_string();
    }

    /// @brief Largest value ignoring NaNs
    static double nan_max(const std::vector<double>& values) {
        double m = std::numeric_limits<double>::quiet_NaN();
        for (const double v : values) m = std::fmax(m, v);
        return m;
    }

    /// @brief The run description that scripts/plot_log.py reads
    static json::Value make_meta(const RunResult& res) {
        const Experiment& cfg = res.config;
        const TimeConfig& tm = cfg.time;
        const data_analysis::Log& log = res.log;
        const std::filesystem::path meta_dir = res.meta.parent_path();

        json::Value experiment = json::Value::object();
        experiment.set("name", cfg.name)
                  .set("description", cfg.description)
                  .set("source", cfg.source.empty() ? json::Value() : json::Value(cfg.source.generic_string()))
                  .set("seed", static_cast<std::size_t>(cfg.seed));

        json::Value files = json::Value::object();
        const std::filesystem::path segments_csv = res.csv.parent_path() / (res.csv.stem().string() + "_segments.csv");
        files.set("csv", relative_to(res.csv, meta_dir))
             .set("segments", relative_to(segments_csv, meta_dir))
             .set("plot_dir", relative_to(res.plot_dir, meta_dir) )
             .set("stem", res.csv.stem().string());

        json::Value system = json::Value::object();
        system.set("N", log.N).set("G", cfg.G).set("softening", cfg.softening)
              .set("bodies", std::string(bodies_type_name(cfg.bodies.type)));

        json::Value schedule = json::Value::array(), labels = json::Value::array();
        for (const std::string& key : cfg.schedule) {
            schedule.push_back(key);
            labels.push_back(integrators::get_integrator(key).label);
        }
        json::Value integrator = json::Value::object();
        integrator.set("schedule", std::move(schedule)).set("labels", std::move(labels));

        json::Value force = json::Value::object();
        force.set("method", std::string(force_method_name(cfg.force.method)))
             .set("theta", cfg.force.method == ForceMethod::barnes_hut ? json::Value(cfg.force.theta) : json::Value())
             .set("description", force_description(cfg.force));

        json::Value time = json::Value::object();
        time.set("duration", tm.duration).set("unit", tm.unit).set("unit_name", tm.unit_name)
            .set("n_steps", tm.n_steps).set("n_frames", tm.n_frames).set("t_total", tm.t_total).set("dt", tm.dt)
            .set("steps_per_frame", tm.steps_per_frame).set("frames_per_segment", tm.frames_per_segment);

        json::Value segments = json::Value::array();
        const std::vector<double> t_col = data_analysis::log_column(log, "t");
        for (const auto& [row, label] : log.segments) {
            json::Value s = json::Value::object();
            s.set("row", row).set("t", row < t_col.size() ? t_col[row] : std::numeric_limits<double>::quiet_NaN())
             .set("label", label);
            segments.push_back(std::move(s));
        }

        const std::vector<double> H_rel = data_analysis::log_column(log, "H_rel");
        json::Value summary = json::Value::object();
        summary.set("runtime_s", res.runtime)
               .set("H_0", log.H_0).set("P_0_abs", norm(log.P_0)).set("L_0_abs", norm(log.L_0))
               .set("max_H_rel", nan_max(H_rel))
               .set("max_P_rel", nan_max(data_analysis::log_column(log, "P_rel")))
               .set("max_L_rel", nan_max(data_analysis::log_column(log, "L_rel")))
               .set("final_H_rel", H_rel.empty() ? 0.0 : H_rel.back());
        if (!res.closure.empty()) {
            json::Value closure = json::Value::array();
            for (const double c : res.closure) closure.push_back(c);
            summary.set("closure", std::move(closure));
        }

        json::Value meta = json::Value::object();
        meta.set("experiment", std::move(experiment))
            .set("files", std::move(files))
            .set("title", make_title(cfg))
            .set("system", std::move(system))
            .set("integrator", std::move(integrator))
            .set("force", std::move(force))
            .set("time", std::move(time))
            .set("segments", std::move(segments))
            .set("summary", std::move(summary))
            .set("plots", plots_to_json(cfg.plots));
        return meta;
    }

    /// @brief Writes the CSV table, the segments file and the meta file of a finished run
    /// @param res The result of simulate; its csv, meta and plot_dir are filled in
    /// @param options Command-line overrides of the output paths
    /// @param os Stream for the list of written files
    void save_results(RunResult& res, const RunOptions& options, std::ostream& os) {
        const Experiment& cfg = res.config;

        // Paths from the command line are relative to the working directory, paths from the experiment file are
        // relative to the project root here
        if (options.csv) {
            res.csv = std::filesystem::absolute(*options.csv).lexically_normal();
        } else if (cfg.output.csv) {
            res.csv = resolve_from_root(*cfg.output.csv);
        } else {
            const std::string stem = default_stem(cfg);
            res.csv = project_root() / "results" / stem / (stem + ".csv");
        }

        if (options.plot_dir) {
            res.plot_dir = std::filesystem::absolute(*options.plot_dir).lexically_normal();
        } else if (cfg.output.plot_dir) {
            res.plot_dir = resolve_from_root(*cfg.output.plot_dir);
        } else {
            res.plot_dir = res.csv.parent_path();
        }

        res.meta = res.csv.parent_path() / (res.csv.stem().string() + "_meta.json");

        data_analysis::log_to_csv(res.log, res.csv);
        json::write_file(make_meta(res), res.meta);

        os << std::format("saved: {}\n", res.csv.string());
        if (!res.log.segments.empty()) {
            os << std::format("saved: {}\n", (res.csv.parent_path() / (res.csv.stem().string() + "_segments.csv")).string());
        }
        os << std::format("saved: {}\n", res.meta.string());
    }

    /// @brief Starts the Python plotter on a saved run, unless plotting is disabled
    /// @return Returns true if figures were made, false if plotting is disabled or failed
    bool plot_results(RunResult& res, const RunOptions& options, std::ostream& os) {
        const Experiment& cfg = res.config;
        const bool enabled = options.plot.value_or(cfg.plots.enabled);
        if (!enabled) {
            os << "plotter: skipped (plotting disabled)\n";
            return false;
        }
        if (res.meta.empty()) {
            throw std::logic_error("plot_results: save_results must be called first");
        }

        PlotterCall call;
        call.python = python_interpreter(options.python ? options.python : cfg.output.python);
        call.script = plotter_script(cfg.output.plotter);
        call.meta = res.meta;
        call.show = options.show;       // without an override, plots.show is read by the plotter from the meta file

        res.plotted = run_plotter(call, os);
        return res.plotted;
    }

    /// @brief Simulates, saves and plots an experiment
    RunResult run_experiment(const Experiment& cfg, const RunOptions& options, std::ostream& os) {
        RunResult res = simulate(cfg, os);
        save_results(res, options, os);
        plot_results(res, options, os);
        return res;
    }

    /// @brief Loads an experiment file, then simulates, saves and plots it
    RunResult run_experiment(const std::filesystem::path& path, const RunOptions& options, std::ostream& os) {
        return run_experiment(load_experiment(path), options, os);
    }
}
