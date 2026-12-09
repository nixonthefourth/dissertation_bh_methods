//
// Created by Mykyta Khomiakov on 4/12/2026.
//

#include "pipeline/experiment.h++"

#include <algorithm>
#include <cmath>
#include <format>
#include <initializer_list>

#include "integrators/registry.h++"

namespace pipeline {

    namespace {

        // Schema checking
        using Keys = std::initializer_list<std::string_view>;

        /// @brief Short form of a value for error messages
        /// @param v The value in question
        std::string show(const json::Value& v) {
            std::string s = json::dump(v, 0);
            if (s.size() > 60) {
                s = s.substr(0, 57) + "...";
            }
            return s;
        }

        /// @brief "a, b, c"
        /// @param items The items in question
        std::string join(const std::vector<std::string>& items) {
            std::string out;
            for (const std::string& item : items) {
                if (!out.empty()) out += ", ";
                out += item;
            }
            return out;
        }

        [[noreturn]] void fail(const std::string& message) {
            throw ExperimentError(message);
        }

        /// @brief Checks one block against its schema
        /// @param block The value read from the file
        /// @param where Name of the block for error messages
        /// @param required Keys that must be present
        /// @param optional Keys that may be present (their defaults are set by the caller)
        /// @param ignore Keys that are allowed but handled elsewhere (e.g. "type" of the bodies block)
        void check_block(const json::Value& block, std::string_view where, Keys required, Keys optional,
                         Keys ignore = {}) {
            if (!block.is_object()) {
                fail(std::format("'{}' must be a JSON object, got {}", where, json::type_name(block.type())));
            }

            std::vector<std::string> missing;
            for (const std::string_view key : required) {
                if (!block.contains(key)) {
                    missing.emplace_back(key);
                }
            }
            if (!missing.empty()) {
                fail(std::format("'{}' is missing the required key(s): {}", where, join(missing)));
            }

            const auto listed = [](Keys keys, const std::string& key) {
                return std::find(keys.begin(), keys.end(), key) != keys.end();
            };
            std::vector<std::string> unknown;
            for (const std::string& key : block.keys()) {
                if (!key.starts_with('_') && !listed(required, key) && !listed(optional, key) && !listed(ignore, key)) {
                    unknown.push_back(key);
                }
            }
            if (!unknown.empty()) {
                std::ranges::sort(unknown);
                std::vector<std::string> allowed;
                for (const std::string_view key : required) allowed.emplace_back(key);
                for (const std::string_view key : optional) allowed.emplace_back(key);
                fail(std::format("'{}' has unknown key(s): {} (allowed: {})", where, join(unknown), join(allowed)));
            }
        }

        /// @brief Optional member. nullptr if the key is absent
        const json::Value* opt(const json::Value& block, std::string_view key) {
            return block.find(key);
        }

        /// @brief Positive number check
        /// @param v Value in question
        /// @param where Block
        /// @return Returns the positive number
        double positive(const json::Value& v, const std::string& where) {
            if (!v.is_number() || !(v.as_number() > 0.0)) {
                fail(std::format("'{}' must be a positive number, got {}", where, show(v)));
            }
            return v.as_number();
        }

        /// @brief Negative number check
        /// @param v Value in question
        /// @param where Block
        /// @return Returns the negative number
        double non_negative(const json::Value& v, const std::string& where) {
            if (!v.is_number() || !(v.as_number() >= 0.0)) {
                fail(std::format("'{}' must be a non-negative number, got {}", where, show(v)));
            }
            return v.as_number();
        }

        /// @brief A whole number written without a decimal point (3000, not 3000.0 for example), positive unless zero_ok
        std::size_t integer(const json::Value& v, const std::string& where, bool zero_ok = false) {
            const double minimum = zero_ok ? 0.0 : 1.0;
            if (!v.is_integer() || v.as_number() < minimum || v.as_number() > 9.0e15) {
                fail(std::format("'{}' must be a {} integer, got {}", where, zero_ok ? "non-negative" : "positive", show(v)));
            }
            return static_cast<std::size_t>(v.as_number());
        }

        /// @brief Boolean check
        /// @param v Value in question
        /// @param where Location
        /// @return Returns the checked value
        bool boolean(const json::Value& v, const std::string& where) {
            if (!v.is_bool()) {
                fail(std::format("'{}' must be true or false, got {}", where, show(v)));
            }
            return v.as_bool();
        }

        /// @brief String check
        /// @param v Value in question
        /// @param where Location
        /// @return Returns the checked value
        std::string string(const json::Value& v, const std::string& where) {
            if (!v.is_string()) {
                fail(std::format("'{}' must be a string, got {}", where, show(v)));
            }
            return v.as_string();
        }

        /// @brief A string, or nullopt for null
        std::optional<std::string> nullable_string(const json::Value& v, const std::string& where) {
            if (v.is_null()) return std::nullopt;
            return string(v, where);
        }

        Vec3 vec3(const json::Value& v, const std::string& where) {
            if (!v.is_array() || v.size() != 3 || !std::ranges::all_of(v.as_array(), &json::Value::is_number)) {
                fail(std::format("'{}' must be a list of 3 numbers (x, y, z), got {}", where, show(v)));
            }
            return {v.at(0).as_number(), v.at(1).as_number(), v.at(2).as_number()};
        }

        // Blocks

        /// @brief Loads the experiment's integrator schedule
        /// @param v The integrator
        /// @return Returns the integrator schedule (could be 1 as well, if there is no hot-swap routine)
        std::vector<std::string> load_schedule(const json::Value& v) {
            std::vector<std::string> schedule;
            if (v.is_string()) {
                schedule.push_back(v.as_string());
            } else if (v.is_array()) {
                if (v.size() == 0) {
                    fail("'integrator' must not be an empty list");
                }
                for (std::size_t k = 0; k < v.size(); ++k) {
                    schedule.push_back(string(v.at(k), std::format("integrator[{}]", k)));
                }
            } else {
                fail(std::format("'integrator' must be a key such as \"VV4\" or a list of keys, got {}", show(v)));
            }

            for (const std::string& key : schedule) {
                if (integrators::find_integrator(key) == nullptr) {
                    fail(std::format("unknown integrator '{}' (available: {})", key, integrators::registry_keys()));
                }
            }
            return schedule;
        }

        /// @brief Force routine loader
        /// @param v The foruce routine
        /// @return Returns the force routine, which is either direct summation or monopole BH tree
        ForceConfig load_force(const json::Value& v) {
            ForceConfig force;
            if (!v.is_object()) {
                fail(std::format("'force' must be a JSON object such as {{\"method\": \"direct\"}}, got {}", show(v)));
            }

            const json::Value* method = opt(v, "method");
            const std::string name = method ? string(*method, "force.method") : "direct";
            if (name == "direct") {
                force.method = ForceMethod::direct;
                check_block(v, "force", {}, {}, {"method"});
            } else if (name == "barnes_hut") {
                force.method = ForceMethod::barnes_hut;
                check_block(v, "force", {}, {"theta"}, {"method"});
                if (const auto* t = opt(v, "theta")) force.theta = non_negative(*t, "force.theta");
            } else {
                fail(std::format("unknown force method '{}' (available: direct, barnes_hut)", name));
            }
            return force;
        }

        /// @brief Load time
        /// @param v Value of the time integration
        /// @param n_segments Segments in case the routine uses hot-swap schedule
        /// @retun Returns the time setting
        TimeConfig load_time(const json::Value& v, std::size_t n_segments) {
            check_block(v, "time", {"duration", "n_steps", "n_frames"}, {"unit", "unit_name"});

            TimeConfig tm;
            tm.duration = positive(v.at("duration"), "time.duration");
            if (const auto* u = opt(v, "unit")) tm.unit = positive(*u, "time.unit");
            if (const auto* u = opt(v, "unit_name")) tm.unit_name = string(*u, "time.unit_name");
            tm.n_steps = integer(v.at("n_steps"), "time.n_steps");
            tm.n_frames = integer(v.at("n_frames"), "time.n_frames");

            // Every frame must hold a whole number of steps, and every integrator segment a whole number of
            // frames, so that the run ends exactly at t_total and every integrator covers the same time
            if (tm.n_steps % tm.n_frames != 0) {
                fail(std::format("time.n_steps ({}) must be divisible by time.n_frames ({})", tm.n_steps, tm.n_frames));
            }
            if (tm.n_frames % n_segments != 0) {
                fail(std::format("time.n_frames ({}) must be divisible by the number of integrator segments ({})",
                                 tm.n_frames, n_segments));
            }

            tm.t_total = tm.duration * tm.unit;
            tm.dt = tm.t_total / static_cast<double>(tm.n_steps);
            tm.steps_per_frame = tm.n_steps / tm.n_frames;
            tm.frames_per_segment = tm.n_frames / n_segments;
            return tm;
        }

        /// @brief Loads the system of bodies
        /// @param v The generation routine of bodies (either explicit that lists all bodies' parameter manually or procedural)
        /// @return Returns the body config
        BodiesConfig load_bodies(const json::Value& v) {
            if (!v.is_object()) {
                fail(std::format("'bodies' must be a JSON object with a \"type\" key, got {}", json::type_name(v.type())));
            }
            const json::Value* type = opt(v, "type");
            if (type == nullptr) {
                fail("'bodies' is missing the required key(s): type (explicit, plummer or random_sphere)");
            }
            const std::string kind = string(*type, "bodies.type");

            BodiesConfig b;
            if (kind == "explicit") {
                b.type = BodiesType::explicit_list;
                check_block(v, "bodies", {"list"}, {"centre_of_mass_frame"}, {"type"});
                if (const auto* c = opt(v, "centre_of_mass_frame")) b.centre_of_mass_frame = boolean(*c, "bodies.centre_of_mass_frame");

                const json::Value& list = v.at("list");
                if (!list.is_array() || list.size() < 2) {
                    fail("'bodies.list' must hold at least two bodies");
                }
                for (std::size_t k = 0; k < list.size(); ++k) {
                    const std::string where = std::format("bodies.list[{}]", k);
                    const json::Value& body = list.at(k);
                    check_block(body, where, {"m", "r", "v"}, {});
                    b.list.push_back({positive(body.at("m"), where + ".m"),
                                      vec3(body.at("r"), where + ".r"),
                                      vec3(body.at("v"), where + ".v")});
                }
                return b;
            }

            if (kind == "plummer") {
                b.type = BodiesType::plummer;
                check_block(v, "bodies", {"N"}, {"M", "a", "r_cut", "virialise"}, {"type"});
                if (const auto* a = opt(v, "a"); a && !a->is_null()) b.a = positive(*a, "bodies.a");
                if (const auto* r = opt(v, "r_cut")) b.r_cut = positive(*r, "bodies.r_cut");
                if (const auto* q = opt(v, "virialise")) b.virialise = boolean(*q, "bodies.virialise");
            } else if (kind == "random_sphere") {
                b.type = BodiesType::random_sphere;
                check_block(v, "bodies", {"N"}, {"M", "R", "mass_spread", "q_virial"}, {"type"});
                if (const auto* r = opt(v, "R")) b.R = positive(*r, "bodies.R");
                if (const auto* d = opt(v, "mass_spread")) {
                    b.mass_spread = non_negative(*d, "bodies.mass_spread");
                    if (b.mass_spread >= 1.0) {
                        fail(std::format("'bodies.mass_spread' must lie in [0, 1) so that every mass is positive, got {}", show(*d)));
                    }
                }
                if (const auto* q = opt(v, "q_virial")) b.q_virial = positive(*q, "bodies.q_virial");
            } else {
                fail(std::format("unknown bodies type '{}' (available: explicit, plummer, random_sphere)", kind));
            }

            b.N = integer(v.at("N"), "bodies.N");
            if (b.N < 2) {
                fail("'bodies.N' must be at least 2");
            }
            if (const auto* m = opt(v, "M")) b.M = positive(*m, "bodies.M");
            return b;
        }

        /// @brief Loading plotting parameters
        /// @param v Parameters of the configuration
        /// @return Returns the loaded plotting parameters
        PlotConfig load_plots(const json::Value& v) {
            check_block(v, "plots", {},
                        {"enabled", "orbit_3d", "orbit_2d", "h_rel", "p_rel", "l_rel", "max_bodies", "highlight",
                         "log_scale", "format", "dpi", "separate", "show", "title", "width", "row_height"});

            PlotConfig p;
            if (const auto* x = opt(v, "enabled")) p.enabled = boolean(*x, "plots.enabled");
            if (const auto* x = opt(v, "orbit_3d")) p.orbit_3d = boolean(*x, "plots.orbit_3d");
            if (const auto* x = opt(v, "h_rel")) p.h_rel = boolean(*x, "plots.h_rel");
            if (const auto* x = opt(v, "p_rel")) p.p_rel = boolean(*x, "plots.p_rel");
            if (const auto* x = opt(v, "l_rel")) p.l_rel = boolean(*x, "plots.l_rel");
            if (const auto* x = opt(v, "log_scale")) p.log_scale = boolean(*x, "plots.log_scale");
            if (const auto* x = opt(v, "separate")) p.separate = boolean(*x, "plots.separate");
            if (const auto* x = opt(v, "show")) p.show = boolean(*x, "plots.show");
            if (const auto* x = opt(v, "max_bodies")) p.max_bodies = integer(*x, "plots.max_bodies");
            if (const auto* x = opt(v, "dpi")) p.dpi = integer(*x, "plots.dpi");
            if (const auto* x = opt(v, "title")) p.title = nullable_string(*x, "plots.title");
            if (const auto* x = opt(v, "width")) p.width = positive(*x, "plots.width");
            if (const auto* x = opt(v, "row_height")) p.row_height = positive(*x, "plots.row_height");

            // orbit_2d: true is shorthand for ["xy"]; false, null and [] all mean "no projections"
            if (const auto* x = opt(v, "orbit_2d")) {
                p.orbit_2d.clear();
                if (x->is_bool()) {
                    if (x->as_bool()) p.orbit_2d = {"xy"};
                } else if (x->is_array()) {
                    for (std::size_t k = 0; k < x->size(); ++k) {
                        const std::string plane = string(x->at(k), std::format("plots.orbit_2d[{}]", k));
                        if (plane != "xy" && plane != "xz" && plane != "yz") {
                            fail(std::format("unknown projection plane '{}' (available: xy, xz, yz)", plane));
                        }
                        p.orbit_2d.push_back(plane);
                    }
                } else if (!x->is_null()) {
                    fail(std::format("'plots.orbit_2d' must be a list of planes such as [\"xy\", \"xz\"], true or false, got {}", show(*x)));
                }
            }

            // null, or a non-empty list of body numbers counted starting from 1 (the upper bound is
            // checked by the runtime once N is known for certain)
            if (const auto* x = opt(v, "highlight"); x && !x->is_null()) {
                if (!x->is_array() || x->size() == 0) {
                    fail(std::format("'plots.highlight' must be null or a non-empty list of body numbers, got {}", show(*x)));
                }
                std::vector<std::size_t> bodies;
                for (std::size_t k = 0; k < x->size(); ++k) {
                    bodies.push_back(integer(x->at(k), std::format("plots.highlight[{}]", k)));
                }
                p.highlight = std::move(bodies);
            }

            if (const auto* x = opt(v, "format")) {
                p.format = string(*x, "plots.format");
                if (p.format != "png" && p.format != "pdf" && p.format != "svg") {
                    fail(std::format("unknown plot format '{}' (available: png, pdf, svg)", p.format));
                }
            }
            return p;
        }

        /// @brief Load reporting
        /// @param v Parameters
        /// @return Returns the report config
        ReportConfig load_report(const json::Value& v) {
            check_block(v, "report", {}, {"closure"});
            ReportConfig r;
            if (const auto* x = opt(v, "closure")) r.closure = boolean(*x, "report.closure");
            return r;
        }

        /// @brief Load output
        /// @param v Parameters of the output (directories for example)
        /// @returns Returns the loaded config
        OutputConfig load_output(const json::Value& v) {
            check_block(v, "output", {}, {"csv", "plot_dir", "python", "plotter"});
            OutputConfig o;
            if (const auto* x = opt(v, "csv")) {
                if (auto s = nullable_string(*x, "output.csv")) {
                    if (!s->ends_with(".csv")) {
                        fail(std::format("'output.csv' must name a .csv file, got \"{}\"", *s));
                    }
                    o.csv = *s;
                }
            }
            if (const auto* x = opt(v, "plot_dir")) {
                if (auto s = nullable_string(*x, "output.plot_dir")) o.plot_dir = *s;
            }
            if (const auto* x = opt(v, "python")) o.python = nullable_string(*x, "output.python");
            if (const auto* x = opt(v, "plotter")) {
                if (auto s = nullable_string(*x, "output.plotter")) o.plotter = *s;
            }
            return o;
        }

        /// @brief Finally, load the whole experiment config
        /// @param root Root block
        /// @param source Shows where the file lives
        Experiment load(const json::Value& root, const std::filesystem::path& source) {
            check_block(root, "experiment", {"name", "integrator", "time", "bodies"},
                        {"description", "seed", "G", "softening", "force", "plots", "report", "output"});

            Experiment cfg;
            cfg.source = source;
            cfg.name = string(root.at("name"), "name");
            if (const auto* x = opt(root, "description")) cfg.description = string(*x, "description");
            if (const auto* x = opt(root, "seed")) cfg.seed = integer(*x, "seed", true);
            if (const auto* x = opt(root, "G")) cfg.G = positive(*x, "G");
            if (const auto* x = opt(root, "softening")) cfg.softening = non_negative(*x, "softening");

            cfg.schedule = load_schedule(root.at("integrator"));
            if (const auto* x = opt(root, "force")) cfg.force = load_force(*x);
            cfg.time = load_time(root.at("time"), cfg.schedule.size());
            cfg.bodies = load_bodies(root.at("bodies"));
            if (const auto* x = opt(root, "plots")) cfg.plots = load_plots(*x);
            if (const auto* x = opt(root, "report")) cfg.report = load_report(*x);
            if (const auto* x = opt(root, "output")) cfg.output = load_output(*x);

            return cfg;
        }
    }

    /// @brief Reads, checks and completes an experiment file
    /// @param path The JSON file itself
    /// @throws ExperimentError Error with a message that names the guilty
    ///         file and the key
    /// @return Returns the experiment with all defaults and derived quantities filled in
    Experiment load_experiment(const json::Value& root, const std::filesystem::path& source) {
        try {
            return load(root, source);
        } catch (const ExperimentError& e) {
            if (source.empty()) throw;
            throw ExperimentError(std::format("{}: {}", source.string(), e.what()));
        }
    }

    /// @brief Checks and completes an experiment given as a JSON value
    /// @param root The experiment object
    /// @param source Name used in error messages and stored in Experiment::source
    /// @return Returns the experiment with all defaults and derived quantities filled in
    Experiment load_experiment(const std::filesystem::path& path) {
        return load_experiment(json::parse_file(path), path);
    }

    /// @brief Name of a force method as written in the JSON file
    /// @param method Force method, which is either direct or barnes-hut
    std::string_view force_method_name(ForceMethod method) {
        return method == ForceMethod::direct ? "direct" : "barnes_hut";
    }

    /// @brief System generation types
    /// @param type System generation mechanism, which could be explicit, plummer or random_sphere
    std::string_view bodies_type_name(BodiesType type) {
        switch (type) {
            case BodiesType::explicit_list: return "explicit";
            case BodiesType::plummer: return "plummer";
            case BodiesType::random_sphere: return "random_sphere";
        }
        return "unknown";
    }

    /// @brief The resolved plot settings as a JSON object
    /// @plots The plots themselves
    json::Value plots_to_json(const PlotConfig& p) {
        json::Value planes = json::Value::array();
        for (const std::string& plane : p.orbit_2d) planes.push_back(plane);

        json::Value highlight;
        if (p.highlight) {
            highlight = json::Value::array();
            for (const std::size_t k : *p.highlight) highlight.push_back(k);
        }

        json::Value out = json::Value::object();
        out.set("orbit_3d", p.orbit_3d)
           .set("orbit_2d", std::move(planes))
           .set("h_rel", p.h_rel)
           .set("p_rel", p.p_rel)
           .set("l_rel", p.l_rel)
           .set("max_bodies", p.max_bodies)
           .set("highlight", std::move(highlight))
           .set("log_scale", p.log_scale)
           .set("format", p.format)
           .set("dpi", p.dpi)
           .set("separate", p.separate)
           .set("show", p.show)
           .set("title", p.title ? json::Value(*p.title) : json::Value())
           .set("width", p.width)
           .set("row_height", p.row_height);
        return out;
    }
}
