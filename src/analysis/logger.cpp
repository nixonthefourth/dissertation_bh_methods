//
// Created by Mykyta Khomiakov on 02/12/2026.
//

#include "./analysis/logger.h++"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <iterator>
#include <limits>
#include <stdexcept>

#include "helpers/object.h++"
#include "helpers/verificators.h++"

namespace data_analysis {
    /// @brief Create the log of a run and record the initial state (row 0) in it.
    /// @param G The constant of the gravitational attraction
    /// @param e The softening factor. It is stored in the log and reused for every later frame, so that H is
    ///          always evaluated with the same softening as the forces.
    /// @param objects A list of bodies
    /// @param n_frames Number of frames to log after the initial state; the table therefore has n_frames + 1 rows
    /// @param t Simulated time of the initial state
    /// @throws std::invalid_argument if H_0 = 0 (the relative Hamiltonian error would be undefined)
    /// @return Returns the new log with row 0 already written
    Log init_log(double G, double e, const Object& objects, std::size_t n_frames, double t) {
        const std::size_t N = objects.size();

        // Absolute Conservation References
        // The state at t = 0 is the reference for every relative error. If P_0 or L_0 is exactly
        // zero (as in a centre-of-mass frame), p_rel and l_rel fall back on the characteristic size
        // of the individual momenta, p_scale and l_scale, which are therefore stored as well.
        const verify::ConservationState HPL = verify::conservation_state(objects, G, e);

        // A relative energy error is undefined for H_0 = 0 (e.g. an exactly parabolic system), since
        // h_rel divides by |H_0|. It is caught here rather than producing a column of infinities.
        if (std::abs(HPL.H) == 0) {
            throw std::invalid_argument("H_0 = 0: the relative Hamiltonian error |H_n - H_0| / |H_0| is undefined");
        }

        Log log;

        // Column names: the scalar columns followed by x_k, y_k, z_k of every body (bodies numbered from 1,
        // as in the plot legends of the experiments)
        log.columns.reserve(n_scalar_columns + 3 * N);
        for (const std::string_view name : log_scalar_columns) {
            log.columns.emplace_back(name);
        }
        for (std::size_t k = 0; k < N; ++k) {
            log.columns.push_back("x_" + std::to_string(k + 1));
            log.columns.push_back("y_" + std::to_string(k + 1));
            log.columns.push_back("z_" + std::to_string(k + 1));
        }

        // Column name -> column number
        for (std::size_t c = 0; c < log.columns.size(); ++c) {
            log.index.emplace(log.columns[c], c);
        }

        // Preallocated table, NaN marks rows not yet written
        log.table.assign((n_frames + 1) * log.columns.size(), std::numeric_limits<double>::quiet_NaN());

        log.N = N;
        log.G = G;
        log.e = e;
        log.H_0 = HPL.H;
        log.P_0 = HPL.P;
        log.L_0 = HPL.L;
        log.P_scale = verify::p_scale(objects);
        log.L_scale = verify::l_scale(objects);

        log_state(log, objects, t);     // row 0: relative errors are zero by definition

        return log;
    }

    /// @brief Record the current state of the system as the next row of the table.
    /// @param log The log created by init_log
    /// @param objects A list of bodies (the state to be logged)
    /// @param t Simulated time of the state
    /// @throws std::out_of_range if the log is full
    /// @throws std::invalid_argument if the number of bodies differs from the one the log was created for
    void log_state(Log& log, const Object& objects, double t) {
        const std::size_t row = log.n_rows;
        if (row >= log.capacity()) {
            throw std::out_of_range(std::format("the log is full: it was created for {} rows", log.capacity()));
        }
        if (objects.size() != log.N) {
            throw std::invalid_argument(std::format("the log was created for {} bodies, but {} were passed",
                                                    log.N, objects.size()));
        }

        // Absolute conserved quantities, evaluated with the EXACT pair sums of the conservation helpers
        // (never with the tree), so that runs with different force routines are judged on the true H
        const verify::ConservationState HPL = verify::conservation_state(objects, log.G, log.e);

        // Relative errors, computed alongside the absolute values and stored in the same row
        const double h_r = verify::h_rel(log.H_0, HPL.H);
        const double p_r = verify::p_rel(log.P_0, HPL.P, log.P_scale);
        const double l_r = verify::l_rel(log.L_0, HPL.L, log.L_scale);

        double* out = log.table.data() + row * log.n_columns();

        // Scalar part of the row (same order as log_scalar_columns)
        out[0] = t;
        out[1] = HPL.H;
        out[2] = norm(HPL.P);
        out[3] = norm(HPL.L);
        out[4] = h_r;
        out[5] = p_r;
        out[6] = l_r;

        // Displacements: x_1, y_1, z_1, x_2, ... (body-major order, as in the notebook)
        double* r = out + n_scalar_columns;
        for (std::size_t k = 0; k < log.N; ++k) {
            r[3 * k + 0] = objects.dx[k];
            r[3 * k + 1] = objects.dy[k];
            r[3 * k + 2] = objects.dz[k];
        }

        ++log.n_rows;
    }

    /// @brief Mark the start of a new integrator segment (used by the hot-swap schedules).
    /// @param log The log created by init_log
    /// @param label Name of the integrator that takes over (e.g. "VV4")
    /// @details The segment starts at the LAST logged row: that row is the state handed over to the new integrator.
    void log_segment(Log& log, std::string label) {
        const std::size_t first_row = log.n_rows > 0 ? log.n_rows - 1 : 0;      // max(n_rows - 1, 0) without unsigned underflow
        log.segments.emplace_back(first_row, std::move(label));
    }

    /// @brief The rows written so far (a view, not a copy).
    /// @param log The log created by init_log
    /// @details Row-major with a stride of log.n_columns(). Every accessor below works on this part only,
    ///          so a log can be inspected even if the run was interrupted half-way.
    /// @return Returns a read-only span over the first n_rows rows
    std::span<const double> log_rows(const Log& log) {
        return std::span<const double>(log.table).first(log.n_rows * log.n_columns());
    }

    /// @brief One column of the table by name, e.g. log_column(log, "H_rel")
    /// @param log The log created by init_log
    /// @param name Column name (see log.columns)
    /// @details A column is strided in a row-major table, so unlike the notebook this returns a copy.
    /// @throws std::invalid_argument if the column does not exist
    /// @return Returns the values of the column over the rows written so far
    std::vector<double> log_column(const Log& log, std::string_view name) {
        const auto it = log.index.find(std::string(name));
        if (it == log.index.end()) {
            throw std::invalid_argument(std::format("the log has no column named \"{}\"", name));
        }

        const std::size_t c = it->second;
        const std::size_t stride = log.n_columns();
        const std::span<const double> rows = log_rows(log);

        std::vector<double> column(log.n_rows);
        for (std::size_t row = 0; row < log.n_rows; ++row) {
            column[row] = rows[row * stride + c];
        }

        return column;
    }

    /// @brief Trajectories of all bodies, in the layout used in Experiments 1 to 3
    /// @param log The log created by init_log
    /// @details traj[k][f] is the displacement of body k (counted from 0) at frame f,
    ///          the equivalent of the notebook's (N, rows, 3) array.
    /// @return Returns the trajectories over the rows written so far
    std::vector<std::vector<Vec3>> log_trajectories(const Log& log) {
        const std::size_t stride = log.n_columns();
        const std::span<const double> rows = log_rows(log);

        std::vector<std::vector<Vec3>> traj(log.N, std::vector<Vec3>(log.n_rows));
        for (std::size_t row = 0; row < log.n_rows; ++row) {
            const double* r = rows.data() + row * stride + n_scalar_columns;
            for (std::size_t k = 0; k < log.N; ++k) {
                traj[k][row] = {r[3 * k + 0], r[3 * k + 1], r[3 * k + 2]};
            }
        }

        return traj;
    }

    /// @brief Largest value ignoring NaNs (the equivalent of np.nanmax; NaN only if every value is NaN)
    static double nan_max(const std::vector<double>& values) {
        double m = std::numeric_limits<double>::quiet_NaN();
        for (const double v : values) {
            m = std::fmax(m, v);    // fmax returns the non-NaN argument if only one of them is NaN
        }
        return m;
    }

    /// @brief Short printed summary of a finished log (the same quantities that Experiments 1 to 3 print)
    /// @param log The log created by init_log
    /// @param os Output stream (std::cout by default)
    /// @throws std::logic_error if no rows have been written
    void log_summary(const Log& log, std::ostream& os) {
        if (log.n_rows == 0) {
            throw std::logic_error("log_summary: the log has no rows");
        }

        const std::vector<double> H_rel = log_column(log, "H_rel");
        const std::vector<double> P_rel = log_column(log, "P_rel");
        const std::vector<double> L_rel = log_column(log, "L_rel");

        os << std::format("H_0 = {:.6f}, |P_0| = {:.1e}, |L_0| = {:.1e}\n",
                          log.H_0, norm(log.P_0), norm(log.L_0));
        os << std::format("max H_rel = {:.3e}, max P_rel = {:.3e}, max L_rel = {:.3e}, final H_rel = {:.3e}\n",
                          nan_max(H_rel), nan_max(P_rel), nan_max(L_rel), H_rel.back());
    }

    /// @brief Opens a CSV file for writing, creating any missing parent folders
    static std::ofstream open_csv(const std::filesystem::path& path) {
        if (path.has_parent_path()) {
            std::filesystem::create_directories(path.parent_path());
        }
        std::ofstream file(path, std::ios::out | std::ios::trunc);
        if (!file) {
            throw std::runtime_error(std::format("log_to_csv: cannot open \"{}\" for writing", path.string()));
        }
        return file;
    }

    /// @brief Quotes a CSV field if it contains a comma, a quote or a line break (RFC 4180)
    static std::string csv_field(std::string_view s) {
        if (s.find_first_of(",\"\r\n") == std::string_view::npos) {
            return std::string(s);
        }
        std::string quoted = "\"";
        for (const char ch : s) {
            if (ch == '"') quoted += '"';   // a quote inside a quoted field is doubled
            quoted += ch;
        }
        quoted += '"';
        return quoted;
    }

    /// @brief Write the rows logged so far to a CSV file, for the Python plotters.
    /// @param log The log created by init_log
    /// @param path Destination file, e.g. "results/plummer_vv4.csv". Missing parent folders are created
    ///             and an existing file is overwritten.
    /// @details The first line is the header (log.columns), followed by one line per logged row.
    ///          "{}" formats a double in its shortest round-trip form, so the file reads back exactly.
    ///          Segments, if any, go to "<stem>_segments.csv" with the columns row,t,label.
    /// @throws std::runtime_error if a file cannot be opened or written
    void log_to_csv(const Log& log, const std::filesystem::path& path) {
        std::ofstream file = open_csv(path);

        const std::size_t stride = log.n_columns();
        const std::span<const double> rows = log_rows(log);

        // One line is built in a reusable buffer and written in one go, which is much faster than
        // streaming every value separately with operator<< for large N
        std::string line;

        // Header
        for (std::size_t c = 0; c < stride; ++c) {
            if (c > 0) line += ',';
            line += csv_field(log.columns[c]);
        }
        line += '\n';
        file.write(line.data(), static_cast<std::streamsize>(line.size()));

        // Rows
        for (std::size_t row = 0; row < log.n_rows; ++row) {
            line.clear();
            const double* r = rows.data() + row * stride;
            for (std::size_t c = 0; c < stride; ++c) {
                if (c > 0) line += ',';
                std::format_to(std::back_inserter(line), "{}", r[c]);
            }
            line += '\n';
            file.write(line.data(), static_cast<std::streamsize>(line.size()));
        }

        file.flush();
        if (!file) {
            throw std::runtime_error(std::format("log_to_csv: writing \"{}\" failed", path.string()));
        }

        // Integrator segments of a hot-swap run, as a small side file
        if (!log.segments.empty()) {
            std::filesystem::path seg_path = path;
            seg_path.replace_filename(path.stem().string() + "_segments" + path.extension().string());

            std::ofstream seg = open_csv(seg_path);
            seg << "row,t,label\n";
            for (const auto& [first_row, label] : log.segments) {
                const double t = first_row < log.n_rows ? rows[first_row * stride]
                                                        : std::numeric_limits<double>::quiet_NaN();
                seg << std::format("{},{},{}\n", first_row, t, csv_field(label));
            }

            seg.flush();
            if (!seg) {
                throw std::runtime_error(std::format("log_to_csv: writing \"{}\" failed", seg_path.string()));
            }
        }
    }
}
