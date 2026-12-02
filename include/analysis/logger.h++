//
// Created by Mykyta Khomiakov on 02/12/2026.
//

#ifndef MAIN_LOGGER_H
#define MAIN_LOGGER_H

#include <array>
#include <cstddef>
#include <filesystem>
#include <iostream>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "helpers/Vec3.h++"
#include "helpers/object.h++"

/// @brief Port of the notebook's logger (cell "Loggers and Plotters", 08/11/26).
/// @details The log of one run holds a single table with ONE ROW PER STORED FRAME and the columns
///              t | H | P_abs | L_abs | H_rel | P_rel | L_rel | x_1 | y_1 | z_1 | ... | x_N | y_N | z_N
///          where
///              t                    – simulated time of the frame
///              H                    – absolute Hamiltonian (total energy), T + V
///              P_abs, L_abs         – norms of the total linear and angular momentum vectors
///              H_rel, P_rel, L_rel  – relative errors with respect to t = 0, computed when the row is logged
///              x_k, y_k, z_k        – displacement of body k
///
///          The table is stored as one flat, row-major std::vector<double> (row r, column c sits at
///          table[r * n_columns() + c]). This is the same memory layout as the notebook's 2D NumPy
///          array, so it maps one-to-one onto a CSV file for the Python plotters.
///          The table is preallocated for the whole run, so logging a frame never reallocates.
namespace data_analysis {

    /// @brief Names of the scalar columns of the log table, in the order in which they are stored.
    ///        The displacement columns x_k, y_k, z_k of every body follow after them.
    inline constexpr std::array<std::string_view, 7> log_scalar_columns = {
        "t", "H", "P_abs", "L_abs", "H_rel", "P_rel", "L_rel"
    };
    inline constexpr std::size_t n_scalar_columns = log_scalar_columns.size();

    /// @brief The log of one run (the notebook's log dictionary)
    struct Log {
        std::vector<double> table;                                  // flat row-major table, NaN marks rows not yet written
        std::vector<std::string> columns;                           // header of the table (one name per column)
        std::unordered_map<std::string, std::size_t> index;         // column name -> column number
        std::size_t n_rows = 0;                                     // number of rows written so far
        std::size_t N = 0;                                          // number of bodies
        double G = 0.0, e = 0.0;                                    // constants reused for every frame
        double H_0 = 0.0;                                           // references of the relative errors
        Vec3 P_0, L_0;                                              // (vectors: p_rel and l_rel need the direction)
        double P_scale = 0.0, L_scale = 0.0;                        // fall-back references for P_0 = 0 or L_0 = 0
        std::vector<std::pair<std::size_t, std::string>> segments;  // (first row, label) of every integrator segment

        /// @brief Number of columns of the table (7 + 3N)
        [[nodiscard]] std::size_t n_columns() const { return columns.size(); }

        /// @brief Number of rows the table was allocated for (n_frames + 1)
        [[nodiscard]] std::size_t capacity() const { return columns.empty() ? 0 : table.size() / columns.size(); }
    };

    /// @brief Create the log of a run and record the initial state (row 0) in it.
    /// @param G The constant of the gravitational attraction
    /// @param e The softening factor. It is stored in the log and reused for every later frame, so that H is
    ///          always evaluated with the same softening as the forces.
    /// @param objects A list of bodies
    /// @param n_frames Number of frames to log after the initial state; the table therefore has n_frames + 1 rows
    /// @param t Simulated time of the initial state
    /// @throws std::invalid_argument if H_0 = 0 (the relative Hamiltonian error would be undefined)
    /// @return Returns the new log with row 0 already written
    Log init_log(double G, double e, const Object& objects, std::size_t n_frames, double t = 0.0);

    /// @brief Record the current state of the system as the next row of the table.
    /// @param log The log created by init_log
    /// @param objects A list of bodies (the state to be logged)
    /// @param t Simulated time of the state
    /// @throws std::out_of_range if the log is full
    /// @throws std::invalid_argument if the number of bodies differs from the one the log was created for
    void log_state(Log& log, const Object& objects, double t);

    /// @brief Mark the start of a new integrator segment (used by the hot-swap schedules).
    /// @param log The log created by init_log
    /// @param label Name of the integrator that takes over (e.g. "VV4")
    /// @details The segment starts at the LAST logged row: that row is the state handed over to the new integrator.
    void log_segment(Log& log, std::string label);

    /// @brief The rows written so far (a view, not a copy).
    /// @param log The log created by init_log
    /// @details Row-major with a stride of log.n_columns(). Every accessor below works on this part only,
    ///          so a log can be inspected even if the run was interrupted half-way.
    /// @return Returns a read-only span over the first n_rows rows
    std::span<const double> log_rows(const Log& log);

    /// @brief One column of the table by name, e.g. log_column(log, "H_rel")
    /// @param log The log created by init_log
    /// @param name Column name (see log.columns)
    /// @details A column is strided in a row-major table, so unlike the notebook this returns a copy.
    /// @throws std::invalid_argument if the column does not exist
    /// @return Returns the values of the column over the rows written so far
    std::vector<double> log_column(const Log& log, std::string_view name);

    /// @brief Trajectories of all bodies, in the layout used in Experiments 1 to 3
    /// @param log The log created by init_log
    /// @details traj[k][f] is the displacement of body k (counted from 0) at frame f,
    ///          the equivalent of the notebook's (N, rows, 3) array.
    /// @return Returns the trajectories over the rows written so far
    std::vector<std::vector<Vec3>> log_trajectories(const Log& log);

    /// @brief Short printed summary of a finished log (the same quantities that Experiments 1 to 3 print)
    /// @param log The log created by init_log
    /// @param os Output stream (std::cout by default)
    /// @throws std::logic_error if no rows have been written
    void log_summary(const Log& log, std::ostream& os = std::cout);

    /// @brief Write the rows logged so far to a CSV file, for the Python plotters.
    /// @param log The log created by init_log
    /// @param path Destination file, e.g. "results/plummer_vv4.csv". Missing parent folders are created
    ///             and an existing file is overwritten.
    /// @details The first line is the header (log.columns), followed by one line per logged row, so the file
    ///          loads directly with pandas.read_csv or np.genfromtxt(..., names=True, delimiter=",").
    ///          Values are written in the shortest form that reads back to the exact same double, so nothing
    ///          is lost in the round trip. Only the first n_rows rows are written: an interrupted run still
    ///          produces a valid file.
    ///          If the log has integrator segments (log_segment), they are written next to it as
    ///          "<stem>_segments.csv" with the columns row,t,label.
    /// @throws std::runtime_error if a file cannot be opened or written
    void log_to_csv(const Log& log, const std::filesystem::path& path);
}

#endif //MAIN_LOGGER_H
