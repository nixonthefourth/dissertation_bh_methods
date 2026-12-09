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

namespace data_analysis {

    /// @brief Names of the scalar-value columns of the log table, in the order in which they are stored.
    ///        The displacement columns x_k, y_k, z_k of every body follow after them.
    inline constexpr std::array<std::string_view, 7> log_scalar_columns = {
        "t", "H", "P_abs", "L_abs", "H_rel", "P_rel", "L_rel"
    };
    inline constexpr std::size_t n_scalar_columns = log_scalar_columns.size();

    /// @brief The log of one run
    struct Log {
        std::vector<double> table; // flat row-major table, NaN marks rows not yet written
        std::vector<std::string> columns; // header of the table (one name per column)
        std::unordered_map<std::string, std::size_t> index; // column name to column number
        std::size_t n_rows = 0; // number of rows written so far
        std::size_t N = 0; // number of bodies
        double G = 0.0, e = 0.0; // constants reused for every frame
        double H_0 = 0.0;  // references of the relative errors
        Vec3 P_0, L_0; // (vectors: p_rel and l_rel need the direction)
        double P_scale = 0.0, L_scale = 0.0; // fall-back references for P_0 = 0 or L_0 = 0
        std::vector<std::pair<std::size_t, std::string>> segments; // (first row, label) of every integrator segment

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
    /// @param n_frames Number of frames to log after the initial state; the table therefore has a structure of
    ///                 n_frames + 1 rows
    /// @param t Simulated time
    /// @throws std::invalid_argument if H_0 = 0 (the relative Hamiltonian error would be undefined)
    /// @return Returns the new log with row 0 already written
    Log init_log(double G, double e, const Object& objects, std::size_t n_frames, double t = 0.0);

    /// @brief Record the current state of the system as the next row of the table.
    /// @param log The log created by init_log
    /// @param objects A list of bodies (the state itself that will be logged)
    /// @param t Simulated time of the state
    /// @throws std::out_of_range if the log is full
    /// @throws std::invalid_argument if the number of bodies differs from the one the log was created for
    void log_state(Log& log, const Object& objects, double t);

    /// @brief Mark the start of a new integrator segment (used for the hot-swap schedules).
    /// @param log The log created by init_log
    /// @param label Name of the integrator that takes over
    /// @details The segment starts at the last logged row: that row is the state handed over to the new integrator.
    void log_segment(Log& log, std::string label);

    /// @brief The read-only rows written so far.
    /// @param log The log created by init_log
    /// @details Row-major with a stride of log.n_columns(). Every acessing parameter below works on this part only,
    ///          so a log can be inspected even if the run was interrupted half-way.
    /// @return Returns a read-only span over the first n_rows rows
    std::span<const double> log_rows(const Log& log);

    /// @brief One column of the table by name
    /// @param log The log created by init_log
    /// @param name Column name
    /// @details A column is strided in a row-major table, so unlike the notebook this returns a copy.
    /// @throws std::invalid_argument if the column does not exist
    /// @return Returns the values of the column over the rows written so far
    std::vector<double> log_column(const Log& log, std::string_view name);

    /// @brief Trajectories of all bodies
    /// @param log The log created by init_log
    /// @details traj[k][f] is the displacement of a body k (counted from 0) at frame f
    /// @return Returns the trajectories over the rows written so far
    std::vector<std::vector<Vec3>> log_trajectories(const Log& log);

    /// @brief Short printed summary of a finished log
    /// @param log The log created by init_log
    /// @param os Output stream (std::cout by default)
    /// @throws std::logic_error if no rows have been written
    void log_summary(const Log& log, std::ostream& os = std::cout);

    /// @brief Write the rows logged so far to a CSV file so that Python plotters can access them
    /// @param log The log created by init_log
    /// @param path Destination file. Missing parent folders are created
    ///             and an existing file is overwritten.
    /// @details The first line is the header (log.columns), followed by one line per logged row.
    ///          "{}" formats a double in its shortest form, so the file reads back exactly.
    ///          Occurring segments go to "<stem>_segments.csv" with the columns row,t,label.
    /// @throws std::runtime_error if a file cannot be opened or written
    void log_to_csv(const Log& log, const std::filesystem::path& path);
}

#endif //MAIN_LOGGER_H
