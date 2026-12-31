#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include <ruckig/calculator.hpp>
#include <ruckig/error.hpp>
#include <ruckig/input_parameter.hpp>
#include <ruckig/output_parameter.hpp>
#include <ruckig/trajectory.hpp>

#ifndef RUCKIG_ENABLE_TIMING
#define RUCKIG_ENABLE_TIMING 1
#endif


namespace ruckig {

//! Main interface for the Ruckig algorithm
template<size_t DOFs = 0, template<class, size_t> class CustomVector = StandardVector, bool throw_error = false>
class Ruckig {
    //! Current input, only for comparison for recalculation
    InputParameter<DOFs, CustomVector> current_input;

    //! Flag that indicates if the current_input was properly initialized
    bool current_input_initialized {false};

    //! Track uniform-step update counts to avoid long-horizon output.time accumulation drift
    size_t time_step_count {0};
    double tracked_delta_time {0.0};
    double tracked_output_time {0.0};
    bool time_tracking_active {false};

    //! Per-DoF segment hint for fast monotonic trajectory sampling
    StandardVector<uint8_t, DOFs> segment_hints {};

    void reset_segment_hints() {
        std::fill(segment_hints.begin(), segment_hints.end(), static_cast<uint8_t>(0));
    }

    Result step_output(OutputParameter<DOFs, CustomVector>& output, Result active_result) {
        if (!std::isfinite(output.time)) {
            if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                throw RuckigError("output time parameter " + std::to_string(output.time) + " should be a finite number.");
#else
                static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
            }
            return Result::ErrorInvalidInput;
        }

        const size_t old_section = output.new_section;
        if (time_tracking_active && output.time == tracked_output_time && delta_time == tracked_delta_time) {
            ++time_step_count;
            output.time = static_cast<double>(time_step_count) * delta_time;
            tracked_output_time = output.time;
        } else {
            time_tracking_active = false;
            output.time += delta_time;
        }

        const double dur = output.trajectory.get_duration();
        bool is_finished = false;
        if (current_input.duration_discretization == DurationDiscretization::Discrete) {
            const double n_steps = (dur > 0.0) ? std::round(dur / delta_time) : 0.0;
            const double finished_tol = std::min(
                std::max(4.0, n_steps) * std::numeric_limits<double>::epsilon() * std::max(1.0, dur),
                1e-3 * delta_time
            );
            is_finished = (output.time >= dur - finished_tol);
            if (is_finished && std::abs(output.time - dur) <= finished_tol) {
                output.time = dur;
            }
        } else {
            is_finished = (output.time >= dur);
        }

        output.trajectory.at_time_with_hint(output.time, output.new_position, output.new_velocity, output.new_acceleration, output.new_jerk, output.new_section, segment_hints.data(), segment_hints.size());
        output.did_section_change = (output.new_section > old_section);  // Report only forward section changes

        output.pass_to_input(current_input);

        if (is_finished) {
            return Result::Finished;
        }

        return active_result;
    }

public:
    //! Calculator for new trajectories
    Calculator<DOFs, CustomVector> calculator;

    //! Max number of intermediate waypoints
    const size_t max_number_of_waypoints;

    //! Degrees of freedom
    const size_t degrees_of_freedom;

    //! Time step between updates (cycle time) in [s]
    double delta_time {0.0};

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Ruckig():
        max_number_of_waypoints(0),
        degrees_of_freedom(DOFs),
        delta_time(-1.0)
    {
    }

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Ruckig(double delta_time):
        max_number_of_waypoints(0),
        degrees_of_freedom(DOFs),
        delta_time(delta_time)
    {
    }

#if defined WITH_CLOUD_CLIENT
    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Ruckig(double delta_time, size_t max_number_of_waypoints):
        current_input(InputParameter<DOFs, CustomVector>(max_number_of_waypoints)),
        calculator(Calculator<DOFs, CustomVector>(max_number_of_waypoints)),
        max_number_of_waypoints(max_number_of_waypoints),
        degrees_of_freedom(DOFs),
        delta_time(delta_time)
    {
    }
#endif

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Ruckig(size_t dofs):
        current_input(InputParameter<DOFs, CustomVector>(dofs)),
        segment_hints(dofs, static_cast<uint8_t>(0)),
        calculator(Calculator<DOFs, CustomVector>(dofs)),
        max_number_of_waypoints(0),
        degrees_of_freedom(dofs),
        delta_time(-1.0)
    {
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Ruckig(size_t dofs, double delta_time):
        current_input(InputParameter<DOFs, CustomVector>(dofs)),
        segment_hints(dofs, static_cast<uint8_t>(0)),
        calculator(Calculator<DOFs, CustomVector>(dofs)),
        max_number_of_waypoints(0),
        degrees_of_freedom(dofs),
        delta_time(delta_time)
    {
    }

#if defined WITH_CLOUD_CLIENT
    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Ruckig(size_t dofs, double delta_time, size_t max_number_of_waypoints):
        current_input(InputParameter<DOFs, CustomVector>(dofs, max_number_of_waypoints)),
        segment_hints(dofs, static_cast<uint8_t>(0)),
        calculator(Calculator<DOFs, CustomVector>(dofs, max_number_of_waypoints)),
        max_number_of_waypoints(max_number_of_waypoints),
        degrees_of_freedom(dofs),
        delta_time(delta_time)
    {
    }
#endif

    //! Reset the instance (e.g. to force a new calculation in the next update)
    void reset() {
        current_input_initialized = false;
        time_step_count = 0;
        tracked_delta_time = 0.0;
        tracked_output_time = 0.0;
        time_tracking_active = false;
        reset_segment_hints();
        calculator.reset();
    }

    //! Filter intermediate positions based on a threshold distance for each DoF
    template<class T> using Vector = CustomVector<T, DOFs>;
    std::vector<Vector<double>> filter_intermediate_positions(const InputParameter<DOFs, CustomVector>& input, const Vector<double>& threshold_distance) const {
        if constexpr (DOFs == 0) {
            if (degrees_of_freedom != input.degrees_of_freedom
                || degrees_of_freedom != static_cast<size_t>(threshold_distance.size())
                || degrees_of_freedom != static_cast<size_t>(input.current_position.size())
                || degrees_of_freedom != static_cast<size_t>(input.target_position.size())) {
#if RUCKIG_HAS_EXCEPTIONS
                throw RuckigError("mismatch in degrees of freedom (vector size).");
#else
                return {};
#endif
            }
            for (const auto& wp : input.intermediate_positions) {
                if (degrees_of_freedom != static_cast<size_t>(wp.size())) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("mismatch in degrees of freedom (vector size).");
#else
                    return {};
#endif
                }
            }
        }

        if (input.intermediate_positions.empty()) {
            return input.intermediate_positions;
        }

        const size_t n_waypoints = input.intermediate_positions.size();
        std::vector<bool> is_active;
        is_active.resize(n_waypoints);
        for (size_t i = 0; i < n_waypoints; ++i) {
            is_active[i] = true;
        }

        size_t start = 0;
        size_t end = start + 2;
        for (; end < n_waypoints + 2; ++end) {
            const auto pos_start = (start == 0) ? input.current_position : input.intermediate_positions[start - 1];
            const auto pos_end = (end == n_waypoints + 1) ? input.target_position : input.intermediate_positions[end - 1];

            // Check for all intermediate positions
            bool are_all_below {true};
            for (size_t current = start + 1; current < end; ++current) {
                const auto pos_current = input.intermediate_positions[current - 1];

                // Is there a point t on the line that holds the threshold?
                double t_start_max = 0.0;
                double t_end_min = 1.0;
                for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                    const double thresh = threshold_distance[dof];
                    if (std::isnan(thresh) || thresh < 0.0
                        || std::isnan(pos_start[dof]) || std::isnan(pos_end[dof]) || std::isnan(pos_current[dof])) {
                        are_all_below = false;
                        break;
                    }
                    const double diff = pos_end[dof] - pos_start[dof];
                    const double scale = std::max(std::abs(pos_start[dof]), std::abs(pos_end[dof]));
                    const double diff_tol = std::numeric_limits<double>::epsilon() * std::max(scale, std::numeric_limits<double>::min());
                    if (std::abs(diff) <= diff_tol) {
                        if (!(std::abs(pos_current[dof] - pos_start[dof]) <= thresh)) {
                            are_all_below = false;
                            break;
                        }
                        continue;
                    }
                    const double h0 = (pos_current[dof] - pos_start[dof]) / diff;
                    const double t_start = h0 - thresh / std::abs(diff);
                    const double t_end = h0 + thresh / std::abs(diff);
                    if (!std::isfinite(t_start) || !std::isfinite(t_end)) {
                        if (!(std::abs(pos_current[dof] - pos_start[dof]) <= thresh)) {
                            are_all_below = false;
                            break;
                        }
                        continue;
                    }

                    t_start_max = std::max(t_start, t_start_max);
                    t_end_min = std::min(t_end, t_end_min);

                    if (!(t_start_max <= t_end_min)) {
                        are_all_below = false;
                        break;
                    }
                }
                if (!are_all_below) {
                    break;
                }
            }

            is_active[end - 2] = !are_all_below;
            if (!are_all_below) {
                start = end - 1;
            }
        }

        std::vector<Vector<double>> filtered_positions;
        filtered_positions.reserve(n_waypoints);
        for (size_t i = 0; i < n_waypoints; ++i) {
            if (is_active[i]) {
                filtered_positions.push_back(input.intermediate_positions[i]);
            }
        }

        return filtered_positions;
    }

    //! Validate the input as well as the Ruckig instance for trajectory calculation
    template<bool throw_validation_error = (RUCKIG_HAS_EXCEPTIONS != 0)>
    bool validate_input(const InputParameter<DOFs, CustomVector>& input, bool check_current_state_within_limits = false, bool check_target_state_within_limits = true) const {
        if constexpr (DOFs == 0) {
            if (degrees_of_freedom != input.degrees_of_freedom) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("mismatch in degrees of freedom (vector size).");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }
        }

        if (!input.template validate<throw_validation_error>(check_current_state_within_limits, check_target_state_within_limits)) {
            return false;
        }

        if (!input.intermediate_positions.empty() && input.control_interface == ControlInterface::Position) {
            if (input.intermediate_positions.size() > max_number_of_waypoints) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("The number of intermediate positions " + std::to_string(input.intermediate_positions.size()) + " exceeds the maximum number of waypoints " + std::to_string(max_number_of_waypoints) + ".");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }
        }

        if ((!std::isfinite(delta_time) || delta_time <= 0.0) && input.duration_discretization != DurationDiscretization::Continuous) {
            if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                throw RuckigError("delta time (control rate) parameter " + std::to_string(delta_time) + " should be larger than zero.");
#else
                static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
            }
            return false;
        }

        return true;
    }

    //! Calculate a new trajectory for the given input
    Result calculate(const InputParameter<DOFs, CustomVector>& input, Trajectory<DOFs, CustomVector>& trajectory) {
        bool was_interrupted {false};
        return calculate(input, trajectory, was_interrupted);
    }

    //! Calculate a new trajectory for the given input and check for interruption
    Result calculate(const InputParameter<DOFs, CustomVector>& input, Trajectory<DOFs, CustomVector>& trajectory, bool& was_interrupted) {
        if constexpr (DOFs == 0) {
            if (degrees_of_freedom != input.degrees_of_freedom || degrees_of_freedom != trajectory.degrees_of_freedom) {
                if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("mismatch in degrees of freedom (vector size).");
#else
                    static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                }
                return Result::ErrorInvalidInput;
            }
        }

        if (!validate_input<throw_error>(input, false, true)) {
            return Result::ErrorInvalidInput;
        }

        return calculator.template calculate<throw_error>(input, trajectory, delta_time, was_interrupted);
    }

    //! Advance the active trajectory by delta_time without re-comparing input parameters
    Result advance(OutputParameter<DOFs, CustomVector>& output) {
#if RUCKIG_ENABLE_TIMING
        const auto start = std::chrono::steady_clock::now();
#endif

        output.new_calculation = false;
        output.did_section_change = false;

        if (!current_input_initialized) {
            if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                throw RuckigError("cannot advance before a trajectory has been calculated.");
#else
                static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
            }
            return Result::ErrorInvalidInput;
        }

        if constexpr (DOFs == 0) {
            if (degrees_of_freedom != output.degrees_of_freedom || degrees_of_freedom != output.trajectory.degrees_of_freedom) {
                if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("mismatch in degrees of freedom (vector size).");
#else
                    static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                }
                return Result::ErrorInvalidInput;
            }
        }

        if (!std::isfinite(delta_time) || delta_time <= 0.0) {
            if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                throw RuckigError("delta time (control rate) parameter " + std::to_string(delta_time) + " should be larger than zero.");
#else
                static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
            }
            return Result::ErrorInvalidInput;
        }

        const Result res = step_output(output, Result::Working);

#if RUCKIG_ENABLE_TIMING
        const auto stop = std::chrono::steady_clock::now();
        output.calculation_duration = static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(stop - start).count()) / 1000.0;
#else
        output.calculation_duration = 0.0;
#endif

        return res;
    }

    //! Get the next output state (with step delta_time) along the calculated trajectory for the given input
    Result update(const InputParameter<DOFs, CustomVector>& input, OutputParameter<DOFs, CustomVector>& output) {
#if RUCKIG_ENABLE_TIMING
        const auto start = std::chrono::steady_clock::now();
#endif

        output.new_calculation = false;
        output.did_section_change = false;

        if constexpr (DOFs == 0) {
            if (degrees_of_freedom != input.degrees_of_freedom || degrees_of_freedom != output.degrees_of_freedom || degrees_of_freedom != output.trajectory.degrees_of_freedom) {
                if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("mismatch in degrees of freedom (vector size).");
#else
                    static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                }
                return Result::ErrorInvalidInput;
            }
        }

        if (!std::isfinite(delta_time) || delta_time <= 0.0) {
            if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                throw RuckigError("delta time (control rate) parameter " + std::to_string(delta_time) + " should be larger than zero.");
#else
                static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
            }
            return Result::ErrorInvalidInput;
        }

        if (!input.template validate_vector_sizes<throw_error>()) {
            return Result::ErrorInvalidInput;
        }

        Result result {Result::Working};
        if (!current_input_initialized || input != current_input) {
            bool was_interrupted {false};
            result = calculate(input, output.trajectory, was_interrupted);
            if (result != Result::Working && result != Result::ErrorPositionalLimits) {
                return result;
            }

            output.was_calculation_interrupted = was_interrupted;
            current_input = input;
            current_input_initialized = true;
            output.time = 0.0;
            output.new_section = 0;
            output.new_calculation = true;
            time_step_count = 0;
            tracked_delta_time = delta_time;
            tracked_output_time = 0.0;
            time_tracking_active = true;
            reset_segment_hints();
        }

        const Result res = step_output(output, result);

#if RUCKIG_ENABLE_TIMING
        const auto stop = std::chrono::steady_clock::now();
        output.calculation_duration = static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(stop - start).count()) / 1000.0;
#else
        output.calculation_duration = 0.0;
#endif

        return res;
    }
};


template<size_t DOFs, template<class, size_t> class CustomVector = StandardVector>
using RuckigThrow = Ruckig<DOFs, CustomVector, true>;


} // namespace ruckig
