#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include <ruckig/error.hpp>
#if !RUCKIG_HAS_EXCEPTIONS
#error "WITH_CLOUD_CLIENT requires C++ exceptions"
#endif
#include <ruckig/input_parameter.hpp>
#include <ruckig/profile.hpp>
#include <ruckig/trajectory.hpp>


namespace httplib { class Client; }

namespace ruckig {

class CloudClient {
    std::shared_ptr<httplib::Client> cli;

public:
    explicit CloudClient();

    nlohmann::json post(const nlohmann::json& params, bool throw_error);
};


NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(BrakeProfile, duration, t, j, a, v, p)
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(Profile, t, t_sum, j, a, v, p, pf, vf, af, brake, accel)


//! Calculation class for a trajectory along waypoints.
template<size_t DOFs, template<class, size_t> class CustomVector = StandardVector>
class WaypointsCalculator {
    template<class T> using Vector = CustomVector<T, DOFs>;

    template<typename T, typename = void>
    struct has_size : std::false_type {};

    template<typename T>
    struct has_size<T, std::void_t<decltype(std::declval<const T&>().size())>> : std::true_type {};

    // Convert the custom MinimumVector type to json, using [] and optional .size()
    template<class V>
    static void vector_to_json(nlohmann::json& j, const V& vector) {
        j = nlohmann::json::array();
        auto& j_vector = j.get_ref<nlohmann::json::array_t&>();

        size_t n {DOFs};
        if constexpr (has_size<V>::value) {
            n = static_cast<size_t>(vector.size());
        }
        j_vector.resize(n);
        for (size_t i = 0; i < n; ++i) {
            j_vector[i] = vector[i];
        }
    }

    // Convert a double vector to json
    template<class V>
    static void double_vector_to_json(nlohmann::json& j, const std::vector<V>& vector) {
        j = nlohmann::json::array();
        auto& j_vector = j.get_ref<nlohmann::json::array_t&>();

        j_vector.resize(vector.size());
        for (size_t i = 0; i < vector.size(); ++i) {
            vector_to_json(j_vector[i], vector[i]);
        }
    }

    CloudClient client;

public:
    size_t degrees_of_freedom;

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit WaypointsCalculator(): degrees_of_freedom(DOFs) { }

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit WaypointsCalculator(size_t): degrees_of_freedom(DOFs) { }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit WaypointsCalculator(size_t dofs): degrees_of_freedom(dofs) { }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit WaypointsCalculator(size_t dofs, size_t): degrees_of_freedom(dofs) { }

    template<bool throw_error>
    Result calculate(const InputParameter<DOFs, CustomVector>& input, Trajectory<DOFs, CustomVector>& traj, double, bool& was_interrupted) {
        std::cout << "[ruckig] calculate trajectory via cloud API." << std::endl;

        nlohmann::json params;
        params["degrees_of_freedom"] = input.degrees_of_freedom;
        vector_to_json<Vector<double>>(params["current_position"], input.current_position);
        vector_to_json<Vector<double>>(params["current_velocity"], input.current_velocity);
        vector_to_json<Vector<double>>(params["current_acceleration"], input.current_acceleration);
        vector_to_json<Vector<double>>(params["target_position"], input.target_position);
        vector_to_json<Vector<double>>(params["target_velocity"], input.target_velocity);
        vector_to_json<Vector<double>>(params["target_acceleration"], input.target_acceleration);
        vector_to_json<Vector<double>>(params["max_velocity"], input.max_velocity);
        vector_to_json<Vector<double>>(params["max_acceleration"], input.max_acceleration);
        vector_to_json<Vector<double>>(params["max_jerk"], input.max_jerk);
        vector_to_json<Vector<double>>(params["max_position"], input.max_position);
        vector_to_json<Vector<double>>(params["min_position"], input.min_position);
        if (input.min_velocity) {
            vector_to_json<Vector<double>>(params["min_velocity"], input.min_velocity.value());
        }
        if (input.min_acceleration) {
            vector_to_json<Vector<double>>(params["min_acceleration"], input.min_acceleration.value());
        }
        if (!input.intermediate_positions.empty()) {
            double_vector_to_json<Vector<double>>(params["intermediate_positions"], input.intermediate_positions);
        }
        if (input.per_section_max_velocity) {
            double_vector_to_json<Vector<double>>(params["per_section_max_velocity"], input.per_section_max_velocity.value());
        }
        if (input.per_section_max_acceleration) {
            double_vector_to_json<Vector<double>>(params["per_section_max_acceleration"], input.per_section_max_acceleration.value());
        }
        if (input.per_section_max_jerk) {
            double_vector_to_json<Vector<double>>(params["per_section_max_jerk"], input.per_section_max_jerk.value());
        }
        if (input.per_section_min_velocity) {
            double_vector_to_json<Vector<double>>(params["per_section_min_velocity"], input.per_section_min_velocity.value());
        }
        if (input.per_section_min_acceleration) {
            double_vector_to_json<Vector<double>>(params["per_section_min_acceleration"], input.per_section_min_acceleration.value());
        }
        vector_to_json<Vector<bool>>(params["enabled"], input.enabled);
        params["control_interface"] = input.control_interface;
        params["synchronization"] = input.synchronization;
        params["duration_discretization"] = input.duration_discretization;
        if (input.per_dof_control_interface) {
            vector_to_json<Vector<ControlInterface>>(params["per_dof_control_interface"], input.per_dof_control_interface.value());
        }
        if (input.per_dof_synchronization) {
            vector_to_json<Vector<Synchronization>>(params["per_dof_synchronization"], input.per_dof_synchronization.value());
        }
        if (input.minimum_duration) {
            params["minimum_duration"] = input.minimum_duration.value();
        }
        if (input.per_section_minimum_duration) {
            vector_to_json<std::vector<double>>(params["per_section_minimum_duration"], input.per_section_minimum_duration.value());
        }

        nlohmann::json result;
        try {
            result = client.post(params, throw_error);
        } catch (const nlohmann::json::exception&) {
            if constexpr (throw_error) {
                throw;
            }
            return Result::Error;
        }

        if (!result.is_object()) {
            return Result::Error;
        }

        const auto msg_it = result.find("message");
        if (msg_it != result.end() && msg_it->is_string() && !msg_it->template get_ref<const std::string&>().empty()) {
            std::cout << "[ruckig] " << msg_it->template get_ref<const std::string&>() << std::endl;
        }

        const auto res_it = result.find("result");
        if (res_it == result.end() || !res_it->is_string()) {
            return Result::Error;
        }
        const std::string& res_str = res_it->template get_ref<const std::string&>();
        Result parsed_result = Result::Working;
        if (res_str == "Result.Error") {
            return Result::Error;
        } else if (res_str == "Result.ErrorInvalidInput") {
            return Result::ErrorInvalidInput;
        } else if (res_str == "Result.ErrorTrajectoryDuration") {
            return Result::ErrorTrajectoryDuration;
        } else if (res_str == "Result.ErrorExecutionTimeCalculation") {
            return Result::ErrorExecutionTimeCalculation;
        } else if (res_str == "Result.ErrorSynchronizationCalculation") {
            return Result::ErrorSynchronizationCalculation;
        } else if (res_str == "Result.ErrorZeroLimits") {
            return Result::ErrorZeroLimits;
        } else if (res_str == "Result.ErrorPositionalLimits") {
            parsed_result = Result::ErrorPositionalLimits;
        } else if (res_str != "Result.Working" && res_str != "Result.Finished") {
            return Result::Error;
        }

        const auto prof_it = result.find("profiles");
        const auto dur_it = result.find("duration");
        const auto cum_it = result.find("cumulative_times");
        if (prof_it == result.end() || !prof_it->is_array() || prof_it->empty()
            || dur_it == result.end() || !dur_it->is_number()
            || cum_it == result.end() || !cum_it->is_array()
            || cum_it->size() != prof_it->size()) {
            // Never return ErrorPositionalLimits without valid profiles (Ruckig::update would reset output.time = 0)
            return Result::Error;
        }

        const size_t n_sections = prof_it->size();
        const size_t dofs = input.degrees_of_freedom;
        for (size_t i = 0; i < n_sections; ++i) {
            if (!(*prof_it)[i].is_array() || (*prof_it)[i].size() < dofs) {
                return Result::Error;
            }
        }

        // Stage deserialized trajectory before mutating traj so parse failures never corrupt active traj
        Trajectory<DOFs, CustomVector> staged_traj = [&]() {
            if constexpr (DOFs == 0) {
                return Trajectory<DOFs, CustomVector>(dofs, n_sections - 1);
            } else {
                return Trajectory<DOFs, CustomVector>(n_sections - 1);
            }
        }();
        try {
            staged_traj.continue_calculation_counter = 0;
            staged_traj.duration = dur_it->template get<double>();
            staged_traj.cumulative_times = cum_it->template get<std::vector<double>>();
            if (!std::isfinite(staged_traj.duration) || staged_traj.duration < 0.0) {
                return Result::Error;
            }
            double prev_cum = 0.0;
            for (const double ct : staged_traj.cumulative_times) {
                if (!std::isfinite(ct) || ct < prev_cum) {
                    return Result::Error;
                }
                prev_cum = ct;
            }
            if (!staged_traj.cumulative_times.empty()) {
                const double dur_tol = 1e-6 * std::max(1.0, staged_traj.duration);
                if (std::abs(staged_traj.cumulative_times.back() - staged_traj.duration) > dur_tol) {
                    return Result::Error;
                }
            }
            for (size_t i = 0; i < n_sections; ++i) {
                for (size_t dof = 0; dof < dofs; ++dof) {
                    const Profile prof = (*prof_it)[i][dof].template get<Profile>();
                    double prev_t = 0.0;
                    for (size_t k = 0; k < 7; ++k) {
                        if (!std::isfinite(prof.t[k]) || prof.t[k] < 0.0
                            || !std::isfinite(prof.t_sum[k]) || prof.t_sum[k] < prev_t) {
                            return Result::Error;
                        }
                        prev_t = prof.t_sum[k];
                    }
                    staged_traj.profiles[i][dof] = prof;
                }
            }
        } catch (const nlohmann::json::exception&) {
            if constexpr (throw_error) {
                throw;
            }
            return Result::Error;
        }

        was_interrupted = false;
        traj.degrees_of_freedom = dofs;
        traj.continue_calculation_counter = 0;
        traj.duration = staged_traj.duration;
        traj.cumulative_times = std::move(staged_traj.cumulative_times);
        traj.profiles = std::move(staged_traj.profiles);

        return parsed_result;
    }

    template<bool throw_error>
    Result continue_calculation(const InputParameter<DOFs, CustomVector>&, Trajectory<DOFs, CustomVector>&, double, bool&) {
        if constexpr (throw_error) {
            throw RuckigError("continue calculation not available in Ruckig Community Version.");
        }
        return Result::Error;
    }
};

} // namespace ruckig_pro
