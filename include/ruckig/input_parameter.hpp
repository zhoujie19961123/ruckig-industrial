#pragma once

#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <ruckig/error.hpp>
#include <ruckig/result.hpp>
#include <ruckig/utils.hpp>

namespace ruckig {

enum class ControlInterface {
    Position, ///< Position-control: Full control over the entire kinematic state (Default)
    Velocity, ///< Velocity-control: Ignores the current position, target position, and velocity limits
};

enum class Synchronization {
    Time, ///< Always synchronize the DoFs to reach the target at the same time (Default)
    TimeIfNecessary, ///< Synchronize only when necessary (e.g. for non-zero target velocity or acceleration)
    Phase, ///< Phase synchronize the DoFs when this is possible, else fallback to "Time" strategy. Phase synchronization will result a straight-line trajectory
    None, ///< Calculate every DoF independently
};

enum class DurationDiscretization {
    Continuous, ///< Every trajectory synchronization duration is allowed (Default)
    Discrete, ///< The trajectory synchronization duration must be a multiple of the control cycle
};


//! Input of the Ruckig algorithm
template<size_t DOFs = 0, template<class, size_t> class CustomVector = StandardVector>
class InputParameter {
    template<class T> using Vector = CustomVector<T, DOFs>;

    template<typename T, typename = void>
    struct has_size : std::false_type {};

    template<typename T>
    struct has_size<T, std::void_t<decltype(std::declval<const T&>().size())>> : std::true_type {};

    template<typename T>
    static constexpr bool has_size_v = has_size<T>::value;

    template<typename Vec>
    inline static size_t vector_size(const Vec& vec) {
        if constexpr (DOFs == 0 || has_size_v<Vec>) {
            return static_cast<size_t>(vec.size());
        } else {
            return DOFs;
        }
    }

    template<size_t, template<class, size_t> class, bool> friend class Ruckig;

    template<bool throw_validation_error = (RUCKIG_HAS_EXCEPTIONS != 0)>
    bool validate_vector_sizes() const {
        auto check_size = [&](const auto& vec, [[maybe_unused]] const char* name) -> bool {
            if (vector_size(vec) != degrees_of_freedom) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError(std::string("mismatch in degrees of freedom (vector size) of ") + name + ".");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }
            return true;
        };

        if (!check_size(current_position, "current_position")
            || !check_size(current_velocity, "current_velocity")
            || !check_size(current_acceleration, "current_acceleration")
            || !check_size(target_position, "target_position")
            || !check_size(target_velocity, "target_velocity")
            || !check_size(target_acceleration, "target_acceleration")
            || !check_size(max_velocity, "max_velocity")
            || !check_size(max_acceleration, "max_acceleration")
            || !check_size(max_jerk, "max_jerk")
            || !check_size(max_position, "max_position")
            || !check_size(min_position, "min_position")
            || !check_size(enabled, "enabled")) {
            return false;
        }
        if ((min_velocity && !check_size(*min_velocity, "min_velocity"))
            || (min_acceleration && !check_size(*min_acceleration, "min_acceleration"))
            || (per_dof_control_interface && !check_size(*per_dof_control_interface, "per_dof_control_interface"))
            || (per_dof_synchronization && !check_size(*per_dof_synchronization, "per_dof_synchronization"))) {
            return false;
        }
        for (const auto& wp : intermediate_positions) {
            if (!check_size(wp, "intermediate_positions")) {
                return false;
            }
        }
        auto check_section_vec = [&](const auto& opt_sec, const char* name) -> bool {
            if (opt_sec) {
                for (const auto& v : *opt_sec) {
                    if (!check_size(v, name)) {
                        return false;
                    }
                }
            }
            return true;
        };
        if (!check_section_vec(per_section_max_velocity, "per_section_max_velocity")
            || !check_section_vec(per_section_max_acceleration, "per_section_max_acceleration")
            || !check_section_vec(per_section_max_jerk, "per_section_max_jerk")
            || !check_section_vec(per_section_min_velocity, "per_section_min_velocity")
            || !check_section_vec(per_section_min_acceleration, "per_section_min_acceleration")
            || !check_section_vec(per_section_max_position, "per_section_max_position")
            || !check_section_vec(per_section_min_position, "per_section_min_position")) {
            return false;
        }
        return true;
    }

    inline static double v_at_a_zero(double v0, double a0, double j) {
        return v0 + (a0 * a0) / (2 * j);
    }

    void initialize() {
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            current_position[dof] = 0.0;
            current_velocity[dof] = 0.0;
            current_acceleration[dof] = 0.0;
            target_position[dof] = 0.0;
            target_velocity[dof] = 0.0;
            target_acceleration[dof] = 0.0;
            max_velocity[dof] = 0.0;
            max_acceleration[dof] = std::numeric_limits<double>::infinity();
            max_jerk[dof] = std::numeric_limits<double>::infinity();
            max_position[dof] = std::numeric_limits<double>::infinity();
            min_position[dof] = -std::numeric_limits<double>::infinity();
            enabled[dof] = true;
        }
    }

    void resize(size_t dofs) {
        current_position.resize(dofs);
        current_velocity.resize(dofs);
        current_acceleration.resize(dofs);
        target_position.resize(dofs);
        target_velocity.resize(dofs);
        target_acceleration.resize(dofs);
        max_velocity.resize(dofs);
        max_acceleration.resize(dofs);
        max_jerk.resize(dofs);
        max_position.resize(dofs);
        min_position.resize(dofs);
        enabled.resize(dofs);
    }

#if defined WITH_CLOUD_CLIENT
    void reserve(size_t max_number_of_waypoints) {
        intermediate_positions.reserve(max_number_of_waypoints);
    }
#endif

public:
    size_t degrees_of_freedom;

    ControlInterface control_interface {ControlInterface::Position};
    Synchronization synchronization {Synchronization::Time};
    DurationDiscretization duration_discretization {DurationDiscretization::Continuous};

    //! Current state
    Vector<double> current_position, current_velocity, current_acceleration;

    //! Target state
    Vector<double> target_position, target_velocity, target_acceleration;

    //! Kinematic constraints
    Vector<double> max_velocity, max_acceleration, max_jerk;

    //! Positional constraints (only in Ruckig Pro)
    Vector<double> max_position, min_position;

    //! Minimum velocity / acceleration limit. If none is given, the negative maximum limit is used.
    std::optional<Vector<double>> min_velocity, min_acceleration;

    //! Intermediate waypoints (only in Ruckig Pro)
    std::vector<Vector<double>> intermediate_positions;

    //! Kinematic constraints for intermediate sections (between waypoints) (only in Ruckig Pro)
    std::optional<std::vector<Vector<double>>> per_section_max_velocity, per_section_max_acceleration, per_section_max_jerk;
    std::optional<std::vector<Vector<double>>> per_section_min_velocity, per_section_min_acceleration;
    std::optional<std::vector<Vector<double>>> per_section_max_position, per_section_min_position;

    //! Is the DoF considered for calculation?
    Vector<bool> enabled;

    //! Per-DoF control_interface (overwrites global control_interface)
    std::optional<Vector<ControlInterface>> per_dof_control_interface;

    //! Per-DoF synchronization (overwrites global synchronization)
    std::optional<Vector<Synchronization>> per_dof_synchronization;

    //! Optional minimum trajectory duration
    std::optional<double> minimum_duration;

    //! Optional minimum trajectory duration for each intermediate sections (only in Ruckig Pro)
    std::optional<std::vector<double>> per_section_minimum_duration;

    //! @brief Optional duration [µs] after which the trajectory calculation is (softly) interrupted (only in Ruckig Pro)
    //!
    //! The total calculation consists of a first iterative phase and a second fixed phase. The interrupt signal
    //! is applied to the iterative phase only, and the real-time capable (constant) second phase is computed
    //! afterwards. Therefore, the total calculation duration might exceed this interrupt signal by a constant offset,
    //! which should be considered (subtracted) here.
    std::optional<double> interrupt_calculation_duration;

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    InputParameter(): degrees_of_freedom(DOFs) {
        initialize();
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    InputParameter(size_t dofs): degrees_of_freedom(dofs) {
        resize(dofs);
        initialize();
    }

#if defined WITH_CLOUD_CLIENT
    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    InputParameter(size_t max_number_of_waypoints): degrees_of_freedom(DOFs) {
        reserve(max_number_of_waypoints);
        initialize();
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    InputParameter(size_t dofs, size_t max_number_of_waypoints): degrees_of_freedom(dofs) {
        reserve(max_number_of_waypoints);
        resize(dofs);
        initialize();
    }
#endif

    //! Validate the input for trajectory calculation
    template<bool throw_validation_error = (RUCKIG_HAS_EXCEPTIONS != 0)>
    bool validate(bool check_current_state_within_limits = false, bool check_target_state_within_limits = true) const {
        if (!validate_vector_sizes<throw_validation_error>()) {
            return false;
        }

        if (minimum_duration && (!std::isfinite(*minimum_duration) || *minimum_duration < 0.0)) {
            if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                throw RuckigError("minimum duration " + std::to_string(*minimum_duration) + " should be a finite number larger than or equal to zero.");
#else
                static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
            }
            return false;
        }
        if (per_section_minimum_duration) {
            for (const double d : *per_section_minimum_duration) {
                if (!std::isfinite(d) || d < 0.0) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("per-section minimum duration " + std::to_string(d) + " should be a finite number larger than or equal to zero.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
            }
        }

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!enabled[dof]) {
                continue;
            }

            const double jMax = max_jerk[dof];
            if (std::isnan(jMax) || jMax < 0.0) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("maximum jerk limit " + std::to_string(jMax) + " of DoF " + std::to_string(dof) + " should be larger than or equal to zero.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }

            const double aMax = max_acceleration[dof];
            if (std::isnan(aMax) || aMax < 0.0) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("maximum acceleration limit " + std::to_string(aMax) + " of DoF " + std::to_string(dof) + " should be larger than or equal to zero.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }

            const double aMin = min_acceleration ? min_acceleration.value()[dof] : -max_acceleration[dof];
            if (std::isnan(aMin) || aMin > 0.0) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("minimum acceleration limit " + std::to_string(aMin) + " of DoF " + std::to_string(dof) + " should be smaller than or equal to zero.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }

            const double a0 = current_acceleration[dof];
            if (!std::isfinite(a0)) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("current acceleration " + std::to_string(a0) + " of DoF " + std::to_string(dof) + " should be a valid number.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }
            const double af = target_acceleration[dof];
            if (!std::isfinite(af)) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("target acceleration " + std::to_string(af) + " of DoF " + std::to_string(dof) + " should be a valid number.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }

            if (check_current_state_within_limits) {
                if (a0 > aMax) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("current acceleration " + std::to_string(a0) + " of DoF " + std::to_string(dof) + " exceeds its maximum acceleration limit " + std::to_string(aMax) + ".");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
                if (a0 < aMin) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("current acceleration " + std::to_string(a0) + " of DoF " + std::to_string(dof) + " undercuts its minimum acceleration limit " + std::to_string(aMin) + ".");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
            }
            if (check_target_state_within_limits) {
                if (af > aMax) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("target acceleration " + std::to_string(af) + " of DoF " + std::to_string(dof) + " exceeds its maximum acceleration limit " + std::to_string(aMax) + ".");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
                if (af < aMin) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("target acceleration " + std::to_string(af) + " of DoF " + std::to_string(dof) + " undercuts its minimum acceleration limit " + std::to_string(aMin) + ".");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
            }

            const double v0 = current_velocity[dof];
            if (!std::isfinite(v0)) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("current velocity " + std::to_string(v0) + " of DoF " + std::to_string(dof) + " should be a valid number.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }
            const double vf = target_velocity[dof];
            if (!std::isfinite(vf)) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("target velocity " + std::to_string(vf) + " of DoF " + std::to_string(dof) + " should be a valid number.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }

            auto control_interface_ = per_dof_control_interface ? per_dof_control_interface.value()[dof] : control_interface;
            if (control_interface_ == ControlInterface::Velocity) {
                if (!std::isfinite(aMax)) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("maximum acceleration limit " + std::to_string(aMax) + " of DoF " + std::to_string(dof) + " should be finite for velocity control interface.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
                if (!std::isfinite(aMin)) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("minimum acceleration limit " + std::to_string(aMin) + " of DoF " + std::to_string(dof) + " should be finite for velocity control interface.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
            } else if (control_interface_ == ControlInterface::Position) {
                if (std::isinf(aMax) != std::isinf(aMin)) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("acceleration limits of DoF " + std::to_string(dof) + " must both be finite or both be infinite.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }

                const double p0 = current_position[dof];
                if (!std::isfinite(p0)) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("current position " + std::to_string(p0) + " of DoF " + std::to_string(dof) + " should be a valid number.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }

                const double pf = target_position[dof];
                if (!std::isfinite(pf)) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("target position " + std::to_string(pf) + " of DoF " + std::to_string(dof) + " should be a valid number.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }

                const double vMax = max_velocity[dof];
                if (std::isnan(vMax) || vMax < 0.0) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("maximum velocity limit " + std::to_string(vMax) + " of DoF " + std::to_string(dof) + " should be larger than or equal to zero.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }

                const double vMin = min_velocity ? min_velocity.value()[dof] : -max_velocity[dof];
                if (std::isnan(vMin) || vMin > 0.0) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("minimum velocity limit " + std::to_string(vMin) + " of DoF " + std::to_string(dof) + " should be smaller than or equal to zero.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
                if (std::isinf(vMax) != std::isinf(vMin)) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("velocity limits of DoF " + std::to_string(dof) + " must both be finite or both be infinite.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
                if (std::isinf(aMax) && std::isinf(jMax) && (!std::isfinite(vMax) || !std::isfinite(vMin))) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("velocity limits of DoF " + std::to_string(dof) + " should be finite for first-order position control interface.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }

                if (check_current_state_within_limits) {
                    if (v0 > vMax) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("current velocity " + std::to_string(v0) + " of DoF " + std::to_string(dof) + " exceeds its maximum velocity limit " + std::to_string(vMax) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                    if (v0 < vMin) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("current velocity " + std::to_string(v0) + " of DoF " + std::to_string(dof) + " undercuts its minimum velocity limit " + std::to_string(vMin) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                }
                if (check_target_state_within_limits) {
                    if (vf > vMax) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("target velocity " + std::to_string(vf) + " of DoF " + std::to_string(dof) + " exceeds its maximum velocity limit " + std::to_string(vMax) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                    if (vf < vMin) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("target velocity " + std::to_string(vf) + " of DoF " + std::to_string(dof) + " undercuts its minimum velocity limit " + std::to_string(vMin) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                }

                if (check_current_state_within_limits) {
                    if (a0 > 0 && jMax > 0 && v_at_a_zero(v0, a0, jMax) > vMax) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("DoF " + std::to_string(dof) + " will inevitably reach a velocity " + std::to_string(v_at_a_zero(v0, a0, jMax)) + " from the current kinematic state that will exceed its maximum velocity limit " + std::to_string(vMax) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                    if (a0 < 0 && jMax > 0 && v_at_a_zero(v0, a0, -jMax) < vMin) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("DoF " + std::to_string(dof) + " will inevitably reach a velocity " + std::to_string(v_at_a_zero(v0, a0, -jMax)) + " from the current kinematic state that will undercut its minimum velocity limit " + std::to_string(vMin) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                }
                if (check_target_state_within_limits) {
                    if (af < 0 && jMax > 0 && v_at_a_zero(vf, af, jMax) > vMax) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("DoF " + std::to_string(dof) + " will inevitably have reached a velocity " + std::to_string(v_at_a_zero(vf, af, jMax)) + " from the target kinematic state that will exceed its maximum velocity limit " + std::to_string(vMax) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                    if (af > 0 && jMax > 0 && v_at_a_zero(vf, af, -jMax) < vMin) {
                        if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("DoF " + std::to_string(dof) + " will inevitably have reached a velocity " + std::to_string(v_at_a_zero(vf, af, -jMax)) + " from the target kinematic state that will undercut its minimum velocity limit " + std::to_string(vMin) + ".");
#else
                            static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                        }
                        return false;
                    }
                }
            }
        }

        if (!intermediate_positions.empty() && control_interface == ControlInterface::Position) {
            if (minimum_duration || duration_discretization != DurationDiscretization::Continuous) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("Intermediate position can not be used together with a global minimum or discrete duration.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }

            if (per_dof_control_interface || per_dof_synchronization) {
                if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                    throw RuckigError("Intermediate positions can only be used together with the position control interface and a global synchronization.");
#else
                    static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                }
                return false;
            }

            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!enabled[dof]) {
                    continue;
                }
                const double jMax = max_jerk[dof];
                if (std::isinf(jMax)) {
                    if constexpr (throw_validation_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("infinite jerk limit of DoF " + std::to_string(dof) + " is currently not supported with intermediate positions.");
#else
                        static_assert(!throw_validation_error, "Ruckig: throw_validation_error=true requires C++ exceptions");
#endif
                    }
                    return false;
                }
            }
        }

        return true;
    }

    bool operator!=(const InputParameter<DOFs, CustomVector>& rhs) const {
        auto vec_eq_all = [](const auto& a, const auto& b) -> bool {
            const size_t n = vector_size(a);
            if (n != vector_size(b)) {
                return false;
            }
            for (size_t i = 0; i < n; ++i) {
                if (a[i] != b[i]) {
                    return false;
                }
            }
            return true;
        };

        auto opt_vec_eq_all = [&](const auto& a, const auto& b) -> bool {
            if (a.has_value() != b.has_value()) {
                return false;
            }
            return !a.has_value() || vec_eq_all(*a, *b);
        };

        auto vec_of_vec_eq = [&](const auto& a, const auto& b) -> bool {
            if (a.size() != b.size()) {
                return false;
            }
            for (size_t i = 0; i < a.size(); ++i) {
                if (!vec_eq_all(a[i], b[i])) {
                    return false;
                }
            }
            return true;
        };

        auto opt_vec_of_vec_eq = [&](const auto& a, const auto& b) -> bool {
            if (a.has_value() != b.has_value()) {
                return false;
            }
            return !a.has_value() || vec_of_vec_eq(*a, *b);
        };

        if (!(degrees_of_freedom == rhs.degrees_of_freedom
            && control_interface == rhs.control_interface
            && synchronization == rhs.synchronization
            && duration_discretization == rhs.duration_discretization
            && minimum_duration == rhs.minimum_duration
            && per_section_minimum_duration == rhs.per_section_minimum_duration
            && vec_eq_all(enabled, rhs.enabled)
            && opt_vec_eq_all(per_dof_control_interface, rhs.per_dof_control_interface)
            && opt_vec_eq_all(per_dof_synchronization, rhs.per_dof_synchronization)
            && vec_of_vec_eq(intermediate_positions, rhs.intermediate_positions)
            && opt_vec_of_vec_eq(per_section_max_velocity, rhs.per_section_max_velocity)
            && opt_vec_of_vec_eq(per_section_max_acceleration, rhs.per_section_max_acceleration)
            && opt_vec_of_vec_eq(per_section_max_jerk, rhs.per_section_max_jerk)
            && opt_vec_of_vec_eq(per_section_min_velocity, rhs.per_section_min_velocity)
            && opt_vec_of_vec_eq(per_section_min_acceleration, rhs.per_section_min_acceleration)
            && opt_vec_of_vec_eq(per_section_max_position, rhs.per_section_max_position)
            && opt_vec_of_vec_eq(per_section_min_position, rhs.per_section_min_position))) {
            return true;
        }

        const size_t en_size = vector_size(enabled);
        const size_t ci_size = per_dof_control_interface ? vector_size(*per_dof_control_interface) : 0;

        auto is_dof_enabled = [&](size_t dof) -> bool {
            return (dof < en_size) ? static_cast<bool>(enabled[dof]) : true;
        };

        auto is_dof_velocity = [&](size_t dof) -> bool {
            const auto ci = (per_dof_control_interface && dof < ci_size)
                ? (*per_dof_control_interface)[dof] : control_interface;
            return ci == ControlInterface::Velocity;
        };

        auto vec_eq_enabled = [&](const auto& a, const auto& b, bool skip_velocity_dofs) -> bool {
            const size_t n = vector_size(a);
            if (n != vector_size(b)) {
                return false;
            }
            for (size_t dof = 0; dof < n; ++dof) {
                if (!is_dof_enabled(dof)) {
                    continue;
                }
                if (skip_velocity_dofs && is_dof_velocity(dof)) {
                    continue;
                }
                if (a[dof] != b[dof]) {
                    return false;
                }
            }
            return true;
        };

        auto opt_vec_eq_enabled = [&](const auto& a, const auto& b, bool skip_velocity_dofs) -> bool {
            if (a.has_value() != b.has_value()) {
                return false;
            }
            return !a.has_value() || vec_eq_enabled(*a, *b, skip_velocity_dofs);
        };

        return !(
            vec_eq_enabled(current_position, rhs.current_position, true)
            && vec_eq_enabled(current_velocity, rhs.current_velocity, false)
            && vec_eq_enabled(current_acceleration, rhs.current_acceleration, false)
            && vec_eq_enabled(target_position, rhs.target_position, true)
            && vec_eq_enabled(target_velocity, rhs.target_velocity, false)
            && vec_eq_enabled(target_acceleration, rhs.target_acceleration, false)
            && vec_eq_enabled(max_velocity, rhs.max_velocity, true)
            && vec_eq_enabled(max_acceleration, rhs.max_acceleration, false)
            && vec_eq_enabled(max_jerk, rhs.max_jerk, false)
            && vec_eq_enabled(max_position, rhs.max_position, true)
            && vec_eq_enabled(min_position, rhs.min_position, true)
            && opt_vec_eq_enabled(min_velocity, rhs.min_velocity, true)
            && opt_vec_eq_enabled(min_acceleration, rhs.min_acceleration, false)
        );
    }

    std::string to_string() const {
        std::stringstream ss;
        ss << "\n";
        if (control_interface == ControlInterface::Velocity) {
            ss << "inp.control_interface = ControlInterface.Velocity\n";
        }
        if (synchronization == Synchronization::Phase) {
            ss << "inp.synchronization = Synchronization.Phase\n";
        } else if (synchronization == Synchronization::None) {
            ss << "inp.synchronization = Synchronization.No\n";
        }
        if (duration_discretization == DurationDiscretization::Discrete) {
            ss << "inp.duration_discretization = DurationDiscretization.Discrete\n";
        }

        ss << "inp.current_position = [" << join<DOFs>(current_position, true) << "]\n";
        ss << "inp.current_velocity = [" << join<DOFs>(current_velocity, true) << "]\n";
        ss << "inp.current_acceleration = [" << join<DOFs>(current_acceleration, true) << "]\n";
        ss << "inp.target_position = [" << join<DOFs>(target_position, true) << "]\n";
        ss << "inp.target_velocity = [" << join<DOFs>(target_velocity, true) << "]\n";
        ss << "inp.target_acceleration = [" << join<DOFs>(target_acceleration, true) << "]\n";
        ss << "inp.max_velocity = [" << join<DOFs>(max_velocity, true) << "]\n";
        ss << "inp.max_acceleration = [" << join<DOFs>(max_acceleration, true) << "]\n";
        ss << "inp.max_jerk = [" << join<DOFs>(max_jerk, true) << "]\n";
        ss << "inp.max_position = [" << join<DOFs>(max_position, true) << "]\n";
        ss << "inp.min_position = [" << join<DOFs>(min_position, true) << "]\n";
        if (min_velocity) {
            ss << "inp.min_velocity = [" << join<DOFs>(min_velocity.value(), true) << "]\n";
        }
        if (min_acceleration) {
            ss << "inp.min_acceleration = [" << join<DOFs>(min_acceleration.value(), true) << "]\n";
        }
        if (minimum_duration) {
            ss << "inp.minimum_duration = " << minimum_duration.value() << "\n";
        }

        if (!intermediate_positions.empty()) {
            ss << "inp.intermediate_positions = [\n";
            for (auto p: intermediate_positions) {
                ss << "    [" << join<DOFs>(p, true) << "],\n";
            }
            ss << "]\n";
        }
        return ss.str();
    }
};

} // namespace ruckig
