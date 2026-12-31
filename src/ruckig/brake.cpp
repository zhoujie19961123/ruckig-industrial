#include <algorithm>
#include <cmath>
#include <limits>

#include <ruckig/brake.hpp>


namespace ruckig {

namespace {

inline double relative_eps(double t_val, double ref1, double ref2) {
    return 16.0 * std::numeric_limits<double>::epsilon() * std::max({std::abs(t_val), std::abs(ref1), std::abs(ref2)});
}

//! Overshoot margin bounded by half the available span to the opposite limit; returns 0 when span == 0.
inline double bounded_overshoot_eps(double t_val, double ref1, double ref2, double base_eps, double t_span) {
    if (t_span <= 0.0) {
        return 0.0;
    }
    const double scaled_base = std::min(base_eps, 1e-6 * t_span);
    return std::min(std::max(scaled_base, relative_eps(t_val, ref1, ref2)), 0.5 * t_span);
}

} // namespace

inline double v_at_t(double v0, double a0, double j, double t) {
    return v0 + t * (a0 + j * t / 2);
}

inline double v_at_a_zero(double v0, double a0, double j) {
    if (std::abs(a0) <= 1e150) {
        return v0 + (a0 * a0)/(2 * j);
    }
    return v0 + 0.5 * a0 * (a0 / j);
}

void BrakeProfile::acceleration_brake(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax) {
    j[0] = -jMax;

    const double t_to_a_max = (a0 - aMax) / jMax;
    const double t_to_a_zero = a0 / jMax;

    const double v_at_a_max = v_at_t(v0, a0, -jMax, t_to_a_max);
    const double v_at_a_zero = v_at_t(v0, a0, -jMax, t_to_a_zero);

    if ((v_at_a_zero > vMax && jMax > 0) || (v_at_a_zero < vMax && jMax < 0)) {
        velocity_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if ((v_at_a_max < vMin && jMax > 0) || (v_at_a_max > vMin && jMax < 0)) {
        // Keep a_1 strictly on the same side of 0 as aMax (and within [aMin, aMax])
        const double t_a_margin = aMax / jMax; // > 0 since aMax and jMax share sign
        const double dt0 = bounded_overshoot_eps(t_to_a_max, a0 / jMax, aMax / jMax, eps, t_a_margin);
        t[0] = t_to_a_max + dt0;

        double a_1 = a0 - jMax * t[0];
        if (a_1 * aMax <= 0.0) {
            // Back off dt0 if rounding pushed a_1 across zero
            t[0] = std::max(t_to_a_max, 0.0);
            a_1 = a0 - jMax * t[0];
        }
        const double v_1 = v_at_t(v0, a0, -jMax, t[0]);
        if (std::abs(a_1) > std::numeric_limits<double>::min() && (a_1 * aMax > 0.0)) {
            const double t_to_v_min = -(v_1 - vMin)/a_1;
            const double t_to_v_max = -a_1/(2*jMax) - (v_1 - vMax)/a_1;
            const double t_span_v = (vMax - vMin) / a_1;
            const double dt1 = bounded_overshoot_eps(t_to_v_max, v_1 / a_1, vMax / a_1, eps, t_span_v);
            t[1] = std::max(std::min(t_to_v_min, t_to_v_max - dt1), 0.0);
        } else {
            // Never hold a wrong-sign or zero a_1 with a t[1] computed from nominal aMax
            t[0] = std::min(std::max(t_to_a_max, 0.0), std::max(t_to_a_zero, 0.0));
            t[1] = 0.0;
        }

    } else {
        const double t_span_a = (aMax - aMin) / jMax; // >= 0 since aMax and jMax share sign
        t[0] = t_to_a_max + bounded_overshoot_eps(t_to_a_max, a0 / jMax, aMax / jMax, eps, t_span_a);
    }
}

void BrakeProfile::velocity_brake(double v0, double a0, double vMax, double vMin, double, double aMin, double jMax) {
    j[0] = -jMax;
    const double t_to_a_min = (a0 - aMin)/jMax;
    const double a0_abs = std::abs(a0);
    const double j_abs = std::abs(jMax);
    double t_to_v_max;
    double t_to_v_min;
    if (a0_abs <= 1e150) {
        t_to_v_max = a0/jMax + std::sqrt(std::max(0.0, a0*a0 + 2 * jMax * (v0 - vMax))) / j_abs;
        t_to_v_min = a0/jMax + std::sqrt(std::max(0.0, a0*a0 / 2 + jMax * (v0 - vMin))) / j_abs;
    } else {
        const double j_over_a = jMax / a0_abs;
        const double scale_t = a0_abs / j_abs;
        t_to_v_max = a0/jMax + scale_t * std::sqrt(std::max(0.0, 1.0 + 2.0 * j_over_a * ((v0 - vMax) / a0_abs)));
        t_to_v_min = a0/jMax + scale_t * std::sqrt(std::max(0.0, 0.5 + j_over_a * ((v0 - vMin) / a0_abs)));
    }
    const double t_min_to_v_max = std::min(t_to_v_max, t_to_v_min);
    const double t_a_margin = -aMin / jMax; // > 0 since aMin and jMax have opposite signs

    if (t_to_a_min < t_min_to_v_max) {
        const double dt_a = std::min(relative_eps(t_to_a_min, a0 / jMax, aMin / jMax), 0.5 * std::max(0.0, t_a_margin));
        t[0] = std::max(t_to_a_min - dt_a, 0.0);

        double a_1 = a0 - jMax * t[0];
        if (a_1 * aMin <= 0.0) {
            // Back off dt_a so a_1 reaches the same sign as aMin instead of accelerating the wrong way
            t[0] = std::max(t_to_a_min, 0.0);
            a_1 = a0 - jMax * t[0];
        }
        const double v_1 = v_at_t(v0, a0, -jMax, t[0]);

        if (std::abs(a_1) > std::numeric_limits<double>::min() && (a_1 * aMin > 0.0)) {
            const double t_to_v_max_with_constant = -(v_1 - vMax)/a_1;
            const double t_to_v_min_with_constant = a_1/(2*jMax) - (v_1 - vMin)/a_1;

            if (t_to_v_max_with_constant <= t_to_v_min_with_constant) {
                const double t_span_v = t_to_v_min_with_constant - t_to_v_max_with_constant;
                const double dt_v = std::min(relative_eps(t_to_v_max_with_constant, v_1 / a_1, vMax / a_1), 0.5 * std::max(0.0, t_span_v));
                t[1] = std::max(std::min(t_to_v_max_with_constant + dt_v, t_to_v_min_with_constant), 0.0);
            } else {
                const double t_span_v = (vMax - vMin) / (-a_1);
                const double dt_v = std::min(relative_eps(t_to_v_min_with_constant, v_1 / a_1, vMin / a_1), 0.5 * std::max(0.0, t_span_v));
                t[1] = std::max(t_to_v_min_with_constant - dt_v, 0.0);
            }
        } else {
            // Never hold a wrong-sign or zero a_1 with a t[1] computed from nominal aMin
            t[1] = 0.0;
        }

    } else {
        const double dt_t = relative_eps(t_min_to_v_max, a0 / jMax, 0.0);
        if (t_to_v_max <= t_to_v_min) {
            const double dt_a = std::min(relative_eps(t_to_a_min, a0 / jMax, aMin / jMax), 0.5 * std::max(0.0, t_a_margin));
            const double t_upper = std::min(t_to_v_min - dt_t, t_to_a_min - dt_a);
            t[0] = std::max(std::min(t_to_v_max + dt_t, t_upper), 0.0);
        } else {
            t[0] = std::max(t_min_to_v_max - dt_t, 0.0);
        }
    }
}

void BrakeProfile::get_position_brake_trajectory(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;

    if (jMax == 0.0 || aMax == 0.0 || aMin == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (a0 > aMax) {
        acceleration_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if (a0 < aMin) {
        acceleration_brake(v0, a0, vMin, vMax, aMin, aMax, -jMax);

    } else if ((v0 > vMax && v_at_a_zero(v0, a0, -jMax) > vMin) || (a0 > 0 && v_at_a_zero(v0, a0, jMax) > vMax)) {
        velocity_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if ((v0 < vMin && v_at_a_zero(v0, a0, jMax) < vMax) || (a0 < 0 && v_at_a_zero(v0, a0, -jMax) < vMin)) {
        velocity_brake(v0, a0, vMin, vMax, aMin, aMax, -jMax);
    }
}

void BrakeProfile::get_second_order_position_brake_trajectory(double v0, double vMax, double vMin, double aMax, double aMin) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;
    a[0] = 0.0;
    a[1] = 0.0;

    if (aMax == 0.0 || aMin == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (v0 > vMax) {
        a[0] = aMin;
        const double t_to_v_max = (vMax - v0)/aMin;
        const double t_span_v = (vMax - vMin) / std::abs(aMin);
        t[0] = t_to_v_max + bounded_overshoot_eps(t_to_v_max, v0 / aMin, vMax / aMin, eps, t_span_v);

    } else if (v0 < vMin) {
        a[0] = aMax;
        const double t_to_v_min = (vMin - v0)/aMax;
        const double t_span_v = (vMax - vMin) / std::abs(aMax);
        t[0] = t_to_v_min + bounded_overshoot_eps(t_to_v_min, v0 / aMax, vMin / aMax, eps, t_span_v);
    }
}

void BrakeProfile::get_velocity_brake_trajectory(double a0, double aMax, double aMin, double jMax) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;

    if (jMax == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (a0 > aMax) {
        j[0] = -jMax;
        const double t_to_a_max = (a0 - aMax)/jMax;
        const double t_span_a = (aMax - aMin) / jMax;
        t[0] = t_to_a_max + bounded_overshoot_eps(t_to_a_max, a0 / jMax, aMax / jMax, eps, t_span_a);

    } else if (a0 < aMin) {
        j[0] = jMax;
        const double t_to_a_min = -(a0 - aMin)/jMax;
        const double t_span_a = (aMax - aMin) / jMax;
        t[0] = t_to_a_min + bounded_overshoot_eps(t_to_a_min, a0 / jMax, aMin / jMax, eps, t_span_a);
    }
}

void BrakeProfile::get_second_order_velocity_brake_trajectory() {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;
}

} // namespace ruckig
