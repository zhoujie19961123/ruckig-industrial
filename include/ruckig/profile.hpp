#pragma once

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <tuple>

#include <ruckig/brake.hpp>
#include <ruckig/roots.hpp>
#include <ruckig/utils.hpp>


namespace ruckig {

//! Information about the position extrema
struct Bound {
    //! The extreme position
    double min {0.0}, max {0.0};

    //! Time when the positions are reached
    double t_min {0.0}, t_max {0.0};
};


//! @brief A single-dof kinematic profile with position, velocity, acceleration and jerk
//!
//! The class members are only available in the Ruckig Community Version.
class Profile {
    constexpr static double v_eps {1e-12};
    constexpr static double a_eps {1e-12};
    constexpr static double j_eps {1e-12};

    constexpr static double p_precision {1e-8};
    constexpr static double v_precision {1e-8};
    constexpr static double a_precision {1e-10};
    constexpr static double t_precision {1e-12};

    constexpr static double t_max {1e12};

    static inline double scaled_tol(double base_eps, double lim) {
        return std::isfinite(lim) ? (base_eps * std::max(1.0, std::abs(lim))) : 0.0;
    }

public:
    std::array<double, 7> t, t_sum, j;
    std::array<double, 8> a, v, p;

    //! Brake sub-profiles
    BrakeProfile brake, accel;

    //! Target (final) kinematic state
    double pf, vf, af;

    enum class ReachedLimits { ACC0_ACC1_VEL, VEL, ACC0, ACC1, ACC0_ACC1, ACC0_VEL, ACC1_VEL, NONE } limits;
    enum class Direction { UP, DOWN } direction;
    enum class ControlSigns { UDDU, UDUD } control_signs;


    // For third-order velocity interface
    template<ControlSigns control_signs, ReachedLimits limits>
    bool check_for_velocity(double jf, double aMax, double aMin) {
        if (t[0] < 0) {
            return false;
        }

        t_sum[0] = t[0];
        for (size_t i = 0; i < 6; ++i) {
            if (t[i+1] < 0) {
                return false;
            }

            t_sum[i+1] = t_sum[i] + t[i+1];
        }

        if constexpr (limits == ReachedLimits::ACC0) {
            if (t[1] < std::numeric_limits<double>::epsilon()) {
                return false;
            }
        }

        if (t_sum.back() > t_max) { // For numerical reasons, is that needed?
            return false;
        }

        if constexpr (control_signs == ControlSigns::UDDU) {
            j = {(t[0] > 0 ? jf : 0), 0, (t[2] > 0 ? -jf : 0), 0, (t[4] > 0 ? -jf : 0), 0, (t[6] > 0 ? jf : 0)};
        } else {
            j = {(t[0] > 0 ? jf : 0), 0, (t[2] > 0 ? -jf : 0), 0, (t[4] > 0 ? jf : 0), 0, (t[6] > 0 ? -jf : 0)};
        }

        for (size_t i = 0; i < 7; ++i) {
            a[i+1] = a[i] + t[i] * j[i];
            v[i+1] = v[i] + t[i] * (a[i] + t[i] * j[i] / 2);
            p[i+1] = p[i] + t[i] * (v[i] + t[i] * (a[i] / 2 + t[i] * j[i] / 6));
        }

        pf = p.back();
        this->control_signs = control_signs;
        this->limits = limits;

        direction = (aMax > aMin || (aMax == aMin && jf > 0)) ? Profile::Direction::UP : Profile::Direction::DOWN;
        const double aHi = std::max(aMax, aMin);
        const double aLo = std::min(aMax, aMin);
        const double aUppLim = aHi + scaled_tol(a_eps, aHi);
        const double aLowLim = aLo - scaled_tol(a_eps, aLo);

        // Velocity limit can be broken in the beginning if both initial velocity and acceleration are too high
        // std::cout << std::setprecision(15) << "target: " << std::abs(p.back() - pf) << " " << std::abs(v.back() - vf) << " " << std::abs(a.back() - af) << " T: " << t_sum.back() << " " << to_string() << std::endl;
        return std::abs(v.back() - vf) < v_precision && std::abs(a.back() - af) < a_precision
            && a[1] >= aLowLim && a[3] >= aLowLim && a[5] >= aLowLim
            && a[1] <= aUppLim && a[3] <= aUppLim && a[5] <= aUppLim;
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_velocity_with_timing(double, double jf, double aMax, double aMin) {
        // Time doesn't need to be checked as every profile has a: tf - ... equation
        return check_for_velocity<control_signs, limits>(jf, aMax, aMin); // && (std::abs(t_sum.back() - tf) < t_precision);
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_velocity_with_timing(double tf, double jf, double aMax, double aMin, double jMax) {
        return (std::abs(jf) <= std::abs(jMax) + scaled_tol(j_eps, jMax)) && check_for_velocity_with_timing<control_signs, limits>(tf, jf, aMax, aMin);
    }

    inline void set_boundary_for_velocity(double p0_new, double v0_new, double a0_new, double vf_new, double af_new) {
        a[0] = a0_new;
        v[0] = v0_new;
        p[0] = p0_new;
        af = af_new;
        vf = vf_new;
    }


    // For second-order velocity interface
    template<ControlSigns control_signs, ReachedLimits limits>
    bool check_for_second_order_velocity(double aUp) {
        // ReachedLimits::ACC0
        if (t[1] < 0.0) {
            return false;
        }

        t_sum = {0, t[1], t[1], t[1], t[1], t[1], t[1]};
        if (t_sum.back() > t_max) { // For numerical reasons, is that needed?
            return false;
        }

        j = {0, 0, 0, 0, 0, 0, 0};
        a = {0, (t[1] > 0) ? aUp : 0, 0, 0, 0, 0, 0, af};
        for (size_t i = 0; i < 7; ++i) {
            v[i+1] = v[i] + t[i] * a[i];
            p[i+1] = p[i] + t[i] * (v[i] + t[i] * a[i] / 2);
        }

        pf = p.back();
        this->control_signs = control_signs;
        this->limits = limits;

        direction = (aUp > 0) ? Profile::Direction::UP : Profile::Direction::DOWN;

        // Velocity limit can be broken in the beginning if both initial velocity and acceleration are too high
        // std::cout << std::setprecision(15) << "target: " << std::abs(p.back() - pf) << " " << std::abs(v.back() - vf) << " " << std::abs(a.back() - af) << " T: " << t_sum.back() << " " << to_string() << std::endl;
        return std::abs(v.back() - vf) < v_precision;
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_second_order_velocity_with_timing(double, double aUp) {
        // Time doesn't need to be checked as every profile has a: tf - ... equation
        return check_for_second_order_velocity<control_signs, limits>(aUp); // && (std::abs(t_sum.back() - tf) < t_precision);
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_second_order_velocity_with_timing(double tf, double aUp, double aMax, double aMin) {
        const double aLo = std::min(aMax, aMin);
        const double aHi = std::max(aMax, aMin);
        return (aLo - scaled_tol(a_eps, aLo) <= aUp) && (aUp <= aHi + scaled_tol(a_eps, aHi)) && check_for_second_order_velocity_with_timing<control_signs, limits>(tf, aUp);
    }


    // For third-order position interface
    template<ControlSigns control_signs, ReachedLimits limits, bool set_limits = false>
    bool check_with_jmax(double jf, double vMax, double vMin, double aMax, double aMin, double jMax_env) {
        if (t[0] < 0) {
            return false;
        }

        std::array<double, 7> lt_sum;
        lt_sum[0] = t[0];
        for (size_t i = 0; i < 6; ++i) {
            const double ti = t[i+1];
            if (ti < 0) {
                return false;
            }
            lt_sum[i+1] = lt_sum[i] + ti;
        }

        if constexpr (limits == ReachedLimits::ACC0_ACC1_VEL || limits == ReachedLimits::ACC0_VEL || limits == ReachedLimits::ACC1_VEL || limits == ReachedLimits::VEL) {
            if (t[3] < std::numeric_limits<double>::epsilon()) {
                return false;
            }
        }

        if constexpr (limits == ReachedLimits::ACC0 || limits == ReachedLimits::ACC0_ACC1) {
            if (t[1] < std::numeric_limits<double>::epsilon()) {
                return false;
            }
        }

        if constexpr (limits == ReachedLimits::ACC1 || limits == ReachedLimits::ACC0_ACC1) {
            if (t[5] < std::numeric_limits<double>::epsilon()) {
                return false;
            }
        }

        if (lt_sum[6] > t_max) { // For numerical reasons, is that needed?
            return false;
        }

        std::array<double, 7> lj;
        if constexpr (control_signs == ControlSigns::UDDU) {
            lj = {(t[0] > 0 ? jf : 0), 0, (t[2] > 0 ? -jf : 0), 0, (t[4] > 0 ? -jf : 0), 0, (t[6] > 0 ? jf : 0)};
        } else {
            lj = {(t[0] > 0 ? jf : 0), 0, (t[2] > 0 ? -jf : 0), 0, (t[4] > 0 ? jf : 0), 0, (t[6] > 0 ? -jf : 0)};
        }

        std::array<double, 8> la, lv, lp;
        la[0] = a[0];
        lv[0] = v[0];
        lp[0] = p[0];

        for (size_t i = 0; i < 7; ++i) {
            const double ti = t[i];
            const double ji = lj[i];
            const double ai = la[i];
            const double vi = lv[i];
            la[i+1] = ai + ti * ji;
            lv[i+1] = vi + ti * (ai + ti * ji / 2);
            lp[i+1] = lp[i] + ti * (vi + ti * (ai / 2 + ti * ji / 6));

            if constexpr (limits == ReachedLimits::ACC0_ACC1_VEL || limits == ReachedLimits::ACC0_ACC1 || limits == ReachedLimits::ACC0_VEL || limits == ReachedLimits::ACC1_VEL || limits == ReachedLimits::VEL) {
                if (i == 2) {
                    la[3] = 0.0;
                }
            }

            if constexpr (set_limits) {
                if constexpr (limits == ReachedLimits::ACC1) {
                    if (i == 2) {
                        la[3] = aMin;
                    }
                }

                if constexpr (limits == ReachedLimits::ACC0_ACC1) {
                    if (i == 0) {
                        la[1] = aMax;
                    }

                    if (i == 4) {
                        la[5] = aMin;
                    }
                }
            }
        }

        // Reject endpoint mismatches before computing envelope tolerances and zero-crossing checks
        if (!(std::abs(lp[7] - pf) < p_precision && std::abs(lv[7] - vf) < v_precision && std::abs(la[7] - af) < a_precision)) {
            return false;
        }

        const double aHi = std::max(aMax, aMin);
        const double aLo = std::min(aMax, aMin);
        const double aUppLim = aHi + scaled_tol(a_eps, aHi);
        const double aLowLim = aLo - scaled_tol(a_eps, aLo);
        if (!(la[1] >= aLowLim && la[3] >= aLowLim && la[5] >= aLowLim
            && la[1] <= aUppLim && la[3] <= aUppLim && la[5] <= aUppLim)) {
            return false;
        }

        const double vUpp = std::max(vMax, vMin);
        const double vLow = std::min(vMax, vMin);
        const double vUppLim = vUpp + scaled_tol(v_eps, vUpp);
        const double vLowLim = vLow - scaled_tol(v_eps, vLow);
        const double j_env = std::abs(jMax_env);
        const double v_init_max = (la[0] > 0.0 && j_env > 0.0) ? (lv[0] + 0.5 * la[0] * (la[0] / j_env)) : lv[0];
        const double v_init_min = (la[0] < 0.0 && j_env > 0.0) ? (lv[0] - 0.5 * la[0] * (la[0] / j_env)) : lv[0];
        const double vUpp01 = std::max(vUpp, v_init_max);
        const double vLow01 = std::min(vLow, v_init_min);
        const double vUppLim_01 = vUpp01 + scaled_tol(v_eps, vUpp01);
        const double vLowLim_01 = vLow01 - scaled_tol(v_eps, vLow01);

        // Velocity limit in segments 0..1 is bounded by the physical initial-state overshoot envelope
        if (!(lv[1] <= vUppLim_01 && lv[2] <= vUppLim_01
            && lv[1] >= vLowLim_01 && lv[2] >= vLowLim_01
            && lv[3] <= vUppLim && lv[4] <= vUppLim && lv[5] <= vUppLim && lv[6] <= vUppLim
            && lv[3] >= vLowLim && lv[4] >= vLowLim && lv[5] >= vLowLim && lv[6] >= vLowLim)) {
            return false;
        }

        for (size_t i = 0; i < 7; ++i) {
            if (la[i+1] * la[i] < 0.0 && lj[i] != 0.0) {
                const double v_a_zero = lv[i] + 0.5 * la[i] * (-la[i] / lj[i]);
                if (i > 1) {
                    if (v_a_zero > vUppLim || v_a_zero < vLowLim) {
                        return false;
                    }
                } else {
                    if (v_a_zero > vUppLim_01 || v_a_zero < vLowLim_01) {
                        return false;
                    }
                }
            }
        }

        t_sum = lt_sum;
        j = lj;
        a = la;
        v = lv;
        p = lp;
        this->control_signs = control_signs;
        this->limits = limits;
        direction = (vMax > vMin || (vMax == vMin && (aMax > aMin || (aMax == aMin && jf > 0)))) ? Profile::Direction::UP : Profile::Direction::DOWN;
        return true;
    }

    template<ControlSigns control_signs, ReachedLimits limits, bool set_limits = false>
    inline bool check(double jf, double vMax, double vMin, double aMax, double aMin) {
        return check_with_jmax<control_signs, limits, set_limits>(jf, vMax, vMin, aMax, aMin, jf);
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_with_timing(double, double jf, double vMax, double vMin, double aMax, double aMin) {
        // Time doesn't need to be checked as every profile has a: tf - ... equation
        return check<control_signs, limits>(jf, vMax, vMin, aMax, aMin); // && (std::abs(t_sum.back() - tf) < t_precision);
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_with_timing(double, double jf, double vMax, double vMin, double aMax, double aMin, double jMax) {
        return (std::abs(jf) <= std::abs(jMax) + scaled_tol(j_eps, jMax)) && check_with_jmax<control_signs, limits>(jf, vMax, vMin, aMax, aMin, jMax);
    }

    inline void set_boundary(const Profile& profile) {
        a[0] = profile.a[0];
        v[0] = profile.v[0];
        p[0] = profile.p[0];
        af = profile.af;
        vf = profile.vf;
        pf = profile.pf;
        brake = profile.brake;
        accel = profile.accel;
    }

    inline void set_boundary(double p0_new, double v0_new, double a0_new, double pf_new, double vf_new, double af_new) {
        a[0] = a0_new;
        v[0] = v0_new;
        p[0] = p0_new;
        af = af_new;
        vf = vf_new;
        pf = pf_new;
    }


    // For second-order position interface
    template<ControlSigns control_signs, ReachedLimits limits>
    bool check_for_second_order(double aUp, double aDown, double vMax, double vMin) {
        if (t[0] < 0) {
            return false;
        }

        t_sum[0] = t[0];
        for (size_t i = 0; i < 6; ++i) {
            if (t[i+1] < 0) {
                return false;
            }

            t_sum[i+1] = t_sum[i] + t[i+1];
        }

        if (t_sum.back() > t_max) { // For numerical reasons, is that needed?
            return false;
        }

        j = {0, 0, 0, 0, 0, 0, 0};
        if constexpr (control_signs == ControlSigns::UDDU) {
            a = {(t[0] > 0 ? aUp : 0), 0, (t[2] > 0 ? aDown : 0), 0, (t[4] > 0 ? aDown : 0), 0, (t[6] > 0 ? aUp : 0), af};
        } else {
            a = {(t[0] > 0 ? aUp : 0), 0, (t[2] > 0 ? aDown : 0), 0, (t[4] > 0 ? aUp : 0), 0, (t[6] > 0 ? aDown : 0), af};
        }

        direction = (vMax > vMin || (vMax == vMin && aUp > aDown)) ? Profile::Direction::UP : Profile::Direction::DOWN;
        const double vHi = std::max(vMax, vMin);
        const double vLo = std::min(vMax, vMin);
        const double vUppLim = vHi + scaled_tol(v_eps, vHi);
        const double vLowLim = vLo - scaled_tol(v_eps, vLo);

        for (size_t i = 0; i < 7; ++i) {
            v[i+1] = v[i] + t[i] * a[i];
            p[i+1] = p[i] + t[i] * (v[i] + t[i] * a[i] / 2);
        }

        this->control_signs = control_signs;
        this->limits = limits;

        // Velocity limit can be broken in the beginning if both initial velocity and acceleration are too high
        // std::cout << std::setprecision(16) << "target: " << std::abs(p.back() - pf) << " " << std::abs(v.back() - vf) << " " << std::abs(a.back() - af) << " T: " << t_sum.back() << " " << to_string() << std::endl;
        return std::abs(p.back() - pf) < p_precision && std::abs(v.back() - vf) < v_precision
            && v[2] <= vUppLim && v[3] <= vUppLim && v[4] <= vUppLim && v[5] <= vUppLim && v[6] <= vUppLim
            && v[2] >= vLowLim && v[3] >= vLowLim && v[4] >= vLowLim && v[5] >= vLowLim && v[6] >= vLowLim;
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_second_order_with_timing(double, double aUp, double aDown, double vMax, double vMin) {
        // Time doesn't need to be checked as every profile has a: tf - ... equation
        return check_for_second_order<control_signs, limits>(aUp, aDown, vMax, vMin); // && (std::abs(t_sum.back() - tf) < t_precision);
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_second_order_with_timing(double tf, double aUp, double aDown, double vMax, double vMin, double aMax, double aMin) {
        const double aLo = std::min(aMax, aMin);
        const double aHi = std::max(aMax, aMin);
        const double aLoTol = scaled_tol(a_eps, aLo);
        const double aHiTol = scaled_tol(a_eps, aHi);
        return (aLo - aLoTol <= aUp) && (aUp <= aHi + aHiTol) && (aLo - aLoTol <= aDown) && (aDown <= aHi + aHiTol) && check_for_second_order_with_timing<control_signs, limits>(tf, aUp, aDown, vMax, vMin);
    }


    // For first-order position interface
    template<ControlSigns control_signs, ReachedLimits limits>
    bool check_for_first_order(double vUp) {
        // ReachedLimits::VEL
        if (t[3] < 0.0) {
            return false;
        }

        t_sum = {0, 0, 0, t[3], t[3], t[3], t[3]};
        if (t_sum.back() > t_max) { // For numerical reasons, is that needed?
            return false;
        }

        j = {0, 0, 0, 0, 0, 0, 0};
        a = {0, 0, 0, 0, 0, 0, 0, af};
        v = {0, 0, 0, t[3] > 0 ? vUp : 0, 0, 0, 0, vf};
        for (size_t i = 0; i < 7; ++i) {
            p[i+1] = p[i] + t[i] * (v[i] + t[i] * a[i] / 2);
        }

        this->control_signs = control_signs;
        this->limits = limits;

        direction = (vUp > 0) ? Profile::Direction::UP : Profile::Direction::DOWN;

        return std::abs(p.back() - pf) < p_precision;
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_first_order_with_timing(double, double vUp) {
        // Time doesn't need to be checked as every profile has a: tf - ... equation
        return check_for_first_order<control_signs, limits>(vUp); // && (std::abs(t_sum.back() - tf) < t_precision);
    }

    template<ControlSigns control_signs, ReachedLimits limits>
    inline bool check_for_first_order_with_timing(double tf, double vUp, double vMax, double vMin) {
        const double vLo = std::min(vMax, vMin);
        const double vHi = std::max(vMax, vMin);
        return (vLo - scaled_tol(v_eps, vLo) <= vUp) && (vUp <= vHi + scaled_tol(v_eps, vHi)) && check_for_first_order_with_timing<control_signs, limits>(tf, vUp);
    }



    // Secondary features
    static void check_position_extremum(double t_ext, double t_sum, double t, double p, double v, double a, double j, Bound& ext) {
        if (0 < t_ext && t_ext < t) {
            double p_ext, a_ext;
            std::tie(p_ext, std::ignore, a_ext) = integrate(t_ext, p, v, a, j);
            if (a_ext > 0 && p_ext < ext.min) {
                ext.min = p_ext;
                ext.t_min = t_sum + t_ext;
            } else if (a_ext < 0 && p_ext > ext.max) {
                ext.max = p_ext;
                ext.t_max = t_sum + t_ext;
            }
        }
    }

    static void check_step_for_position_extremum(double t_sum, double t, double p, double v, double a, double j, Bound& ext) {
        if (p < ext.min) {
            ext.min = p;
            ext.t_min = t_sum;
        }
        if (p > ext.max) {
            ext.max = p;
            ext.t_max = t_sum;
        }

        if (j != 0.0) {
            const double b = a / j;
            const double c = 2.0 * (v / j);
            if (std::isfinite(b) && std::isfinite(c)) {
                const double abs_b = std::abs(b);
                if (abs_b <= 1e150) {
                    const double D_t = b * b - c;
                    if (D_t > 0.0 && std::isfinite(D_t)) {
                        const double D_sqrt = std::sqrt(D_t);
                        if (b != 0.0) {
                            const double q = -b - std::copysign(D_sqrt, b);
                            check_position_extremum(q, t_sum, t, p, v, a, j, ext);
                            if (q != 0.0) {
                                check_position_extremum(c / q, t_sum, t, p, v, a, j, ext);
                            }
                        } else {
                            check_position_extremum(-D_sqrt, t_sum, t, p, v, a, j, ext);
                            check_position_extremum(D_sqrt, t_sum, t, p, v, a, j, ext);
                        }
                    }
                } else {
                    const double D_sc = 1.0 - (c / b) / b;
                    if (D_sc > 0.0 && std::isfinite(D_sc)) {
                        const double D_sqrt = abs_b * std::sqrt(D_sc);
                        const double q = -b - std::copysign(D_sqrt, b);
                        check_position_extremum(q, t_sum, t, p, v, a, j, ext);
                        if (q != 0.0 && std::isfinite(q)) {
                            check_position_extremum(c / q, t_sum, t, p, v, a, j, ext);
                        }
                    }
                }
            }
        } else if (a != 0.0) {
            check_position_extremum(-v / a, t_sum, t, p, v, a, 0.0, ext);
        }
    }

    Bound get_position_extrema() const {
        Bound extrema;
        extrema.min = std::numeric_limits<double>::infinity();
        extrema.max = -std::numeric_limits<double>::infinity();

        if (brake.duration > 0.0) {
            if (brake.t[0] > 0.0) {
                check_step_for_position_extremum(0.0, brake.t[0], brake.p[0], brake.v[0], brake.a[0], brake.j[0], extrema);
            }
            if (brake.t[1] > 0.0) {
                check_step_for_position_extremum(brake.t[0], brake.t[1], brake.p[1], brake.v[1], brake.a[1], brake.j[1], extrema);
            }
        }

        double t_current_sum {0.0};
        for (size_t i = 0; i < 7; ++i) {
            if (i > 0) {
                t_current_sum = t_sum[i - 1];
            }
            check_step_for_position_extremum(t_current_sum + brake.duration, t[i], p[i], v[i], a[i], j[i], extrema);
        }

        const double p_end = p.back();
        if (p_end < extrema.min) {
            extrema.min = p_end;
            extrema.t_min = t_sum.back() + brake.duration;
        }
        if (p_end > extrema.max) {
            extrema.max = p_end;
            extrema.t_max = t_sum.back() + brake.duration;
        }

        return extrema;
    }

    bool get_first_state_at_position(double pt, double& time, double time_after=0.0) const {
        if (!std::isfinite(pt) || !std::isfinite(time_after)) {
            return false;
        }

        double t_cum = 0.0;

        auto check_segment = [&](double seg_t, double seg_p, double seg_v, double seg_a, double seg_j) -> bool {
            if (seg_t <= 0.0) {
                return false;
            }

            const double t_seg_end = t_cum + seg_t;
            const double t_after_tol = 64.0 * DBL_EPSILON * std::max(std::abs(time_after), t_seg_end);
            if (time_after > t_seg_end + t_after_tol) {
                t_cum = t_seg_end;
                return false;
            }

            // Dimensionless time u = t / seg_t in [0, 1]
            const double c3 = (seg_j * seg_t * seg_t * seg_t) / 6.0;
            const double c2 = (seg_a * seg_t * seg_t) / 2.0;
            const double c1 = seg_v * seg_t;
            const double c0 = seg_p - pt;

            const double seg_disp = std::abs(c3) + std::abs(c2) + std::abs(c1);
            const double p_seg_end = seg_p + (c1 + c2 + c3);
            const double p_ulp = DBL_EPSILON * std::max({std::abs(seg_p), std::abs(p_seg_end), std::abs(pt)});

            auto eval_f = [&](double u) -> double {
                return ((c3 * u + c2) * u + c1) * u + c0;
            };
            auto eval_df = [&](double u) -> double {
                return (3.0 * c3 * u + 2.0 * c2) * u + c1;
            };

            // Fast bound rejection: on u in [0, 1], |c3*u^3 + c2*u^2 + c1*u| <= seg_disp
            if (std::abs(c0) > seg_disp * (1.0 + 1e-9) + 16.0 * p_ulp) {
                t_cum = t_seg_end;
                return false;
            }

            // Exact knot hit at segment start
            if (c0 == 0.0 && t_cum + t_after_tol >= time_after) {
                time = std::min(t_seg_end, std::max(time_after, t_cum));
                return true;
            }

            // Stationary segment
            if (seg_disp == 0.0) {
                if (std::abs(c0) <= 2.0 * p_ulp) {
                    time = std::min(t_seg_end, std::max(time_after, t_cum));
                    return true;
                }
                t_cum = t_seg_end;
                return false;
            }

            // Interior self-query check right at time_after
            if (time_after > t_cum && time_after <= t_seg_end) {
                const double u_ta = (time_after - t_cum) / seg_t;
                if (std::abs(eval_f(u_ta)) <= 4.0 * p_ulp) {
                    time = time_after;
                    return true;
                }
            }

            const double u_lo = (time_after > t_cum) ? std::max(0.0, std::min(1.0, (time_after - t_cum - t_after_tol) / seg_t)) : 0.0;

            // Partition [u_lo, 1.0] at stationary points (v(t) == 0) into at most 3 monotonic sub-intervals
            std::array<double, 4> u_knots {u_lo, 1.0, 0.0, 0.0};
            size_t n_knots = 2;
            auto add_knot = [&](double u_val) {
                if (std::isfinite(u_val) && u_val > u_lo && u_val < 1.0) {
                    u_knots[n_knots++] = u_val;
                }
            };

            if (seg_j != 0.0) {
                const double b = seg_a / seg_j;
                const double c = 2.0 * (seg_v / seg_j);
                if (std::isfinite(b) && std::isfinite(c)) {
                    const double abs_b = std::abs(b);
                    if (abs_b <= 1e150) {
                        const double D_t = b * b - c;
                        if (D_t >= 0.0 && std::isfinite(D_t)) {
                            const double D_sqrt = std::sqrt(D_t);
                            if (b != 0.0) {
                                const double q = -b - std::copysign(D_sqrt, b);
                                add_knot(q / seg_t);
                                if (q != 0.0) {
                                    add_knot((c / q) / seg_t);
                                }
                            } else {
                                add_knot(-D_sqrt / seg_t);
                                add_knot(D_sqrt / seg_t);
                            }
                        }
                    } else {
                        const double D_sc = 1.0 - (c / b) / b;
                        if (D_sc >= 0.0 && std::isfinite(D_sc)) {
                            const double D_sqrt = abs_b * std::sqrt(D_sc);
                            const double q = -b - std::copysign(D_sqrt, b);
                            add_knot(q / seg_t);
                            if (q != 0.0 && std::isfinite(q)) {
                                add_knot((c / q) / seg_t);
                            }
                        }
                    }
                }
            } else if (seg_a != 0.0) {
                add_knot((-seg_v / seg_a) / seg_t);
            }

            std::sort(u_knots.begin(), u_knots.begin() + static_cast<std::ptrdiff_t>(n_knots));

            const double ext_tol = std::max(16.0 * p_ulp, 1e-14 * seg_disp);

            for (size_t k = 0; k + 1 < n_knots; ++k) {
                const double ua = u_knots[k];
                const double ub = u_knots[k + 1];
                const double fa = eval_f(ua);
                const double fb = eval_f(ub);

                if (fa == 0.0 || (k > 0 && std::abs(fa) <= ext_tol)) {
                    const double t_cand = t_cum + ua * seg_t;
                    if (t_cand + t_after_tol >= time_after) {
                        time = std::min(t_seg_end, std::max(time_after, t_cand));
                        return true;
                    }
                }

                if ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0)) {
                    double lo = ua;
                    double hi = ub;
                    double flo = fa;
                    double u = 0.5 * (lo + hi);
                    const double u_sec = ua - fa * (ub - ua) / (fb - fa);
                    if (std::isfinite(u_sec) && u_sec > lo && u_sec < hi) {
                        u = u_sec;
                    }

                    for (int iter = 0; iter < 64; ++iter) {
                        const double fu = eval_f(u);
                        if (fu == 0.0 || (hi - lo) <= 4.0 * DBL_EPSILON * std::max(1.0, u)) {
                            break;
                        }
                        if ((flo < 0.0) == (fu < 0.0)) {
                            lo = u;
                            flo = fu;
                        } else {
                            hi = u;
                        }
                        const double dfu = eval_df(u);
                        double u_next = 0.5 * (lo + hi);
                        if (dfu != 0.0) {
                            const double u_newton = u - fu / dfu;
                            if (std::isfinite(u_newton) && u_newton > lo && u_newton < hi) {
                                u_next = u_newton;
                            }
                        }
                        u = u_next;
                    }

                    const double t_cand = t_cum + u * seg_t;
                    if (t_cand + t_after_tol >= time_after) {
                        time = std::min(t_seg_end, std::max(time_after, t_cand));
                        return true;
                    }
                }

                if (k + 2 == n_knots && fb == 0.0) {
                    if (t_seg_end + t_after_tol >= time_after) {
                        time = std::min(t_seg_end, std::max(time_after, t_seg_end));
                        return true;
                    }
                }
            }

            t_cum = t_seg_end;
            return false;
        };

        if (brake.duration > 0.0) {
            if (check_segment(brake.t[0], brake.p[0], brake.v[0], brake.a[0], brake.j[0])) {
                return true;
            }
            if (check_segment(brake.t[1], brake.p[1], brake.v[1], brake.a[1], brake.j[1])) {
                return true;
            }
        }

        for (size_t i = 0; i < 7; ++i) {
            if (check_segment(t[i], p[i], v[i], a[i], j[i])) {
                return true;
            }
        }

        const double total_duration = t_sum.back() + brake.duration;
        const double p_start = (brake.duration > 0.0) ? ((brake.t[0] > 0.0) ? brake.p[0] : brake.p[1]) : p[0];
        const double p_end = p.back();
        const double p_disp = std::max(std::abs(p_end - p_start), std::abs(p_end - p[0]));
        const double p_abs_eps = 16.0 * DBL_EPSILON * std::max({std::abs(p_start), std::abs(p_end), std::abs(pt)});
        const double p_tol = std::max(1e-9 * p_disp, p_abs_eps);
        const double t_end_tol = 64.0 * DBL_EPSILON * std::max(std::abs(time_after), total_duration);
        if (std::abs(p_end - pt) <= p_tol && total_duration + t_end_tol >= time_after) {
            time = total_duration;
            return true;
        }

        return false;
    }

    std::string to_string() const {
        std::string result;
        switch (direction) {
            case Direction::UP: result += "UP_"; break;
            case Direction::DOWN: result += "DOWN_"; break;
        }
        switch (limits) {
            case ReachedLimits::ACC0_ACC1_VEL: result += "ACC0_ACC1_VEL"; break;
            case ReachedLimits::VEL: result += "VEL"; break;
            case ReachedLimits::ACC0: result += "ACC0"; break;
            case ReachedLimits::ACC1: result += "ACC1"; break;
            case ReachedLimits::ACC0_ACC1: result += "ACC0_ACC1"; break;
            case ReachedLimits::ACC0_VEL: result += "ACC0_VEL"; break;
            case ReachedLimits::ACC1_VEL: result += "ACC1_VEL"; break;
            case ReachedLimits::NONE: result += "NONE"; break;
        }
        switch (control_signs) {
            case ControlSigns::UDDU: result += "_UDDU"; break;
            case ControlSigns::UDUD: result += "_UDUD"; break;
        }
        return result;
    }
};

} // namespace ruckig
