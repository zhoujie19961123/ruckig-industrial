#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>

#include <ruckig/block.hpp>
#include <ruckig/position.hpp>


namespace ruckig {

namespace {

inline double clamp_tiny_neg_t(double val, double ref, double jMax) {
    constexpr double a_eps {1e-12};
    const double tol = std::min(16.0 * DBL_EPSILON * std::abs(ref), a_eps / std::abs(jMax));
    return (val < 0.0 && val >= -tol) ? 0.0 : val;
}

inline double clamp_tiny_neg_sq(double val, double ref_sq) {
    const double tol = 16.0 * DBL_EPSILON * std::abs(ref_sq);
    return (val < 0.0 && val >= -tol) ? 0.0 : val;
}

//! Minimum stopping displacement from (v >= 0, a) to (0, 0) under v >= 0, a >= a_neg_lim (< 0), |j| <= jMax (> 0)
inline double dp_stop_pos(double v, double a, double a_neg_lim, double jMax) {
    if (v <= 0.0 && a <= 0.0) {
        return 0.0;
    }
    if (a < 0.0 && jMax * v <= 0.5 * a * a) {
        const double t2 = -a / jMax;
        const double dp = t2 * (v + t2 * (0.5 * a + t2 * jMax / 6.0));
        return std::max(0.0, dp);
    }
    const double a_low_sq = jMax * v + 0.5 * a * a;
    const double a_low_mag = std::sqrt(std::max(0.0, a_low_sq));
    double t0 {0.0}, t1 {0.0}, t2 {0.0};
    if (a_low_mag <= -a_neg_lim) {
        const double a_low = -a_low_mag;
        t0 = std::max(0.0, (a - a_low) / jMax);
        t2 = a_low_mag / jMax;
    } else {
        t0 = std::max(0.0, (a - a_neg_lim) / jMax);
        t2 = -a_neg_lim / jMax;
        const double v_rem = v + (0.5 * a * a - a_neg_lim * a_neg_lim) / jMax;
        t1 = std::max(0.0, v_rem / (-a_neg_lim));
    }
    double p_cur {0.0}, v_cur {v}, a_cur {a};
    std::tie(p_cur, v_cur, a_cur) = integrate(t0, p_cur, v_cur, a_cur, -jMax);
    std::tie(p_cur, v_cur, a_cur) = integrate(t1, p_cur, v_cur, a_cur, 0.0);
    std::tie(p_cur, v_cur, a_cur) = integrate(t2, p_cur, v_cur, a_cur, jMax);
    return std::max(0.0, p_cur);
}

} // namespace

PositionThirdOrderStep1::PositionThirdOrderStep1(double p0, double v0, double a0, double pf, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax): v0(v0), a0(a0), vf(vf), af(af), _vMax(vMax), _vMin(vMin), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    pd = pf - p0;

    v0_v0 = v0 * v0;
    vf_vf = vf * vf;

    a0_a0 = a0 * a0;
    af_af = af * af;

    a0_p3 = a0 * a0_a0;
    a0_p4 = a0_a0 * a0_a0;
    af_p3 = af * af_af;
    af_p4 = af_af * af_af;

    // max values needs to be invariant to plus minus sign change
    jMax_jMax = jMax * jMax;
}

void PositionThirdOrderStep1::time_all_vel(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax, bool) const {
    if (vMax == 0.0 || jMax_jMax == 0.0 || !std::isfinite(jMax_jMax)) {
        return;
    }
    const double base_max = std::max({std::abs(jMax), std::abs(a0), std::abs(af), std::abs(v0), std::abs(vf), std::abs(pd)});
    if (!(base_max < 1e50 && std::abs(vMax) < 1e50)) {
        return;
    }
    const bool a_max_ok = (std::abs(aMax) < 1e50);
    const bool a_min_ok = (std::abs(aMin) < 1e50);

    const double d_aMax_j = aMax * jMax;
    const double d_aMin_j = aMin * jMax;
    const bool d_aMax_j_ok = (a_max_ok && d_aMax_j != 0.0 && std::isfinite(d_aMax_j));
    const bool d_aMin_j_ok = (a_min_ok && d_aMin_j != 0.0 && std::isfinite(d_aMin_j));

    // ACC0_ACC1_VEL
    if (d_aMax_j_ok && d_aMin_j_ok) {
        const double d_all = 24*aMax*aMin*jMax_jMax*vMax;
        if (d_all != 0.0 && std::isfinite(d_all)) {
            profile->t[0] = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
            profile->t[1] = (a0_a0/2 - aMax*aMax - jMax*(v0 - vMax))/d_aMax_j;
            profile->t[2] = aMax/jMax;
            profile->t[3] = (3*(a0_p4*aMin - af_p4*aMax) + 8*aMax*aMin*(af_p3 - a0_p3 + 3*jMax*(a0*v0 - af*vf)) + 6*a0_a0*aMin*(aMax*aMax - 2*jMax*v0) - 6*af_af*aMax*(aMin*aMin - 2*jMax*vf) - 12*jMax*(aMax*aMin*(aMax*(v0 + vMax) - aMin*(vf + vMax) - 2*jMax*pd) + (aMin - aMax)*jMax*vMax*vMax + jMax*(aMax*vf_vf - aMin*v0_v0)))/d_all;
            profile->t[4] = -aMin/jMax;
            profile->t[5] = -(af_af/2 - aMin*aMin - jMax*(vf - vMax))/d_aMin_j;
            profile->t[6] = clamp_tiny_neg_t(profile->t[4] + af/jMax, std::max(std::abs(profile->t[4]), std::abs(af/jMax)), jMax);

            if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
                add_profile(profile);
                return;
            }
        }
    }

    // ACC1_VEL
    const double t_acc0_ref_sq = a0_a0/(2*jMax_jMax) + (std::abs(vMax) + std::abs(v0))/std::abs(jMax);
    const double t_acc0_sq = clamp_tiny_neg_sq(a0_a0/(2*jMax_jMax) + (vMax - v0)/jMax, t_acc0_ref_sq);
    const bool t_acc0_ok = (t_acc0_sq >= 0.0 && std::isfinite(t_acc0_sq));
    const double t_acc0 = t_acc0_ok ? std::sqrt(t_acc0_sq) : 0.0;
    const double d_acc1 = 24*aMin*jMax_jMax*vMax;
    const bool d_acc1_ok = (a_min_ok && d_acc1 != 0.0 && std::isfinite(d_acc1));

    if (d_acc1_ok && t_acc0_ok) {
        profile->t[0] = clamp_tiny_neg_t(t_acc0 - a0/jMax, std::max(std::abs(t_acc0), std::abs(a0/jMax)), jMax);
        profile->t[1] = 0;
        profile->t[2] = t_acc0;
        profile->t[3] = -(3*af_p4 - 8*aMin*(af_p3 - a0_p3) - 24*aMin*jMax*(a0*v0 - af*vf) + 6*af_af*(aMin*aMin - 2*jMax*vf) - 12*jMax*(2*aMin*jMax*pd + aMin*aMin*(vf + vMax) + jMax*(vMax*vMax - vf_vf) + aMin*t_acc0*(a0_a0 - 2*jMax*(v0 + vMax))))/d_acc1;
        // profile->t[4] = -aMin/jMax;
        // profile->t[5] = -(af_af/2 - aMin*aMin + jMax*(vMax - vf))/(aMin*jMax);
        // profile->t[6] = profile->t[4] + af/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // Handle sqrt 1-ULP amplification when a0/jMax is small and state lies on the t[2] boundary (t[0] == 0)
    const double t_a0_zero = a0/jMax;
    const bool need_a0_fallback = (t_a0_zero >= 0.0 && (!t_acc0_ok || t_acc0 < t_a0_zero));
    if (d_acc1_ok && need_a0_fallback) {
        profile->t[0] = 0;
        profile->t[1] = 0;
        profile->t[2] = t_a0_zero;
        profile->t[3] = -(3*af_p4 - 8*aMin*(af_p3 - a0_p3) - 24*aMin*jMax*(a0*v0 - af*vf) + 6*af_af*(aMin*aMin - 2*jMax*vf) - 12*jMax*(2*aMin*jMax*pd + aMin*aMin*(vf + vMax) + jMax*(vMax*vMax - vf_vf) + aMin*t_a0_zero*(a0_a0 - 2*jMax*(v0 + vMax))))/d_acc1;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // ACC0_VEL
    const double t_acc1_ref_sq = af_af/(2*jMax_jMax) + (std::abs(vMax) + std::abs(vf))/std::abs(jMax);
    const double t_acc1_sq = clamp_tiny_neg_sq(af_af/(2*jMax_jMax) + (vMax - vf)/jMax, t_acc1_ref_sq);
    const bool t_acc1_ok = (t_acc1_sq >= 0.0 && std::isfinite(t_acc1_sq));
    const double t_acc1 = t_acc1_ok ? std::sqrt(t_acc1_sq) : 0.0;
    const double d_acc0 = 24*aMax*jMax_jMax*vMax;
    const bool d_acc0_ok = (d_aMax_j_ok && d_acc0 != 0.0 && std::isfinite(d_acc0));

    if (d_acc0_ok && t_acc1_ok) {
        profile->t[0] = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
        profile->t[1] = (a0_a0/2 - aMax*aMax - jMax*(v0 - vMax))/d_aMax_j;
        profile->t[2] = aMax/jMax;
        profile->t[3] = (3*a0_p4 + 8*aMax*(af_p3 - a0_p3) + 24*aMax*jMax*(a0*v0 - af*vf) + 6*a0_a0*(aMax*aMax - 2*jMax*v0) - 12*jMax*(-2*aMax*jMax*pd + aMax*aMax*(v0 + vMax) + jMax*(vMax*vMax - v0_v0) + aMax*t_acc1*(-af_af + 2*(vf + vMax)*jMax)))/d_acc0;
        profile->t[4] = t_acc1;
        profile->t[5] = 0;
        profile->t[6] = clamp_tiny_neg_t(t_acc1 + af/jMax, std::max(std::abs(t_acc1), std::abs(af/jMax)), jMax);

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // Symmetric fallback: handle sqrt 1-ULP amplification when -af/jMax is small and target lies on the t[4] boundary (t[6] == 0)
    const double t_af_zero = -af/jMax;
    const bool need_af_fallback = (t_af_zero >= 0.0 && (!t_acc1_ok || t_acc1 < t_af_zero));
    if (d_acc0_ok && need_af_fallback) {
        profile->t[3] = (3*a0_p4 + 8*aMax*(af_p3 - a0_p3) + 24*aMax*jMax*(a0*v0 - af*vf) + 6*a0_a0*(aMax*aMax - 2*jMax*v0) - 12*jMax*(-2*aMax*jMax*pd + aMax*aMax*(v0 + vMax) + jMax*(vMax*vMax - v0_v0) + aMax*t_af_zero*(-af_af + 2*(vf + vMax)*jMax)))/d_acc0;
        profile->t[4] = t_af_zero;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // VEL
    const double d_vel_3 = 3*jMax_jMax*vMax;
    const double d_vel_1 = jMax*vMax;
    if (d_vel_3 == 0.0 || !std::isfinite(d_vel_3) || d_vel_1 == 0.0 || !std::isfinite(d_vel_1)) {
        return;
    }

    // Solution 3/4
    auto try_vel = [&](double ta0, double t0, double ta1, double t6) -> bool {
        profile->t[0] = t0;
        profile->t[1] = 0;
        profile->t[2] = ta0;
        profile->t[3] = (af_p3 - a0_p3)/d_vel_3 + (a0*v0 - af*vf + (af_af*ta1 + a0_a0*ta0)/2)/d_vel_1 - (v0/vMax + 1.0)*ta0 - (vf/vMax + 1.0)*ta1 + pd/vMax;
        profile->t[4] = ta1;
        profile->t[5] = 0;
        profile->t[6] = t6;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return true;
        }
        return false;
    };

    const double t0_norm = t_acc0_ok ? clamp_tiny_neg_t(t_acc0 - a0/jMax, std::max(std::abs(t_acc0), std::abs(a0/jMax)), jMax) : 0.0;
    const double t6_norm = t_acc1_ok ? clamp_tiny_neg_t(t_acc1 + af/jMax, std::max(std::abs(t_acc1), std::abs(af/jMax)), jMax) : 0.0;

    if (t_acc0_ok && t_acc1_ok && try_vel(t_acc0, t0_norm, t_acc1, t6_norm)) {
        return;
    }
    if (need_a0_fallback && t_acc1_ok && try_vel(t_a0_zero, 0.0, t_acc1, t6_norm)) {
        return;
    }
    if (need_af_fallback && t_acc0_ok && try_vel(t_acc0, t0_norm, t_af_zero, 0.0)) {
        return;
    }
    if (need_a0_fallback && need_af_fallback) {
        try_vel(t_a0_zero, 0.0, t_af_zero, 0.0);
    }
}

void PositionThirdOrderStep1::time_acc0_acc1(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax, bool return_after_found) const {
    if (aMax == 0.0 || aMin == 0.0 || aMax == aMin) {
        return;
    }
    const double lim_max = std::max({std::abs(aMax), std::abs(aMin), std::abs(jMax), std::abs(a0), std::abs(af), std::abs(v0), std::abs(vf), std::abs(pd)});
    if (!(lim_max < 1e50)) {
        return;
    }
    const double d_am = aMax - aMin;
    const double d_h1 = 3*d_am*jMax_jMax;
    const double d_aMax_j = 2*aMax*jMax;
    const double d_aMin_j = 2*aMin*jMax;
    if (d_am == 0.0 || !std::isfinite(d_am) || d_h1 == 0.0 || !std::isfinite(d_h1)
        || d_aMax_j == 0.0 || !std::isfinite(d_aMax_j) || d_aMin_j == 0.0 || !std::isfinite(d_aMin_j)) {
        return;
    }
    double h1 = (3*(af_p4*aMax - a0_p4*aMin) + aMax*aMin*(8*(a0_p3 - af_p3) + 3*aMax*aMin*d_am + 6*aMin*af_af - 6*aMax*a0_a0) + 12*jMax*(aMax*aMin*((aMax - 2*a0)*v0 - (aMin - 2*af)*vf) + aMin*a0_a0*v0 - aMax*af_af*vf))/d_h1 + 4*(aMax*vf_vf - aMin*v0_v0 - 2*aMin*aMax*pd)/d_am;

    if (h1 >= 0 && std::isfinite(h1)) {
        h1 = std::sqrt(h1) / 2;
        const double h2 = a0_a0/d_aMax_j + (aMin - 2*aMax)/(2*jMax) - v0/aMax;
        const double h3 = -af_af/d_aMin_j - (aMax - 2*aMin)/(2*jMax) + vf/aMin;

        // UDDU: Solution 2
        if (h2 > h1/aMax && h3 > -h1/aMin) {
            profile->t[0] = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
            profile->t[1] = h2 - h1/aMax;
            profile->t[2] = aMax/jMax;
            profile->t[3] = 0;
            profile->t[4] = -aMin/jMax;
            profile->t[5] = h3 + h1/aMin;
            profile->t[6] = clamp_tiny_neg_t(profile->t[4] + af/jMax, std::max(std::abs(profile->t[4]), std::abs(af/jMax)), jMax);

            if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1, true>(jMax, vMax, vMin, aMax, aMin)) {
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // UDDU: Solution 1
        if (h2 > -h1/aMax && h3 > h1/aMin) {
            profile->t[0] = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
            profile->t[1] = h2 + h1/aMax;
            profile->t[2] = aMax/jMax;
            profile->t[3] = 0;
            profile->t[4] = -aMin/jMax;
            profile->t[5] = h3 - h1/aMin;
            profile->t[6] = clamp_tiny_neg_t(profile->t[4] + af/jMax, std::max(std::abs(profile->t[4]), std::abs(af/jMax)), jMax);

            if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1, true>(jMax, vMax, vMin, aMax, aMin)) {
                add_profile(profile);
            }
        }
    }
}

void PositionThirdOrderStep1::time_all_none_acc0_acc1(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax, bool return_after_found) const {
    const double base_max = std::max({std::abs(jMax), std::abs(a0), std::abs(af), std::abs(v0), std::abs(vf), std::abs(pd)});
    const double d_j3_none = 3*jMax*jMax_jMax;
    if (!(base_max < 1e50) || jMax_jMax == 0.0 || !std::isfinite(jMax_jMax) || d_j3_none == 0.0 || !std::isfinite(d_j3_none)) {
        return;
    }
    const double d_2aMax_j = 2*aMax*jMax;
    const double d_2aMin_j = 2*jMax*aMin;
    const double d_j4 = jMax_jMax*jMax_jMax;
    const double d_12j4 = 12*d_j4;
    const bool a_max_ok = (std::abs(aMax) < 1e50 && aMax != 0.0 && d_2aMax_j != 0.0 && std::isfinite(d_2aMax_j) && d_12j4 != 0.0 && std::isfinite(d_12j4));
    const bool a_min_ok = (std::abs(aMin) < 1e50 && aMin != 0.0 && d_2aMin_j != 0.0 && std::isfinite(d_2aMin_j) && d_j4 != 0.0 && std::isfinite(d_j4));
    // NONE UDDU / UDUD Strategy: t7 == 0 (equals UDDU), this one is in particular prone to numerical issues
    const double h2_none = (a0_a0 - af_af)/(2*jMax) + (vf - v0);
    const double h2_h2 = h2_none*h2_none;
    const double t_min_none = (a0 - af)/jMax;
    const double t_max_none = (aMax - aMin)/jMax;
    const double t_max_none_ref = std::isfinite(t_max_none) ? std::abs(t_max_none) : 0.0;

    std::array<double, 4> polynom_none;
    polynom_none[0] = 0;
    polynom_none[1] = -2*(a0_a0 + af_af - 2*jMax*(v0 + vf))/jMax_jMax;
    polynom_none[2] = 4*(a0_p3 - af_p3 + 3*jMax*(af*vf - a0*v0))/(3*jMax*jMax_jMax) - 4*pd/jMax;
    polynom_none[3] = -h2_h2/jMax_jMax;

    auto roots_none = roots::solve_quart_monic(polynom_none);

    for (double t: roots_none) {
        const double tol_min = 16.0 * DBL_EPSILON * std::max(std::abs(t_min_none), t_max_none_ref);
        const double tol_max = tol_min;
        if (t < t_min_none - tol_min || t > t_max_none + tol_max) {
            continue;
        }
        if (t_min_none <= t_max_none + tol_max) {
            t = std::min(std::max(t, std::max(0.0, t_min_none)), std::max(0.0, t_max_none));
        }

        // Multi-step Newton refinement (regarding pd) to converge near t[0]==0 / t[6]==0 boundaries
        if (t > DBL_EPSILON) {
            for (int iter = 0; iter < 3; ++iter) {
                const double h1 = jMax*t*t;
                if (h1 == 0.0) {
                    break;
                }
                const double orig = -h2_h2/(4*jMax*t) + h2_none*(af/jMax + t) + (4*a0_p3 + 2*af_p3 - 6*a0_a0*(af + 2*jMax*t) + 12*(af - a0)*jMax*v0 + 3*jMax_jMax*(-4*pd + (h1 + 8*v0)*t))/(12*jMax_jMax);
                const double deriv = h2_none + 2*v0 - a0_a0/jMax + h2_h2/(4*h1) + (3*h1)/4;
                if (!std::isfinite(orig) || !std::isfinite(deriv) || deriv == 0.0) {
                    break;
                }
                const double step = orig / deriv;
                const double t_next = t - step;
                if (!std::isfinite(t_next) || t_next <= 0.0) {
                    break;
                }
                t = t_next;
                if (std::abs(step) <= 4.0 * DBL_EPSILON * std::max(1.0, std::abs(t))) {
                    break;
                }
            }
        }

        const double denom_h0 = 2 * jMax * t;
        if (t <= 0.0 || denom_h0 == 0.0) {
            continue;
        }
        const double h0 = h2_none/denom_h0;
        const double t_ref_none = std::max({std::abs(t), std::abs(a0/jMax), std::abs(af/jMax), t_max_none_ref});
        profile->t[0] = clamp_tiny_neg_t(h0 + t/2 - a0/jMax, t_ref_none, jMax);
        profile->t[1] = 0;
        profile->t[2] = clamp_tiny_neg_t(t, t_ref_none, jMax);
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = clamp_tiny_neg_t(-h0 + t/2 + af/jMax, t_ref_none, jMax);

        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            if (return_after_found) {
                return;
            }
        }
    }

    auto has_dup_time_dir = [&](double t_cand, Profile::Direction dir) -> bool {
        double t_scale = t_cand;
        for (auto it = valid_profiles.cbegin(); it != profile; ++it) {
            t_scale = std::max(t_scale, it->t_sum.back());
        }
        for (auto it = valid_profiles.cbegin(); it != profile; ++it) {
            if (it->direction != dir) {
                continue;
            }
            const double t_ex = it->t_sum.back();
            const double tol = Block::dedup_time_tol(t_cand, t_ex, t_scale);
            if (std::abs(t_cand - t_ex) <= tol) {
                return true;
            }
        }
        return false;
    };

    // Exact 2-step quadratic boundary recovery for t[6]==0 and t[0]==0 (e.g. antisymmetric pd=0, v0=-vf, a0=af)
    {
        auto try_two_step = [&](double t0, double t2, double t6) -> bool {
            const double t_ref = std::max({std::abs(a0/jMax), std::abs(af/jMax), std::abs(t0), std::abs(t2), std::abs(t6)});
            profile->t[0] = clamp_tiny_neg_t(t0, t_ref, jMax);
            profile->t[1] = 0;
            profile->t[2] = clamp_tiny_neg_t(t2, t_ref, jMax);
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = clamp_tiny_neg_t(t6, t_ref, jMax);
            if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)
                && !has_dup_time_dir(profile->t_sum.back(), profile->direction)) {
                add_profile(profile);
                return return_after_found;
            }
            return false;
        };

        const double disc_ref = 0.5 * (a0_a0 + af_af) + std::abs(jMax * (vf - v0));
        const double disc_t6 = clamp_tiny_neg_sq(0.5 * (a0_a0 + af_af) + jMax * (vf - v0), disc_ref);
        if (disc_t6 >= 0.0) {
            const double r = std::sqrt(disc_t6);
            if (try_two_step((r - a0) / jMax, (r - af) / jMax, 0.0)) {
                return;
            }
            if (r > 0.0 && try_two_step((-r - a0) / jMax, (-r - af) / jMax, 0.0)) {
                return;
            }
        }
        const double disc_t0 = clamp_tiny_neg_sq(0.5 * (a0_a0 + af_af) - jMax * (vf - v0), disc_ref);
        if (disc_t0 >= 0.0) {
            const double r = std::sqrt(disc_t0);
            if (try_two_step(0.0, (a0 - r) / jMax, (af - r) / jMax)) {
                return;
            }
            if (r > 0.0 && try_two_step(0.0, (a0 + r) / jMax, (af + r) / jMax)) {
                return;
            }
        }
    }

    // ACC0
    if (a_max_ok) {
        const double h3_acc0 = (a0_a0 - af_af)/(2*aMax*jMax) + (vf - v0)/aMax;
        const double t_min_acc0 = (aMax - af)/jMax;
        const double t_max_acc0 = (aMax - aMin)/jMax;
        const double t_max_acc0_ref = std::isfinite(t_max_acc0) ? std::abs(t_max_acc0) : 0.0;

        const double h0_acc0 = 3*(af_p4 - a0_p4) + 8*(a0_p3 - af_p3)*aMax + 24*aMax*jMax*(af*vf - a0*v0) - 6*a0_a0*(aMax*aMax - 2*jMax*v0) + 6*af_af*(aMax*aMax - 2*jMax*vf) + 12*jMax*(jMax*(vf_vf - v0_v0 - 2*aMax*pd) - aMax*aMax*(vf - v0));
        const double h2_acc0 = -af_af + aMax*aMax + 2*jMax*vf;

        std::array<double, 4> polynom_acc0;
        polynom_acc0[0] = -2*aMax/jMax;
        polynom_acc0[1] = h2_acc0/jMax_jMax;
        polynom_acc0[2] = 0;
        polynom_acc0[3] = h0_acc0/(12*jMax_jMax*jMax_jMax);

        auto roots_acc0 = roots::solve_quart_monic(polynom_acc0);
        for (double t: roots_acc0) {
            const double tol_min = 16.0 * DBL_EPSILON * std::max(std::abs(t_min_acc0), t_max_acc0_ref);
            const double tol_max = tol_min;
            if (t < t_min_acc0 - tol_min || t > t_max_acc0 + tol_max) {
                continue;
            }
            const double dom_lo = std::max(0.0, t_min_acc0);
            const double dom_hi = std::max(0.0, t_max_acc0);
            if (t_min_acc0 <= t_max_acc0 + tol_max) {
                t = std::min(std::max(t, dom_lo), dom_hi);
            }
            const double t_init = t;

            // Single Newton step (regarding pd)
            if (t > DBL_EPSILON) {
                const double d_acc0 = 12*jMax_jMax*t;
                if (d_acc0 != 0.0) {
                    const double h1 = jMax*t;
                    const double orig = h0_acc0/d_acc0 + t*(h2_acc0 + h1*(h1 - 2*aMax));
                    const double deriv = 2*(h2_acc0 + h1*(2*h1 - 3*aMax));

                    if (std::isfinite(orig) && std::isfinite(deriv) && deriv != 0.0) {
                        const double t_next = t - orig / deriv;
                        if (std::isfinite(t_next)) {
                            if (t_min_acc0 <= t_max_acc0 + tol_max) {
                                t = (t_next >= dom_lo - tol_min && t_next <= dom_hi + tol_max)
                                    ? std::min(std::max(t_next, dom_lo), dom_hi)
                                    : t_init;
                            } else {
                                t = t_next;
                            }
                        }
                    }
                }
            }

            auto try_acc0 = [&](double tc) -> bool {
                const double t_ref_acc0 = std::max({std::abs(tc), std::abs(aMax/jMax), t_max_acc0_ref});
                profile->t[0] = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
                profile->t[1] = h3_acc0 - 2*tc + jMax/aMax*tc*tc;
                profile->t[2] = clamp_tiny_neg_t(tc, t_ref_acc0, jMax);
                profile->t[3] = 0;
                profile->t[4] = 0;
                profile->t[5] = 0;
                profile->t[6] = clamp_tiny_neg_t((af - aMax)/jMax + tc, t_ref_acc0, jMax);

                return profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin);
            };

            if (try_acc0(t) || (std::abs(t - t_init) > 1e-6 * std::max({std::abs(t_init), t_max_acc0_ref, std::abs(aMax / jMax)}) && try_acc0(t_init))) {
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // Exact boundary recovery for t[6]==0 (t = t_min_acc0), t[2]==0 (t = 0), and a[3]==aMin (t = t_max_acc0) against FMA/1-ULP root sign drift
        if (aMax != 0.0) {
            const double tol_acc0 = 16.0 * DBL_EPSILON * std::max(std::abs(t_min_acc0), t_max_acc0_ref);
            if (t_min_acc0 <= t_max_acc0 + tol_acc0 && t_max_acc0 >= -tol_acc0) {
                const double ref_t_acc0 = std::max({std::abs(t_min_acc0), t_max_acc0_ref, std::abs(aMax / jMax)});
                const double ref_t2_acc0 = ref_t_acc0 * ref_t_acc0;
                const double val_tol_acc0 = 1e-5 * (ref_t2_acc0 * ref_t2_acc0 + std::abs(polynom_acc0[0]) * ref_t2_acc0 * ref_t_acc0 + std::abs(polynom_acc0[1]) * ref_t2_acc0);
                auto try_acc0_boundary = [&](double t_b, double t6_b) -> bool {
                    const double val = ((t_b + polynom_acc0[0]) * t_b + polynom_acc0[1]) * (t_b * t_b) + polynom_acc0[3];
                    if (!(std::abs(val) <= val_tol_acc0)) {
                        return false;
                    }
                    const double t_ref_acc0 = std::max({std::abs(t_b), std::abs(aMax/jMax), t_max_acc0_ref});
                    const double t0_c = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
                    const double t1_c = h3_acc0 - 2*t_b + jMax/aMax*t_b*t_b;
                    const double t2_c = clamp_tiny_neg_t(t_b, t_ref_acc0, jMax);
                    const double t6_c = clamp_tiny_neg_t(t6_b, t_ref_acc0, jMax);
                    if (t0_c < 0.0 || t1_c < std::numeric_limits<double>::epsilon() || t2_c < 0.0 || t6_c < 0.0) {
                        return false;
                    }
                    profile->t[0] = t0_c;
                    profile->t[1] = t1_c;
                    profile->t[2] = t2_c;
                    profile->t[3] = 0;
                    profile->t[4] = 0;
                    profile->t[5] = 0;
                    profile->t[6] = t6_c;

                    if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)
                        && !has_dup_time_dir(profile->t_sum.back(), profile->direction)) {
                        add_profile(profile);
                        return return_after_found;
                    }
                    return false;
                };
                if (t_min_acc0 > 0.0) {
                    if (try_acc0_boundary(t_min_acc0, 0.0)) {
                        return;
                    }
                }
                if (t_min_acc0 <= tol_acc0) {
                    if (try_acc0_boundary(0.0, (af - aMax)/jMax)) {
                        return;
                    }
                }
                if (t_max_acc0 > 0.0 && std::isfinite(t_max_acc0)) {
                    if (try_acc0_boundary(t_max_acc0, (af - aMin)/jMax)) {
                        return;
                    }
                }
            }
        }
    }

    // ACC1
    if (a_min_ok) {
        const double h3_acc1 = -(a0_a0 + af_af)/(2*jMax*aMin) + aMin/jMax + (vf - v0)/aMin;
        const double t_min_acc1 = (aMin - a0)/jMax;
        const double t_max_acc1 = (aMax - a0)/jMax;
        const double t_max_acc1_ref = std::isfinite(t_max_acc1) ? std::abs(t_max_acc1) : 0.0;

        const double h0_acc1 = (a0_p4 - af_p4)/4 + 2*(af_p3 - a0_p3)*aMin/3 + (a0_a0 - af_af)*aMin*aMin/2 + jMax*(af_af*vf + a0_a0*v0 + 2*aMin*(jMax*pd - a0*v0 - af*vf) + aMin*aMin*(v0 + vf) + jMax*(v0_v0 - vf_vf));
        const double h2_acc1 = a0_a0 - a0*aMin + 2*jMax*v0;

        std::array<double, 4> polynom_acc1;
        polynom_acc1[0] = 2*(2*a0 - aMin)/jMax;
        polynom_acc1[1] = (5*a0_a0 + aMin*(aMin - 6*a0) + 2*jMax*v0)/jMax_jMax;
        polynom_acc1[2] = 2*(a0 - aMin)*h2_acc1/(jMax_jMax*jMax);
        polynom_acc1[3] = h0_acc1/(jMax_jMax*jMax_jMax);

        auto roots_acc1 = roots::solve_quart_monic(polynom_acc1);
        for (double t: roots_acc1) {
            const double tol_min = 16.0 * DBL_EPSILON * std::max(std::abs(t_min_acc1), t_max_acc1_ref);
            const double tol_max = tol_min;
            if (t < t_min_acc1 - tol_min || t > t_max_acc1 + tol_max) {
                continue;
            }
            const double dom_lo = std::max(0.0, t_min_acc1);
            const double dom_hi = std::max(0.0, t_max_acc1);
            if (t_min_acc1 <= t_max_acc1 + tol_max) {
                t = std::min(std::max(t, dom_lo), dom_hi);
            }
            const double t_init = t;

            // Triple Newton step (regarding pd) with domain guard and fallback to unrefined t
            if (t > DBL_EPSILON) {
                const double h5 = a0_p3 + 2*jMax*a0*v0;
                double h1 = jMax*t;
                double orig = -(h0_acc1/2 + h1*(h5 + a0*(aMin - 2*h1)*(aMin - h1) + a0_a0*(5*h1/2 - 2*aMin) + aMin*aMin*h1/2 + jMax*(h1/2 - aMin)*(h1*t + 2*v0)))/jMax;
                double deriv = (aMin - a0 - h1)*(h2_acc1 + h1*(4*a0 - aMin + 2*h1));
                if (std::isfinite(orig) && std::isfinite(deriv) && deriv != 0.0) {
                    const double t_step1 = t - std::min(orig / deriv, t);
                    if (std::isfinite(t_step1)) {
                        t = (t_min_acc1 <= t_max_acc1 + tol_max) ? std::min(std::max(t_step1, dom_lo), dom_hi) : t_step1;
                    }

                    h1 = jMax*t;
                    orig = -(h0_acc1/2 + h1*(h5 + a0*(aMin - 2*h1)*(aMin - h1) + a0_a0*(5*h1/2 - 2*aMin) + aMin*aMin*h1/2 + jMax*(h1/2 - aMin)*(h1*t + 2*v0)))/jMax;

                    if (std::isfinite(orig) && std::abs(orig) > 1e-9) {
                        deriv = (aMin - a0 - h1)*(h2_acc1 + h1*(4*a0 - aMin + 2*h1));
                        if (std::isfinite(deriv) && deriv != 0.0) {
                            const double t_step2 = t - orig / deriv;
                            if (std::isfinite(t_step2)) {
                                t = (t_min_acc1 <= t_max_acc1 + tol_max) ? std::min(std::max(t_step2, dom_lo), dom_hi) : t_step2;
                            }

                            h1 = jMax*t;
                            orig = -(h0_acc1/2 + h1*(h5 + a0*(aMin - 2*h1)*(aMin - h1) + a0_a0*(5*h1/2 - 2*aMin) + aMin*aMin*h1/2 + jMax*(h1/2 - aMin)*(h1*t + 2*v0)))/jMax;

                            if (std::isfinite(orig) && std::abs(orig) > 1e-9) {
                                deriv = (aMin - a0 - h1)*(h2_acc1 + h1*(4*a0 - aMin + 2*h1));
                                if (std::isfinite(deriv) && deriv != 0.0) {
                                    const double t_step3 = t - orig / deriv;
                                    if (std::isfinite(t_step3)) {
                                        t = (t_min_acc1 <= t_max_acc1 + tol_max) ? std::min(std::max(t_step3, dom_lo), dom_hi) : t_step3;
                                    }
                                }
                            }
                        }
                    }
                }
            }

            auto try_acc1 = [&](double tc) -> bool {
                const double t_ref_acc1 = std::max({std::abs(tc), std::abs(aMin/jMax), t_max_acc1_ref});
                profile->t[0] = clamp_tiny_neg_t(tc, t_ref_acc1, jMax);
                profile->t[1] = 0;
                profile->t[2] = clamp_tiny_neg_t((a0 - aMin)/jMax + tc, t_ref_acc1, jMax);
                profile->t[3] = 0;
                profile->t[4] = 0;
                profile->t[5] = h3_acc1 - (2*a0 + jMax*tc)*tc/aMin;
                profile->t[6] = clamp_tiny_neg_t((af - aMin)/jMax, std::max(std::abs(af), std::abs(aMin))/jMax, jMax);

                return profile->check<ControlSigns::UDDU, ReachedLimits::ACC1, true>(jMax, vMax, vMin, aMax, aMin);
            };

            if (try_acc1(t) || (std::abs(t - t_init) > 1e-6 * std::max({std::abs(t_init), t_max_acc1_ref, std::abs(aMin / jMax)}) && try_acc1(t_init))) {
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // Exact boundary recovery for t[0]==0 (t = 0), t[2]==0 (t = t_min_acc1), and a[1]==aMax (t = t_max_acc1) against FMA/1-ULP root sign drift
        if (aMin != 0.0) {
            const double tol_acc1 = 16.0 * DBL_EPSILON * std::max(std::abs(t_min_acc1), t_max_acc1_ref);
            if (t_min_acc1 <= t_max_acc1 + tol_acc1 && t_max_acc1 >= -tol_acc1) {
                const double ref_t_acc1 = std::max({std::abs(t_min_acc1), t_max_acc1_ref, std::abs(aMin / jMax)});
                const double ref_t2_acc1 = ref_t_acc1 * ref_t_acc1;
                const double val_tol_acc1 = 1e-5 * (ref_t2_acc1 * ref_t2_acc1 + std::abs(polynom_acc1[0]) * ref_t2_acc1 * ref_t_acc1 + std::abs(polynom_acc1[1]) * ref_t2_acc1 + std::abs(polynom_acc1[2]) * ref_t_acc1);
                auto try_acc1_boundary = [&](double t_b, double t0_b, double t2_b) -> bool {
                    const double val = (((t_b + polynom_acc1[0]) * t_b + polynom_acc1[1]) * t_b + polynom_acc1[2]) * t_b + polynom_acc1[3];
                    if (!(std::abs(val) <= val_tol_acc1)) {
                        return false;
                    }
                    const double t_ref_acc1 = std::max({std::abs(t_b), std::abs(aMin/jMax), t_max_acc1_ref});
                    const double t2_c = clamp_tiny_neg_t(t2_b, t_ref_acc1, jMax);
                    const double t5_c = h3_acc1 - (2*a0 + jMax*t_b)*t_b/aMin;
                    const double t6_c = clamp_tiny_neg_t((af - aMin)/jMax, std::max(std::abs(af), std::abs(aMin))/jMax, jMax);
                    if (t0_b < 0.0 || t2_c < 0.0 || t5_c < std::numeric_limits<double>::epsilon() || t6_c < 0.0) {
                        return false;
                    }
                    profile->t[0] = t0_b;
                    profile->t[1] = 0;
                    profile->t[2] = t2_c;
                    profile->t[3] = 0;
                    profile->t[4] = 0;
                    profile->t[5] = t5_c;
                    profile->t[6] = t6_c;

                    if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1, true>(jMax, vMax, vMin, aMax, aMin)
                        && !has_dup_time_dir(profile->t_sum.back(), profile->direction)) {
                        add_profile(profile);
                        return return_after_found;
                    }
                    return false;
                };
                if (t_min_acc1 <= tol_acc1) {
                    if (try_acc1_boundary(0.0, 0.0, (a0 - aMin)/jMax)) {
                        return;
                    }
                }
                if (t_min_acc1 > 0.0) {
                    if (try_acc1_boundary(t_min_acc1, t_min_acc1, 0.0)) {
                        return;
                    }
                }
                if (t_max_acc1 > 0.0 && std::isfinite(t_max_acc1)) {
                    try_acc1_boundary(t_max_acc1, t_max_acc1, (aMax - aMin)/jMax);
                }
            }
        }
    }
}


void PositionThirdOrderStep1::time_acc1_vel_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    if (vMax == 0.0) {
        return;
    }
    const double lim_max = std::max({std::abs(vMax), std::abs(aMin), std::abs(jMax), std::abs(a0), std::abs(af), std::abs(v0), std::abs(vf), std::abs(pd)});
    if (!(lim_max < 1e50)) {
        return;
    }
    const double d_all = 24*aMin*jMax_jMax*vMax;
    const double d_aMin_j = aMin*jMax;
    if (aMin == 0.0 || jMax_jMax == 0.0 || !std::isfinite(jMax_jMax)
        || d_all == 0.0 || !std::isfinite(d_all) || d_aMin_j == 0.0 || !std::isfinite(d_aMin_j)) {
        return;
    }

    profile->t[0] = 0;
    profile->t[1] = 0;
    profile->t[2] = a0/jMax;
    profile->t[3] = -(3*af_p4 - 8*aMin*(af_p3 - a0_p3) - 24*aMin*jMax*(a0*v0 - af*vf) + 6*af_af*(aMin*aMin - 2*jMax*vf) - 12*jMax*(2*aMin*jMax*pd + aMin*aMin*(vf + vMax) + jMax*(vMax*vMax - vf_vf) + aMin*a0*(a0_a0 - 2*jMax*(v0 + vMax))/jMax))/d_all;
    profile->t[4] = -aMin/jMax;
    profile->t[5] = -(af_af/2 - aMin*aMin + jMax*(vMax - vf))/d_aMin_j;
    profile->t[6] = profile->t[4] + af/jMax;

    if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC1_VEL>(jMax, vMax, vMin, aMax, aMin)) {
        add_profile(profile);
    }
}

void PositionThirdOrderStep1::time_acc0_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    const double base_max = std::max({std::abs(jMax), std::abs(a0), std::abs(af), std::abs(v0), std::abs(vf), std::abs(pd)});
    if (!(base_max < 1e48)) {
        return;
    }
    const bool a_max_ok = (std::abs(aMax) < 1e48);
    const bool a_min_ok = (std::abs(aMin) < 1e48);

    // Two step
    if (a0 != 0.0) {
        const double d_a0_j = 2*a0*jMax;
        if (d_a0_j != 0.0 && std::isfinite(d_a0_j)) {
            profile->t[0] = 0;
            profile->t[1] = (af_af - a0_a0 + 2*jMax*(vf - v0))/d_a0_j;
            profile->t[2] = (a0 - af)/jMax;
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
                add_profile(profile);
                return;
            }
        }
    }

    // Three step - Removed pf
    const double d_aMax_j = 2*aMax*jMax;
    const bool d_aMax_j_ok = (a_max_ok && aMax != 0.0 && d_aMax_j != 0.0 && std::isfinite(d_aMax_j));
    if (d_aMax_j_ok) {
        profile->t[0] = (-a0 + aMax)/jMax;
        profile->t[1] = (a0_a0 + af_af - 2*aMax*aMax + 2*jMax*(vf - v0))/d_aMax_j;
        profile->t[2] = (-af + aMax)/jMax;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }

    // Three step - Removed aMax
    {
        const double h0 = 3*(af_af - a0_a0 + 2*jMax*(v0 + vf));
        const double jh0 = jMax * h0;
        if (h0 != 0.0 && jh0 != 0.0 && std::isfinite(2.0 * jh0)) {
            const double h2 = a0_p3 + 2*af_p3 + 6*jMax_jMax*pd + 6*(af - a0)*jMax*vf - 3*a0*af_af;
            const double h1_sq = 2*(2*h2*h2 + h0*(a0_p4 - 6*a0_a0*(af_af + 2*jMax*vf) + 8*a0*(af_p3 + 3*jMax_jMax*pd + 3*af*jMax*vf) - 3*(af_p4 + 4*af_af*jMax*vf + 4*jMax_jMax*(vf_vf - v0_v0))));
            if (h1_sq >= 0.0 && std::isfinite(h1_sq)) {
                const double h1 = std::sqrt(h1_sq) * std::abs(jMax) / jMax;
                profile->t[0] = (4*af_p3 + 2*a0_p3 - 6*a0*af_af + 12*jMax_jMax*pd + 12*(af - a0)*jMax*vf + h1)/(2.0 * jh0);
                profile->t[1] = -h1/jh0;
                profile->t[2] = (-4*a0_p3 - 2*af_p3 + 6*a0_a0*af + 12*jMax_jMax*pd - 12*(af - a0)*jMax*v0 + h1)/(2.0 * jh0);
                profile->t[3] = 0;
                profile->t[4] = 0;
                profile->t[5] = 0;
                profile->t[6] = 0;

                if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
                    add_profile(profile);
                    return;
                }
            }
        }
    }

    // Three step - t=(aMax - aMin)/jMax
    if (d_aMax_j_ok && a_min_ok) {
        const double t = (aMax - aMin)/jMax;

        profile->t[0] = (-a0 + aMax)/jMax;
        profile->t[1] = (a0_a0 - af_af)/d_aMax_j + (vf - v0 + jMax*t*t)/aMax - 2*t;
        profile->t[2] = t;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = (af - aMin)/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }
}

void PositionThirdOrderStep1::time_vel_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    if (vMax == 0.0) {
        return;
    }
    const double lim_max = std::max({std::abs(vMax), std::abs(jMax), std::abs(a0), std::abs(af), std::abs(v0), std::abs(vf), std::abs(pd)});
    if (!(lim_max < 1e50)) {
        return;
    }
    const double d_2j2 = 2*jMax_jMax;
    const double d_vel_3 = 3*jMax_jMax*vMax;
    const double d_vel_1 = jMax*vMax;
    if (d_2j2 == 0.0 || !std::isfinite(d_2j2) || d_vel_3 == 0.0 || !std::isfinite(d_vel_3)
        || d_vel_1 == 0.0 || !std::isfinite(d_vel_1)) {
        return;
    }

    const double h1_sq = af_af/d_2j2 + (vMax - vf)/jMax;
    if (!(h1_sq >= 0.0 && std::isfinite(h1_sq))) {
        return;
    }
    const double h1 = std::sqrt(h1_sq);

    // Four step
    {
        // Solution 3/4
        profile->t[0] = -a0/jMax;
        profile->t[1] = 0;
        profile->t[2] = 0;
        profile->t[3] = (af_p3 - a0_p3)/d_vel_3 + (a0*v0 - af*vf + (af_af*h1)/2)/d_vel_1 - (vf/vMax + 1.0)*h1 + pd/vMax;
        profile->t[4] = h1;
        profile->t[5] = 0;
        profile->t[6] = h1 + af/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }


    // Four step
    {
        profile->t[0] = 0;
        profile->t[1] = 0;
        profile->t[2] = a0/jMax;
        profile->t[3] = (af_p3 - a0_p3)/d_vel_3 + (a0*v0 - af*vf + (af_af*h1 + a0_p3/jMax)/2)/d_vel_1 - (v0/vMax + 1.0)*a0/jMax - (vf/vMax + 1.0)*h1 + pd/vMax;
        profile->t[4] = h1;
        profile->t[5] = 0;
        profile->t[6] = h1 + af/jMax;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::VEL>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }
}

void PositionThirdOrderStep1::time_none_two_step(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, double jMax) const {
    const double lim_max = std::max({std::abs(a0), std::abs(af), std::abs(jMax), std::abs(v0), std::abs(vf)});
    if (!(lim_max < 1e150)) {
        return;
    }

    // Two step (t[6] == 0)
    const double disc_ref = 0.5 * (a0_a0 + af_af) + std::abs(jMax * (vf - v0));
    {
        const double disc = clamp_tiny_neg_sq(0.5 * (a0_a0 + af_af) + jMax * (vf - v0), disc_ref);
        if (disc >= 0.0) {
            const double r = std::sqrt(disc);
            for (const double h0 : {r, -r}) {
                const double t_ref = std::max({std::abs(a0/jMax), std::abs(af/jMax), std::abs(h0/jMax)});
                profile->t[0] = clamp_tiny_neg_t((h0 - a0)/jMax, t_ref, jMax);
                profile->t[1] = 0;
                profile->t[2] = clamp_tiny_neg_t((h0 - af)/jMax, t_ref, jMax);
                profile->t[3] = 0;
                profile->t[4] = 0;
                profile->t[5] = 0;
                profile->t[6] = 0;

                if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)) {
                    add_profile(profile);
                    return;
                }
            }
        }
    }

    // Two step (t[0] == 0)
    {
        const double disc = clamp_tiny_neg_sq(0.5 * (a0_a0 + af_af) - jMax * (vf - v0), disc_ref);
        if (disc >= 0.0) {
            const double r = std::sqrt(disc);
            for (const double h0 : {r, -r}) {
                const double t_ref = std::max({std::abs(a0/jMax), std::abs(af/jMax), std::abs(h0/jMax)});
                profile->t[0] = 0;
                profile->t[1] = 0;
                profile->t[2] = clamp_tiny_neg_t((a0 - h0)/jMax, t_ref, jMax);
                profile->t[3] = 0;
                profile->t[4] = 0;
                profile->t[5] = 0;
                profile->t[6] = clamp_tiny_neg_t((af - h0)/jMax, t_ref, jMax);

                if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)) {
                    add_profile(profile);
                    return;
                }
            }
        }
    }

    // Single step
    {
        profile->t[0] = (af - a0)/jMax;
        profile->t[1] = 0;
        profile->t[2] = 0;
        profile->t[3] = 0;
        profile->t[4] = 0;
        profile->t[5] = 0;
        profile->t[6] = 0;

        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, vMax, vMin, aMax, aMin)) {
            add_profile(profile);
            return;
        }
    }
}

bool PositionThirdOrderStep1::time_all_single_step(Profile* profile, double vMax, double vMin, double aMax, double aMin, double) const {
    if (std::abs(af - a0) > DBL_EPSILON) {
        return false;
    }

    profile->t[0] = 0;
    profile->t[1] = 0;
    profile->t[2] = 0;
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (std::abs(a0) > DBL_EPSILON) {
        const double term_ap = 2*a0*pd;
        if (!std::isfinite(term_ap) || !std::isfinite(v0_v0)) {
            return false;
        }
        const double q_sq = term_ap + v0_v0;
        if (!(q_sq >= 0.0 && std::isfinite(q_sq))) {
            return false;
        }
        const double q = std::sqrt(q_sq);

        // Solution 1
        profile->t[3] = (-v0 + q) / a0;
        if (profile->t[3] >= 0.0 && profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }

        // Solution 2
        profile->t[3] = -(v0 + q) / a0;
        if (profile->t[3] >= 0.0 && profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }

    } else if (std::abs(v0) > DBL_EPSILON) {
        profile->t[3] = pd / v0;
        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }

    } else if (std::abs(pd) < DBL_EPSILON) {
        if (profile->check<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    return false;
}


bool PositionThirdOrderStep1::get_profile(const Profile& input, Block& block) {
    // Zero-limits or underflowing-jMax^4 special case (normal TargetCalculator path normalizes via (S, tau) first)
    if (_jMax == 0.0 || _aMax == 0.0 || _aMin == 0.0) {
        auto& p = block.p_min;
        p.set_boundary(input);

        if (time_all_single_step(&p, _vMax, _vMin, _aMax, _aMin, _jMax)) {
            block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
            block.a = std::nullopt;
            block.b = std::nullopt;
            if (std::abs(v0) > DBL_EPSILON || std::abs(a0) > DBL_EPSILON) {
                block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
            }
            return true;
        }
        return false;
    }
    if (jMax_jMax == 0.0 || jMax_jMax * jMax_jMax == 0.0) {
        return false;
    }

    const ProfileIter start = valid_profiles.begin();
    ProfileIter profile = start;
    profile->set_boundary(input);

    if (std::abs(vf) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        const double vMax = (pd >= 0) ? _vMax : _vMin;
        const double vMin = (pd >= 0) ? _vMin : _vMax;
        const double aMax = (pd >= 0) ? _aMax : _aMin;
        const double aMin = (pd >= 0) ? _aMin : _aMax;
        const double jMax = (pd >= 0) ? _jMax : -_jMax;

        if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(pd) < DBL_EPSILON) {
            time_all_none_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax, true);

        } else {
            // There is no blocked interval when vf==0 && af==0, so return after first found profile
            time_all_vel(profile, vMax, vMin, aMax, aMin, jMax, true);
            if (profile > start) { goto return_block; }
            time_all_none_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax, true);
            if (profile > start) { goto return_block; }
            time_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax, true);
            if (profile > start) { goto return_block; }
            time_vel_two_step(profile, vMax, vMin, aMax, aMin, jMax);
            if (profile > start) { goto return_block; }
            time_acc1_vel_two_step(profile, vMax, vMin, aMax, aMin, jMax);
            if (profile > start) { goto return_block; }

            time_all_vel(profile, vMin, vMax, aMin, aMax, -jMax, true);
            if (profile > start) { goto return_block; }
            time_all_none_acc0_acc1(profile, vMin, vMax, aMin, aMax, -jMax, true);
            if (profile > start) { goto return_block; }
            time_acc0_acc1(profile, vMin, vMax, aMin, aMax, -jMax, true);
        }

    } else {
        time_all_none_acc0_acc1(profile, _vMax, _vMin, _aMax, _aMin, _jMax, false);
        time_all_none_acc0_acc1(profile, _vMin, _vMax, _aMin, _aMax, -_jMax, false);
        time_acc0_acc1(profile, _vMax, _vMin, _aMax, _aMin, _jMax, false);
        time_acc0_acc1(profile, _vMin, _vMax, _aMin, _aMax, -_jMax, false);
        time_all_vel(profile, _vMax, _vMin, _aMax, _aMin, _jMax, false);
        time_all_vel(profile, _vMin, _vMax, _aMin, _aMax, -_jMax, false);
    }

    if (profile == start) {
        time_none_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_none_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
        if (profile > start) { goto return_block; }
        time_acc0_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_acc0_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
        if (profile > start) { goto return_block; }
        time_vel_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_vel_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
        if (profile > start) { goto return_block; }
        time_acc1_vel_two_step(profile, _vMax, _vMin, _aMax, _aMin, _jMax);
        if (profile > start) { goto return_block; }
        time_acc1_vel_two_step(profile, _vMin, _vMax, _aMin, _aMax, -_jMax);
    }

return_block:
    size_t valid_profile_counter = static_cast<size_t>(std::distance(start, profile));
    Block::deduplicate_even_profiles(valid_profiles, valid_profile_counter);

    // Asymmetric zero velocity limit: velocity cannot cross 0, so when |pd| lies strictly below
    // the minimum stop-and-go displacement, feasible durations are bounded above by the slowest
    // extremal profile and (t_upper, +inf) is blocked.
    if ((_vMax == 0.0 || _vMin == 0.0) && _vMax != _vMin && valid_profile_counter >= 1 && valid_profile_counter <= 5) {
        double dp_stop_go {0.0};
        bool bounded_above {false};
        if (_vMin == 0.0 && _vMax > 0.0) {
            dp_stop_go = dp_stop_pos(v0, a0, _aMin, _jMax) + dp_stop_pos(vf, -af, -_aMax, _jMax);
            bounded_above = (pd < dp_stop_go - 1e-12 * std::max(1.0, dp_stop_go));
        } else if (_vMax == 0.0 && _vMin < 0.0) {
            dp_stop_go = -(dp_stop_pos(-v0, -a0, -_aMax, _jMax) + dp_stop_pos(-vf, af, _aMin, _jMax));
            bounded_above = (pd > dp_stop_go + 1e-12 * std::max(1.0, -dp_stop_go));
        }
        if (bounded_above) {
            std::array<size_t, 5> ord {0, 1, 2, 3, 4};
            std::sort(ord.begin(), ord.begin() + static_cast<std::ptrdiff_t>(valid_profile_counter),
                [&](size_t a, size_t b) { return valid_profiles[a].t_sum.back() < valid_profiles[b].t_sum.back(); });
            // Collapse a seam duplicate when bounded-above yields an odd count (3 or 5)
            if (valid_profile_counter == 3 || valid_profile_counter == 5) {
                size_t dup_k {valid_profile_counter};
                double best_diff {std::numeric_limits<double>::infinity()};
                const double t_scale = valid_profiles[ord[valid_profile_counter - 1]].t_sum.back();
                for (size_t k = 1; k < valid_profile_counter; ++k) {
                    const double t0 = valid_profiles[ord[k - 1]].t_sum.back();
                    const double t1 = valid_profiles[ord[k]].t_sum.back();
                    const double diff = std::abs(t1 - t0);
                    const double tol = Block::dedup_time_tol(t0, t1, t_scale);
                    if (diff <= tol && diff < best_diff) {
                        best_diff = diff;
                        dup_k = k;
                    }
                }
                if (dup_k < valid_profile_counter) {
                    for (size_t k = dup_k; k + 1 < valid_profile_counter; ++k) {
                        ord[k] = ord[k + 1];
                    }
                    --valid_profile_counter;
                }
            }
            if (valid_profile_counter == 1 || valid_profile_counter == 2 || valid_profile_counter == 4) {
                block.set_min_profile(valid_profiles[ord[0]]);
                if (valid_profile_counter == 1) {
                    block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
                } else if (valid_profile_counter == 2) {
                    const double t_upper = valid_profiles[ord[1]].t_sum.back() + valid_profiles[ord[1]].brake.duration + valid_profiles[ord[1]].accel.duration;
                    block.a = Block::Interval(t_upper, std::numeric_limits<double>::infinity());
                } else {
                    block.a = Block::Interval(valid_profiles[ord[1]], valid_profiles[ord[2]]);
                    const double t_upper = valid_profiles[ord[3]].t_sum.back() + valid_profiles[ord[3]].brake.duration + valid_profiles[ord[3]].accel.duration;
                    block.b = Block::Interval(t_upper, std::numeric_limits<double>::infinity());
                }
                return true;
            }
        } else if (valid_profile_counter == 2 && std::abs(pd - dp_stop_go) <= 1e-6 * std::max(1.0, std::abs(dp_stop_go))) {
            const size_t idx_min = (valid_profiles[0].t_sum.back() <= valid_profiles[1].t_sum.back()) ? 0 : 1;
            block.set_min_profile(valid_profiles[idx_min]);
            return true;
        }
    }

    return Block::calculate_block(block, valid_profiles, valid_profile_counter);
}

} // namespace ruckig
