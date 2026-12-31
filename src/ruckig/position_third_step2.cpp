#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <limits>
#include <utility>

#include <ruckig/block.hpp>
#include <ruckig/position.hpp>
#include <ruckig/profile.hpp>
#include <ruckig/roots.hpp>


namespace ruckig {

namespace {

inline double clamp_tiny_neg_t(double val, double ref, double jMax) {
    constexpr double a_eps {1e-12};
    const double tol = std::min(16.0 * DBL_EPSILON * std::abs(ref), a_eps / std::abs(jMax));
    return (val < 0.0 && val >= -tol) ? 0.0 : val;
}

inline bool safe_sqrt_nonneg(double val, double ref_sq, double& out) {
    if (!std::isfinite(val)) {
        return false;
    }
    const double ref = std::isfinite(ref_sq) ? std::abs(ref_sq) : 0.0;
    if (val < 0.0) {
        if (val >= -1e-12 * ref) {
            out = 0.0;
            return true;
        }
        return false;
    }
    out = std::sqrt(val);
    return std::isfinite(out);
}

inline double quartic_const_scale(const std::array<double, 4>& p, double t_sc) {
    const double t2 = t_sc * t_sc;
    const double t3 = t2 * t_sc;
    const double t4 = t2 * t2;
    return std::max({std::numeric_limits<double>::min(), std::abs(p[2]) * t_sc, std::abs(p[1]) * t2, std::abs(p[0]) * t3, t4});
}

template<typename Func>
inline double bisect_monotonic_zero(Func&& f, double lo, double hi, double flo) {
    for (int iter = 0; iter < 60; ++iter) {
        const double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) {
            return mid;
        }
        const double fmid = f(mid);
        if (fmid == 0.0) {
            return mid;
        }
        if ((flo < 0.0) == (fmid < 0.0)) {
            lo = mid;
            flo = fmid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

template<typename EvalFunc>
inline double solve_bracketed_root(EvalFunc&& eval_fd, double lo, double hi, double flo, double fhi) {
    if (flo == 0.0) {
        return lo;
    }
    if (fhi == 0.0) {
        return hi;
    }
    double a = lo, b = hi;
    double fa = flo;
    double x = 0.5 * (a + b);
    double dx_old = std::abs(b - a);
    double dx = dx_old;
    for (int iter = 0; iter < 64; ++iter) {
        auto [fx, dfx] = eval_fd(x);
        if (fx == 0.0) {
            return x;
        }
        if ((fa < 0.0) == (fx < 0.0)) {
            a = x;
            fa = fx;
        } else {
            b = x;
        }

        const bool newton_ok = std::isfinite(dfx) && std::abs(dfx) > DBL_EPSILON
            && (((x - b) * dfx - fx) * ((x - a) * dfx - fx) < 0.0)
            && (std::abs(2.0 * fx) <= std::abs(dx_old * dfx));

        dx_old = dx;
        if (newton_ok) {
            dx = fx / dfx;
            const double x_next = x - dx;
            if (x_next == x) {
                return x;
            }
            x = x_next;
        } else {
            dx = 0.5 * (b - a);
            const double x_next = a + dx;
            if (x_next == a || x_next == b) {
                return x_next;
            }
            x = x_next;
        }

        if (std::abs(dx) <= 4.0 * DBL_EPSILON * std::abs(x)
            || (b - a) <= 4.0 * DBL_EPSILON * std::max(std::abs(a), std::abs(b))) {
            return x;
        }
    }
    return x;
}

} // namespace

PositionThirdOrderStep2::PositionThirdOrderStep2(double tf, double p0, double v0, double a0, double pf, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax): v0(v0), a0(a0), tf(tf), vf(vf), af(af), _vMax(vMax), _vMin(vMin), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    pd = pf - p0;
    tf_tf = tf * tf;
    tf_p3 = tf_tf * tf;
    tf_p4 = tf_tf * tf_tf;

    vd = vf - v0;
    vd_vd = vd * vd;
    v0_v0 = v0 * v0;
    vf_vf = vf * vf;

    ad = af - a0;
    ad_ad = ad * ad;
    a0_a0 = a0 * a0;
    af_af = af * af;

    a0_p3 = a0 * a0_a0;
    a0_p4 = a0_a0 * a0_a0;
    a0_p5 = a0_p3 * a0_a0;
    a0_p6 = a0_p4 * a0_a0;
    af_p3 = af * af_af;
    af_p4 = af_af * af_af;
    af_p5 = af_p3 * af_af;
    af_p6 = af_p4 * af_af;

    // max values needs to be invariant to plus minus sign change
    jMax_jMax = jMax * jMax;

    g1 = -pd + tf*v0;
    g2 = -2*pd + tf*(v0 + vf);
}

bool PositionThirdOrderStep2::time_acc0_acc1_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    const double j_abs = std::abs(jMax);
    const double t_sc_lim = std::max({std::abs(a0), std::abs(af), std::abs(aMax), std::abs(aMin)}) / j_abs;
    const double t_tol_g = 16.0 * DBL_EPSILON * t_sc_lim;
    const double t_tol_tf = 1e-9 * std::abs(tf) + t_tol_g;
    const double v_tol_g = 1e-9 * std::max({std::isfinite(vMax) ? std::abs(vMax) : 0.0, std::isfinite(vMin) ? std::abs(vMin) : 0.0, std::abs(v0), std::abs(vf), std::abs(aMax * aMax / jMax), std::abs(aMin * aMin / jMax)});

    // Profile UDDU, Solution 1
    if (aMax != 0.0 && aMin != 0.0 && aMax != aMin && (2*(aMax - aMin) + ad)/jMax < tf) {
        const double t0_g = (-a0 + aMax)/jMax;
        const double t2_g = aMax/jMax;
        const double t4_g = -aMin/jMax;
        const double t6_g = (af - aMin)/jMax;
        bool feasible = (t2_g > 0.0 && t4_g > 0.0 && t0_g >= -t_tol_tf && t6_g >= -t_tol_tf);
        if (feasible) {
            const double v_a2 = v0 + (2*aMax*aMax - a0_a0)/(2*jMax);
            const double v_a4 = vf + (2*aMin*aMin - af_af)/(2*jMax);
            if (jMax > 0.0) {
                feasible = (v_a2 <= vMax + v_tol_g && v_a4 <= vMax + v_tol_g);
                if (feasible) {
                    const double vc = std::max(v_a2, v_a4);
                    const double t1_min = std::max(0.0, (vc - v_a2)/aMax);
                    const double t5_min = std::max(0.0, (v_a4 - vc)/aMin);
                    feasible = (t0_g + t2_g + t4_g + t6_g + t1_min + t5_min <= tf + t_tol_tf);
                }
            } else {
                feasible = (v_a2 >= vMax - v_tol_g && v_a4 >= vMax - v_tol_g);
                if (feasible) {
                    const double vc = std::min(v_a2, v_a4);
                    const double t1_min = std::max(0.0, (vc - v_a2)/aMax);
                    const double t5_min = std::max(0.0, (v_a4 - vc)/aMin);
                    feasible = (t0_g + t2_g + t4_g + t6_g + t1_min + t5_min <= tf + t_tol_tf);
                }
            }
        }
        if (feasible) {
            const double s1 = a0_p4 + af_p4;
            const double s2 = -4*a0_p3*(2*aMax + aMin)/3;
            const double s3 = -4*af_p3*(aMax + 2*aMin)/3;
            const double s4 = 2*(a0_a0 - af_af)*aMax*aMax;
            const double s5 = (4*a0*aMax - 2*a0_a0)*(af_af - 2*af*aMin + (aMin - aMax)*aMin + 2*jMax*(aMin*tf - vd));
            const double s6 = 2*af_af*(aMin*aMin + 2*jMax*(aMax*tf - vd));
            const double s7 = 4*jMax*(2*aMin*(af*vd + jMax*g1) + (aMax*aMax - aMin*aMin)*vd + jMax*vd_vd);
            const double s8 = 8*aMax*jMax_jMax*(pd - tf*vf);
            const double num = (s1 + s2 + s3 + s4 + s5 + s6 + s7 + s8)/(aMax*aMin);
            const double r1 = 4*af_af + 2*a0_a0;
            const double r2 = (4*af + aMax - aMin)*(aMax - aMin);
            const double r3 = 4*jMax*(aMin - aMax + jMax*tf - 2*af)*tf;
            const double disc = num + r1 + r2 + r3;
            const double disc_ref = (std::abs(a0_p4) + std::abs(af_p4) + std::abs(s2) + std::abs(s3) + std::abs(s4) + std::abs(s5) + std::abs(s6) + std::abs(s7) + std::abs(s8))/std::abs(aMax*aMin) + r1 + std::abs(r2) + std::abs(r3);
            double h1_raw;
            if (safe_sqrt_nonneg(disc, disc_ref, h1_raw)) {
                const double h1 = h1_raw * j_abs/jMax;

                profile.t[0] = (-a0 + aMax)/jMax;
                profile.t[1] = (-(af_af - a0_a0 + 2*aMax*aMax + aMin*(aMin - 2*ad - 3*aMax) + 2*jMax*(aMin*tf - vd)) + aMin*h1)/(2*(aMax - aMin)*jMax);
                profile.t[2] = aMax/jMax;
                profile.t[3] = (aMin - aMax + h1)/(2*jMax);
                profile.t[4] = -aMin/jMax;
                profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3] + 2*profile.t[4] + af/jMax);
                profile.t[6] = profile.t[4] + af/jMax;

                if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    // Profile UDUD
    if (aMax != 0.0 && (-a0 + 4*aMax - af)/jMax < tf) {
        const double t0_g = (-a0 + aMax)/jMax;
        const double t2_g = aMax/jMax;
        const double t6_g = (aMax - af)/jMax;
        bool feasible = (t2_g > 0.0 && t0_g >= -t_tol_tf && t6_g >= -t_tol_tf);
        if (feasible) {
            const double v_a2 = v0 + (2*aMax*aMax - a0_a0)/(2*jMax);
            const double v_a4 = vf + (af_af - 2*aMax*aMax)/(2*jMax);
            const double t15_min = (v_a4 - v_a2)/aMax;
            feasible = (t15_min >= -t_tol_tf) && (t0_g + 2*t2_g + t6_g + std::max(0.0, t15_min) <= tf + t_tol_tf);
            if (feasible) {
                if (jMax > 0.0) {
                    feasible = (v_a2 <= vMax + v_tol_g && v_a4 >= vMin - v_tol_g);
                } else {
                    feasible = (v_a2 >= vMax - v_tol_g && v_a4 <= vMin + v_tol_g);
                }
            }
        }
        if (feasible) {
            const double denom = 12*aMax*jMax*(a0_a0 + af_af - 2*(a0 + af)*aMax + 2*(aMax*aMax - aMax*jMax*tf + jMax*vd));
            if (denom != 0.0) {
                profile.t[0] = (-a0 + aMax)/jMax;
                profile.t[1] = (3*(a0_p4 + af_p4) - 4*(a0_p3 + af_p3)*aMax - 4*af_p3*aMax + 24*(a0 + af)*aMax*aMax*aMax - 6*(af_af + a0_a0)*(aMax*aMax - 2*jMax*vd) + 6*a0_a0*(af_af - 2*af*aMax - 2*aMax*jMax*tf) - 12*aMax*aMax*(2*aMax*aMax - 2*aMax*jMax*tf + jMax*vd) - 24*af*aMax*jMax*vd + 12*jMax_jMax*(2*aMax*g1 + vd_vd))/denom;
                profile.t[2] = aMax/jMax;
                profile.t[3] = (-a0_a0 - af_af + 2*aMax*(a0 + af - 2*aMax) - 2*jMax*vd)/(2*aMax*jMax) + tf;
                profile.t[4] = profile.t[2];
                profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3] + 2*profile.t[4] - af/jMax);
                profile.t[6] = profile.t[4] - af/jMax;

                if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC0_ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc1_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    // Profile UDDU
    if (std::abs(aMin) < 1e29) {
        const double ph1 = a0_a0 + af_af - aMin*(a0 + 2*af - aMin) - 2*jMax*(vd - aMin*tf);
        const double ph2 = 2*aMin*(jMax*g1 + af*vd) - aMin*aMin*vd + jMax*vd_vd;
        const double ph3 = af_af + aMin*(aMin - 2*af) - 2*jMax*(vd - aMin*tf);

        std::array<double, 4> polynom;
        polynom[0] = (2*(2*a0 - aMin))/jMax;
        polynom[1] = (4*a0_a0 + ph1 - 3*a0*aMin)/jMax_jMax;
        polynom[2] = (2*a0*ph1)/(jMax_jMax*jMax);
        polynom[3] = (3*(a0_p4 + af_p4) - 4*(a0_p3 + 2*af_p3)*aMin + 6*af_af*(aMin*aMin - 2*jMax*vd) + 12*jMax*ph2 + 6*a0_a0*ph3)/(12*jMax_jMax*jMax_jMax);

        const double t_min = -a0/jMax;
        const double t_max = std::min((tf + 2*aMin/jMax - (a0 + af)/jMax)/2, (aMax - a0)/jMax);
        const double t_sc = std::max(std::abs(t_min), std::abs(t_max));
        const double t_tol_min = 16.0 * DBL_EPSILON * t_sc;
        const double t_tol_max = t_tol_min;

        auto try_root_uddu = [&](double t) -> bool {
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);
            const double t_init = t;
            auto eval_with_t = [&](double tc) -> bool {
                const double h1 = -((a0_a0 + af_af)/2 + jMax*(-vd + 2*a0*tc + jMax*tc*tc))/aMin;

                profile.t[0] = clamp_tiny_neg_t(tc, t_sc, jMax);
                profile.t[1] = 0;
                profile.t[2] = clamp_tiny_neg_t(a0/jMax + tc, t_sc, jMax);
                profile.t[3] = tf - (h1 - aMin + a0 + af)/jMax - 2*tc;
                profile.t[4] = -aMin/jMax;
                profile.t[5] = (h1 + aMin)/jMax;
                profile.t[6] = clamp_tiny_neg_t(profile.t[4] + af/jMax, std::max(std::abs(profile.t[4]), std::abs(af/jMax)), jMax);

                return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin);
            };

            // Single Newton step (regarding pd)
            if (std::abs(a0 + jMax*t) > 16*DBL_EPSILON) {
                const double h0 = jMax*t*t;
                const double orig = -pd + (3*(a0_p4 + af_p4) - 8*af_p3*aMin - 4*a0_p3*aMin + 6*af_af*(aMin*aMin + 2*jMax*(h0 - vd)) + 6*a0_a0*(af_af - 2*af*aMin + aMin*aMin + 2*aMin*jMax*(-2*t + tf) + 2*jMax*(5*h0 - vd)) + 24*a0*jMax*t*(a0_a0 + af_af - 2*af*aMin + aMin*aMin + 2*jMax*(aMin*(-t + tf) + h0 - vd)) - 24*af*aMin*jMax*(h0 - vd) + 12*jMax*(aMin*aMin*(h0 - vd) + jMax*(h0 - vd)*(h0 - vd)))/(24*aMin*jMax_jMax) + h0*(tf - t) + tf*v0;
                const double deriv = (a0 + jMax*t)*((a0_a0 + af_af)/(aMin*jMax) + (aMin - a0 - 2*af)/jMax + (4*a0*t + 2*h0 - 2*vd)/aMin + 2*tf - 3*t);

                if (std::isfinite(orig) && std::isfinite(deriv) && std::abs(deriv) > DBL_EPSILON) {
                    const double t_next = t - orig / deriv;
                    if (std::isfinite(t_next) && t_next >= t_min - t_tol_min && t_next <= t_max + t_tol_max) {
                        t = std::min(std::max(t_next, lo), hi);
                    }
                }
            }

            if (eval_with_t(t)) {
                return true;
            }
            return (t != t_init) && eval_with_t(t_init);
        };

        if (t_min <= t_max + t_tol_max && t_max >= -t_tol_max) {
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);
            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t < t_min - t_tol_min || t > t_max + t_tol_max) {
                    continue;
                }
                t = std::min(std::max(t, lo), hi);
                if (try_root_uddu(t)) {
                    return true;
                }
            }
            if (t_min <= t_tol_min && std::abs(polynom[3]) <= 256.0 * DBL_EPSILON * quartic_const_scale(polynom, std::max(t_sc, std::abs(tf)))) {
                if (try_root_uddu(0.0)) {
                    return true;
                }
            }
        }
    }

    // Profile UDUD
    if (std::abs(aMax) < 1e29) {
        const double ph1 = a0_a0 - af_af + (2*af - a0)*aMax - aMax*aMax - 2*jMax*(vd - aMax*tf);
        const double ph2 = aMax*aMax + 2*jMax*vd;
        const double ph3 = af_af + ph2 - 2*aMax*(af + jMax*tf);
        const double ph4 = 2*aMax*jMax*g1 + aMax*aMax*vd + jMax*vd_vd;

        std::array<double, 4> polynom;
        polynom[0] = (4*a0 - 2*aMax)/jMax;
        polynom[1] = (4*a0_a0 - 3*a0*aMax + ph1)/jMax_jMax;
        polynom[2] = (2*a0*ph1)/(jMax_jMax*jMax);
        polynom[3] = (3*(a0_p4 + af_p4) - 4*(a0_p3 + 2*af_p3)*aMax - 24*af*aMax*jMax*vd + 12*jMax*ph4 - 6*a0_a0*ph3 + 6*af_af*ph2)/(12*jMax_jMax*jMax_jMax);

        const double t_min = -a0/jMax;
        const double t_max = std::min((tf + ad/jMax - 2*aMax/jMax)/2, (aMax - a0)/jMax);
        const double t_sc = std::max(std::abs(t_min), std::abs(t_max));
        const double t_tol_min = 16.0 * DBL_EPSILON * t_sc;
        const double t_tol_max = t_tol_min;

        auto try_root_udud = [&](double t) -> bool {
            const double h1 = ((a0_a0 - af_af)/2 + jMax_jMax*t*t - jMax*(vd - 2*a0*t))/aMax;

            profile.t[0] = clamp_tiny_neg_t(t, t_sc, jMax);
            profile.t[1] = 0;
            profile.t[2] = clamp_tiny_neg_t(t + a0/jMax, t_sc, jMax);
            profile.t[3] = tf + (h1 + ad - aMax)/jMax - 2*t;
            profile.t[4] = aMax/jMax;
            profile.t[5] = -(h1 + aMax)/jMax;
            profile.t[6] = clamp_tiny_neg_t(profile.t[4] - af/jMax, std::max(std::abs(profile.t[4]), std::abs(af/jMax)), jMax);

            return profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin);
        };

        if (t_min <= t_max + t_tol_max && t_max >= -t_tol_max) {
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);
            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t > t_max + t_tol_max || t < t_min - t_tol_min) {
                    continue;
                }
                t = std::min(std::max(t, lo), hi);
                if (try_root_udud(t)) {
                    return true;
                }
            }
            if (t_min <= t_tol_min && std::abs(polynom[3]) <= 256.0 * DBL_EPSILON * quartic_const_scale(polynom, std::max(t_sc, std::abs(tf)))) {
                if (try_root_udud(0.0)) {
                    return true;
                }
            }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc0_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    if (tf < std::max((-a0 + aMax)/jMax, 0.0) + std::max(aMax/jMax, 0.0)) {
        return false;
    }

    const double ph1 = 12*jMax*(-aMax*aMax*vd - jMax*vd_vd + 2*aMax*jMax*(-pd + tf*vf));

    // Profile UDDU
    {
        std::array<double, 4> polynom;
        polynom[0] = (2*aMax)/jMax;
        polynom[1] = (a0_a0 - af_af + 2*ad*aMax + aMax*aMax + 2*jMax*(vd - aMax*tf))/jMax_jMax;
        polynom[2] = 0;
        polynom[3] = -(-3*(a0_p4 + af_p4) + 4*(af_p3 + 2*a0_p3)*aMax - 12*a0*aMax*(af_af - 2*jMax*vd) + 6*a0_a0*(af_af - aMax*aMax - 2*jMax*vd) + 6*af_af*(aMax*aMax - 2*aMax*jMax*tf + 2*jMax*vd) + ph1)/(12*jMax_jMax*jMax_jMax);

        const double t_min = -af/jMax;
        const double t_max = std::min(tf - (2*aMax - a0)/jMax, -aMin/jMax);
        const double t_sc = std::max(std::abs(t_min), std::abs(t_max));
        const double t_tol_min = 16.0 * DBL_EPSILON * t_sc;
        const double t_tol_max = t_tol_min;

        auto try_root_uddu = [&](double t) -> bool {
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);
            const double t_init = t;
            auto eval_with_t = [&](double tc) -> bool {
                const double h1 = ((a0_a0 - af_af)/2 + jMax*(jMax*tc*tc + vd))/aMax;

                profile.t[0] = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
                profile.t[1] = (h1 - aMax)/jMax;
                profile.t[2] = aMax/jMax;
                profile.t[3] = tf - (h1 + ad + aMax)/jMax - 2*tc;
                profile.t[4] = clamp_tiny_neg_t(tc, t_sc, jMax);
                profile.t[5] = 0;
                profile.t[6] = clamp_tiny_neg_t(af/jMax + tc, t_sc, jMax);

                return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_VEL>(tf, jMax, vMax, vMin, aMax, aMin);
            };

            // Single Newton step (regarding pd)
            if (t > DBL_EPSILON) {
                double h1 = jMax*t*t + vd;
                double orig = (-3*(a0_p4 + af_p4) + 4*(af_p3 + 2*a0_p3)*aMax - 24*af*aMax*jMax_jMax*t*t - 12*a0*aMax*(af_af - 2*jMax*h1) + 6*a0_a0*(af_af - aMax*aMax - 2*jMax*h1) + 6*af_af*(aMax*aMax - 2*aMax*jMax*tf + 2*jMax*h1) - 12*jMax*(aMax*aMax*h1 + jMax*h1*h1 + 2*aMax*jMax*(pd + jMax*t*t*(t - tf) - tf*vf)))/(24*aMax*jMax_jMax);
                double deriv = -t*(a0_a0 - af_af + 2*aMax*(ad - jMax*tf) + aMax*aMax + 3*aMax*jMax*t + 2*jMax*h1)/aMax;

                if (std::isfinite(orig) && std::isfinite(deriv) && std::abs(deriv) > DBL_EPSILON) {
                    const double t_next = t - orig / deriv;
                    if (std::isfinite(t_next) && t_next >= t_min - t_tol_min && t_next <= t_max + t_tol_max) {
                        t = std::min(std::max(t_next, lo), hi);
                    }
                }
            }

            if (eval_with_t(t)) {
                return true;
            }
            return (t != t_init) && eval_with_t(t_init);
        };

        if (t_min <= t_max + t_tol_max && t_max >= -t_tol_max) {
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);
            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t < t_min - t_tol_min || t > t_max + t_tol_max) {
                    continue;
                }
                t = std::min(std::max(t, lo), hi);
                if (try_root_uddu(t)) {
                    return true;
                }
            }
            if (t_min <= t_tol_min && std::abs(polynom[3]) <= 256.0 * DBL_EPSILON * quartic_const_scale(polynom, std::max(t_sc, std::abs(tf)))) {
                if (try_root_uddu(0.0)) {
                    return true;
                }
            }
        }
    }

    // Profile UDUD
    {
        std::array<double, 4> polynom;
        polynom[0] = (-2*aMax)/jMax;
        polynom[1] = -(a0_a0 + af_af - 2*(a0 + af)*aMax + aMax*aMax + 2*jMax*(vd - aMax*tf))/jMax_jMax;
        polynom[2] = 0;
        polynom[3] = (3*(a0_p4 + af_p4) - 4*(af_p3 + 2*a0_p3)*aMax + 6*a0_a0*(af_af + aMax*aMax + 2*jMax*vd) - 12*a0*aMax*(af_af + 2*jMax*vd) + 6*af_af*(aMax*aMax - 2*aMax*jMax*tf + 2*jMax*vd) - ph1)/(12*jMax_jMax*jMax_jMax);

        const double t_min = af/jMax;
        const double t_max = std::min(tf - aMax/jMax, aMax/jMax);
        const double t_sc = std::max(std::abs(t_min), std::abs(t_max));
        const double t_tol_min = 16.0 * DBL_EPSILON * t_sc;
        const double t_tol_max = t_tol_min;

        auto try_root_udud = [&](double t) -> bool {
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);
            const double t_init = t;
            auto eval_with_t = [&](double tc) -> bool {
                const double h1 = ((a0_a0 + af_af)/2 + jMax*(vd - jMax*tc*tc))/aMax;

                profile.t[0] = clamp_tiny_neg_t((-a0 + aMax)/jMax, std::max(std::abs(a0), std::abs(aMax))/jMax, jMax);
                profile.t[1] = (h1 - aMax)/jMax;
                profile.t[2] = aMax/jMax;
                profile.t[3] = tf - (h1 - a0 - af + aMax)/jMax - 2*tc;
                profile.t[4] = clamp_tiny_neg_t(tc, t_sc, jMax);
                profile.t[5] = 0;
                profile.t[6] = clamp_tiny_neg_t(-(af/jMax) + tc, t_sc, jMax);

                return profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC0_VEL>(tf, jMax, vMax, vMin, aMax, aMin);
            };

            // Single Newton step (regarding pd)
            if (t > DBL_EPSILON) {
                double h1 = jMax*t*t - vd;
                double orig = -(3*(a0_p4 + af_p4) - 4*(2*a0_p3 + af_p3)*aMax + 24*af*aMax*jMax_jMax*t*t - 12*a0*aMax*(af_af - 2*jMax*h1) + 6*a0_a0*(af_af + aMax*aMax - 2*jMax*h1) + 6*af_af*(aMax*aMax - 2*jMax*(tf*aMax + h1)) + 12*jMax*(-aMax*aMax*h1 + jMax*h1*h1 - 2*aMax*jMax*(-pd + jMax*t*t*(t - tf) + tf*vf)))/(24*aMax*jMax_jMax);
                double deriv = t*(a0_a0 + af_af - 2*jMax*h1 - 2*(a0 + af + jMax*tf)*aMax + aMax*aMax + 3*aMax*jMax*t)/aMax;

                if (std::isfinite(orig) && std::isfinite(deriv) && std::abs(deriv) > DBL_EPSILON) {
                    const double t_next = t - orig / deriv;
                    if (std::isfinite(t_next) && t_next >= t_min - t_tol_min && t_next <= t_max + t_tol_max) {
                        t = std::min(std::max(t_next, lo), hi);
                    }
                }
            }

            if (eval_with_t(t)) {
                return true;
            }
            return (t != t_init) && eval_with_t(t_init);
        };

        if (t_min <= t_max + t_tol_max && t_max >= -t_tol_max) {
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);
            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t < t_min - t_tol_min || t > t_max + t_tol_max) {
                    continue;
                }
                t = std::min(std::max(t, lo), hi);
                if (try_root_udud(t)) {
                    return true;
                }
            }
            if (t_min <= t_tol_min && std::abs(polynom[3]) <= 256.0 * DBL_EPSILON * quartic_const_scale(polynom, std::max(t_sc, std::abs(tf)))) {
                if (try_root_udud(0.0)) {
                    return true;
                }
            }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    const double tz_min = std::max(0.0, -a0/jMax);
    const double tz_max = std::min((tf - a0/jMax)/2, (aMax - a0)/jMax);

    // Profile UDDU
    if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(vf) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        std::array<double, 4> polynom;
        polynom[0] = 1;
        polynom[1] = -tf/2;
        polynom[2] = 0;
        polynom[3] = pd/(2*jMax);

        const double t_q = tf/4;
        const double t_tol_q = 16.0 * DBL_EPSILON * std::abs(tf);
        auto roots = roots::solve_cubic(polynom[0], polynom[1], polynom[2], polynom[3]);
        for (double t: roots) {
            if (t < -t_tol_q || t > t_q + t_tol_q) {
                continue;
            }
            t = std::min(std::max(t, 0.0), std::max(0.0, t_q));
            const double t_init = t;

            // Single Newton step (regarding pd)
            if (t > DBL_EPSILON) {
                const double orig = -pd + jMax*t*t*(tf - 2*t);
                const double deriv = 2*jMax*t*(tf - 3*t);
                if (std::isfinite(orig) && std::isfinite(deriv) && std::abs(deriv) > DBL_EPSILON) {
                    const double t_next = t - orig / deriv;
                    if (std::isfinite(t_next) && t_next >= -t_tol_q && t_next <= t_q + t_tol_q) {
                        t = std::min(std::max(t_next, 0.0), std::max(0.0, t_q));
                    }
                }
            }

            auto try_t = [&](double tc) -> bool {
                profile.t[0] = tc;
                profile.t[1] = 0;
                profile.t[2] = tc;
                profile.t[3] = tf - 4*tc;
                profile.t[4] = tc;
                profile.t[5] = 0;
                profile.t[6] = tc;
                return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::VEL>(tf, jMax, vMax, vMin, aMax, aMin);
            };
            if (try_t(t) || (t != t_init && try_t(t_init))) {
                return true;
            }
        }

    } else {
        const double p1 = af_af - 2*jMax*(-2*af*tf + jMax*tf_tf + 3*vd);
        const double ph1 = af_p3 - 3*jMax_jMax*g1 - 3*af*jMax*vd;
        const double ph2 = af_p4 + 8*af_p3*jMax*tf + 12*jMax*(3*jMax*vd_vd - af_af*vd + 2*af*jMax*(g1 - tf*vd) - 2*jMax_jMax*tf*g1);
        const double ph3 = a0*(af - jMax*tf);
        const double ph4 = jMax*(-ad + jMax*tf);

        if (ph4 != 0.0 && 144*jMax_jMax*jMax_jMax*jMax_jMax*ph4 != 0.0 && 12*jMax_jMax*jMax*ph4 != 0.0) {
        // Find root of 5th order polynom
        std::array<double, 6> polynom;
        polynom[0] = 1.0;
        polynom[1] = (15*a0_a0 + af_af + 4*af*jMax*tf - 16*ph3 - 2*jMax*(jMax*tf_tf + 3*vd))/(4*ph4);
        polynom[2] = (29*a0_p3 - 2*af_p3 - 33*a0*ph3 + 6*jMax_jMax*g1 + 6*af*jMax*vd + 6*a0*p1)/(6*jMax*ph4);
        polynom[3] = (61*a0_p4 - 76*a0_a0*ph3 - 16*a0*ph1 + 30*a0_a0*p1 + ph2)/(24*jMax_jMax*ph4);
        polynom[4] = (a0*(7*a0_p4 - 10*a0_a0*ph3 - 4*a0*ph1 + 6*a0_a0*p1 + ph2))/(12*jMax_jMax*jMax*ph4);
        polynom[5] = (7*a0_p6 + af_p6 - 12*a0_p4*ph3 + 48*af_p3*jMax_jMax*g1 - 8*a0_p3*ph1 - 72*jMax_jMax*jMax*(jMax*g1*g1 + vd_vd*vd + 2*af*g1*vd) - 6*af_p4*jMax*vd + 36*af_af*jMax_jMax*vd_vd + 9*a0_p4*p1 + 3*a0_a0*ph2)/(144*jMax_jMax*jMax_jMax*ph4);

        auto deriv = roots::poly_monic_derivative(polynom);
        auto dderiv = roots::poly_derivative(deriv);

        // Solve 4th order derivative analytically
        auto d_extremas = roots::solve_quart_monic(deriv[1], deriv[2], deriv[3], deriv[4]);

        double tz_current {tz_min};

        const double tz_ref = std::max(std::abs(tz_min), std::abs(tz_max));
        const auto verify_root = [&](double t) {
            if (t > tf || std::isnan(t)) {
                return false;
            }

            const double h1_ref = (a0_a0 + af_af)/(2*jMax_jMax) + (std::abs(t*(2*a0 + jMax*t)) + std::abs(vd))/std::abs(jMax);
            double h1;
            if (!safe_sqrt_nonneg((a0_a0 + af_af)/(2*jMax_jMax) + (t*(2*a0 + jMax*t) - vd)/jMax, h1_ref, h1)) {
                return false;
            }

            profile.t[0] = clamp_tiny_neg_t(t, tz_ref, jMax);
            profile.t[1] = 0;
            profile.t[2] = clamp_tiny_neg_t(t + a0/jMax, tz_ref, jMax);
            profile.t[3] = tf - 2*(t + h1) - (a0 + af)/jMax;
            profile.t[4] = h1;
            profile.t[5] = 0;
            profile.t[6] = clamp_tiny_neg_t(h1 + af/jMax, std::max(std::abs(h1), std::abs(af/jMax)), jMax);

            return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::VEL>(tf, jMax, vMax, vMin, aMax, aMin);
        };

        const auto check_root = [&](double t) {
            const double t_init = t;
            // Single Newton step (regarding pd)
            {
                const double h1_ref = (a0_a0 + af_af)/(2*jMax_jMax) + (std::abs(t*(2*a0 + jMax*t)) + std::abs(vd))/std::abs(jMax);
                double h1;
                if (safe_sqrt_nonneg((a0_a0 + af_af)/(2*jMax_jMax) + (2*a0*t + jMax*t*t - vd)/jMax, h1_ref, h1)) {
                    const double orig = -pd - (2*a0_p3 + 4*af_p3 + 24*a0*jMax*t*(af + jMax*(h1 + t - tf)) + 6*a0_a0*(af + jMax*(2*t - tf)) + 6*(a0_a0 + af_af)*jMax*h1 + 12*af*jMax*(jMax*t*t - vd) + 12*jMax_jMax*(jMax*t*t*(h1 + t - tf) - tf*v0 - h1*vd))/(12*jMax_jMax);
                    const double deriv_newton = -(a0 + jMax*t)*(3*(h1 + t) - 2*tf + (a0 + 2*af)/jMax);
                    if (std::isfinite(orig) && std::isfinite(deriv_newton) && std::abs(deriv_newton) > DBL_EPSILON) {
                        const double t_next = t - orig / deriv_newton;
                        if (std::isfinite(t_next) && t_next >= -16.0 * DBL_EPSILON * std::max(tz_ref, tf) && t_next <= tf + 16.0 * DBL_EPSILON * std::max(tz_ref, tf)) {
                            t = t_next;
                        }
                    }
                }
            }

            if (verify_root(t)) {
                return true;
            }
            return (t != t_init) && verify_root(t_init);
        };

        const auto check_root_direct = [&](double t) {
            return verify_root(t) || check_root(t);
        };

        for (double tz: d_extremas) {
            if (tz >= tz_max) {
                continue;
            }

            const double orig = roots::poly_eval(deriv, tz);
            if (std::abs(orig) > roots::tolerance) {
                const double dd = roots::poly_eval(dderiv, tz);
                if (std::isfinite(orig) && std::isfinite(dd) && std::abs(dd) > DBL_EPSILON) {
                    const double tz_next = tz - orig / dd;
                    const double tz_tol = 16.0 * DBL_EPSILON * std::max(tz_ref, std::abs(tf));
                    if (std::isfinite(tz_next) && tz_next >= tz_min - tz_tol && tz_next <= tz_max + tz_tol) {
                        tz = tz_next;
                    }
                }
            }

            const double val_new = roots::poly_eval(polynom, tz);
            if (std::abs(val_new) < 64 * std::abs(roots::poly_eval(dderiv, tz)) * roots::tolerance) {
                if (check_root(tz)) {
                    return true;
                }
            } else if (roots::poly_eval(polynom, tz_current) * val_new < 0) {
                if (check_root(roots::shrink_interval(polynom, tz_current, tz))) {
                    return true;
                }
            }
            tz_current = tz;
        }
        const double val_max = roots::poly_eval(polynom, tz_max);
        if (roots::poly_eval(polynom, tz_current) * val_max < 0) {
            if (check_root(roots::shrink_interval(polynom, tz_current, tz_max))) {
                return true;
            }
        } else if (std::abs(val_max) < 8 * DBL_EPSILON) {
            if (check_root(tz_max)) {
                return true;
            }
        }

        // Direct unsquared fallback on orig(t) to recover roots lost by degree-5 polynomial cancellation
        {
            const double c_uddu = (a0_a0 - af_af)/(2*jMax_jMax) + vd/jMax;
            const double tz_lo = std::max(tz_min, -a0/jMax + std::sqrt(std::max(0.0, c_uddu)));
            if (tz_lo <= tz_max) {
                auto eval_uddu = [&](double t) -> std::pair<double, double> {
                    const double u = t + a0/jMax;
                    const double h1 = std::sqrt(std::max(0.0, u*u - c_uddu));
                    const double orig = -pd - (2*a0_p3 + 4*af_p3 + 24*a0*jMax*t*(af + jMax*(h1 + t - tf)) + 6*a0_a0*(af + jMax*(2*t - tf)) + 6*(a0_a0 + af_af)*jMax*h1 + 12*af*jMax*(jMax*t*t - vd) + 12*jMax_jMax*(jMax*t*t*(h1 + t - tf) - tf*v0 - h1*vd))/(12*jMax_jMax);
                    const double deriv_n = -(a0 + jMax*t)*(3*(h1 + t) - 2*tf + (a0 + 2*af)/jMax);
                    return {orig, deriv_n};
                };
                auto g_uddu = [&](double t) -> double {
                    const double u = t + a0/jMax;
                    const double h1 = std::sqrt(std::max(0.0, u*u - c_uddu));
                    return 3*(h1 + t) - 2*tf + (a0 + 2*af)/jMax;
                };

                std::array<double, 3> pts;
                size_t n_pts {0};
                pts[n_pts++] = tz_lo;
                const double g_lo = g_uddu(tz_lo);
                const double g_hi = g_uddu(tz_max);
                if (g_lo * g_hi < 0.0) {
                    pts[n_pts++] = bisect_monotonic_zero(g_uddu, tz_lo, tz_max, g_lo);
                }
                if (tz_max > tz_lo) {
                    pts[n_pts++] = tz_max;
                }

                const double f_endpoint_tol = 1e-7 * std::max(1.0, std::abs(pd));
                double f_prev = eval_uddu(pts[0]).first;
                if (std::abs(f_prev) <= f_endpoint_tol && check_root_direct(pts[0])) {
                    return true;
                }
                for (size_t k = 0; k + 1 < n_pts; ++k) {
                    const double f_next = eval_uddu(pts[k + 1]).first;
                    if ((f_prev <= 0.0 && f_next >= 0.0) || (f_prev >= 0.0 && f_next <= 0.0)) {
                        const double t_root = solve_bracketed_root(eval_uddu, pts[k], pts[k + 1], f_prev, f_next);
                        if (check_root_direct(t_root)) {
                            return true;
                        }
                    } else if (std::abs(f_next) <= f_endpoint_tol && check_root_direct(pts[k + 1])) {
                        return true;
                    }
                    f_prev = f_next;
                }
            }
        }
        }
    }

    // Profile UDUD
    {
        const double ph1 = af_af - 2*jMax*(2*af*tf + jMax*tf_tf - 3*vd);
        const double ph2 = af_p3 - 3*jMax_jMax*g1 + 3*af*jMax*vd;
        const double ph3 = 2*jMax*tf*g1 + 3*vd_vd;
        const double ph4 = af_p4 - 8*af_p3*jMax*tf + 12*jMax*(jMax*ph3 + af_af*vd + 2*af*jMax*(g1 - tf*vd));
        const double ph5 = af + jMax*tf;

        // Find root of 6th order polynom
        if (144*jMax_jMax*jMax_jMax*jMax_jMax*jMax_jMax*jMax_jMax != 0.0) {
        std::array<double, 7> polynom;
        polynom[0] = 1.0;
        polynom[1] = (5*a0 - ph5)/jMax;
        polynom[2] = (39*a0_a0 - ph1 - 16*a0*ph5)/(4*jMax_jMax);
        polynom[3] = (55*a0_p3 - 33*a0_a0*ph5 - 6*a0*ph1 + 2*ph2)/(6*jMax_jMax*jMax);
        polynom[4] = (101*a0_p4 + ph4 - 76*a0_p3*ph5 - 30*a0_a0*ph1 + 16*a0*ph2)/(24*jMax_jMax*jMax_jMax);
        polynom[5] = (a0*(11*a0_p4 + ph4 - 10*a0_p3*ph5 - 6*a0_a0*ph1 + 4*a0*ph2))/(12*jMax_jMax*jMax_jMax*jMax);
        polynom[6] = (11*a0_p6 - af_p6 - 12*a0_p5*ph5 - 48*af_p3*jMax_jMax*g1 - 9*a0_p4*ph1 + 72*jMax_jMax*jMax*(jMax*g1*g1 - vd_vd*vd - 2*af*g1*vd) - 6*af_p4*jMax*vd - 36*af_af*jMax_jMax*vd_vd + 8*a0_p3*ph2 + 3*a0_a0*ph4)/(144*jMax_jMax*jMax_jMax*jMax_jMax);

        std::array<double, 6> deriv = roots::poly_monic_derivative(polynom);
        std::array<double, 5> dderiv = roots::poly_monic_derivative(deriv);

        double dd_tz_current {tz_min};
        roots::Set<std::pair<double, double>, 6> dd_tz_intervals;

        auto dd_extremas = roots::solve_quart_monic(dderiv[1], dderiv[2], dderiv[3], dderiv[4]);
        for (double tz: dd_extremas) {
            if (tz >= tz_max) {
                continue;
            }

            const double orig = roots::poly_eval(dderiv, tz);
            if (std::abs(orig) > roots::tolerance) {
                const double ddd = roots::poly_eval(roots::poly_derivative(dderiv), tz);
                if (std::isfinite(orig) && std::isfinite(ddd) && std::abs(ddd) > DBL_EPSILON) {
                    const double tz_next = tz - orig / ddd;
                    const double tz_tol = 16.0 * DBL_EPSILON * std::max(std::max(std::abs(tz_min), std::abs(tz_max)), std::abs(tf));
                    if (std::isfinite(tz_next) && tz_next >= tz_min - tz_tol && tz_next <= tz_max + tz_tol) {
                        tz = tz_next;
                    }
                }
            }

            if (roots::poly_eval(deriv, dd_tz_current) * roots::poly_eval(deriv, tz) < 0) {
                dd_tz_intervals.insert({dd_tz_current, tz});
            }
            dd_tz_current = tz;
        }
        if (roots::poly_eval(deriv, dd_tz_current) * roots::poly_eval(deriv, tz_max) < 0) {
            dd_tz_intervals.insert({dd_tz_current, tz_max});
        }

        double tz_current {tz_min};

        const double tz_ref = std::max(std::abs(tz_min), std::abs(tz_max));
        const auto verify_root = [&](double t) {
            if (t > tf || std::isnan(t)) {
                return false;
            }

            const double h1_ref = (a0_a0 + af_af)/(2*jMax_jMax) + (std::abs((2*a0 + jMax*t)*t) + std::abs(vd))/std::abs(jMax);
            double h1;
            if (!safe_sqrt_nonneg((af_af - a0_a0)/(2*jMax_jMax) - ((2*a0 + jMax*t)*t - vd)/jMax, h1_ref, h1)) {
                return false;
            }

            profile.t[0] = clamp_tiny_neg_t(t, tz_ref, jMax);
            profile.t[1] = 0;
            profile.t[2] = clamp_tiny_neg_t(t + a0/jMax, tz_ref, jMax);
            profile.t[3] = tf - 2*(t + h1) + ad/jMax;
            profile.t[4] = h1;
            profile.t[5] = 0;
            profile.t[6] = clamp_tiny_neg_t(h1 - af/jMax, std::max(std::abs(h1), std::abs(af/jMax)), jMax);

            return profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::VEL>(tf, jMax, vMax, vMin, aMax, aMin);
        };

        const auto check_root = [&](double t) {
            const double t_init = t;
            const double t_guard = 16.0 * DBL_EPSILON * std::max(tz_ref, tf);
            // Double Newton step (regarding pd)
            {
                double h1_ref = (a0_a0 + af_af)/(2*jMax_jMax) + (std::abs((2*a0 + jMax*t)*t) + std::abs(vd))/std::abs(jMax);
                double h1;
                if (safe_sqrt_nonneg((af_af - a0_a0)/(2*jMax_jMax) - ((2*a0 + jMax*t)*t - vd)/jMax, h1_ref, h1)) {
                    double orig = -pd + (af_p3 - a0_p3 + 3*a0_a0*jMax*(tf - 2*t))/(6*jMax_jMax) + (2*a0 + jMax*t)*t*(tf - t) + (jMax*h1 - af)*h1*h1 + tf*v0;
                    double deriv_newton = (a0 + jMax*t)*(2*(af + jMax*tf) - 3*jMax*(h1 + t) - a0)/jMax;

                    if (std::isfinite(orig) && std::isfinite(deriv_newton) && std::abs(deriv_newton) > DBL_EPSILON) {
                        const double t_next = t - orig / deriv_newton;
                        if (std::isfinite(t_next) && t_next >= -t_guard && t_next <= tf + t_guard) {
                            t = t_next;
                            h1_ref = (a0_a0 + af_af)/(2*jMax_jMax) + (std::abs((2*a0 + jMax*t)*t) + std::abs(vd))/std::abs(jMax);
                            if (safe_sqrt_nonneg((af_af - a0_a0)/(2*jMax_jMax) - ((2*a0 + jMax*t)*t - vd)/jMax, h1_ref, h1)) {
                                orig = -pd + (af_p3 - a0_p3 + 3*a0_a0*jMax*(tf - 2*t))/(6*jMax_jMax) + (2*a0 + jMax*t)*t*(tf - t) + (jMax*h1 - af)*h1*h1 + tf*v0;
                                if (std::abs(orig) > 1e-9) {
                                    deriv_newton = (a0 + jMax*t)*(2*(af + jMax*tf) - 3*jMax*(h1 + t) - a0)/jMax;
                                    if (std::isfinite(deriv_newton) && std::abs(deriv_newton) > DBL_EPSILON) {
                                        const double t_next2 = t - orig / deriv_newton;
                                        if (std::isfinite(t_next2) && t_next2 >= -t_guard && t_next2 <= tf + t_guard) {
                                            t = t_next2;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if (verify_root(t)) {
                return true;
            }
            return (t != t_init) && verify_root(t_init);
        };

        const auto check_root_direct = [&](double t) {
            return verify_root(t) || check_root(t);
        };

        for (auto interval: dd_tz_intervals) {
            const double tz = roots::shrink_interval(deriv, interval.first, interval.second);

            if (tz >= tz_max) {
                continue;
            }

            const double p_val = roots::poly_eval(polynom, tz);
            if (std::abs(p_val) < 64 * std::abs(roots::poly_eval(dderiv, tz)) * roots::tolerance) {
                if (check_root(tz)) {
                    return true;
                }

            } else if (roots::poly_eval(polynom, tz_current) * p_val < 0) {
                if (check_root(roots::shrink_interval(polynom, tz_current, tz))) {
                    return true;
                }
            }
            tz_current = tz;
        }
        if (roots::poly_eval(polynom, tz_current) * roots::poly_eval(polynom, tz_max) < 0) {
            if (check_root(roots::shrink_interval(polynom, tz_current, tz_max))) {
                return true;
            }
        }

        // Direct unsquared fallback on orig(t) to recover roots lost by degree-6 polynomial cancellation
        {
            const double c_udud = (a0_a0 + af_af)/(2*jMax_jMax) + vd/jMax;
            if (c_udud >= 0.0) {
                const double tz_hi = std::min(tz_max, -a0/jMax + std::sqrt(c_udud));
                if (tz_min <= tz_hi) {
                    auto eval_udud = [&](double t) -> std::pair<double, double> {
                        const double u = t + a0/jMax;
                        const double h1 = std::sqrt(std::max(0.0, c_udud - u*u));
                        const double orig = -pd + (af_p3 - a0_p3 + 3*a0_a0*jMax*(tf - 2*t))/(6*jMax_jMax) + (2*a0 + jMax*t)*t*(tf - t) + (jMax*h1 - af)*h1*h1 + tf*v0;
                        const double deriv_n = (a0 + jMax*t)*(2*(af + jMax*tf) - 3*jMax*(h1 + t) - a0)/jMax;
                        return {orig, deriv_n};
                    };
                    auto g_udud = [&](double t) -> double {
                        const double u = t + a0/jMax;
                        const double h1 = std::sqrt(std::max(0.0, c_udud - u*u));
                        return 2*(af + jMax*tf) - 3*jMax*(h1 + t) - a0;
                    };

                    // u + sqrt(c_udud - u^2) is monotonic on each side of u = sqrt(c_udud / 2)
                    std::array<double, 3> g_pts;
                    size_t n_g {0};
                    g_pts[n_g++] = tz_min;
                    const double t_peak = -a0/jMax + std::sqrt(0.5 * c_udud);
                    if (t_peak > tz_min && t_peak < tz_hi) {
                        g_pts[n_g++] = t_peak;
                    }
                    if (tz_hi > tz_min) {
                        g_pts[n_g++] = tz_hi;
                    }

                    std::array<double, 5> pts;
                    size_t n_pts {0};
                    pts[n_pts++] = g_pts[0];
                    double g_prev = g_udud(g_pts[0]);
                    for (size_t k = 0; k + 1 < n_g; ++k) {
                        const double g_next = g_udud(g_pts[k + 1]);
                        if (g_prev * g_next < 0.0) {
                            pts[n_pts++] = bisect_monotonic_zero(g_udud, g_pts[k], g_pts[k + 1], g_prev);
                        }
                        pts[n_pts++] = g_pts[k + 1];
                        g_prev = g_next;
                    }

                    const double f_endpoint_tol = 1e-7 * std::max(1.0, std::abs(pd));
                    double f_prev = eval_udud(pts[0]).first;
                    if (std::abs(f_prev) <= f_endpoint_tol && check_root_direct(pts[0])) {
                        return true;
                    }
                    for (size_t k = 0; k + 1 < n_pts; ++k) {
                        const double f_next = eval_udud(pts[k + 1]).first;
                        if ((f_prev <= 0.0 && f_next >= 0.0) || (f_prev >= 0.0 && f_next <= 0.0)) {
                            const double t_root = solve_bracketed_root(eval_udud, pts[k], pts[k + 1], f_prev, f_next);
                            if (check_root_direct(t_root)) {
                                return true;
                            }
                        } else if (std::abs(f_next) <= f_endpoint_tol && check_root_direct(pts[k + 1])) {
                            return true;
                        }
                        f_prev = f_next;
                    }
                }
            }
        }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc0_acc1(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        const double h1 = 2*aMin*g1 + vd_vd + aMax*(2*pd + aMin*tf_tf - 2*tf*vf);
        const double h2 = ((aMax - aMin)*(-aMin*vd + aMax*(aMin*tf - vd)));

        if (h1 != 0.0 && h2 != 0.0) {
            const double jf = h2/h1;
            if (jf != 0.0) {
                profile.t[0] = aMax/jf;
                profile.t[1] = (-2*aMax*h1 + aMin*aMin*g2)/h2;
                profile.t[2] = profile.t[0];
                profile.t[3] = 0;
                profile.t[4] = -aMin/jf;
                profile.t[5] = tf - (2*profile.t[0] + profile.t[1] + 2*profile.t[4]);
                profile.t[6] = profile.t[4];

                return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jf, vMax, vMin, aMax, aMin, jMax);
            }
        }
        return false;
    }

    // Profile UDDU, Solution 1
    // {
    //     profile.t[0] = (-a0 + aMax)/jMax;
    //     profile.t[1] = -((af_af - a0_a0)/2 + aMax*aMax + aMin*aMin - ad*aMin - 2*aMax*aMin + jMax*(aMin*tf - vd))/((aMax - aMin)*jMax);
    //     profile.t[2] = aMax/jMax;
    //     profile.t[3] = 0;
    //     profile.t[4] = -aMin/jMax;
    //     profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3] + 2*profile.t[4] + af/jMax);
    //     profile.t[6] = profile.t[4] + af/jMax;

    //     if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
    //         std::cout << "f2" << std::endl;
    //         return true;
    //     }
    // }

    // UDDU
    if (aMax != aMin) {
        const double denom_jf = 6*(2*aMin*g1 + vd*vd + aMax*(2*pd + aMin*tf_tf - 2*tf*vf));
        if (denom_jf != 0.0) {
            const double d1 = 144*pow2((aMax - aMin)*(-aMin*vd + aMax*(aMin*tf - vd)) - af_af*(aMax*tf - vd) + 2*af*aMin*(aMax*tf - vd) + a0_a0*(aMin*tf + v0 - vf) - 2*a0*aMax*(aMin*tf - vd));
            const double d2 = 48*ad*(3*a0_p3 - 3*af_p3 + 12*aMax*aMin*(-aMax + aMin) + 4*af_af*(aMax + 2*aMin) + a0*(-3*af_af + 8*af*(aMin - aMax) + 6*(aMax*aMax + 2*aMax*aMin - aMin*aMin)) + 6*af*(aMax*aMax - 2*aMax*aMin - aMin*aMin) + a0_a0*(3*af - 4*(2*aMax + aMin)))*(2*aMin*g1 + vd*vd + aMax*(2*pd + aMin*tf*tf - 2*tf*vf));
            double h1;
            if (!safe_sqrt_nonneg(d1 + d2, d1 + std::abs(d2), h1)) {
                return false;
            }

            const double jf = -(3*af_af*aMax*tf - 3*a0_a0*aMin*tf - 6*ad*aMax*aMin*tf + 3*aMax*aMin*(aMin - aMax)*tf + 3*(a0_a0 - af_af)*vd + 6*vd*(af*aMin - a0*aMax) + 3*(aMax*aMax - aMin*aMin)*vd + h1/4)/denom_jf;
            if (std::isfinite(jf) && jf != 0.0) {
                profile.t[0] = (aMax - a0)/jf;
                profile.t[1] = (a0_a0 - af_af + 2*ad*aMin - 2*(aMax*aMax - 2*aMax*aMin + aMin*aMin + aMin*jf*tf - jf*vd))/(2*(aMax - aMin)*jf);
                profile.t[2] = aMax/jf;
                profile.t[3] = 0;
                profile.t[4] = -aMin/jf;
                profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + 2*profile.t[4] + af/jf);
                profile.t[6] = profile.t[4] + af/jf;

                if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
                    return true;
                }
            }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc1(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    // a3 != 0
    // Case UDDU
    if (-ad + jMax*tf != 0.0) {
        const double d0_1 = a0_p4 + af_p4 + 6*af_af*jMax_jMax*tf_tf + 6*a0_a0*(af - jMax*tf)*(af - jMax*tf);
        const double d0_2 = -4*af_p3*jMax*tf - 4*a0_p3*(af - jMax*tf) + 24*af*jMax_jMax*g1 - 4*a0*(af_p3 - 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) - 12*jMax_jMax*(-vd_vd + jMax*tf*g2);
        const double d0 = jMax_jMax*(d0_1 + d0_2)/3;
        const double d0_ref = jMax_jMax*(d0_1 + std::abs(d0_2))/3;
        double h0_raw;
        if (safe_sqrt_nonneg(d0, d0_ref, h0_raw)) {
            const double h0 = h0_raw/jMax;
            const double d1_a = a0_a0 + af_af;
            const double d1_b = -2*a0*af - 2*ad*jMax*tf + 2*h0;
            const double d1 = (d1_a + d1_b)/jMax_jMax + tf_tf;
            const double d1_ref = (d1_a + std::abs(d1_b))/jMax_jMax + tf_tf;
            double h1;
            if (safe_sqrt_nonneg(d1, d1_ref, h1)) {
                profile.t[0] = -(a0_a0 + af_af + 2*a0*(jMax*tf - af) - 2*jMax*vd + h0)/(2*jMax*(-ad + jMax*tf));
                profile.t[1] = 0;
                profile.t[2] = (tf - h1)/2 - ad/(2*jMax);
                profile.t[3] = 0;
                profile.t[4] = 0;
                profile.t[5] = h1;
                profile.t[6] = tf - (profile.t[0] + profile.t[2] + profile.t[5]);

                if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    // Case UDUD
    if (ad + jMax*tf != 0.0) {
        const double d0_1 = a0_p4 + af_p4 + 6*af_af*jMax_jMax*tf_tf + 6*a0_a0*(af + jMax*tf)*(af + jMax*tf);
        const double d0_2 = 4*(af_p3 - a0_p3)*jMax*tf + 24*af*jMax_jMax*g1 - 4*a0*(a0_a0*af + af_p3 + 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) + 12*jMax_jMax*(vd_vd + jMax*tf*g2);
        const double d0 = jMax_jMax*(d0_1 + d0_2)/3;
        const double d0_ref = jMax_jMax*(d0_1 + std::abs(d0_2))/3;
        double h0_raw;
        if (safe_sqrt_nonneg(d0, d0_ref, h0_raw)) {
            const double h0 = h0_raw/jMax;
            const double d1_a = a0_a0 + af_af;
            const double d1_b = -2*a0*af + 2*ad*jMax*tf + 2*h0;
            const double d1 = (d1_a + d1_b)/jMax_jMax + tf_tf;
            const double d1_ref = (d1_a + std::abs(d1_b))/jMax_jMax + tf_tf;
            double h1;
            if (safe_sqrt_nonneg(d1, d1_ref, h1)) {
                profile.t[0] = 0;
                profile.t[1] = 0;
                profile.t[2] = -(a0_a0 + af_af - 2*a0*af + 2*jMax*(vd - a0*tf) + h0)/(2*jMax*(ad + jMax*tf));
                profile.t[3] = 0;
                profile.t[4] = ad/(2*jMax) + (tf - h1)/2;
                profile.t[5] = h1;
                profile.t[6] = tf - (profile.t[5] + profile.t[4] + profile.t[2]);

                if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    // Case UDDU, Solution 2
    if (std::abs(aMin) < 1e29) {
        const double h0a = a0_p3 - af_p3 - 3*a0_a0*aMin + 3*aMin*aMin*(a0 + jMax*tf) + 3*af*aMin*(-aMin - 2*jMax*tf) - 3*af_af*(-aMin - jMax*tf) - 3*jMax_jMax*(-2*pd - aMin*tf_tf + 2*tf*vf);
        const double h0b = a0_a0 + af_af - 2*(a0 + af)*aMin + 2*(aMin*aMin - jMax*(-aMin*tf + vd));
        const double h0c = a0_p4 + 3*af_p4 - 4*(a0_p3 + 2*af_p3)*aMin + 6*a0_a0*aMin*aMin + 6*af_af*(aMin*aMin - 2*jMax*vd) + 12*jMax*(2*aMin*jMax*g1 - aMin*aMin*vd + jMax*vd_vd) + 24*af*aMin*jMax*vd - 4*a0*(af_p3 - 3*af*aMin*(-aMin - 2*jMax*tf) + 3*af_af*(-aMin - jMax*tf) + 3*jMax*(-aMin*aMin*tf + jMax*(-2*pd - aMin*tf_tf + 2*tf*vf)));
        const double d_s2 = 4*h0a*h0a - 6*h0b*h0c;
        const double h2 = 6*jMax*h0b;
        double h1_raw;

        if (h2 != 0.0 && safe_sqrt_nonneg(d_s2, 4*h0a*h0a + 6*std::abs(h0b*h0c), h1_raw)) {
            const double h1 = std::abs(jMax)/jMax * h1_raw;
            profile.t[0] = 0;
            profile.t[1] = 0;
            profile.t[2] = (2*h0a + h1)/h2;
            const double d3 = 2*jMax*(a0 - aMin - jMax*profile.t[2]);
            if (d3 != 0.0) {
                profile.t[3] = -(a0_a0 + af_af - 2*(a0 + af)*aMin + 2*(aMin*aMin + aMin*jMax*tf - jMax*vd))/d3;
                profile.t[4] = (a0 - aMin)/jMax - profile.t[2];
                profile.t[5] = tf - (profile.t[2] + profile.t[3] + profile.t[4] + (af - aMin)/jMax);
                profile.t[6] = (af - aMin)/jMax;

                if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    // Case UDUD, Solution 1
    if (std::abs(aMax) < 1e29) {
        const double h0a = -a0_p3 + af_p3 + 3*(a0_a0 - af_af)*aMax - 3*ad*aMax*aMax - 6*af*aMax*jMax*tf + 3*af_af*jMax*tf + 3*jMax*(aMax*aMax*tf + jMax*(-2*pd - aMax*tf_tf + 2*tf*vf));
        const double h0b = a0_a0 - af_af + 2*ad*aMax + 2*jMax*(aMax*tf - vd);
        const double h0c = a0_p4 + 3*af_p4 - 4*(a0_p3 + 2*af_p3)*aMax + 6*a0_a0*aMax*aMax - 24*af*aMax*jMax*vd + 12*jMax*(2*aMax*jMax*g1 + jMax*vd_vd + aMax*aMax*vd) + 6*af_af*(aMax*aMax + 2*jMax*vd) - 4*a0*(af_p3 + 3*af*aMax*(aMax - 2*jMax*tf) - 3*af_af*(aMax - jMax*tf) + 3*jMax*(aMax*aMax*tf + jMax*(-2*pd - aMax*tf_tf + 2*tf*vf)));
        const double d_s1 = 4*h0a*h0a - 6*h0b*h0c;
        const double h2 = 6*jMax*h0b;
        double h1_raw;

        if (h2 != 0.0 && safe_sqrt_nonneg(d_s1, 4*h0a*h0a + 6*std::abs(h0b*h0c), h1_raw)) {
            const double h1 = std::abs(jMax)/jMax * h1_raw;
            profile.t[0] = 0;
            profile.t[1] = 0;
            profile.t[2] = -(2*h0a + h1)/h2;
            profile.t[3] = 2*h1/h2;
            profile.t[4] = (aMax - a0)/jMax + profile.t[2];
            profile.t[5] = tf - (profile.t[2] + profile.t[3] + profile.t[4] + (-af + aMax)/jMax);
            profile.t[6] = (-af + aMax)/jMax;

            if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }
    return false;
}

bool PositionThirdOrderStep2::time_acc0(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    // UDUD
    {
        const double t1 = ad_ad/(2*jMax_jMax);
        const double t2 = -ad*(aMax - a0)/(jMax_jMax);
        const double t3 = (aMax*tf - vd)/jMax;
        double h1;
        if (safe_sqrt_nonneg(t1 + t2 + t3, t1 + std::abs(t2) + std::abs(t3), h1)) {
            profile.t[0] = (aMax - a0)/jMax;
            profile.t[1] = tf - ad/jMax - 2*h1;
            profile.t[2] = h1;
            profile.t[3] = 0;
            profile.t[4] = (af - aMax)/jMax + h1;
            profile.t[5] = 0;
            profile.t[6] = 0;

            if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    // UDUD
    {
        const double h0a = -a0_a0 + af_af - 2*ad*aMax + 2*jMax*(aMax*tf - vd);
        const double h0b = a0_p3 + 2*af_p3 - 6*af_af*aMax - 3*a0_a0*(af - jMax*tf) - 3*a0*aMax*(aMax - 2*af + 2*jMax*tf) - 3*jMax*(jMax*(-2*pd + aMax*tf_tf + 2*tf*v0) + aMax*(aMax*tf - 2*vd)) + 3*af*(aMax*aMax + 2*aMax*jMax*tf - 2*jMax*vd);
        const double h1 = 3*jMax*h0a;
        const double h0_term = 18*h0a*h0a*h0a;
        double h0_raw;

        if (h1 != 0.0 && safe_sqrt_nonneg(4*h0b*h0b - h0_term, 4*h0b*h0b + std::abs(h0_term), h0_raw)) {
            const double h0 = std::abs(jMax) * h0_raw;
            profile.t[0] = (-a0 + aMax)/jMax;
            profile.t[1] = (-a0_p3 + af_p3 + af_af*(-6*aMax + 3*jMax*tf) + a0_a0*(-3*af + 6*aMax + 3*jMax*tf) + 6*af*(aMax*aMax - jMax*vd) + 3*a0*(af_af - 2*(aMax*aMax + jMax*vd)) - 6*jMax*(aMax*(aMax*tf - 2*vd) + jMax*g2))/h1;
            profile.t[2] = -(ad + h0/h1)/(2*jMax) + tf/2 - profile.t[1]/2;
            profile.t[3] = h0/(jMax*h1);
            profile.t[4] = 0;
            profile.t[5] = 0;
            profile.t[6] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3]);

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    // a3 != 0

    // UDDU Solution 1
    {
        const double h0a = a0_p3 + 2*af_p3 - 6*(af_af + aMax*aMax)*aMax - 6*(a0 + af)*aMax*jMax*tf + 9*aMax*aMax*(af + jMax*tf) + 3*a0*aMax*(-2*af + 3*aMax) + 3*a0_a0*(af - 2*aMax + jMax*tf) - 6*jMax_jMax*g1 + 6*(af - aMax)*jMax*vd - 3*aMax*jMax_jMax*tf_tf;
        const double h0b = a0_a0 + af_af + 2*(aMax*aMax - (a0 + af)*aMax + jMax*(vd - aMax*tf));
        const double h2 = 6*jMax*h0b;
        const double h1_term = 18*h0b*h0b*h0b;
        double h1_raw;

        if (h2 != 0.0 && safe_sqrt_nonneg(4*h0a*h0a - h1_term, 4*h0a*h0a + std::abs(h1_term), h1_raw)) {
            const double h1 = std::abs(jMax)/jMax * h1_raw;
            profile.t[0] = (-a0 + aMax)/jMax;
            profile.t[1] = ad/jMax - 2 * profile.t[0] - (2*h0a - h1)/h2 + tf;
            profile.t[2] = -(2*h0a + h1)/h2;
            profile.t[3] = (2*h0a - h1)/h2;
            profile.t[4] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3]);
            profile.t[5] = 0;
            profile.t[6] = 0;

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_none(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        if (tf_p3 != 0.0) {
            if (std::abs(vf) < DBL_EPSILON) {
                const double jf = 32.0 * pd / tf_p3;
                profile.t[0] = tf/4;
                profile.t[1] = 0;
                profile.t[2] = 2*profile.t[0];
                profile.t[3] = 0;
                profile.t[4] = 0;
                profile.t[5] = 0;
                profile.t[6] = profile.t[0];

                if (std::isfinite(jf) && profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
                    return true;
                }
            }

            const double d_none = tf_tf*vf_vf + pow2(4*pd - tf*vf);
            double h1;
            if (safe_sqrt_nonneg(d_none, d_none, h1)) {
                const double jf = 4*(4*pd - 2*tf*vf + h1)/tf_p3;

                profile.t[0] = tf/4;
                profile.t[1] = 0;
                profile.t[2] = 2*profile.t[0];
                profile.t[3] = 0;
                profile.t[4] = 0;
                profile.t[5] = 0;
                profile.t[6] = profile.t[0];

                if (std::isfinite(jf) && profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
                    return true;
                }
            }
        }
    }

    if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        // Solution 1
        // {
        //     const double h1 = std::sqrt(16*pd*(pd - tf*(v0 + vf)) + tf_tf*(5*v0_v0 + 6*v0*vf + 5*vf_vf));
        //     const double jf = 4*(4*pd - 2*tf*(v0 + vf) - h1)/tf_p3;

        //     profile.t[0] = (tf*(v0 + 3*vf) - 4*pd)/(4*vd);
        //     profile.t[1] = 0;
        //     profile.t[2] = tf/2;
        //     profile.t[3] = 0;
        //     profile.t[4] = 0;
        //     profile.t[5] = 0;
        //     profile.t[6] = profile.t[4];

        //     if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
        //         std::cout << "i2" << std::endl;
        //         return true;
        //     }
        // }

        // Is that really needed?
        // Profiles with a3 != 0, Solution UDDU
        {
            // First acc, then constant
            {
                std::array<double, 4> polynom;
                polynom[0] = -2*tf;
                polynom[1] = 2*vd/jMax + tf_tf;
                polynom[2] = 4*(pd - tf*vf)/jMax;
                polynom[3] = (vd_vd + jMax*tf*g2)/(jMax_jMax);

                const double t_hi = std::min(tf/2, (aMax - a0)/jMax);
                const double t_tol = 16.0 * DBL_EPSILON * std::max(std::abs(tf), std::abs(t_hi));
                auto roots = roots::solve_quart_monic(polynom);
                for (double t: roots) {
                    if (t < -t_tol || t > t_hi + t_tol) {
                        continue;
                    }
                    t = std::min(std::max(t, 0.0), std::max(0.0, t_hi));
                    const double t_init = t;

                    // Single Newton step (regarding pd)
                    const double d_t = 2*t - tf;
                    if (d_t != 0.0 && jMax*d_t*d_t != 0.0) {
                        const double h1 = (jMax*t*(t - tf) + vd)/(jMax*d_t);
                        const double h2 = (2*jMax*t*(t - tf) + jMax*tf_tf - 2*vd)/(jMax*d_t*d_t);
                        const double orig = (-2*pd + 2*tf*v0 + h1*h1*jMax*(tf - 2*t) + jMax*tf*(2*h1*t - t*t - (h1 - t)*tf))/2;
                        const double deriv = (jMax*tf*d_t*(h2 - 1))/2 + h1*jMax*(tf - d_t*h2 - h1);

                        if (std::isfinite(orig) && std::isfinite(deriv) && std::abs(deriv) > DBL_EPSILON) {
                            const double t_next = t - orig / deriv;
                            if (std::isfinite(t_next) && t_next >= -t_tol && t_next <= t_hi + t_tol) {
                                t = std::min(std::max(t_next, 0.0), std::max(0.0, t_hi));
                            }
                        }
                    }

                    auto try_t = [&](double tc) -> bool {
                        if (jMax*(2*tc - tf) == 0.0) {
                            return false;
                        }
                        profile.t[0] = tc;
                        profile.t[1] = 0;
                        profile.t[2] = (jMax*tc*(tc - tf) + vd)/(jMax*(2*tc - tf));
                        profile.t[3] = tf - 2*tc;
                        profile.t[4] = tc - profile.t[2];
                        profile.t[5] = 0;
                        profile.t[6] = 0;
                        return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin);
                    };
                    if (try_t(t) || (t != t_init && try_t(t_init))) {
                        return true;
                    }
                }
            }
        }
    }

    // UDUD T 0246
    {
        const double h1 = 12*jMax*(-a0_a0 - af_af + 2*af*jMax*tf + 2*a0*(af + jMax*tf) + jMax*(jMax*tf_tf + 4*v0 - 4*vf));
        if (h1 != 0.0) {
            const double dt1 = 2*pow2(a0_p3 - af_p3 - 3*af_af*jMax*tf + 9*af*jMax_jMax*tf_tf - 3*a0_a0*(af + jMax*tf) + 3*a0*pow2(af + jMax*tf) + 3*jMax_jMax*(8*pd + jMax*tf_tf*tf - 8*tf*vf));
            const double dt2 = 3*(a0_a0 + af_af - 2*af*jMax*tf - 2*a0*(af + jMax*tf) - jMax*(jMax*tf_tf + 4*v0 - 4*vf))*(a0_p4 + af_p4 + 4*af_p3*jMax*tf + 6*af_af*jMax_jMax*tf_tf - 3*jMax_jMax*jMax_jMax*tf_tf*tf_tf - 4*a0_p3*(af + jMax*tf) + 6*a0_a0*pow2(af + jMax*tf) - 12*af*jMax_jMax*(8*pd + jMax*tf_tf*tf - 8*tf*v0) + 48*jMax_jMax*vd_vd + 48*jMax_jMax*jMax*tf*g2 - 4*a0*(af_p3 + 3*af_af*jMax*tf - 9*af*jMax_jMax*tf_tf - 3*jMax_jMax*(8*pd + jMax*tf_tf*tf - 8*tf*vf)));
            const double d_0246 = 2*jMax_jMax*(dt1 - dt2);
            const double d_0246_ref = 2*jMax_jMax*(dt1 + std::abs(dt2));
            double h0_raw;
            if (safe_sqrt_nonneg(d_0246, d_0246_ref, h0_raw)) {
                const double h0 = h0_raw/jMax;
                const double h2 = -4*a0_p3 + 4*af_p3 + 12*a0_a0*af - 12*a0*af_af + 48*jMax_jMax*pd + 12*(a0_a0 - af_af)*jMax*tf - 24*jMax_jMax*tf*(v0 + vf) + 24*ad*jMax*vd;
                const double h3 = 2*a0_p3 - 2*af_p3 - 6*a0_a0*af + 6*a0*af_af;

                profile.t[0] = (h3 - 48*jMax_jMax*(tf*vf - pd) - 6*(a0_a0 + af_af)*jMax*tf + 12*a0*af*jMax*tf + 6*(a0 + 3*af + jMax*tf)*tf_tf*jMax_jMax - h0)/h1;
                profile.t[1] = 0;
                profile.t[2] = (h2 + h0)/h1;
                profile.t[3] = 0;
                profile.t[4] = (-h2 + h0)/h1;
                profile.t[5] = 0;
                profile.t[6] = (-h3 + 48*jMax_jMax*(tf*v0 - pd) - 6*(a0_a0 + af_af)*jMax*tf + 12*a0*af*jMax*tf + 6*(af + 3*a0 + jMax*tf)*tf_tf*jMax_jMax - h0)/h1;

                if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    // Profiles with a3 != 0, Solution UDDU
    {
        // T 0234
        {
            const double ph1 = af + jMax*tf;
            if (jMax_jMax * jMax_jMax != 0.0) {

            std::array<double, 4> polynom;
            polynom[0] = -2*(ad + jMax*tf)/jMax;
            polynom[1] = 2*(a0_a0 + af_af + jMax*(af*tf + vd) - 2*a0*ph1)/jMax_jMax + tf_tf;
            polynom[2] = 2*(a0_p3 - af_p3 - 3*af_af*jMax*tf + 3*a0*ph1*(ph1 - a0) - 6*jMax_jMax*(-pd + tf*vf))/(3*jMax_jMax*jMax);
            polynom[3] = (a0_p4 + af_p4 + 4*af_p3*jMax*tf - 4*a0_p3*ph1 + 6*a0_a0*ph1*ph1 + 24*jMax_jMax*af*g1 - 4*a0*(af_p3 + 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) + 6*jMax_jMax*af_af*tf_tf + 12*jMax_jMax*(vd_vd + jMax*tf*g2))/(12*jMax_jMax*jMax_jMax);

            const double t_min = ad/jMax;
            const double t_max = std::min((aMax - a0)/jMax, (ad/jMax + tf) / 2);
            const double t_sc = std::max({std::abs(t_min), std::abs(t_max), std::abs(tf)});
            const double t_tol = 16.0 * DBL_EPSILON * t_sc;
            const double lo = std::max(0.0, t_min);
            const double hi = std::max(lo, t_max);

            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t < t_min - t_tol || t > t_max + t_tol) {
                    continue;
                }
                t = std::min(std::max(t, lo), hi);
                const double t_init = t;

                // Single Newton step (regarding pd)
                {
                    const double h0 = jMax*(2*t - tf) - ad;
                    if (h0 != 0.0 && h0*h0 != 0.0 && 2*jMax*h0 != 0.0) {
                        const double h1 = (ad_ad - 2*af*jMax*t + 2*a0*jMax*(t - tf) + 2*jMax*(jMax*t*(t - tf) + vd))/(2*jMax*h0);
                        const double h2 = (-ad_ad + 2*jMax_jMax*(tf_tf + t*(t - tf)) + (a0 + af)*jMax*tf - ad*h0 - 2*jMax*vd)/(h0*h0);
                        const double orig = (-a0_p3 + af_p3 + 3*ad_ad*jMax*(h1 - t) + 3*ad*jMax_jMax*(h1 - t)*(h1 - t) - 3*a0*af*ad + 3*jMax_jMax*(a0*tf_tf - 2*pd + 2*tf*v0 + h1*h1*jMax*(tf - 2*t) + jMax*tf*(2*h1*t - t*t - (h1 - t)*tf)))/(6*jMax_jMax);
                        const double deriv = (h0*(-ad + jMax*tf)*(h2 - 1))/(2*jMax) + h1*(-ad + jMax*(tf - h1) - h0*h2);

                        if (std::isfinite(orig) && std::isfinite(deriv) && std::abs(deriv) > DBL_EPSILON) {
                            const double t_next = t - orig / deriv;
                            if (std::isfinite(t_next) && t_next >= t_min - t_tol && t_next <= t_max + t_tol) {
                                t = std::min(std::max(t_next, lo), hi);
                            }
                        }
                    }
                }

                auto try_t = [&](double tc) -> bool {
                    const double d2 = 2*jMax*(-ad + jMax*(2*tc - tf));
                    if (d2 == 0.0) {
                        return false;
                    }
                    profile.t[0] = tc;
                    profile.t[1] = 0;
                    profile.t[2] = (ad_ad + 2*jMax*(-a0*tf - ad*tc + jMax*tc*(tc - tf) + vd))/d2;
                    profile.t[3] = ad/jMax + tf - 2*tc;
                    profile.t[4] = tf - (tc + profile.t[2] + profile.t[3]);
                    profile.t[5] = 0;
                    profile.t[6] = 0;
                    return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin);
                };
                if (try_t(t) || (t != t_init && try_t(t_init))) {
                    return true;
                }
            }
            }
        }

        // T 3456
        {
            const double h1 = 3*jMax*(ad_ad + 2*jMax*(a0*tf - vd));
            if (h1 != 0.0) {
                const double h2 = ad_ad + 2*jMax*(a0*tf - vd);
                const double d1 = 4*pow2(2*(a0_p3 - af_p3) - 6*a0_a0*(af - jMax*tf) + 6*jMax_jMax*g1 + 3*a0*(2*af_af - 2*jMax*af*tf + jMax_jMax*tf_tf) + 6*ad*jMax*vd);
                const double d2 = 18*h2*h2*h2;
                double h0_raw;
                if (safe_sqrt_nonneg(d1 - d2, d1 + std::abs(d2), h0_raw)) {
                    const double h0 = h0_raw/h1 * std::abs(jMax)/jMax;

                    profile.t[0] = 0;
                    profile.t[1] = 0;
                    profile.t[2] = 0;
                    profile.t[3] = (af_p3 - a0_p3 + 3*(af_af - a0_a0)*jMax*tf - 3*ad*(a0*af + 2*jMax*vd) - 6*jMax_jMax*g2)/h1;
                    profile.t[4] = (tf - profile.t[3] - h0)/2 - ad/(2*jMax);
                    profile.t[5] = h0;
                    profile.t[6] = (tf - profile.t[3] + ad/jMax - h0)/2;

                    if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                        return true;
                    }
                }
            }
        }

        // T 2346
        {
            const double ph1 = ad_ad + 2*(af + a0)*jMax*tf - jMax*(jMax*tf_tf + 4*vd);
            if (ph1 != 0.0) {
                const double ph2 = jMax*tf_tf*g1 - vd*(-2*pd - tf*v0 + 3*tf*vf);
                const double ph3 = 5*af_af - 8*af*jMax*tf + 2*jMax*(2*jMax*tf_tf - vd);
                const double ph4 = jMax_jMax*tf_p4 - 2*vd_vd + 8*jMax*tf*(-pd + tf*vf);
                const double ph5 = (5*af_p4 - 8*af_p3*jMax*tf - 12*af_af*jMax*(jMax*tf_tf + vd) + 24*af*jMax_jMax*(-2*pd + jMax*tf_p3 + 2*tf*vf) - 6*jMax_jMax*ph4);
                const double ph6 = -vd_vd + jMax*tf*(-2*pd + 3*tf*v0 - tf*vf) - af*g2;

                std::array<double, 4> polynom;
                polynom[0] = -(4*(a0_p3 - af_p3) - 12*a0_a0*(af - jMax*tf) + 6*a0*(2*af_af - 2*af*jMax*tf + jMax*(jMax*tf_tf - 2*vd)) + 6*af*jMax*(3*jMax*tf_tf + 2*vd) - 6*jMax_jMax*(-4*pd + jMax*tf_p3 - 2*tf*v0 + 6*tf*vf))/(3*jMax*ph1);
                polynom[1] = -(-a0_p4 - af_p4 + 4*a0_p3*(af - jMax*tf) + a0_a0*(-6*af_af + 8*af*jMax*tf - 4*jMax*(jMax*tf_tf - vd)) + 2*af_af*jMax*(jMax*tf_tf + 2*vd) - 4*af*jMax_jMax*(-3*pd + jMax*tf_p3 + 2*tf*v0 + tf*vf) + jMax_jMax*(jMax_jMax*tf_p4 - 8*vd_vd + 4*jMax*tf*(-3*pd + tf*v0 + 2*tf*vf)) + 2*a0*(2*af_p3 - 2*af_af*jMax*tf + af*jMax*(-3*jMax*tf_tf - 4*vd) + jMax_jMax*(-6*pd + jMax*tf_p3 - 4*tf*v0 + 10*tf*vf)))/(jMax_jMax*ph1);
                polynom[2] = -(a0_p5 - af_p5 + af_p4*jMax*tf - 5*a0_p4*(af - jMax*tf) + 2*a0_p3*ph3 + 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*jMax_jMax*af*ph6 - 2*a0_a0*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*(-2*pd - tf*v0 + 3*tf*vf)) - 12*jMax_jMax*jMax*ph2 + a0*ph5)/(3*jMax_jMax*jMax*ph1);
                polynom[3] = -(-a0_p6 - af_p6 + 6*a0_p5*(af - jMax*tf) - 48*af_p3*jMax_jMax*g1 + 72*jMax_jMax*jMax*(jMax*g1*g1 + vd_vd*vd + 2*af*g1*vd) - 3*a0_p4*ph3 - 36*af_af*jMax_jMax*vd_vd + 6*af_p4*jMax*vd + 4*a0_p3*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*(-2*pd - tf*v0 + 3*tf*vf)) - 3*a0_a0*ph5 + 6*a0*(af_p5 - af_p4*jMax*tf - 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*jMax_jMax*(-af*ph6 + jMax*ph2)))/(18*jMax_jMax*jMax_jMax*ph1);

                const double t_max = (a0 - aMin)/jMax;
                const double t_tol = 16.0 * DBL_EPSILON * std::max(std::abs(t_max), std::abs(tf));
                const double hi = std::max(0.0, t_max);

                auto roots = roots::solve_quart_monic(polynom);
                for (double t: roots) {
                    if (t < -t_tol || t > t_max + t_tol) {
                        continue;
                    }
                    t = std::min(std::max(t, 0.0), hi);
                    const double t_init = t;

                    // Single Newton step (regarding pd)
                    {
                        const double h1_a = ad_ad/2;
                        const double h1_b = jMax*(af*t + (jMax*t - a0)*(t - tf) - vd);
                        const double h1_in = h1_a + h1_b;
                        const double h2 = -ad + jMax*(tf - 2*t);
                        double h3;
                        if (safe_sqrt_nonneg(h1_in, h1_a + std::abs(h1_b), h3)) {
                            const double orig = (af_p3 - a0_p3 + 3*af*jMax*t*(af + jMax*t) + 3*a0_a0*(af + jMax*t) - 3*a0*(af_af + 2*af*jMax*t + jMax_jMax*(t*t - tf_tf)) + 3*jMax_jMax*(-2*pd + jMax*t*(t - tf)*tf + 2*tf*v0))/(6*jMax_jMax) - h3*h3*h3/(jMax*std::abs(jMax)) + ((-ad - jMax*t)*h1_in)/(jMax_jMax);
                            const double deriv = (6*jMax*h2*h3/std::abs(jMax) + 2*(-ad - jMax*tf)*h2 - 2*(3*ad_ad + af*jMax*(8*t - 2*tf) + 4*a0*jMax*(-2*t + tf) + 2*jMax*(jMax*t*(3*t - 2*tf) - vd)))/(4*jMax);

                            if (std::isfinite(orig) && std::isfinite(deriv) && std::abs(deriv) > DBL_EPSILON) {
                                const double t_next = t - orig / deriv;
                                if (std::isfinite(t_next) && t_next >= -t_tol && t_next <= t_max + t_tol) {
                                    t = std::min(std::max(t_next, 0.0), hi);
                                }
                            }
                        }
                    }

                    auto try_t = [&](double tc) -> bool {
                        const double h1_a = 2*ad_ad;
                        const double h1_b = 4*jMax*(ad*tc + a0*tf + jMax*tc*(tc - tf) - vd);
                        double h1_raw;
                        if (!safe_sqrt_nonneg(h1_a + h1_b, h1_a + std::abs(h1_b), h1_raw)) {
                            return false;
                        }
                        const double h1 = h1_raw/std::abs(jMax);

                        // Solution 2 with aPlat
                        profile.t[0] = 0;
                        profile.t[1] = 0;
                        profile.t[2] = tc;
                        profile.t[3] = tf - 2*tc - ad/jMax - h1;
                        profile.t[4] = h1/2;
                        profile.t[5] = 0;
                        profile.t[6] = tf - (tc + profile.t[3] + profile.t[4]);

                        return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin);
                    };
                    if (try_t(t) || (t != t_init && try_t(t_init))) {
                        return true;
                    }
                }
            }
        }
    }

    // Profiles with a3 != 0, Solution UDUD
    {
        // T 0124
        {
            const double ph0 = -2*pd - tf*v0 + 3*tf*vf;
            const double ph1 = -ad + jMax*tf;
            const double ph7 = 3*jMax_jMax*ph1*ph1;
            if (ph1 != 0.0 && ph7 != 0.0 && jMax*ph7 != 0.0) {
            const double ph2 = jMax*tf_tf*g1 - vd*ph0;
            const double ph3 = 5*af_af + 2*jMax*(2*jMax*tf_tf - vd - 4*af*tf);
            const double ph4 = jMax_jMax*tf_p4 - 2*vd_vd + 8*jMax*tf*(-pd + tf*vf);
            const double ph5 = (5*af_p4 - 8*af_p3*jMax*tf - 12*af_af*jMax*(jMax*tf_tf + vd) + 24*af*jMax_jMax*(-2*pd + jMax*tf_p3 + 2*tf*vf) - 6*jMax_jMax*ph4);
            const double ph6 = -vd_vd + jMax*tf*(-2*pd + 3*tf*v0 - tf*vf);

            std::array<double, 4> polynom;
            polynom[0] = (4*af*tf - 2*jMax*tf_tf - 4*vd)/ph1;
            polynom[1] = (-2*(a0_p4 + af_p4) + 8*af_p3*jMax*tf + 6*af_af*jMax_jMax*tf_tf + 8*a0_p3*(af - jMax*tf) - 12*a0_a0*(af - jMax*tf)*(af - jMax*tf) - 12*af*jMax_jMax*(-pd + jMax*tf_p3 - 2*tf*v0 + 3*tf*vf) + 2*a0*(4*af_p3 - 12*af_af*jMax*tf + 9*af*jMax_jMax*tf_tf - 3*jMax_jMax*(2*pd + jMax*tf_p3 - 2*tf*vf)) + 3*jMax_jMax*(jMax_jMax*tf_p4 + 4*vd_vd - 4*jMax*tf*(pd + tf*v0 - 2*tf*vf)))/ph7;
            polynom[2] = (-a0_p5 + af_p5 - af_p4*jMax*tf + 5*a0_p4*(af - jMax*tf) - 2*a0_p3*ph3 - 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*af_af*jMax_jMax*g2 - 12*af*jMax_jMax*ph6 + 2*a0_a0*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*ph0) + 12*jMax_jMax*jMax*ph2 + a0*(-5*af_p4 + 8*af_p3*jMax*tf + 12*af_af*jMax*(jMax*tf_tf + vd) - 24*af*jMax_jMax*(-2*pd + jMax*tf_p3 + 2*tf*vf) + 6*jMax_jMax*ph4))/(jMax*ph7);
            polynom[3] = -(a0_p6 + af_p6 - 6*a0_p5*(af - jMax*tf) + 48*af_p3*jMax_jMax*g1 - 72*jMax_jMax*jMax*(jMax*g1*g1 + vd_vd*vd + 2*af*g1*vd) + 3*a0_p4*ph3 - 6*af_p4*jMax*vd + 36*af_af*jMax_jMax*vd_vd - 4*a0_p3*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*ph0) + 3*a0_a0*ph5 - 6*a0*(af_p5 - af_p4*jMax*tf - 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*jMax_jMax*(af_af*g2 - af*ph6 + jMax*ph2)))/(6*jMax_jMax*ph7);

            const double t_hi = std::min(tf, (aMax - a0)/jMax);
            const double t_tol = 16.0 * DBL_EPSILON * std::max(std::abs(tf), std::abs((aMax - a0)/jMax));

            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t < -t_tol || t > t_hi + t_tol) {
                    continue;
                }
                t = std::min(std::max(t, 0.0), std::max(0.0, t_hi));

                const double h1_a = ad_ad/(2*jMax_jMax);
                const double h1_b = (a0*(t + tf) - af*t + jMax*t*tf - vd)/jMax;
                double h1;
                if (!safe_sqrt_nonneg(h1_a + h1_b, h1_a + std::abs(h1_b), h1)) {
                    continue;
                }

                profile.t[0] = t;
                profile.t[1] = tf - ad/jMax - 2*h1;
                profile.t[2] = h1;
                profile.t[3] = 0;
                profile.t[4] = ad/jMax + h1 - t;
                profile.t[5] = 0;
                profile.t[6] = 0;

                if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
            }
        }
    }

    // 3 step profile (ak. UZD), sometimes missed because of numerical errors T 012
    {
        const double h1_a = -ad_ad;
        const double h1_b = jMax*(2*(a0 + af)*tf - 4*vd + jMax*tf_tf);
        double h1_raw;
        if (safe_sqrt_nonneg(h1_a + h1_b, ad_ad + std::abs(h1_b), h1_raw)) {
            const double h1 = h1_raw / std::abs(jMax);

            profile.t[0] = (tf - h1 + ad/jMax)/2;
            profile.t[1] = h1;
            profile.t[2] = (tf - h1 - ad/jMax)/2;
            profile.t[3] = 0;
            profile.t[4] = 0;
            profile.t[5] = 0;
            profile.t[6] = 0;

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    // 3 step profile (ak. UZU), sometimes missed because of numerical errors
    {
        std::array<double, 4> polynom;
        polynom[0] = ad_ad;
        polynom[1] = ad_ad*tf;
        polynom[2] = (a0_a0 + af_af + 10*a0*af)*tf_tf + 24*(tf*(af*v0 - a0*vf) - pd*ad) + 12*vd_vd;
        polynom[3] = -3*tf*((a0_a0 + af_af + 2*a0*af)*tf_tf - 4*vd*(a0 + af)*tf + 4*vd_vd);

        const double t_tol_uzu = 16.0 * DBL_EPSILON * std::abs(tf);
        auto roots = roots::solve_cubic(polynom[0], polynom[1], polynom[2], polynom[3]);
        for (double t: roots) {
            if (t < -t_tol_uzu || t >= tf || t == 0.0) {
                continue;
            }
            if (t < 0.0) {
                continue;
            }

            const double jf = ad/(tf - t);
            if (jf == 0.0 || !std::isfinite(jf) || 2*jf*t == 0.0) {
                continue;
            }

            profile.t[0] = (2*(vd - a0*tf) + ad*(t - tf))/(2*jf*t);
            profile.t[1] = t;
            profile.t[2] = 0;
            profile.t[3] = 0;
            profile.t[4] = 0;
            profile.t[5] = 0;
            profile.t[6] = tf - (profile.t[0] + profile.t[1]);

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
                return true;
            }
        }
    }

    // 3 step profile (ak. UDU), sometimes missed because of numerical errors
    if (ad - jMax*tf != 0.0) {
        profile.t[0] = (ad_ad/jMax + 2*(a0 + af)*tf - jMax*tf_tf - 4*vd)/(4*(ad - jMax*tf));
        profile.t[1] = 0;
        profile.t[2] = -ad/(2*jMax) + tf/2;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = tf - (profile.t[0] + profile.t[2]);

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    return false;
}

bool PositionThirdOrderStep2::get_profile(Profile& profile) {
    if (!(tf > 0.0 && std::isfinite(tf) && tf <= 1e12)) {
        return false;
    }
    if (_jMax == 0.0 || _aMax == 0.0 || _aMin == 0.0) {
        profile.t = {0.0, 0.0, 0.0, tf, 0.0, 0.0, 0.0};
        return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, 0.0, _vMax, _vMin, _aMax, _aMin, _jMax);
    }
    if (jMax_jMax == 0.0 || jMax_jMax * jMax_jMax == 0.0 || (jMax_jMax * jMax_jMax * _jMax) == 0.0) {
        return false;
    }
    // Test all cases to get ones that match
    // However we should guess which one is correct and try them first...
    const bool up_first = (pd > tf * v0);
    const double vMax = up_first ? _vMax : _vMin;
    const double vMin = up_first ? _vMin : _vMax;
    const double aMax = up_first ? _aMax : _aMin;
    const double aMin = up_first ? _aMin : _aMax;
    const double jMax = up_first ? _jMax : -_jMax;

    const double base_max = std::max({std::abs(jMax), std::abs(v0), std::abs(vf), std::abs(a0), std::abs(af), std::abs(pd), std::abs(tf)});
    const bool j_safe = (base_max < 1e29) && (std::abs(jMax) * tf < 1e30);
    const bool vMax_ok = j_safe && (std::abs(vMax) < 1e29);
    const bool vMin_ok = j_safe && (std::abs(vMin) < 1e29);
    const bool aMax_ok = j_safe && (std::abs(aMax) < 1e29);
    const bool aMin_ok = j_safe && (std::abs(aMin) < 1e29);
    const bool found = (vMax_ok && aMax_ok && aMin_ok && time_acc0_acc1_vel(profile, vMax, vMin, aMax, aMin, jMax))
        || (vMax_ok && time_vel(profile, vMax, vMin, aMax, aMin, jMax))
        || (vMax_ok && aMax_ok && time_acc0_vel(profile, vMax, vMin, aMax, aMin, jMax))
        || (vMax_ok && aMin_ok && time_acc1_vel(profile, vMax, vMin, aMax, aMin, jMax))
        || (vMin_ok && aMin_ok && aMax_ok && time_acc0_acc1_vel(profile, vMin, vMax, aMin, aMax, -jMax))
        || (vMin_ok && time_vel(profile, vMin, vMax, aMin, aMax, -jMax))
        || (vMin_ok && aMin_ok && time_acc0_vel(profile, vMin, vMax, aMin, aMax, -jMax))
        || (vMin_ok && aMax_ok && time_acc1_vel(profile, vMin, vMax, aMin, aMax, -jMax))
        || (aMax_ok && aMin_ok && time_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax))
        || (aMax_ok && time_acc0(profile, vMax, vMin, aMax, aMin, jMax))
        || (aMin_ok && time_acc1(profile, vMax, vMin, aMax, aMin, jMax))
        || (j_safe && time_none(profile, vMax, vMin, aMax, aMin, jMax))
        || (aMin_ok && aMax_ok && time_acc0_acc1(profile, vMin, vMax, aMin, aMax, -jMax))
        || (aMin_ok && time_acc0(profile, vMin, vMax, aMin, aMax, -jMax))
        || (aMax_ok && time_acc1(profile, vMin, vMax, aMin, aMax, -jMax))
        || (j_safe && time_none(profile, vMin, vMax, aMin, aMax, -jMax));
    if (found) {
        return true;
    }

    // Cancellation-free fallback for large tf: solve 1D cruise velocity v_c in [_vMin, _vMax]
    // connecting jerk-limited ramps (v0, a0)->(v_c, 0) and (v_c, 0)->(vf, af) via a constant-velocity
    // segment t3 = tf - (T_A + T_C) with exact a[3] = 0.0.
    if (!(_jMax > 0.0) || !std::isfinite(_jMax) || !(_aMax > 0.0) || !(_aMin < 0.0)
        || !(_vMin <= _vMax) || !std::isfinite(tf)) {
        return false;
    }

    struct RampSeg {
        int s {1};
        double t0 {0.0}, t1 {0.0}, t2 {0.0};
        double dp {0.0};
    };

    auto eval_ramp_pos = [](double vs, double as, double ve, double a_hi, double jM, RampSeg& out) -> bool {
        const double dv = ve - vs;
        const double t_as = as / jM;
        const double dv_over_j = dv / jM;
        const double t_as_sq = t_as * t_as;
        if (!std::isfinite(dv) || !std::isfinite(t_as) || !std::isfinite(dv_over_j) || !std::isfinite(t_as_sq)) {
            return false;
        }
        const double t_peak_sq = dv_over_j + 0.5 * t_as_sq;
        const double sq_tol = 16.0 * DBL_EPSILON * std::max(std::abs(dv_over_j), t_as_sq);
        if (!std::isfinite(t_peak_sq) || !std::isfinite(sq_tol) || t_peak_sq < -sq_tol) {
            return false;
        }
        const double t_peak = std::sqrt(std::max(0.0, t_peak_sq));
        const double t_ahi = a_hi / jM;
        double t0 {0.0}, t1 {0.0}, t2 {0.0};
        if (t_peak <= t_ahi) {
            t0 = t_peak - t_as;
            t2 = t_peak;
            const double t_tol = 16.0 * DBL_EPSILON * (t_peak + std::abs(t_as));
            if (t0 < -t_tol) {
                return false;
            }
            t0 = std::max(0.0, t0);
            t2 = std::max(0.0, t2);
        } else {
            if (!std::isfinite(a_hi) || as > a_hi + 1e-12 * a_hi) {
                return false;
            }
            t0 = std::max(0.0, t_ahi - t_as);
            t2 = t_ahi;
            const double dv_ramps = a_hi * t_ahi - 0.5 * as * t_as;
            if (!std::isfinite(dv_ramps)) {
                return false;
            }
            t1 = (dv - dv_ramps) / a_hi;
            const double t_tol = 16.0 * DBL_EPSILON * (std::abs(dv) + std::abs(dv_ramps)) / a_hi;
            if (!std::isfinite(t1) || !std::isfinite(t_tol) || t1 < -t_tol) {
                return false;
            }
            t1 = std::max(0.0, t1);
        }
        auto [p1, v1, a1] = integrate(t0, 0.0, vs, as, jM);
        auto [p2, v2, a2] = integrate(t1, p1, v1, a1, 0.0);
        auto [p3, v3, a3] = integrate(t2, p2, v2, a2, -jM);
        (void)v3;
        (void)a3;
        out = {1, t0, t1, t2, p3};
        return std::isfinite(p3) && std::isfinite(t0 + t1 + t2);
    };

    auto eval_ramp = [&](double vs, double as, double ve, double a_hi, double a_lo, double jM, RampSeg& out) -> bool {
        const double v_star = vs + 0.5 * as * (std::abs(as) / jM);
        if (ve >= v_star) {
            return eval_ramp_pos(vs, as, ve, a_hi, jM, out);
        }
        RampSeg neg;
        if (!eval_ramp_pos(-vs, -as, -ve, -a_lo, jM, neg)) {
            return false;
        }
        out = {-1, neg.t0, neg.t1, neg.t2, -neg.dp};
        return true;
    };

    auto eval_cruise = [&](double vc, double& f_val, RampSeg& segA, RampSeg& segC, double& t3_out) -> bool {
        if (!eval_ramp(v0, a0, vc, _aMax, _aMin, _jMax, segA)) {
            return false;
        }
        if (!eval_ramp(vf, -af, vc, -_aMin, -_aMax, _jMax, segC)) {
            return false;
        }
        const double T_A = segA.t0 + segA.t1 + segA.t2;
        const double T_C = segC.t0 + segC.t1 + segC.t2;
        const double t3 = tf - (T_A + T_C);
        if (!std::isfinite(t3) || t3 < 0.0) {
            return false;
        }
        t3_out = t3;
        f_val = segA.dp + vc * t3 + segC.dp - pd;
        return std::isfinite(f_val);
    };

    auto try_apply_cruise = [&](double vc) -> bool {
        RampSeg segA, segC;
        double f_val {0.0}, t3 {0.0};
        if (!eval_cruise(vc, f_val, segA, segC, t3)) {
            return false;
        }
        profile.t = {segA.t0, segA.t1, segA.t2, t3, segC.t2, segC.t1, segC.t0};
        const int sA = segA.s;
        const int sC = -segC.s;
        const double vM = (sA > 0) ? _vMax : _vMin;
        const double vm = (sA > 0) ? _vMin : _vMax;
        const double aM = (sA > 0) ? _aMax : _aMin;
        const double am = (sA > 0) ? _aMin : _aMax;
        const double jf = (sA > 0) ? _jMax : -_jMax;
        const bool is_uddu = (sC == -sA);
        if (t3 >= DBL_EPSILON) {
            return is_uddu
                ? profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::VEL>(tf, jf, vM, vm, aM, am)
                : profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::VEL>(tf, jf, vM, vm, aM, am);
        }
        return is_uddu
            ? profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vM, vm, aM, am)
            : profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::NONE>(tf, jf, vM, vm, aM, am);
    };

    const double v_avg = pd / tf;
    const double v_guess = std::clamp(v_avg, _vMin, _vMax);
    const double v_a_star_raw = v0 + 0.5 * a0 * (std::abs(a0) / _jMax);
    const double v_c_star_raw = vf - 0.5 * af * (std::abs(af) / _jMax);
    const double v_a_star = std::clamp(v_a_star_raw, _vMin, _vMax);
    const double v_c_star = std::clamp(v_c_star_raw, _vMin, _vMax);
    const double v_local = std::max({
        1.0,
        std::isfinite(v_guess) ? std::abs(v_guess) : 0.0,
        std::isfinite(v0) ? std::abs(v0) : 0.0,
        std::isfinite(vf) ? std::abs(vf) : 0.0,
        std::isfinite(v_a_star_raw) ? std::abs(v_a_star_raw) : 0.0,
        std::isfinite(v_c_star_raw) ? std::abs(v_c_star_raw) : 0.0
    });

    std::array<double, 32> pts {};
    size_t n_pts {0};
    auto push_pt = [&](double v) {
        if (std::isfinite(v) && n_pts < pts.size()) {
            pts[n_pts++] = std::clamp(v, _vMin, _vMax);
        }
    };
    push_pt(_vMin);
    push_pt(_vMax);
    push_pt(0.0);
    push_pt(v_guess);
    push_pt(v0);
    push_pt(vf);
    push_pt(v_a_star);
    push_pt(v_c_star);
    if (std::isfinite(_vMin) && std::isfinite(_vMax)) {
        const double v_span = _vMax - _vMin;
        if (std::isfinite(v_span)) {
            push_pt(_vMin + 0.25 * v_span);
            push_pt(_vMin + 0.50 * v_span);
            push_pt(_vMin + 0.75 * v_span);
        }
    }
    for (double s : {1e-9, 1e-6, 1e-3, 1e-1, 0.5, 1.0, 4.0, 16.0}) {
        push_pt(v_guess - s * v_local);
        push_pt(v_guess + s * v_local);
    }

    std::sort(pts.begin(), pts.begin() + static_cast<std::ptrdiff_t>(n_pts));
    size_t n_uniq {0};
    for (size_t i = 0; i < n_pts; ++i) {
        if (n_uniq == 0 || pts[i] != pts[n_uniq - 1]) {
            pts[n_uniq++] = pts[i];
        }
    }

    bool have_prev {false};
    double prev_v {0.0}, prev_f {0.0};
    for (size_t i = 0; i < n_uniq; ++i) {
        const double vi = pts[i];
        RampSeg segA, segC;
        double fi {0.0}, t3 {0.0};
        if (!eval_cruise(vi, fi, segA, segC, t3)) {
            have_prev = false;
            continue;
        }
        if (fi == 0.0) {
            if (try_apply_cruise(vi)) {
                return true;
            }
        }
        if (have_prev && ((prev_f < 0.0) != (fi < 0.0))) {
            double lo = prev_v, hi = vi, flo = prev_f;
            bool ok_bracket {true};
            for (int iter = 0; iter < 64; ++iter) {
                const double mid = lo + 0.5 * (hi - lo);
                if (mid == lo || mid == hi) {
                    break;
                }
                double fm {0.0}, t3m {0.0};
                RampSeg sA, sC;
                if (!eval_cruise(mid, fm, sA, sC, t3m)) {
                    ok_bracket = false;
                    break;
                }
                if (fm == 0.0) {
                    lo = hi = mid;
                    break;
                }
                if ((flo < 0.0) == (fm < 0.0)) {
                    lo = mid;
                    flo = fm;
                } else {
                    hi = mid;
                }
            }
            if (ok_bracket) {
                const double vc = lo + 0.5 * (hi - lo);
                if (try_apply_cruise(vc) || try_apply_cruise(lo) || try_apply_cruise(hi)) {
                    return true;
                }
            }
        }
        prev_v = vi;
        prev_f = fi;
        have_prev = true;
    }

    return false;
}

} // namespace ruckig
