#include <ruckig/block.hpp>
#include <ruckig/velocity.hpp>
#include <ruckig/profile.hpp>
#include <ruckig/roots.hpp>


namespace ruckig {

VelocityThirdOrderStep2::VelocityThirdOrderStep2(double tf, double v0, double a0, double vf, double af, double aMax, double aMin, double jMax): a0(a0), tf(tf), af(af), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    vd = vf - v0;
    ad = af - a0;
}

bool VelocityThirdOrderStep2::time_acc0(Profile& profile, double aMax, double aMin, double jMax) {
    // UD Solution 1/2
    if (jMax != 0.0 && std::isfinite(jMax)) {
        const double ad_over_j = ad / jMax;
        const double delta = -ad_over_j * ad_over_j + 2.0 * ((a0 + af) * tf - 2.0 * vd) / jMax;
        const double tf2 = tf * tf;
        if (std::isfinite(delta) && std::isfinite(tf2)) {
            const double disc_raw = delta + tf2;
            const double disc_ref = std::abs(delta) + tf2;
            const double disc = (disc_raw < 0.0 && disc_raw >= -16.0 * DBL_EPSILON * disc_ref) ? 0.0 : disc_raw;
            if (disc >= 0.0 && std::isfinite(disc)) {
                const double h1 = std::sqrt(disc);
                // Rationalize (tf ± ad/jMax - h1)/2 when the leading sum is positive to eliminate catastrophic cancellation at large tf
                const double s0 = tf + ad_over_j;
                const double s2 = tf - ad_over_j;
                const double d0 = s0 + h1;
                const double d2 = s2 + h1;
                const double ad_j_sq = ad_over_j * ad_over_j;
                profile.t[0] = (s0 > 0.0 && d0 != 0.0 && std::isfinite(d0))
                    ? ((ad_j_sq + 2.0 * (vd - a0 * tf) / jMax) / d0)
                    : (0.5 * ad_over_j + 0.5 * (tf - h1));
                profile.t[2] = (s2 > 0.0 && d2 != 0.0 && std::isfinite(d2))
                    ? ((ad_j_sq + 2.0 * (vd - af * tf) / jMax) / d2)
                    : (-0.5 * ad_over_j + 0.5 * (tf - h1));
                profile.t[1] = h1;
                profile.t[3] = 0;
                profile.t[4] = 0;
                profile.t[5] = 0;
                profile.t[6] = 0;

                if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin)) {
                    profile.pf = profile.p.back();
                    return true;
                }
            }
        }
    }

    // UU Solution
    if (std::isfinite(jMax) && jMax != 0.0) {
        const double h1 = (-ad + jMax * tf);
        if (h1 != 0.0 && std::isfinite(h1)) {
            profile.t[0] = -0.5 * (ad / jMax) * (ad / h1) + (vd - a0 * tf) / h1;
            profile.t[1] = -ad / jMax + tf;
            profile.t[2] = 0;
            profile.t[3] = 0;
            profile.t[4] = 0;
            profile.t[5] = 0;
            profile.t[6] = tf - (profile.t[0] + profile.t[1]);

            if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin)) {
                profile.pf = profile.p.back();
                return true;
            }
        }
    }

    // UU Solution - 2 step
    if (std::isfinite(jMax) && jMax != 0.0) {
        profile.t[0] = 0;
        profile.t[1] = -ad/jMax + tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = ad/jMax;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    return false;
}

bool VelocityThirdOrderStep2::time_none(Profile& profile, double aMax, double aMin, double jMax) {
    if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON && std::abs(vd) < DBL_EPSILON) {
        profile.t[0] = 0;
        profile.t[1] = tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, aMax, aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // UD Solution 1/2
    if (ad != 0.0) {
        const double h1 = 2*(af*tf - vd);
        if (h1 != 0.0) {
            profile.t[0] = h1/ad;
            profile.t[1] = tf - profile.t[0];
            profile.t[2] = 0;
            profile.t[3] = 0;
            profile.t[4] = 0;
            profile.t[5] = 0;
            profile.t[6] = 0;

            const double jf = ad*ad/h1;
            const double j_tol = std::isfinite(jMax) ? 1e-12 * std::max(1.0, std::abs(jMax)) : 0.0;

            if (std::abs(jf) <= std::abs(jMax) + j_tol && profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, aMax, aMin)) {
                profile.pf = profile.p.back();
                return true;
            }
        }
    } else if (tf > 0.0) {
        // Symmetric 2-step boundary when a0 == af (e.g. exact tf == t_min with t[1] == 0)
        const double tf2 = tf * tf;
        if (tf2 != 0.0) {
            const double jf = 4.0 * (vd - a0 * tf) / tf2;
            const double j_tol = std::isfinite(jMax) ? 1e-12 * std::max(1.0, std::abs(jMax)) : 0.0;
            profile.t[0] = tf / 2.0;
            profile.t[1] = 0;
            profile.t[2] = tf / 2.0;
            profile.t[3] = 0;
            profile.t[4] = 0;
            profile.t[5] = 0;
            profile.t[6] = 0;

            if (std::isfinite(jf) && std::abs(jf) <= std::abs(jMax) + j_tol && profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, aMax, aMin)) {
                profile.pf = profile.p.back();
                return true;
            }
        }
    }

    return false;
}

bool VelocityThirdOrderStep2::get_profile(Profile& profile) {
    if (tf <= 0.0 || !std::isfinite(tf)) {
        return false;
    }
    if (_jMax == 0.0) {
        profile.t = {0.0, tf, 0.0, 0.0, 0.0, 0.0, 0.0};
        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, 0.0, _aMax, _aMin)) {
            profile.pf = profile.p.back();
            return true;
        }
        return false;
    }
    // Test all cases to get ones that match
    // However we should guess which one is correct and try them first...
    if (vd > 0) {
        return check_all(profile, _aMax, _aMin, _jMax) || check_all(profile, _aMin, _aMax, -_jMax);
    }

    return check_all(profile, _aMin, _aMax, -_jMax) || check_all(profile, _aMax, _aMin, _jMax);
}

} // namespace ruckig
