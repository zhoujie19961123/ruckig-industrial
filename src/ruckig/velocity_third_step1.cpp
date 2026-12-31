#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>

#include <ruckig/block.hpp>
#include <ruckig/velocity.hpp>


namespace ruckig {

namespace {

inline double clamp_tiny_neg(double val, double ref, double jMax) {
    constexpr double a_eps {1e-12};
    const double tol = std::min(16.0 * DBL_EPSILON * std::abs(ref), a_eps / std::abs(jMax));
    return (val < 0.0 && val >= -tol) ? 0.0 : val;
}

} // namespace

VelocityThirdOrderStep1::VelocityThirdOrderStep1(double v0, double a0, double vf, double af, double aMax, double aMin, double jMax): a0(a0), af(af), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    vd = vf - v0;
}

void VelocityThirdOrderStep1::time_acc0(ProfileIter& profile, double aMax, double aMin, double jMax, bool) const {
    if (aMax == 0.0 || jMax == 0.0 || !std::isfinite(aMax) || !std::isfinite(jMax)) {
        return;
    }

    const double t_ref = std::abs(aMax / jMax);
    profile->t[0] = clamp_tiny_neg((-a0 + aMax)/jMax, t_ref, jMax);
    profile->t[1] = 0.5 * (a0 / aMax) * (a0 / jMax) + 0.5 * (af / aMax) * (af / jMax) - aMax / jMax + vd / aMax;
    profile->t[2] = clamp_tiny_neg((-af + aMax)/jMax, t_ref, jMax);
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, aMax, aMin)) {
        profile->pf = profile->p.back();
        add_profile(profile);
    }
}

void VelocityThirdOrderStep1::time_none(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const {
    if (jMax == 0.0 || !std::isfinite(jMax)) {
        return;
    }
    const double a_term = 0.5 * (a0 * a0 + af * af);
    const double jv_term = jMax * vd;
    if (!std::isfinite(a_term) || !std::isfinite(jv_term)) {
        return;
    }
    const double h1_sq = a_term + jv_term;
    const double h1_ref = a_term + std::abs(jv_term);
    if (!std::isfinite(h1_sq) || !std::isfinite(h1_ref)) {
        return;
    }
    const double h1_tol = 16.0 * DBL_EPSILON * h1_ref;
    if (h1_sq >= -h1_tol) {
        const double h1 = std::sqrt(h1_sq > 0.0 ? h1_sq : 0.0);
        const double t_ref = std::max({std::abs(a0 / jMax), std::abs(af / jMax), std::abs(h1 / jMax)});

        // Solution 1
        {
            profile->t[0] = clamp_tiny_neg(-(a0 + h1)/jMax, t_ref, jMax);
            profile->t[1] = 0;
            profile->t[2] = clamp_tiny_neg(-(af + h1)/jMax, t_ref, jMax);
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, aMax, aMin)) {
                profile->pf = profile->p.back();
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // Solution 2 (must run even when h1 == 0 to preserve 3-profile fold parity)
        {
            profile->t[0] = clamp_tiny_neg((-a0 + h1)/jMax, t_ref, jMax);
            profile->t[1] = 0;
            profile->t[2] = clamp_tiny_neg((-af + h1)/jMax, t_ref, jMax);
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, aMax, aMin)) {
                profile->pf = profile->p.back();
                add_profile(profile);
            }
        }
    }
}

bool VelocityThirdOrderStep1::time_all_single_step(Profile* profile, double aMax, double aMin, double) const {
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
        profile->t[3] = vd / a0;
        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, aMax, aMin)) {
            profile->pf = profile->p.back();
            return true;
        }

    } else if (std::abs(vd) < DBL_EPSILON) {
        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, aMax, aMin)) {
            profile->pf = profile->p.back();
            return true;
        }
    }

    return false;
}


bool VelocityThirdOrderStep1::get_profile(const Profile& input, Block& block) {
    // Zero-limits special case
    if (_jMax == 0.0) {
        auto& p = block.p_min;
        p.set_boundary(input);

        if (time_all_single_step(&p, _aMax, _aMin, _jMax)) {
            block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
            block.a = std::nullopt;
            block.b = std::nullopt;
            if (std::abs(a0) > DBL_EPSILON) {
                block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
            }
            return true;
        }
        return false;
    }

    const ProfileIter start = valid_profiles.begin();
    ProfileIter profile = start;
    profile->set_boundary(input);

    if (std::abs(af) < DBL_EPSILON) {
        // There is no blocked interval when af==0, so return after first found profile
        const double aMax = (vd >= 0) ? _aMax : _aMin;
        const double aMin = (vd >= 0) ? _aMin : _aMax;
        const double jMax = (vd >= 0) ? _jMax : -_jMax;

        time_none(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }

        time_none(profile, aMin, aMax, -jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, aMin, aMax, -jMax, true);

    } else {
        time_none(profile, _aMax, _aMin, _jMax, false);
        time_none(profile, _aMin, _aMax, -_jMax, false);
        time_acc0(profile, _aMax, _aMin, _jMax, false);
        time_acc0(profile, _aMin, _aMax, -_jMax, false);
    }

return_block:
    size_t valid_profile_counter = static_cast<size_t>(std::distance(start, profile));
    Block::deduplicate_even_profiles(valid_profiles, valid_profile_counter);

    // Asymmetric zero acceleration limit: acceleration cannot cross 0, so when |vd| lies strictly below
    // the minimum stop-and-go velocity change, the extremal profiles bound [t_min, t_max] and (t_max, +inf) is blocked.
    if ((_aMax == 0.0 || _aMin == 0.0) && _aMax != _aMin && (valid_profile_counter == 1 || valid_profile_counter == 2)) {
        const size_t idx_min = (valid_profile_counter == 2 && valid_profiles[1].t_sum.back() < valid_profiles[0].t_sum.back()) ? 1 : 0;
        const size_t idx_max = (valid_profile_counter == 2) ? (1 - idx_min) : 0;
        block.set_min_profile(valid_profiles[idx_min]);

        bool bounded_above {false};
        if (_aMin == 0.0 && _aMax > 0.0) {
            const double dv_stop_go = 0.5 * a0 * (a0 / _jMax) + 0.5 * af * (af / _jMax);
            bounded_above = (vd < dv_stop_go - 1e-12 * std::max(1.0, dv_stop_go));
        } else if (_aMax == 0.0 && _aMin < 0.0) {
            const double dv_stop_go = -(0.5 * a0 * (a0 / _jMax) + 0.5 * af * (af / _jMax));
            bounded_above = (vd > dv_stop_go + 1e-12 * std::max(1.0, -dv_stop_go));
        }
        if (bounded_above) {
            const double t_upper = valid_profiles[idx_max].t_sum.back() + valid_profiles[idx_max].brake.duration + valid_profiles[idx_max].accel.duration;
            block.a = Block::Interval(t_upper, std::numeric_limits<double>::infinity());
        }
        return true;
    }

    return Block::calculate_block(block, valid_profiles, valid_profile_counter);
}

} // namespace ruckig
