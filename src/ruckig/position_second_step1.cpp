#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>

#include <ruckig/block.hpp>
#include <ruckig/position.hpp>


namespace ruckig {

namespace {

inline double clamp_tiny_neg(double val, double ref, double max_tol = std::numeric_limits<double>::infinity()) {
    const double tol = std::min(16.0 * DBL_EPSILON * std::abs(ref), max_tol);
    return (val < 0.0 && val >= -tol) ? 0.0 : val;
}

} // namespace

PositionSecondOrderStep1::PositionSecondOrderStep1(double p0, double v0, double pf, double vf, double vMax, double vMin, double aMax, double aMin): v0(v0), vf(vf), _vMax(vMax), _vMin(vMin), _aMax(aMax), _aMin(aMin) {
    pd = pf - p0;
}

void PositionSecondOrderStep1::time_acc0(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, bool) const {
    if (vMax == 0.0 || aMax == 0.0 || aMin == 0.0 || !std::isfinite(vMax) || !std::isfinite(aMax) || !std::isfinite(aMin)) {
        return;
    }

    constexpr double v_eps {1e-12};
    profile->t[0] = clamp_tiny_neg((-v0 + vMax)/aMax, std::max(std::abs(v0 / aMax), std::abs(vMax / aMax)), v_eps / std::abs(aMax));
    const double t1_ref = std::abs(pd / vMax) + std::abs(vMax / aMax) + std::abs(vMax / aMin);
    const double t1_raw = 0.5 * (v0 / aMax) * (v0 / vMax) - 0.5 * (vf / aMin) * (vf / vMax) + 0.5 * (vMax / aMin - vMax / aMax) + pd / vMax;
    if (!std::isfinite(t1_raw) || !std::isfinite(t1_ref)) {
        return;
    }
    profile->t[1] = clamp_tiny_neg(t1_raw, t1_ref);
    profile->t[2] = clamp_tiny_neg((vf - vMax)/aMin, std::max(std::abs(vf / aMin), std::abs(vMax / aMin)), v_eps / std::abs(aMin));
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (profile->check_for_second_order<ControlSigns::UDDU, ReachedLimits::ACC0>(aMax, aMin, vMax, vMin)) {
        add_profile(profile);
    }
}

void PositionSecondOrderStep1::time_none(ProfileIter& profile, double vMax, double vMin, double aMax, double aMin, bool return_after_found) const {
    if (aMax == 0.0 || aMin == 0.0 || aMax == aMin || !std::isfinite(aMax) || !std::isfinite(aMin)) {
        return;
    }
    const double s = std::max(std::abs(aMax), std::abs(aMin));
    const double da_s = aMax / s - aMin / s;
    if (da_s == 0.0 || !std::isfinite(da_s)) {
        return;
    }
    const double w_max = (aMax / s) / da_s;
    const double w_min = (aMin / s) / da_s;
    const double t_vf = w_max * vf * vf;
    const double t_v0 = w_min * v0 * v0;
    const double t_pd = 2.0 * w_max * aMin * pd;
    if (!std::isfinite(t_vf) || !std::isfinite(t_v0) || !std::isfinite(t_pd)) {
        return;
    }
    const double h1_sq = t_vf - t_v0 - t_pd;
    const double h1_ref = std::abs(t_vf) + std::abs(t_v0) + std::abs(t_pd);
    if (!std::isfinite(h1_sq) || !std::isfinite(h1_ref)) {
        return;
    }
    const double h1_tol = 16.0 * DBL_EPSILON * h1_ref;
    if (h1_sq >= -h1_tol) {
        const double h1 = std::sqrt(h1_sq > 0.0 ? h1_sq : 0.0);
        constexpr double v_eps {1e-12};
        const double t_ref0 = std::max(std::abs(v0 / aMax), std::abs(h1 / aMax));
        const double t_ref2 = std::max(std::abs(vf / aMin), std::abs(h1 / aMin));

        // Solution 1
        {
            profile->t[0] = clamp_tiny_neg(-(v0 + h1)/aMax, t_ref0, v_eps / std::abs(aMax));
            profile->t[1] = 0;
            profile->t[2] = clamp_tiny_neg((vf + h1)/aMin, t_ref2, v_eps / std::abs(aMin));
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(aMax, aMin, vMax, vMin)) {
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // Solution 2 (must run even when h1 == 0 to preserve 3-profile fold parity)
        {
            profile->t[0] = clamp_tiny_neg((-v0 + h1)/aMax, t_ref0, v_eps / std::abs(aMax));
            profile->t[1] = 0;
            profile->t[2] = clamp_tiny_neg((vf - h1)/aMin, t_ref2, v_eps / std::abs(aMin));
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(aMax, aMin, vMax, vMin)) {
                add_profile(profile);
            }
        }
    }
}

bool PositionSecondOrderStep1::time_all_single_step(Profile* profile, double vMax, double vMin, double, double) const {
    if (std::abs(vf - v0) > DBL_EPSILON) {
        return false;
    }

    profile->t[0] = 0;
    profile->t[1] = 0;
    profile->t[2] = 0;
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (std::abs(v0) > DBL_EPSILON) {
        profile->t[3] = pd / v0;
        if (profile->check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, 0.0, vMax, vMin)) {
            return true;
        }

    } else if (std::abs(pd) < DBL_EPSILON) {
        if (profile->check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, 0.0, vMax, vMin)) {
            return true;
        }
    }

    return false;
}


bool PositionSecondOrderStep1::get_profile(const Profile& input, Block& block) {
    // Zero-limits special case
    if ((_vMax == 0.0 && _vMin == 0.0) || (_aMax == 0.0 && _aMin == 0.0)) {
        auto& p = block.p_min;
        p.set_boundary(input);

        if (time_all_single_step(&p, _vMax, _vMin, _aMax, _aMin)) {
            block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
            block.a = std::nullopt;
            block.b = std::nullopt;
            if (std::abs(v0) > DBL_EPSILON) {
                block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
            }
            return true;
        }
        return false;
    }

    // Asymmetric zero acceleration limit: only one acceleration sign is permitted
    if (_aMax == 0.0 || _aMin == 0.0) {
        const double v_hi = std::max(_vMax, _vMin);
        const double v_lo = std::min(_vMax, _vMin);

        if (std::abs(vf - v0) <= DBL_EPSILON) {
            auto& p = block.p_min;
            p.set_boundary(input);
            if (time_all_single_step(&p, v_hi, v_lo, _aMax, _aMin)) {
                block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
                block.a = std::nullopt;
                block.b = std::nullopt;
                if (std::abs(v0) > DBL_EPSILON) {
                    block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
                }
                return true;
            }
            return false;
        }

        const double a_lim = (_aMax != 0.0) ? _aMax : _aMin;
        const double t_acc = (vf - v0) / a_lim;
        if (t_acc < 0.0) {
            return false;
        }
        const double dp_acc = 0.5 * (v0 + vf) * t_acc;
        const double dp_rem = pd - dp_acc;

        Profile p_a;
        p_a.set_boundary(input);
        bool ok_a {false};
        if (std::abs(vf) > DBL_EPSILON) {
            const double t_c = clamp_tiny_neg(dp_rem / vf, std::max(std::abs(pd / vf), std::abs(dp_acc / vf)));
            if (t_c >= 0.0) {
                p_a.t = {t_acc, t_c, 0.0, 0.0, 0.0, 0.0, 0.0};
                ok_a = p_a.check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(a_lim, 0.0, v_hi, v_lo);
            }
        } else {
            p_a.t = {t_acc, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            ok_a = p_a.check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(a_lim, 0.0, v_hi, v_lo);
        }

        Profile p_b;
        p_b.set_boundary(input);
        bool ok_b {false};
        if (std::abs(v0) > DBL_EPSILON) {
            const double t_c = clamp_tiny_neg(dp_rem / v0, std::max(std::abs(pd / v0), std::abs(dp_acc / v0)));
            if (t_c >= 0.0) {
                p_b.t = {0.0, 0.0, 0.0, t_c, 0.0, 0.0, t_acc};
                ok_b = p_b.check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(a_lim, 0.0, v_hi, v_lo);
            }
        } else {
            p_b.t = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, t_acc};
            ok_b = p_b.check_for_second_order<ControlSigns::UDDU, ReachedLimits::NONE>(a_lim, 0.0, v_hi, v_lo);
        }

        if (!ok_a && !ok_b) {
            return false;
        }

        const bool pick_a = ok_a && (!ok_b || p_a.t_sum.back() <= p_b.t_sum.back());
        const Profile& p_fast = pick_a ? p_a : p_b;
        block.set_min_profile(p_fast);

        // If v0 and vf have the same nonzero sign, velocity cannot pause at 0, so duration has a finite upper bound
        if ((v0 > 0.0 && vf > 0.0) || (v0 < 0.0 && vf < 0.0)) {
            if (ok_a && ok_b) {
                const Profile& p_slow = pick_a ? p_b : p_a;
                const double t_upper = p_slow.t_sum.back() + p_slow.brake.duration + p_slow.accel.duration;
                block.a = Block::Interval(t_upper, std::numeric_limits<double>::infinity());
            } else {
                const double v_slow = (std::abs(v0) <= std::abs(vf)) ? v0 : vf;
                const double t_c_slow = dp_rem / v_slow;
                if (std::isinf(t_c_slow) && t_c_slow > 0.0) {
                    // Upper bound exceeds double range; leave unbounded above
                } else if (std::isfinite(t_c_slow) && t_c_slow >= 0.0) {
                    const double t_upper = std::max(block.t_min, t_acc + t_c_slow + p_fast.brake.duration + p_fast.accel.duration);
                    if (std::isfinite(t_upper)) {
                        block.a = Block::Interval(t_upper, std::numeric_limits<double>::infinity());
                    }
                } else {
                    block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
                }
            }
        }
        return true;
    }

    const ProfileIter start = valid_profiles.begin();
    ProfileIter profile = start;
    profile->set_boundary(input);

    if (std::abs(vf) < DBL_EPSILON) {
        // There is no blocked interval when vf==0, so return after first found profile
        const double vMax = (pd >= 0) ? _vMax : _vMin;
        const double vMin = (pd >= 0) ? _vMin : _vMax;
        const double aMax = (pd >= 0) ? _aMax : _aMin;
        const double aMin = (pd >= 0) ? _aMin : _aMax;

        time_none(profile, vMax, vMin, aMax, aMin, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, vMax, vMin, aMax, aMin, true);
        if (profile > start) { goto return_block; }

        time_none(profile, vMin, vMax, aMin, aMax, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, vMin, vMax, aMin, aMax, true);

    } else {
        time_none(profile, _vMax, _vMin, _aMax, _aMin, false);
        time_none(profile, _vMin, _vMax, _aMin, _aMax, false);
        time_acc0(profile, _vMax, _vMin, _aMax, _aMin, false);
        time_acc0(profile, _vMin, _vMax, _aMin, _aMax, false);
    }

return_block:
    size_t valid_profile_counter = static_cast<size_t>(std::distance(start, profile));
    Block::deduplicate_even_profiles(valid_profiles, valid_profile_counter);

    // Asymmetric zero velocity limit: velocity cannot cross 0, so when pd lies strictly below
    // the stop-and-go displacement, the extremal profiles bound a finite feasible interval [t_min, t_max]
    // and (t_max, +inf) is blocked (rather than [t_min, t_max] being blocked).
    if ((_vMax == 0.0 || _vMin == 0.0) && _vMax != _vMin && (valid_profile_counter == 1 || valid_profile_counter == 2)) {
        const size_t idx_min = (valid_profile_counter == 2 && valid_profiles[1].t_sum.back() < valid_profiles[0].t_sum.back()) ? 1 : 0;
        const size_t idx_max = (valid_profile_counter == 2) ? (1 - idx_min) : 0;
        block.set_min_profile(valid_profiles[idx_min]);

        bool bounded_above {false};
        if (_vMin == 0.0 && _vMax > 0.0) {
            const double dp_stop_go = -0.5 * v0 * (v0 / _aMin) + 0.5 * vf * (vf / _aMax);
            bounded_above = (pd < dp_stop_go - 1e-12 * std::max(1.0, dp_stop_go));
        } else if (_vMax == 0.0 && _vMin < 0.0) {
            const double dp_stop_go = -0.5 * v0 * (v0 / _aMax) + 0.5 * vf * (vf / _aMin);
            bounded_above = (pd > dp_stop_go + 1e-12 * std::max(1.0, -dp_stop_go));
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
