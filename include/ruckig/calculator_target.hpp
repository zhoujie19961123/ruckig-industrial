#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>

#include <ruckig/block.hpp>
#include <ruckig/brake.hpp>
#include <ruckig/error.hpp>
#include <ruckig/input_parameter.hpp>
#include <ruckig/profile.hpp>
#include <ruckig/position.hpp>
#include <ruckig/trajectory.hpp>
#include <ruckig/velocity.hpp>


#if defined(__GNUC__) || defined(__clang__)
#define RUCKIG_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define RUCKIG_NOINLINE __declspec(noinline)
#else
#define RUCKIG_NOINLINE
#endif

namespace ruckig {

//! Calculation class for a state-to-state trajectory.
template<size_t DOFs, template<class, size_t> class CustomVector = StandardVector>
class TargetCalculator {
private:
    template<class T> using Vector = CustomVector<T, DOFs>;
    template<class T> using StandardVectorIntervals = StandardSizeVector<T, DOFs, 3*DOFs+1>;

    constexpr static double eps {std::numeric_limits<double>::epsilon()};
    constexpr static bool return_error_at_maximal_duration {true};

    Vector<double> new_phase_control, pd; // For phase synchronization
    StandardVectorIntervals<double> possible_t_syncs;
    StandardVectorIntervals<size_t> idx;

    StandardVector<Block, DOFs> blocks;
    StandardVector<Profile, DOFs> work_profiles;
    StandardVector<double, DOFs> inp_min_velocity, inp_min_acceleration;
    StandardVector<double, DOFs> spatial_scale, time_scale;

    StandardVector<ControlInterface, DOFs> inp_per_dof_control_interface;
    StandardVector<Synchronization, DOFs> inp_per_dof_synchronization;

    struct DofStep1Key {
        double p0, v0, a0, pf, vf, af;
        double v_max, v_min, a_max, a_min, j_max;
        uint8_t ci;
        uint8_t enabled;
        uint8_t pad[6];
    };
    static_assert(sizeof(DofStep1Key) == 11 * sizeof(double) + 8 && std::is_trivially_copyable<DofStep1Key>::value, "DofStep1Key layout");

    StandardVector<DofStep1Key, DOFs> cached_s1_key;
    StandardVector<uint8_t, DOFs> cached_s1_valid;
    StandardVector<double, DOFs> cached_s1_spatial_scale;
    StandardVector<double, DOFs> cached_s1_time_scale;
    StandardVector<double, DOFs> cached_s2_t_profile;
    StandardVector<uint8_t, DOFs> cached_s2_valid;
    StandardVector<uint8_t, DOFs> s1_hit_this_call;

    struct DofLimits {
        double vMax;
        double vMin;
        double aMax;
        double aMin;
        double jMax;
    };

    inline DofLimits get_dof_limits(size_t dof, const InputParameter<DOFs, CustomVector>& inp) const {
        return DofLimits {
            inp.max_velocity[dof],
            inp_min_velocity[dof],
            inp.max_acceleration[dof],
            inp_min_acceleration[dof],
            inp.max_jerk[dof]
        };
    }

    inline void commit_trajectory(Trajectory<DOFs, CustomVector>& traj, double total_duration) const {
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            traj.profiles[0][dof] = work_profiles[dof];
            traj.independent_min_durations[dof] = blocks[dof].t_min;
        }
        traj.continue_calculation_counter = 0;
        traj.duration = total_duration;
        traj.cumulative_times[0] = total_duration;
    }

    //! Round a positive finite value to the nearest power of 2 (exact in IEEE-754 scaling)
    inline static double pow2_near(double x) {
        if (!std::isfinite(x) || x <= 0.0) {
            return 1.0;
        }
        int exp {0};
        const double mant = std::frexp(x, &exp);
        return std::ldexp(1.0, (mant >= 0.7071067811865475) ? exp : (exp - 1));
    }

    //! Round a non-negative duration up to a multiple of delta_time
    inline static double discretize_duration(double t, double delta_time) {
        if (std::isinf(t) || t <= 0.0) {
            return t;
        }
        const double k_real = t / delta_time;
        if (!std::isfinite(k_real) || k_real >= 1.0 / eps) {
            return t;
        }
        const double tol = std::min(1e-3 * delta_time, 4.0 * eps * std::max(1.0, t));
        const double k_near = std::round(k_real);
        if (k_near >= 1.0) {
            const double t_near = k_near * delta_time;
            if (std::abs(t - t_near) <= tol) {
                return t_near;
            }
        }
        const double k_up = std::max(1.0, std::ceil(k_real));
        const double t_up = k_up * delta_time;
        return (t_up + tol < t) ? ((k_up + 1.0) * delta_time) : t_up;
    }

    //! Check whether a candidate time is blocked by block b, tolerating exact extremal boundary snaps under Discrete mode
    inline static bool is_blocked_for_sync(const Block& b, double t, bool discrete) {
        if (!b.is_blocked(t)) {
            return false;
        }
        if (discrete) {
            const double t_tol = 4.0 * eps * std::max(1.0, t);
            if (std::abs(t - b.t_min) <= t_tol) {
                return false;
            }
            if (b.a && std::isfinite(b.a->right) && std::abs(t - b.a->right) <= t_tol) {
                return false;
            }
            if (b.b && std::isfinite(b.b->right) && std::abs(t - b.b->right) <= t_tol) {
                return false;
            }
        }
        return true;
    }

    //! Check whether a DoF has any zero kinematic limit relevant to its control interface
    inline bool is_dof_zero_limited(size_t dof, const InputParameter<DOFs, CustomVector>& inp) const {
        if (inp.max_acceleration[dof] == 0.0 || inp_min_acceleration[dof] == 0.0 || inp.max_jerk[dof] == 0.0) {
            return true;
        }
        if (inp_per_dof_control_interface[dof] == ControlInterface::Position) {
            return inp.max_velocity[dof] == 0.0 || inp_min_velocity[dof] == 0.0;
        }
        return false;
    }

    //! Check whether a DoF is strictly zero-limited (single-step only, no scaling fallback)
    inline bool is_dof_strictly_zero_limited(size_t dof, const InputParameter<DOFs, CustomVector>& inp) const {
        if (inp.max_jerk[dof] == 0.0) {
            return true;
        }
        if (inp_per_dof_control_interface[dof] == ControlInterface::Position) {
            const bool v_both_zero = (inp.max_velocity[dof] == 0.0 && inp_min_velocity[dof] == 0.0);
            if (!std::isinf(inp.max_jerk[dof])) {
                return inp.max_acceleration[dof] == 0.0 || inp_min_acceleration[dof] == 0.0 || v_both_zero;
            } else if (!std::isinf(inp.max_acceleration[dof])) {
                return v_both_zero || (inp.max_acceleration[dof] == 0.0 && inp_min_acceleration[dof] == 0.0);
            } else {
                return v_both_zero;
            }
        }
        return inp.max_acceleration[dof] == 0.0 && inp_min_acceleration[dof] == 0.0;
    }

    //! Compute power-of-2 spatial and time scales for a DoF under large/tiny units or extreme characteristic times
    void compute_scales(size_t dof, const InputParameter<DOFs, CustomVector>& inp, double& S_out, double& tau_out) const {
        S_out = 1.0;
        tau_out = 1.0;

        const double a_lim = std::max(std::abs(inp.max_acceleration[dof]), std::abs(inp_min_acceleration[dof]));
        const double j_lim = std::abs(inp.max_jerk[dof]);
        const bool a_pos = std::isfinite(a_lim) && a_lim > 0.0;
        const bool j_pos = std::isfinite(j_lim) && j_lim > 0.0;

        if (inp_per_dof_control_interface[dof] == ControlInterface::Position) {
            const double v_lim = std::max(std::abs(inp.max_velocity[dof]), std::abs(inp_min_velocity[dof]));
            const bool v_pos = std::isfinite(v_lim) && v_lim > 0.0;
            const double dist = std::abs(inp.target_position[dof] - inp.current_position[dof]);
            const double v0_abs = std::abs(inp.current_velocity[dof]);
            const double vf_abs = std::abs(inp.target_velocity[dof]);
            const double a0_abs = std::abs(inp.current_acceleration[dof]);
            const double af_abs = std::abs(inp.target_acceleration[dof]);

            // Extreme characteristic time scale (e.g. very high aMax/jMax relative to vMax): normalize tau upfront to avoid losing blocking intervals
            if (v_pos && a_pos) {
                const double tau_va = v_lim / a_lim;
                if (j_pos) {
                    const double tau_aj = a_lim / j_lim;
                    if ((tau_va < 1e-3 && tau_aj < 1e-2) || (tau_va > 1e3 && tau_aj > 1e2)) {
                        tau_out = pow2_near(std::sqrt(tau_va * tau_aj));
                    }
                } else if (tau_va < 1e-3 || tau_va > 1e3) {
                    tau_out = pow2_near(tau_va);
                }
            }

            if (tau_out != 1.0) {
                const double state_at_tau = std::max({
                    dist,
                    v0_abs * tau_out,
                    vf_abs * tau_out,
                    a0_abs * tau_out * tau_out,
                    af_abs * tau_out * tau_out
                });
                const double lim_at_tau = v_pos ? (v_lim * tau_out) : (a_pos ? (a_lim * tau_out * tau_out) : 1.0);
                if (state_at_tau > 0.0) {
                    S_out = pow2_near(std::min(lim_at_tau, state_at_tau));
                } else if (lim_at_tau > 0.0) {
                    S_out = pow2_near(lim_at_tau);
                }
                return;
            }

            double ref_lim {1.0};
            if (v_pos) {
                ref_lim = v_lim;
            } else if (a_pos) {
                ref_lim = a_lim;
            } else if (j_pos) {
                ref_lim = j_lim;
            }
            const double ref_state = std::max({dist, v0_abs, vf_abs, a0_abs, af_abs});

            if (ref_lim > 16.0 && ref_state > 16.0) {
                S_out = pow2_near(std::min(ref_lim, ref_state));
            } else if (ref_lim < 1e-2 && ref_state > 0.0 && ref_state < 1e-2) {
                S_out = pow2_near(std::max(ref_lim, ref_state));
            } else if (ref_state > 0.0 && (ref_state < 1e-6 || (ref_lim > 16.0 && ref_state < 1e-4))) {
                const double p_abs = std::max(std::abs(inp.current_position[dof]), std::abs(inp.target_position[dof]));
                const double v_noise = 16.0 * eps * (v_pos ? v_lim : 0.0);
                const double a_noise = 16.0 * eps * (a_pos ? a_lim : 0.0);
                if (dist > 16.0 * eps * p_abs || v0_abs > v_noise || vf_abs > v_noise || a0_abs > a_noise || af_abs > a_noise) {
                    if (!is_dof_strictly_zero_limited(dof, inp)) {
                        const double t_d = std::max({
                            v_pos ? (dist / v_lim) : 0.0,
                            a_pos ? std::sqrt(dist / a_lim) : 0.0,
                            j_pos ? std::cbrt(dist / j_lim) : 0.0
                        });
                        const double v_end = std::max(v0_abs, vf_abs);
                        const double t_v = std::max({
                            a_pos ? (v_end / a_lim) : 0.0,
                            j_pos ? std::sqrt(v_end / j_lim) : 0.0
                        });
                        const double t_a = j_pos ? (std::max(a0_abs, af_abs) / j_lim) : 0.0;
                        const double tau_est = std::max({t_d, t_v, t_a});
                        if (tau_est > 0.0 && (tau_est < 0.125 || tau_est > 8.0)) {
                            tau_out = pow2_near(tau_est);
                        }
                        const double state_at_tau = std::max({
                            dist,
                            v0_abs * tau_out,
                            vf_abs * tau_out,
                            a0_abs * tau_out * tau_out,
                            af_abs * tau_out * tau_out
                        });
                        if (state_at_tau > 0.0) {
                            S_out = pow2_near(state_at_tau);
                        }
                    } else {
                        S_out = pow2_near(ref_state);
                    }
                }
            }
        } else {
            const double vd = std::abs(inp.target_velocity[dof] - inp.current_velocity[dof]);
            const double v0_abs = std::abs(inp.current_velocity[dof]);
            const double vf_abs = std::abs(inp.target_velocity[dof]);
            const double a0_abs = std::abs(inp.current_acceleration[dof]);
            const double af_abs = std::abs(inp.target_acceleration[dof]);

            if (a_pos && j_pos) {
                const double tau_aj = a_lim / j_lim;
                if (tau_aj < 1e-3 || tau_aj > 1e3) {
                    tau_out = pow2_near(tau_aj);
                    const double vel_at_tau = std::max({vd, v0_abs, vf_abs, a0_abs * tau_out, af_abs * tau_out, a_lim * tau_out});
                    S_out = (vel_at_tau > 0.0) ? pow2_near(vel_at_tau * tau_out) : 1.0;
                    return;
                }
            }

            double ref_lim {1.0};
            if (a_pos) {
                ref_lim = a_lim;
            } else if (j_pos) {
                ref_lim = j_lim;
            }
            const double ref_state = std::max({vd, a0_abs, af_abs});

            if (ref_lim > 16.0 && ref_state > 16.0) {
                S_out = pow2_near(std::min(ref_lim, ref_state));
            } else if (ref_lim < 1e-2 && ref_state > 0.0 && ref_state < 1e-2) {
                S_out = pow2_near(std::max(ref_lim, ref_state));
            } else if (ref_state > 0.0 && (ref_state < 1e-6 || (ref_lim > 16.0 && ref_state < 1e-4))) {
                const double v_abs = std::max(v0_abs, vf_abs);
                const double a_noise = 16.0 * eps * (a_pos ? a_lim : 0.0);
                if (vd > 16.0 * eps * v_abs || a0_abs > a_noise || af_abs > a_noise) {
                    if (!is_dof_strictly_zero_limited(dof, inp)) {
                        const double t_v = std::max({
                            a_pos ? (vd / a_lim) : 0.0,
                            j_pos ? std::sqrt(vd / j_lim) : 0.0
                        });
                        const double t_a = j_pos ? (std::max(a0_abs, af_abs) / j_lim) : 0.0;
                        const double tau_est = std::max(t_v, t_a);
                        if (tau_est > 0.0 && (tau_est < 0.125 || tau_est > 8.0)) {
                            tau_out = pow2_near(tau_est);
                        }
                        const double vel_at_tau = std::max({vd, a0_abs * tau_out, af_abs * tau_out});
                        if (vel_at_tau > 0.0) {
                            S_out = pow2_near(vel_at_tau * tau_out);
                        }
                    } else {
                        S_out = pow2_near(ref_state);
                    }
                }
            }
        }
    }

    //! Check whether a zero-duration trajectory is physically consistent with the boundary conditions
    inline bool is_zero_duration_valid(size_t dof, const DofLimits& lim, const Profile& p_base) const {
        const double aMax = lim.aMax;
        const double aMin = lim.aMin;
        const double a_lim_mag = std::max(std::isfinite(aMax) ? std::abs(aMax) : 0.0, std::isfinite(aMin) ? std::abs(aMin) : 0.0);
        if (inp_per_dof_control_interface[dof] == ControlInterface::Position) {
            const double p_coord_tol = 16.0 * eps * std::max(std::abs(p_base.p[0]), std::abs(p_base.pf));
            if (std::abs(p_base.pf - p_base.p[0]) > p_coord_tol) {
                return false;
            }
            if (!std::isinf(aMax)) {
                const double vMax = lim.vMax;
                const double vMin = lim.vMin;
                const double v_lim_mag = std::max(std::isfinite(vMax) ? std::abs(vMax) : 0.0, std::isfinite(vMin) ? std::abs(vMin) : 0.0);
                const double v_coord_tol = 16.0 * eps * std::max({std::abs(p_base.v[0]), std::abs(p_base.vf), v_lim_mag});
                if (std::abs(p_base.vf - p_base.v[0]) > v_coord_tol) {
                    return false;
                }
            }
            if (!std::isinf(lim.jMax)) {
                const double a_coord_tol = 16.0 * eps * std::max({std::abs(p_base.a[0]), std::abs(p_base.af), a_lim_mag});
                if (std::abs(p_base.af - p_base.a[0]) > a_coord_tol) {
                    return false;
                }
            }
        } else {
            const double v_coord_tol = 16.0 * eps * std::max(std::abs(p_base.v[0]), std::abs(p_base.vf));
            if (std::abs(p_base.vf - p_base.v[0]) > v_coord_tol) {
                return false;
            }
            if (!std::isinf(lim.jMax)) {
                const double a_coord_tol = 16.0 * eps * std::max({std::abs(p_base.a[0]), std::abs(p_base.af), a_lim_mag});
                if (std::abs(p_base.af - p_base.a[0]) > a_coord_tol) {
                    return false;
                }
            }
        }
        return true;
    }

    inline bool is_zero_duration_valid(size_t dof, const InputParameter<DOFs, CustomVector>& inp, const Profile& p_base) const {
        return is_zero_duration_valid(dof, get_dof_limits(dof, inp), p_base);
    }

    //! Clamp spatial scale S so a non-zero motion scale is never crushed below solver precision (1e-8)
    inline static double safe_spatial_scale(double S_cand, double state_scale) {
        double S = pow2_near(S_cand);
        if (state_scale > 0.0) {
            const double max_S = pow2_near(1e4 * state_scale);
            if (S > max_S) {
                S = max_S;
            }
        }
        return (std::isfinite(S) && S > 0.0) ? S : 1.0;
    }

    //! Exponent-safe S^{s_exp} * tau^{t_exp} scaling helper (exact ldexp path when S, tau are powers of 2)
    struct ScaleFactors {
        double mS, mT;
        int eS, eT;
        bool pow2;

        ScaleFactors(double S, double tau) {
            mS = std::frexp(S, &eS);
            mT = std::frexp(tau, &eT);
            pow2 = (mS == 0.5 && mT == 0.5);
            if (pow2) {
                --eS;
                --eT;
            }
        }

        double apply(double val, int s_exp, int t_exp) const {
            if (val == 0.0) {
                return 0.0;
            }
            const int exp_sum = s_exp * eS + t_exp * eT;
            if (pow2) {
                return std::ldexp(val, exp_sum);
            }
            const double ms = (s_exp == 0) ? 1.0 : ((s_exp > 0) ? mS : (1.0 / mS));
            double mt {1.0};
            if (t_exp > 0) {
                for (int i = 0; i < t_exp; ++i) mt *= mT;
            } else if (t_exp < 0) {
                const double inv_mt = 1.0 / mT;
                for (int i = 0; i < -t_exp; ++i) mt *= inv_mt;
            }
            return std::ldexp(val * ms * mt, exp_sum);
        }
    };

    //! Scale a kinematic limit using exponent-safe scaling; caps finite overflow to a safe finite ceiling
    //! so extreme subnormal/micro displacements never turn finite limits into +/-inf (avoiding spurious order drop).
    inline static bool scale_limit_safe(double val, const ScaleFactors& sf, int s_exp, int t_exp, double& out) {
        if (std::isinf(val) || val == 0.0) {
            out = val;
            return true;
        }
        constexpr double kMaxScaledLimit {1e30};
        const double scaled = sf.apply(val, s_exp, t_exp);
        if (!std::isfinite(scaled) || std::abs(scaled) > kMaxScaledLimit) {
            out = (val > 0.0) ? kMaxScaledLimit : -kMaxScaledLimit;
            return true;
        }
        out = scaled;
        return (val > 0.0) ? (out > 0.0) : (out < 0.0);
    }

    //! Unscale a normalized profile back to original coordinates, re-integrate, and verify accuracy & limits
    RUCKIG_NOINLINE bool unscale_and_verify_profile(
        const Profile& p_sc,
        const Profile& p_base,
        Profile& p_out,
        size_t dof,
        const DofLimits& lim,
        double S,
        double tau,
        std::optional<double> expected_tf
    ) const {
        const ScaleFactors sf(S, tau);

        p_out.set_boundary(p_base);
        p_out.control_signs = p_sc.control_signs;
        p_out.limits = p_sc.limits;
        p_out.direction = p_sc.direction;

        double t_sum {0.0};
        for (size_t i = 0; i < 7; ++i) {
            const double ti = p_sc.t[i] * tau;
            if (!std::isfinite(ti) || ti < 0.0) {
                return false;
            }
            p_out.t[i] = ti;
            t_sum += ti;
            p_out.t_sum[i] = t_sum;
        }
        if (expected_tf && std::abs(t_sum - *expected_tf) > 1e-9 * std::max(1.0, *expected_tf)) {
            return false;
        }

        const double aMax = lim.aMax;
        const double aMin = lim.aMin;
        const double jMax = lim.jMax;

        const double a_lim_mag = std::max(std::isfinite(aMax) ? std::abs(aMax) : 0.0, std::isfinite(aMin) ? std::abs(aMin) : 0.0);
        const double a_ref_lim = std::max({a_lim_mag, std::abs(p_base.a[0]), std::abs(p_base.af)});
        const double j_ref_lim = std::isfinite(jMax) ? std::abs(jMax) : 0.0;

        const double a_tol_lim = 1e-9 * a_ref_lim;
        const double j_tol_lim = 1e-9 * j_ref_lim;

        switch (inp_per_dof_control_interface[dof]) {
            case ControlInterface::Position: {
                const double vMax = lim.vMax;
                const double vMin = lim.vMin;
                const double pd_orig = p_base.pf - p_base.p[0];
                const double v_lim_mag = std::max(std::isfinite(vMax) ? std::abs(vMax) : 0.0, std::isfinite(vMin) ? std::abs(vMin) : 0.0);
                const double v_ref_lim = std::max({v_lim_mag, std::abs(p_base.v[0]), std::abs(p_base.vf)});
                const double v_tol_lim = 1e-9 * v_ref_lim;

                if (t_sum == 0.0 && !is_zero_duration_valid(dof, lim, p_base)) {
                    return false;
                }
                const double p_coord_floor = 16.0 * eps * std::max(std::abs(p_base.p[0]), std::abs(p_base.pf));
                const double p_zero_motion_floor = (t_sum > 0.0 && std::abs(pd_orig) <= p_coord_floor) ? (1e-12 * v_lim_mag * t_sum) : 0.0;

                if (!std::isinf(jMax)) {
                    for (size_t i = 0; i < 7; ++i) {
                        const double ji = sf.apply(p_sc.j[i], 1, -3);
                        if (!std::isfinite(ji) || std::abs(ji) > jMax + j_tol_lim) {
                            return false;
                        }
                        p_out.j[i] = ji;
                    }
                    const bool zero_a3 = (
                        p_sc.limits == Profile::ReachedLimits::ACC0_ACC1_VEL
                        || p_sc.limits == Profile::ReachedLimits::ACC0_ACC1
                        || p_sc.limits == Profile::ReachedLimits::ACC0_VEL
                        || p_sc.limits == Profile::ReachedLimits::ACC1_VEL
                        || p_sc.limits == Profile::ReachedLimits::VEL
                    );
                    const double v_init_max = (p_base.a[0] > 0.0 && jMax > 0.0) ? (p_base.v[0] + 0.5 * p_base.a[0] * (p_base.a[0] / jMax)) : p_base.v[0];
                    const double v_init_min = (p_base.a[0] < 0.0 && jMax > 0.0) ? (p_base.v[0] - 0.5 * p_base.a[0] * (p_base.a[0] / jMax)) : p_base.v[0];
                    const double v_upp_01 = std::max(vMax, v_init_max) + v_tol_lim;
                    const double v_low_01 = std::min(vMin, v_init_min) - v_tol_lim;

                    double dp {0.0};
                    double dp_path_len {0.0};
                    double max_abs_v {std::max(std::abs(p_base.v[0]), std::abs(p_base.vf))};
                    double max_abs_a {std::max(std::abs(p_base.a[0]), std::abs(p_base.af))};
                    for (size_t i = 0; i < 7; ++i) {
                        p_out.a[i + 1] = p_out.a[i] + p_out.t[i] * p_out.j[i];
                        p_out.v[i + 1] = p_out.v[i] + p_out.t[i] * (p_out.a[i] + p_out.t[i] * p_out.j[i] / 2.0);
                        const double seg_dp = p_out.t[i] * (p_out.v[i] + p_out.t[i] * (p_out.a[i] / 2.0 + p_out.t[i] * p_out.j[i] / 6.0));
                        dp += seg_dp;
                        dp_path_len += std::max(std::abs(seg_dp), 0.5 * p_out.t[i] * (std::abs(p_out.v[i]) + std::abs(p_out.v[i + 1])));
                        max_abs_v = std::max(max_abs_v, std::abs(p_out.v[i + 1]));
                        max_abs_a = std::max(max_abs_a, std::abs(p_out.a[i + 1]));
                        p_out.p[i + 1] = p_base.p[0] + dp;
                        if (i == 2 && zero_a3 && std::abs(p_out.a[3]) <= 1e-6 * a_ref_lim) {
                            p_out.a[3] = 0.0;
                        }
                        if (p_out.a[i + 1] * p_out.a[i] < 0.0 && p_out.j[i] != 0.0) {
                            const double v_a_zero = p_out.v[i] + 0.5 * p_out.a[i] * (-p_out.a[i] / p_out.j[i]);
                            if (i > 1) {
                                if (v_a_zero > vMax + v_tol_lim || v_a_zero < vMin - v_tol_lim) {
                                    return false;
                                }
                            } else {
                                if (v_a_zero > v_upp_01 || v_a_zero < v_low_01) {
                                    return false;
                                }
                            }
                        }
                    }
                    if (p_out.a[1] < aMin - a_tol_lim || p_out.a[3] < aMin - a_tol_lim || p_out.a[5] < aMin - a_tol_lim
                        || p_out.a[1] > aMax + a_tol_lim || p_out.a[3] > aMax + a_tol_lim || p_out.a[5] > aMax + a_tol_lim
                        || p_out.v[1] < v_low_01 || p_out.v[2] < v_low_01
                        || p_out.v[1] > v_upp_01 || p_out.v[2] > v_upp_01
                        || p_out.v[3] < vMin - v_tol_lim || p_out.v[4] < vMin - v_tol_lim || p_out.v[5] < vMin - v_tol_lim || p_out.v[6] < vMin - v_tol_lim
                        || p_out.v[3] > vMax + v_tol_lim || p_out.v[4] > vMax + v_tol_lim || p_out.v[5] > vMax + v_tol_lim || p_out.v[6] > vMax + v_tol_lim) {
                        return false;
                    }
                    const double p_tol_end = std::max({1e-6 * std::max(std::abs(pd_orig), dp_path_len), p_coord_floor, p_zero_motion_floor});
                    const double v_tol_end = (t_sum > 0.0) ? std::max(1e-6 * max_abs_v, 1e-12 * v_lim_mag) : (1e-6 * max_abs_v);
                    const double a_tol_end = (t_sum > 0.0) ? std::max(1e-6 * max_abs_a, 1e-12 * a_lim_mag) : (1e-6 * max_abs_a);
                    return std::abs(dp - pd_orig) <= p_tol_end
                        && std::abs(p_out.v.back() - p_base.vf) <= v_tol_end
                        && std::abs(p_out.a.back() - p_base.af) <= a_tol_end;
                } else if (!std::isinf(aMax)) {
                    p_out.j = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                    for (size_t i = 0; i < 7; ++i) {
                        const double ai = sf.apply(p_sc.a[i], 1, -2);
                        if (!std::isfinite(ai) || ai > aMax + a_tol_lim || ai < aMin - a_tol_lim) {
                            return false;
                        }
                        p_out.a[i] = ai;
                    }
                    p_out.a[7] = p_base.af;
                    double dp {0.0};
                    double dp_path_len {0.0};
                    double max_abs_v {std::max(std::abs(p_base.v[0]), std::abs(p_base.vf))};
                    for (size_t i = 0; i < 7; ++i) {
                        p_out.v[i + 1] = p_out.v[i] + p_out.t[i] * p_out.a[i];
                        const double seg_dp = p_out.t[i] * (p_out.v[i] + p_out.t[i] * p_out.a[i] / 2.0);
                        dp += seg_dp;
                        dp_path_len += std::max(std::abs(seg_dp), 0.5 * p_out.t[i] * (std::abs(p_out.v[i]) + std::abs(p_out.v[i + 1])));
                        max_abs_v = std::max(max_abs_v, std::abs(p_out.v[i + 1]));
                        p_out.p[i + 1] = p_base.p[0] + dp;
                    }
                    if (p_out.v[2] < vMin - v_tol_lim || p_out.v[3] < vMin - v_tol_lim || p_out.v[4] < vMin - v_tol_lim || p_out.v[5] < vMin - v_tol_lim || p_out.v[6] < vMin - v_tol_lim
                        || p_out.v[2] > vMax + v_tol_lim || p_out.v[3] > vMax + v_tol_lim || p_out.v[4] > vMax + v_tol_lim || p_out.v[5] > vMax + v_tol_lim || p_out.v[6] > vMax + v_tol_lim) {
                        return false;
                    }
                    const double p_tol_end = std::max({1e-6 * std::max(std::abs(pd_orig), dp_path_len), p_coord_floor, p_zero_motion_floor});
                    const double v_tol_end = (t_sum > 0.0) ? std::max(1e-6 * max_abs_v, 1e-12 * v_lim_mag) : (1e-6 * max_abs_v);
                    return std::abs(dp - pd_orig) <= p_tol_end
                        && std::abs(p_out.v.back() - p_base.vf) <= v_tol_end;
                } else {
                    p_out.j = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                    p_out.a = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, p_base.af};
                    for (size_t i = 0; i < 7; ++i) {
                        const double vi = sf.apply(p_sc.v[i], 1, -1);
                        if (!std::isfinite(vi) || vi > vMax + v_tol_lim || vi < vMin - v_tol_lim) {
                            return false;
                        }
                        p_out.v[i] = vi;
                    }
                    p_out.v[7] = p_base.vf;
                    double dp {0.0};
                    double dp_path_len {0.0};
                    for (size_t i = 0; i < 7; ++i) {
                        const double seg_dp = p_out.t[i] * p_out.v[i];
                        dp += seg_dp;
                        dp_path_len += std::abs(seg_dp);
                        p_out.p[i + 1] = p_base.p[0] + dp;
                    }
                    const double p_tol_end = std::max({1e-6 * std::max(std::abs(pd_orig), dp_path_len), p_coord_floor, p_zero_motion_floor});
                    return std::abs(dp - pd_orig) <= p_tol_end;
                }
            }
            case ControlInterface::Velocity: {
                if (t_sum == 0.0 && !is_zero_duration_valid(dof, lim, p_base)) {
                    return false;
                }
                const double vd_orig = std::abs(p_base.vf - p_base.v[0]);
                const double v_coord_floor = 16.0 * eps * std::max(std::abs(p_base.v[0]), std::abs(p_base.vf));
                const double v_zero_motion_floor = (t_sum > 0.0 && vd_orig <= v_coord_floor) ? (1e-12 * a_lim_mag * t_sum) : 0.0;
                if (!std::isinf(jMax)) {
                    for (size_t i = 0; i < 7; ++i) {
                        const double ji = sf.apply(p_sc.j[i], 1, -3);
                        if (!std::isfinite(ji) || std::abs(ji) > jMax + j_tol_lim) {
                            return false;
                        }
                        p_out.j[i] = ji;
                    }
                    double dp {0.0};
                    double dv_path_len {0.0};
                    double max_abs_v {std::max(std::abs(p_base.v[0]), std::abs(p_base.vf))};
                    double max_abs_a {std::max(std::abs(p_base.a[0]), std::abs(p_base.af))};
                    for (size_t i = 0; i < 7; ++i) {
                        p_out.a[i + 1] = p_out.a[i] + p_out.t[i] * p_out.j[i];
                        const double seg_dv = p_out.t[i] * (p_out.a[i] + p_out.t[i] * p_out.j[i] / 2.0);
                        p_out.v[i + 1] = p_out.v[i] + seg_dv;
                        dv_path_len += std::max(std::abs(seg_dv), 0.5 * p_out.t[i] * (std::abs(p_out.a[i]) + std::abs(p_out.a[i + 1])));
                        dp += p_out.t[i] * (p_out.v[i] + p_out.t[i] * (p_out.a[i] / 2.0 + p_out.t[i] * p_out.j[i] / 6.0));
                        max_abs_v = std::max(max_abs_v, std::abs(p_out.v[i + 1]));
                        max_abs_a = std::max(max_abs_a, std::abs(p_out.a[i + 1]));
                        p_out.p[i + 1] = p_base.p[0] + dp;
                    }
                    p_out.pf = p_out.p.back();
                    if (p_out.a[1] < aMin - a_tol_lim || p_out.a[3] < aMin - a_tol_lim || p_out.a[5] < aMin - a_tol_lim
                        || p_out.a[1] > aMax + a_tol_lim || p_out.a[3] > aMax + a_tol_lim || p_out.a[5] > aMax + a_tol_lim) {
                        return false;
                    }
                    const double v_tol_end = std::max({1e-6 * std::max({vd_orig, dv_path_len, max_abs_v}), v_coord_floor, v_zero_motion_floor});
                    const double a_tol_end = (t_sum > 0.0) ? std::max(1e-6 * max_abs_a, 1e-12 * a_lim_mag) : (1e-6 * max_abs_a);
                    return std::abs(p_out.v.back() - p_base.vf) <= v_tol_end
                        && std::abs(p_out.a.back() - p_base.af) <= a_tol_end;
                } else {
                    p_out.j = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                    for (size_t i = 0; i < 7; ++i) {
                        const double ai = sf.apply(p_sc.a[i], 1, -2);
                        if (!std::isfinite(ai) || ai > aMax + a_tol_lim || ai < aMin - a_tol_lim) {
                            return false;
                        }
                        p_out.a[i] = ai;
                    }
                    p_out.a[7] = p_base.af;
                    double dp {0.0};
                    double dv_path_len {0.0};
                    double max_abs_v {std::max(std::abs(p_base.v[0]), std::abs(p_base.vf))};
                    for (size_t i = 0; i < 7; ++i) {
                        const double seg_dv = p_out.t[i] * p_out.a[i];
                        p_out.v[i + 1] = p_out.v[i] + seg_dv;
                        dv_path_len += std::abs(seg_dv);
                        dp += p_out.t[i] * (p_out.v[i] + p_out.t[i] * p_out.a[i] / 2.0);
                        max_abs_v = std::max(max_abs_v, std::abs(p_out.v[i + 1]));
                        p_out.p[i + 1] = p_base.p[0] + dp;
                    }
                    p_out.pf = p_out.p.back();
                    const double v_tol_end = std::max({1e-6 * std::max({vd_orig, dv_path_len, max_abs_v}), v_coord_floor, v_zero_motion_floor});
                    return std::abs(p_out.v.back() - p_base.vf) <= v_tol_end;
                }
            }
        }
        return false;
    }

    //! Invoke raw Step 1 solver in isolated stack frame (keeps Step1 object off caller's stack)
    RUCKIG_NOINLINE static bool run_step1_raw(
        ControlInterface ci,
        const Profile& p_in,
        double vMax, double vMin,
        double aMax, double aMin,
        double jMax,
        Block& block
    ) {
        switch (ci) {
            case ControlInterface::Position: {
                if (!std::isinf(jMax)) {
                    PositionThirdOrderStep1 step1 {p_in.p[0], p_in.v[0], p_in.a[0], p_in.pf, p_in.vf, p_in.af, vMax, vMin, aMax, aMin, jMax};
                    return step1.get_profile(p_in, block);
                } else if (!std::isinf(aMax)) {
                    PositionSecondOrderStep1 step1 {p_in.p[0], p_in.v[0], p_in.pf, p_in.vf, vMax, vMin, aMax, aMin};
                    return step1.get_profile(p_in, block);
                } else {
                    PositionFirstOrderStep1 step1 {p_in.p[0], p_in.pf, vMax, vMin};
                    return step1.get_profile(p_in, block);
                }
            }
            case ControlInterface::Velocity: {
                if (!std::isinf(jMax)) {
                    VelocityThirdOrderStep1 step1 {p_in.v[0], p_in.a[0], p_in.vf, p_in.af, aMax, aMin, jMax};
                    return step1.get_profile(p_in, block);
                } else {
                    VelocitySecondOrderStep1 step1 {p_in.v[0], p_in.vf, aMax, aMin};
                    return step1.get_profile(p_in, block);
                }
            }
        }
        return false;
    }

    //! Unscale a solved Step 1 Block in-place to avoid holding duplicate Blocks on stack
    RUCKIG_NOINLINE bool unscale_block_in_place(
        Block& block,
        const Profile& p_in,
        size_t dof,
        const InputParameter<DOFs, CustomVector>& inp,
        double S,
        double tau
    ) const {
        const DofLimits lim = get_dof_limits(dof, inp);
        const double t_pre = p_in.brake.duration + p_in.accel.duration;
        Profile p_tmp;
        if (!unscale_and_verify_profile(block.p_min, p_in, p_tmp, dof, lim, S, tau, std::nullopt)) {
            return false;
        }
        block.p_min = p_tmp;
        block.t_min = block.p_min.t_sum.back() + t_pre;

        auto unscale_iv = [&](std::optional<Block::Interval>& iv) -> bool {
            if (!iv) {
                return true;
            }
            if (std::isfinite(iv->right)) {
                if (!unscale_and_verify_profile(iv->profile, p_in, p_tmp, dof, lim, S, tau, std::nullopt)) {
                    return false;
                }
                iv->profile = p_tmp;
                iv->right = iv->profile.t_sum.back() + t_pre;
                iv->left = std::min(iv->left * tau + t_pre, iv->right);
            } else {
                iv->left = iv->left * tau + t_pre;
            }
            return true;
        };

        return unscale_iv(block.a) && unscale_iv(block.b);
    }

    //! Run Step 1 for a single DoF under spatial scale S and time scale tau (writes directly into block)
    RUCKIG_NOINLINE bool run_step1_with_scale(size_t dof, const InputParameter<DOFs, CustomVector>& inp, const Profile& p_in, Block& block, double S, double tau) const {
        const ControlInterface ci = inp_per_dof_control_interface[dof];
        // Fast path: identity scaling and well-conditioned origin (Velocity ignores p[0])
        if (S == 1.0 && tau == 1.0 && (ci == ControlInterface::Velocity || std::abs(p_in.p[0]) <= 16.0)) {
            if (!run_step1_raw(ci, p_in, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof], block)) {
                return false;
            }
            return !(block.t_min == 0.0 && !is_zero_duration_valid(dof, inp, p_in));
        }

        if (!std::isfinite(S) || S <= 0.0 || !std::isfinite(tau) || tau <= 0.0) {
            return false;
        }

        const ScaleFactors sf(S, tau);

        double aMax_sc, aMin_sc, jMax_sc;
        if (!scale_limit_safe(inp.max_acceleration[dof], sf, -1, 2, aMax_sc)
            || !scale_limit_safe(inp_min_acceleration[dof], sf, -1, 2, aMin_sc)
            || !scale_limit_safe(inp.max_jerk[dof], sf, -1, 3, jMax_sc)) {
            return false;
        }

        double vMax_sc {0.0}, vMin_sc {0.0};
        bool found {false};
        {
            Profile p_sc_in;
            p_sc_in.brake.duration = 0.0;
            p_sc_in.accel.duration = 0.0;
            if (ci == ControlInterface::Position) {
                if (!scale_limit_safe(inp.max_velocity[dof], sf, -1, 1, vMax_sc)
                    || !scale_limit_safe(inp_min_velocity[dof], sf, -1, 1, vMin_sc)) {
                    return false;
                }
                const double pd_sc = sf.apply(p_in.pf - p_in.p[0], -1, 0);
                const double v0_sc = sf.apply(p_in.v[0], -1, 1);
                const double a0_sc = sf.apply(p_in.a[0], -1, 2);
                const double vf_sc = sf.apply(p_in.vf, -1, 1);
                const double af_sc = sf.apply(p_in.af, -1, 2);
                if (!std::isfinite(pd_sc) || !std::isfinite(v0_sc) || !std::isfinite(a0_sc) || !std::isfinite(vf_sc) || !std::isfinite(af_sc)) {
                    return false;
                }
                p_sc_in.set_boundary(0.0, v0_sc, a0_sc, pd_sc, vf_sc, af_sc);
            } else {
                const double v0_sc = sf.apply(p_in.v[0], -1, 1);
                const double a0_sc = sf.apply(p_in.a[0], -1, 2);
                const double vf_sc = sf.apply(p_in.vf, -1, 1);
                const double af_sc = sf.apply(p_in.af, -1, 2);
                if (!std::isfinite(v0_sc) || !std::isfinite(a0_sc) || !std::isfinite(vf_sc) || !std::isfinite(af_sc)) {
                    return false;
                }
                p_sc_in.set_boundary_for_velocity(0.0, v0_sc, a0_sc, vf_sc, af_sc);
            }
            found = run_step1_raw(ci, p_sc_in, vMax_sc, vMin_sc, aMax_sc, aMin_sc, jMax_sc, block);
        }

        if (!found) {
            return false;
        }

        return unscale_block_in_place(block, p_in, dof, inp, S, tau);
    }

    //! Build deduplicated (S, tau) fallback candidates for Step 1
    size_t build_step1_candidates(size_t dof, const InputParameter<DOFs, CustomVector>& inp, const Profile& p_in, std::array<std::pair<double, double>, 14>& out) const {
        const double a_max_abs = std::abs(inp.max_acceleration[dof]);
        const double a_min_abs = std::abs(inp_min_acceleration[dof]);
        const double A = std::max(a_max_abs, a_min_abs);
        const double A_slow = std::min(a_max_abs, a_min_abs);
        const double J = std::abs(inp.max_jerk[dof]);
        const double A_fin = std::isfinite(A) ? A : 0.0;
        const double A_slow_fin = std::isfinite(A_slow) ? A_slow : 0.0;
        const double J_fin = std::isfinite(J) ? J : 0.0;
        const bool is_pos = (inp_per_dof_control_interface[dof] == ControlInterface::Position);

        size_t count {0};
        auto push_unique = [&](double S, double tau) {
            if (!std::isfinite(S) || S <= 0.0 || !std::isfinite(tau) || tau <= 0.0) {
                return;
            }
            if (S == spatial_scale[dof] && tau == time_scale[dof]) {
                return;
            }
            for (size_t j = 0; j < count; ++j) {
                if (out[j].first == S && out[j].second == tau) {
                    return;
                }
            }
            if (count < out.size()) {
                out[count++] = {S, tau};
            }
        };

        const double v0_abs = std::abs(p_in.v[0]);
        const double vf_abs = std::abs(p_in.vf);
        const double a0_abs = std::abs(p_in.a[0]);
        const double af_abs = std::abs(p_in.af);

        if (is_pos) {
            const double V = std::max(std::abs(inp.max_velocity[dof]), std::abs(inp_min_velocity[dof]));
            const double V_fin = std::isfinite(V) ? V : 0.0;
            const double dist = std::abs(p_in.pf - p_in.p[0]);

            auto state_S = [&](double tau) {
                return std::max({dist, v0_abs * tau, vf_abs * tau, a0_abs * tau * tau, af_abs * tau * tau});
            };
            auto S_for = [&](double raw, double tau) {
                const double st = state_S(tau);
                const double base = (raw > 0.0) ? raw : ((st > 0.0) ? st : 1.0);
                return safe_spatial_scale(base, st);
            };

            const double tau_pj = (dist > 0.0 && J_fin > 0.0) ? pow2_near(std::cbrt(dist / J_fin)) : 1.0;
            const double tau_pa = (dist > 0.0 && A_fin > 0.0) ? pow2_near(std::sqrt(dist / A_fin)) : 1.0;
            const double tau_pv = (dist > 0.0 && V_fin > 0.0) ? pow2_near(dist / V_fin) : 1.0;
            const double tau_va = (V_fin > 0.0 && A_fin > 0.0) ? pow2_near(V_fin / A_fin) : 1.0;
            const double tau_vj = (V_fin > 0.0 && J_fin > 0.0) ? pow2_near(std::sqrt(V_fin / J_fin)) : 1.0;
            const double tau_aj = (A_fin > 0.0 && J_fin > 0.0) ? pow2_near(A_fin / J_fin) : 1.0;

            push_unique(S_for(state_S(tau_pj), tau_pj), tau_pj);
            push_unique(S_for(state_S(tau_pa), tau_pa), tau_pa);
            push_unique(S_for(state_S(1.0), 1.0), 1.0);
            push_unique(S_for(1.0, 1.0), 1.0);
            push_unique(S_for(state_S(tau_vj), tau_vj), tau_vj);
            push_unique(S_for(state_S(tau_va), tau_va), tau_va);
            push_unique(S_for(state_S(tau_aj), tau_aj), tau_aj);
            push_unique(S_for(state_S(tau_pv), tau_pv), tau_pv);
            push_unique(S_for(std::max({state_S(tau_va), V_fin * tau_va, A_fin * tau_va * tau_va}), tau_va), tau_va);
            push_unique(S_for(std::max({state_S(tau_vj), V_fin * tau_vj, A_fin * tau_vj * tau_vj}), tau_vj), tau_vj);
            push_unique(S_for(std::max({state_S(tau_aj), A_fin * tau_aj * tau_aj}), tau_aj), tau_aj);
            push_unique(S_for(std::max(A_fin, J_fin), 1.0), 1.0);
            if (A_slow_fin > 0.0 && A_slow_fin < 0.1 * A_fin) {
                const double tau_va_slow = (V_fin > 0.0) ? pow2_near(V_fin / A_slow_fin) : 1.0;
                const double tau_pa_slow = (dist > 0.0) ? pow2_near(std::sqrt(dist / A_slow_fin)) : 1.0;
                push_unique(S_for(state_S(tau_va_slow), tau_va_slow), tau_va_slow);
                push_unique(S_for(state_S(tau_pa_slow), tau_pa_slow), tau_pa_slow);
            }
        } else {
            const double vd = std::abs(p_in.vf - p_in.v[0]);
            auto vel_S = [&](double tau) {
                const double v_mag = std::max({vd, v0_abs, vf_abs, a0_abs * tau, af_abs * tau});
                const double raw = (v_mag > 0.0) ? (v_mag * tau) : (A_fin * tau * tau);
                return (raw > 0.0) ? pow2_near(raw) : 1.0;
            };
            const double tau_va = (vd > 0.0 && A_fin > 0.0) ? pow2_near(vd / A_fin) : 1.0;
            const double tau_vj = (vd > 0.0 && J_fin > 0.0) ? pow2_near(std::sqrt(vd / J_fin)) : 1.0;
            const double tau_aj = (A_fin > 0.0 && J_fin > 0.0) ? pow2_near(A_fin / J_fin) : 1.0;

            push_unique(vel_S(tau_vj), tau_vj);
            push_unique(vel_S(tau_va), tau_va);
            push_unique(vel_S(tau_aj), tau_aj);
            push_unique(vel_S(1.0), 1.0);
            push_unique(1.0, 1.0);
            push_unique(1.0, tau_va);
            push_unique(1.0, tau_vj);
            push_unique(1.0, tau_aj);
            if (A_slow_fin > 0.0 && A_slow_fin < 0.1 * A_fin && vd > 0.0) {
                const double tau_va_slow = pow2_near(vd / A_slow_fin);
                push_unique(vel_S(tau_va_slow), tau_va_slow);
            }
        }
        return count;
    }

    //! Solve Step 1 with upfront (S, tau) normalization and automatic deduplicated (S, tau) fallback
    RUCKIG_NOINLINE bool solve_step1(size_t dof, const InputParameter<DOFs, CustomVector>& inp, const Profile& p_in, Block& block, bool has_zero_limits) const {
        const ControlInterface ci = inp_per_dof_control_interface[dof];
        if (spatial_scale[dof] == 1.0 && time_scale[dof] == 1.0 && (ci == ControlInterface::Velocity || std::abs(p_in.p[0]) <= 16.0)) {
            if (run_step1_raw(ci, p_in, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof], block)
                && !(block.t_min == 0.0 && !is_zero_duration_valid(dof, inp, p_in))) {
                return true;
            }
        } else if (run_step1_with_scale(dof, inp, p_in, block, spatial_scale[dof], time_scale[dof])) {
            return true;
        }
        if (has_zero_limits) {
            return false;
        }

        std::array<std::pair<double, double>, 14> candidates;
        const size_t n = build_step1_candidates(dof, inp, p_in, candidates);
        for (size_t i = 0; i < n; ++i) {
            if (run_step1_with_scale(dof, inp, p_in, block, candidates[i].first, candidates[i].second)) {
                return true;
            }
        }
        return false;
    }

    //! Cold-path Step 1 refinement when Step 2 fails on a DoF whose Step 1 missed a blocking interval
    //! Caller passes p_base backed by work_profiles[dof] (aliased outside block) to avoid stack-copying Profile
    RUCKIG_NOINLINE bool refine_step1_block(
        size_t dof,
        const InputParameter<DOFs, CustomVector>& inp,
        const Profile& p_base,
        Block& block,
        double t_target,
        bool discrete
    ) const {
        const double t_prof = std::max(0.0, t_target - p_base.brake.duration - p_base.accel.duration);
        std::array<std::pair<double, double>, 14> candidates;
        const size_t n = build_step1_candidates(dof, inp, p_base, candidates);

        const double tau_target = (t_prof > 0.0) ? pow2_near(t_prof) : 1.0;
        const bool is_pos = (inp_per_dof_control_interface[dof] == ControlInterface::Position);
        double S_target {1.0};
        if (is_pos) {
            const double st = std::max({
                std::abs(p_base.pf - p_base.p[0]),
                std::abs(p_base.v[0]) * tau_target,
                std::abs(p_base.vf) * tau_target,
                std::abs(p_base.a[0]) * tau_target * tau_target,
                std::abs(p_base.af) * tau_target * tau_target
            });
            S_target = (st > 0.0) ? pow2_near(st) : 1.0;
        } else {
            const double vm = std::max({std::abs(p_base.vf - p_base.v[0]), std::abs(p_base.v[0]), std::abs(p_base.vf)});
            S_target = (vm > 0.0) ? pow2_near(vm * tau_target) : 1.0;
        }

        if (tau_target != time_scale[dof] || S_target != spatial_scale[dof]) {
            if (run_step1_with_scale(dof, inp, p_base, block, S_target, tau_target) && is_blocked_for_sync(block, t_target, discrete)) {
                return true;
            }
        }

        for (size_t i = 0; i < n; ++i) {
            if (run_step1_with_scale(dof, inp, p_base, block, candidates[i].first, candidates[i].second)
                && is_blocked_for_sync(block, t_target, discrete)) {
                return true;
            }
        }
        return false;
    }

    //! Run Step 2 for a single DoF under explicit limits, spatial scale S, and time scale tau
    RUCKIG_NOINLINE bool run_step2_with_scale(size_t dof, const DofLimits& lim, const Profile& p_base, Profile& p_out, double t_profile, double S, double tau) const {
        if (!std::isfinite(t_profile) || t_profile < 0.0) {
            return false;
        }

        const ControlInterface ci = inp_per_dof_control_interface[dof];
        // Fast path: identity scaling and well-conditioned origin (Velocity ignores p[0])
        if (S == 1.0 && tau == 1.0 && (ci == ControlInterface::Velocity || std::abs(p_base.p[0]) <= 16.0)) {
            p_out.set_boundary(p_base);
            switch (ci) {
                case ControlInterface::Position: {
                    if (!std::isinf(lim.jMax)) {
                        PositionThirdOrderStep2 step2 {t_profile, p_base.p[0], p_base.v[0], p_base.a[0], p_base.pf, p_base.vf, p_base.af, lim.vMax, lim.vMin, lim.aMax, lim.aMin, lim.jMax};
                        return step2.get_profile(p_out);
                    } else if (!std::isinf(lim.aMax)) {
                        PositionSecondOrderStep2 step2 {t_profile, p_base.p[0], p_base.v[0], p_base.pf, p_base.vf, lim.vMax, lim.vMin, lim.aMax, lim.aMin};
                        return step2.get_profile(p_out);
                    } else {
                        PositionFirstOrderStep2 step2 {t_profile, p_base.p[0], p_base.pf, lim.vMax, lim.vMin};
                        return step2.get_profile(p_out);
                    }
                }
                case ControlInterface::Velocity: {
                    if (!std::isinf(lim.jMax)) {
                        VelocityThirdOrderStep2 step2 {t_profile, p_base.v[0], p_base.a[0], p_base.vf, p_base.af, lim.aMax, lim.aMin, lim.jMax};
                        return step2.get_profile(p_out);
                    } else {
                        VelocitySecondOrderStep2 step2 {t_profile, p_base.v[0], p_base.vf, lim.aMax, lim.aMin};
                        return step2.get_profile(p_out);
                    }
                }
            }
            return false;
        }

        if (!std::isfinite(S) || S <= 0.0 || !std::isfinite(tau) || tau <= 0.0) {
            return false;
        }

        const ScaleFactors sf(S, tau);
        const double t_profile_sc = sf.apply(t_profile, 0, -1);
        if (!std::isfinite(t_profile_sc) || t_profile_sc < 0.0) {
            return false;
        }

        double aMax_sc, aMin_sc, jMax_sc;
        if (!scale_limit_safe(lim.aMax, sf, -1, 2, aMax_sc)
            || !scale_limit_safe(lim.aMin, sf, -1, 2, aMin_sc)
            || !scale_limit_safe(lim.jMax, sf, -1, 3, jMax_sc)) {
            return false;
        }

        Profile p_sc;
        bool found {false};

        switch (ci) {
            case ControlInterface::Position: {
                double vMax_sc, vMin_sc;
                if (!scale_limit_safe(lim.vMax, sf, -1, 1, vMax_sc)
                    || !scale_limit_safe(lim.vMin, sf, -1, 1, vMin_sc)) {
                    return false;
                }
                const double pd_sc = sf.apply(p_base.pf - p_base.p[0], -1, 0);
                const double v0_sc = sf.apply(p_base.v[0], -1, 1);
                const double a0_sc = sf.apply(p_base.a[0], -1, 2);
                const double vf_sc = sf.apply(p_base.vf, -1, 1);
                const double af_sc = sf.apply(p_base.af, -1, 2);
                if (!std::isfinite(pd_sc) || !std::isfinite(v0_sc) || !std::isfinite(a0_sc) || !std::isfinite(vf_sc) || !std::isfinite(af_sc)) {
                    return false;
                }
                p_sc.set_boundary(0.0, v0_sc, a0_sc, pd_sc, vf_sc, af_sc);
                if (!std::isinf(lim.jMax)) {
                    PositionThirdOrderStep2 step2 {t_profile_sc, 0.0, v0_sc, a0_sc, pd_sc, vf_sc, af_sc, vMax_sc, vMin_sc, aMax_sc, aMin_sc, jMax_sc};
                    found = step2.get_profile(p_sc);
                } else if (!std::isinf(lim.aMax)) {
                    PositionSecondOrderStep2 step2 {t_profile_sc, 0.0, v0_sc, pd_sc, vf_sc, vMax_sc, vMin_sc, aMax_sc, aMin_sc};
                    found = step2.get_profile(p_sc);
                } else {
                    PositionFirstOrderStep2 step2 {t_profile_sc, 0.0, pd_sc, vMax_sc, vMin_sc};
                    found = step2.get_profile(p_sc);
                }
            } break;
            case ControlInterface::Velocity: {
                const double v0_sc = sf.apply(p_base.v[0], -1, 1);
                const double a0_sc = sf.apply(p_base.a[0], -1, 2);
                const double vf_sc = sf.apply(p_base.vf, -1, 1);
                const double af_sc = sf.apply(p_base.af, -1, 2);
                if (!std::isfinite(v0_sc) || !std::isfinite(a0_sc) || !std::isfinite(vf_sc) || !std::isfinite(af_sc)) {
                    return false;
                }
                p_sc.set_boundary_for_velocity(0.0, v0_sc, a0_sc, vf_sc, af_sc);
                if (!std::isinf(lim.jMax)) {
                    VelocityThirdOrderStep2 step2 {t_profile_sc, v0_sc, a0_sc, vf_sc, af_sc, aMax_sc, aMin_sc, jMax_sc};
                    found = step2.get_profile(p_sc);
                } else {
                    VelocitySecondOrderStep2 step2 {t_profile_sc, v0_sc, vf_sc, aMax_sc, aMin_sc};
                    found = step2.get_profile(p_sc);
                }
            } break;
        }

        if (!found) {
            return false;
        }

        return unscale_and_verify_profile(p_sc, p_base, p_out, dof, lim, S, tau, t_profile);
    }

    //! Solve Step 2 with explicit limits, upfront (S, tau) normalization, and deduplicated dimensionless-error fallback
    RUCKIG_NOINLINE bool solve_step2_with_limits(size_t dof, const DofLimits& lim, Profile& p, double t_profile) const {
        {
            Profile first_try;
            if (run_step2_with_scale(dof, lim, p, first_try, t_profile, spatial_scale[dof], time_scale[dof])) {
                p = first_try;
                return true;
            }
        }

        if (!std::isfinite(t_profile) || t_profile <= 0.0) {
            return false;
        }

        const bool is_pos = (inp_per_dof_control_interface[dof] == ControlInterface::Position);
        const bool is_3rd = !std::isinf(lim.jMax);
        const double A = std::max(std::abs(lim.aMax), std::abs(lim.aMin));
        const double J = std::abs(lim.jMax);
        const double A_fin = std::isfinite(A) ? A : 0.0;
        const double J_fin = std::isfinite(J) ? J : 0.0;

        const double v0_abs = std::abs(p.v[0]);
        const double vf_abs = std::abs(p.vf);
        const double a0_abs = std::abs(p.a[0]);
        const double af_abs = std::abs(p.af);

        double V_fin {0.0};
        double dist {0.0};
        if (is_pos) {
            const double V = std::max(std::abs(lim.vMax), std::abs(lim.vMin));
            V_fin = std::isfinite(V) ? V : 0.0;
            dist = std::abs(p.pf - p.p[0]);
        } else {
            dist = std::abs(p.vf - p.v[0]);
        }

        const double V_eff = std::max({V_fin, v0_abs, vf_abs});
        const double A_eff = std::max({A_fin, a0_abs, af_abs});
        const double tau_T = pow2_near(t_profile);
        const double tau_q = pow2_near(0.25 * t_profile);
        const double tau_sq = pow2_near(std::sqrt(t_profile));
        const double tau_va = (V_fin > 0.0 && A_fin > 0.0) ? pow2_near(V_fin / A_fin) : ((dist > 0.0 && A_fin > 0.0) ? pow2_near(dist / A_fin) : 1.0);
        const double tau_aj = (A_fin > 0.0 && J_fin > 0.0) ? pow2_near(A_fin / J_fin) : 1.0;
        const double tau_vj = (V_fin > 0.0 && J_fin > 0.0) ? pow2_near(std::sqrt(V_fin / J_fin)) : ((dist > 0.0 && J_fin > 0.0) ? pow2_near(std::sqrt(dist / J_fin)) : 1.0);

        std::array<std::pair<double, double>, 19> candidates;
        size_t n_cand {0};
        auto push_unique = [&](double S, double tau) {
            if (!std::isfinite(S) || S <= 0.0 || !std::isfinite(tau) || tau <= 0.0) {
                return;
            }
            if (S == spatial_scale[dof] && tau == time_scale[dof]) {
                return;
            }
            for (size_t j = 0; j < n_cand; ++j) {
                if (candidates[j].first == S && candidates[j].second == tau) {
                    return;
                }
            }
            if (n_cand < candidates.size()) {
                candidates[n_cand++] = {S, tau};
            }
        };

        if (is_pos) {
            auto state_S = [&](double tau) {
                return std::max({dist, v0_abs * tau, vf_abs * tau, a0_abs * tau * tau, af_abs * tau * tau});
            };
            auto S_for = [&](double raw, double tau) {
                const double st = state_S(tau);
                const double base = (raw > 0.0) ? raw : ((st > 0.0) ? st : 1.0);
                return safe_spatial_scale(base, st);
            };
            const double S_base = S_for(std::max(dist, V_fin), 1.0);
            const double S_v_q = S_for(std::max(V_eff * tau_q, dist), tau_q);
            const double S_v_T = S_for(std::max(V_eff * tau_T, dist), tau_T);
            const double d_pos = (dist > 0.0) ? dist : std::max(state_S(tau_T), 1e-12);
            const double S_bal_q = (A_eff > 0.0) ? S_for(std::max(std::sqrt(d_pos * A_eff) * tau_q, dist), tau_q) : S_v_q;
            const double S_bal_T = (A_eff > 0.0) ? S_for(std::max(std::sqrt(d_pos * A_eff) * tau_T, dist), tau_T) : S_v_T;

            push_unique(S_for(state_S(tau_T), tau_T), tau_T);
            push_unique(S_for(1.0, tau_T), tau_T);
            push_unique(S_base, 1.0);
            push_unique(S_for(S_base, tau_T), tau_T);
            push_unique(S_for(1.0, tau_sq), tau_sq);
            push_unique(S_for(std::max(V_fin * tau_sq, dist), tau_sq), tau_sq);
            push_unique(S_v_q, tau_q);
            push_unique(S_for(2.0 * S_v_q, tau_q), tau_q);
            push_unique(S_bal_q, tau_q);
            push_unique(S_v_T, tau_T);
            push_unique(S_bal_T, tau_T);
            push_unique(S_for(std::max({dist, V_fin * tau_va, A_fin * tau_va * tau_va}), tau_va), tau_va);
            push_unique(S_for(std::max({dist, V_fin * tau_vj, A_fin * tau_vj * tau_vj}), tau_vj), tau_vj);
            push_unique(S_for(std::max({dist, A_fin * tau_aj * tau_aj}), tau_aj), tau_aj);
            push_unique(S_for(std::max(A_fin * tau_T * tau_T, dist), tau_T), tau_T);
            push_unique(S_for(std::max(J_fin * tau_T * tau_T * tau_T, dist), tau_T), tau_T);
            // Unclamped fallback scales so tiny-state/stationary axes synchronized to large t_profile never starve Step 2
            push_unique(1.0, 1.0);
            push_unique(1.0, tau_T);
            push_unique(pow2_near(std::max({V_eff * tau_T, dist, 1e-12})), tau_T);
        } else {
            auto vel_S = [&](double tau) {
                const double v_mag = std::max({dist, v0_abs, vf_abs, a0_abs * tau, af_abs * tau, A_fin * tau});
                return (v_mag > 0.0) ? pow2_near(v_mag * tau) : 1.0;
            };
            push_unique(vel_S(tau_T), tau_T);
            push_unique(vel_S(tau_q), tau_q);
            push_unique(vel_S(tau_sq), tau_sq);
            push_unique(vel_S(tau_va), tau_va);
            push_unique(vel_S(tau_vj), tau_vj);
            push_unique(vel_S(tau_aj), tau_aj);
            push_unique(vel_S(1.0), 1.0);
            push_unique(1.0, tau_T);
            push_unique(1.0, 1.0);
        }

        const double p_round_floor = is_pos ? (8.0 * eps * std::max(std::abs(p.p[0]), std::abs(p.pf))) : 0.0;
        bool has_best {false};
        double best_rel_err {std::numeric_limits<double>::infinity()};
        Profile best_p;
        Profile trial;

        for (size_t i = 0; i < n_cand; ++i) {
            if (run_step2_with_scale(dof, lim, p, trial, t_profile, candidates[i].first, candidates[i].second)) {
                double p_span = dist;
                double v_span = std::max(v0_abs, vf_abs);
                double a_span = std::max(a0_abs, af_abs);
                for (size_t k = 0; k < 8; ++k) {
                    if (is_pos) {
                        p_span = std::max(p_span, std::abs(trial.p[k] - trial.p[0]));
                    }
                    v_span = std::max(v_span, std::abs(trial.v[k]));
                    a_span = std::max(a_span, std::abs(trial.a[k]));
                }
                const double err_p = is_pos ? std::max(0.0, std::abs(trial.p.back() - p.pf) - p_round_floor) : 0.0;
                const double rel_p = (is_pos && p_span > 0.0) ? (err_p / p_span) : err_p;
                const double err_v = std::abs(trial.v.back() - p.vf);
                const double rel_v = (v_span > 0.0) ? (err_v / v_span) : err_v;
                const double err_a = is_3rd ? std::abs(trial.a.back() - p.af) : 0.0;
                const double rel_a = (is_3rd && a_span > 0.0) ? (err_a / a_span) : err_a;
                const double rel_err = std::max({rel_p, rel_v, rel_a});
                if (rel_err <= 1e-8) {
                    p = trial;
                    return true;
                }
                if (rel_err < best_rel_err) {
                    best_rel_err = rel_err;
                    best_p = trial;
                    has_best = true;
                }
            }
        }

        if (has_best) {
            p = best_p;
            return true;
        }

        return false;
    }

    inline bool solve_step2(size_t dof, const InputParameter<DOFs, CustomVector>& inp, Profile& p, double t_profile) const {
        return solve_step2_with_limits(dof, get_dof_limits(dof, inp), p, t_profile);
    }

    //! Extract the effective scalar control magnitude(s) from the anchor DoF's solved profile for phase synchronization
    bool extract_phase_control(const InputParameter<DOFs, CustomVector>& inp, const Profile& p_limiting, size_t limiting_dof, double& control_up, double& control_down) const {
        if (!std::isinf(inp.max_jerk[limiting_dof])) {
            const bool is_uddu = (p_limiting.control_signs == Profile::ControlSigns::UDDU);
            if (p_limiting.t[0] > 0.0) {
                control_up = p_limiting.j[0];
            } else if (p_limiting.t[2] > 0.0) {
                control_up = -p_limiting.j[2];
            } else if (p_limiting.t[4] > 0.0) {
                control_up = is_uddu ? -p_limiting.j[4] : p_limiting.j[4];
            } else if (p_limiting.t[6] > 0.0) {
                control_up = is_uddu ? p_limiting.j[6] : -p_limiting.j[6];
            } else {
                control_up = 0.0;
            }
            control_down = -control_up;
            return std::isfinite(control_up);
        }

        if (!std::isinf(inp.max_acceleration[limiting_dof])) {
            if (inp_per_dof_control_interface[limiting_dof] == ControlInterface::Velocity) {
                control_up = (p_limiting.t[1] > 0.0) ? p_limiting.a[1] : 0.0;
                control_down = -control_up;
                return std::isfinite(control_up);
            }

            const bool is_uddu = (p_limiting.control_signs == Profile::ControlSigns::UDDU);
            bool has_up {false}, has_down {false};
            double a_up {0.0}, a_down {0.0};
            if (p_limiting.t[0] > 0.0) { a_up = p_limiting.a[0]; has_up = true; }
            else if (is_uddu && p_limiting.t[6] > 0.0) { a_up = p_limiting.a[6]; has_up = true; }
            else if (!is_uddu && p_limiting.t[4] > 0.0) { a_up = p_limiting.a[4]; has_up = true; }

            if (p_limiting.t[2] > 0.0) { a_down = p_limiting.a[2]; has_down = true; }
            else if (is_uddu && p_limiting.t[4] > 0.0) { a_down = p_limiting.a[4]; has_down = true; }
            else if (!is_uddu && p_limiting.t[6] > 0.0) { a_down = p_limiting.a[6]; has_down = true; }

            control_up = has_up ? a_up : 0.0;
            control_down = has_down ? a_down : 0.0;
            return std::isfinite(control_up) && std::isfinite(control_down);
        }

        // First-order position interface
        control_up = (p_limiting.t[3] > 0.0) ? p_limiting.v[3] : 0.0;
        control_down = -control_up;
        return std::isfinite(control_up);
    }

    //! Is the trajectory (in principle) phase synchronizable?
    bool is_input_collinear(const InputParameter<DOFs, CustomVector>& inp, double control_limiting, size_t anchor_dof) {
        const ControlInterface anchor_interface = inp_per_dof_control_interface[anchor_dof];
        const bool is_pos = (anchor_interface == ControlInterface::Position);
        const bool anchor_inf_j = std::isinf(inp.max_jerk[anchor_dof]);
        const bool anchor_inf_a = std::isinf(inp.max_acceleration[anchor_dof]);
        const bool has_vel = !is_pos || !anchor_inf_a;
        const bool has_acc = !anchor_inf_j;

        // Require all enabled Phase DoFs to match anchor_dof's control interface and derivative order; never touch pd for Velocity DoFs
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!inp.enabled[dof] || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                continue;
            }
            if (inp_per_dof_control_interface[dof] != anchor_interface
                || std::isinf(inp.max_jerk[dof]) != anchor_inf_j
                || std::isinf(inp.max_acceleration[dof]) != anchor_inf_a) {
                return false;
            }
            if (is_pos) {
                pd[dof] = inp.target_position[dof] - inp.current_position[dof];
            }
        }
        if (is_pos) {
            pd[anchor_dof] = inp.target_position[anchor_dof] - inp.current_position[anchor_dof];
        }

        // Select the kinematic vector with largest magnitude on anchor_dof to minimize ULP amplification
        const Vector<double>* scale_vector = nullptr;
        double best_scale_abs {eps};
        if (is_pos && std::abs(pd[anchor_dof]) > best_scale_abs) {
            best_scale_abs = std::abs(pd[anchor_dof]);
            scale_vector = &pd;
        }
        if (has_vel && std::abs(inp.current_velocity[anchor_dof]) > best_scale_abs) {
            best_scale_abs = std::abs(inp.current_velocity[anchor_dof]);
            scale_vector = &inp.current_velocity;
        }
        if (has_acc && std::abs(inp.current_acceleration[anchor_dof]) > best_scale_abs) {
            best_scale_abs = std::abs(inp.current_acceleration[anchor_dof]);
            scale_vector = &inp.current_acceleration;
        }
        if (has_vel && std::abs(inp.target_velocity[anchor_dof]) > best_scale_abs) {
            best_scale_abs = std::abs(inp.target_velocity[anchor_dof]);
            scale_vector = &inp.target_velocity;
        }
        if (has_acc && std::abs(inp.target_acceleration[anchor_dof]) > best_scale_abs) {
            best_scale_abs = std::abs(inp.target_acceleration[anchor_dof]);
            scale_vector = &inp.target_acceleration;
        }

        if (!scale_vector) {
            return false; // Zero everywhere on anchor_dof is trivial and handled elsewhere
        }

        const double scale_anchor = scale_vector->operator[](anchor_dof);
        const bool scale_is_pd = (scale_vector == &pd);
        const double pd_scale = is_pos ? (pd[anchor_dof] / scale_anchor) : 0.0;
        const double v0_scale = has_vel ? (inp.current_velocity[anchor_dof] / scale_anchor) : 0.0;
        const double vf_scale = has_vel ? (inp.target_velocity[anchor_dof] / scale_anchor) : 0.0;
        const double a0_scale = has_acc ? (inp.current_acceleration[anchor_dof] / scale_anchor) : 0.0;
        const double af_scale = has_acc ? (inp.target_acceleration[anchor_dof] / scale_anchor) : 0.0;
        const double p_mag_anchor = is_pos ? std::max({1.0, spatial_scale[anchor_dof], std::abs(inp.current_position[anchor_dof]), std::abs(inp.target_position[anchor_dof])}) : 1.0;

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!inp.enabled[dof] || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                continue;
            }
            if (dof == anchor_dof) {
                new_phase_control[dof] = control_limiting;
                continue;
            }

            const double current_scale = scale_vector->operator[](dof);
            const double ratio = current_scale / scale_anchor;
            const double base_ref = std::max(1.0, spatial_scale[dof]);
            const double p_mag_dof = is_pos ? std::max({base_ref, std::abs(inp.current_position[dof]), std::abs(inp.target_position[dof])}) : base_ref;
            const double pd_err_bound = is_pos ? (p_mag_dof + std::abs(ratio) * p_mag_anchor) : 0.0;

            auto kin_tol = [&](double val, double val_scale) {
                const double ref = std::max(base_ref, std::abs(val));
                double tol = 16.0 * eps * ref;
                if (scale_is_pd) {
                    const double prop = 16.0 * eps * std::abs(val_scale) * pd_err_bound;
                    tol += std::min(prop, 1e-9 * ref);
                }
                return tol;
            };

            const double pd_tol = is_pos ? std::min(16.0 * eps * pd_err_bound, 1e-9 * p_mag_dof) : 0.0;

            if (
                (is_pos && std::abs(pd[dof] - pd_scale * current_scale) > pd_tol)
                || (has_vel && std::abs(inp.current_velocity[dof] - v0_scale * current_scale) > kin_tol(inp.current_velocity[dof], v0_scale))
                || (has_acc && std::abs(inp.current_acceleration[dof] - a0_scale * current_scale) > kin_tol(inp.current_acceleration[dof], a0_scale))
                || (has_vel && std::abs(inp.target_velocity[dof] - vf_scale * current_scale) > kin_tol(inp.target_velocity[dof], vf_scale))
                || (has_acc && std::abs(inp.target_acceleration[dof] - af_scale * current_scale) > kin_tol(inp.target_acceleration[dof], af_scale))
            ) {
                return false;
            }

            new_phase_control[dof] = control_limiting * ratio;
        }

        return true;
    }

    //! Check a candidate phase-synchronized profile, using spatial/time normalization when needed
    RUCKIG_NOINLINE bool check_phase_profile(size_t dof, const InputParameter<DOFs, CustomVector>& inp, Profile& p, double t_profile, double phase_control_up, double phase_control_down) const {
        const ControlInterface ci = inp_per_dof_control_interface[dof];
        auto run_check = [&](Profile& prof, double t_prof, double ctrl_up, double ctrl_down, double vMax, double vMin, double aMax, double aMin, double jMax) -> bool {
            // Profile::ReachedLimits::NONE is a small hack, as there is no specialization for that in the check function
            switch (ci) {
                case ControlInterface::Position: {
                    switch (prof.control_signs) {
                        case Profile::ControlSigns::UDDU: {
                            if (!std::isinf(jMax)) {
                                return prof.check_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, vMax, vMin, aMax, aMin, jMax);
                            } else if (!std::isinf(aMax)) {
                                return prof.check_for_second_order_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, ctrl_down, vMax, vMin, aMax, aMin);
                            } else {
                                return prof.check_for_first_order_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, vMax, vMin);
                            }
                        }
                        case Profile::ControlSigns::UDUD: {
                            if (!std::isinf(jMax)) {
                                return prof.check_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, vMax, vMin, aMax, aMin, jMax);
                            } else {
                                return prof.check_for_second_order_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, ctrl_down, vMax, vMin, aMax, aMin);
                            }
                        }
                    }
                } break;
                case ControlInterface::Velocity: {
                    switch (prof.control_signs) {
                        case Profile::ControlSigns::UDDU: {
                            if (!std::isinf(jMax)) {
                                return prof.check_for_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, aMax, aMin, jMax);
                            } else {
                                return prof.check_for_second_order_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, aMax, aMin);
                            }
                        }
                        case Profile::ControlSigns::UDUD: {
                            if (!std::isinf(jMax)) {
                                return prof.check_for_velocity_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, aMax, aMin, jMax);
                            } else {
                                return prof.check_for_second_order_velocity_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_prof, ctrl_up, aMax, aMin);
                            }
                        }
                    }
                } break;
            }
            return false;
        };

        const double S = spatial_scale[dof];
        const double tau = time_scale[dof];
        if (S == 1.0 && tau == 1.0 && (ci == ControlInterface::Velocity || std::abs(p.p[0]) <= 16.0)) {
            return run_check(p, t_profile, phase_control_up, phase_control_down, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
        }

        const ScaleFactors sf(S, tau);

        Profile p_sc;
        for (size_t i = 0; i < 7; ++i) {
            p_sc.t[i] = sf.apply(p.t[i], 0, -1);
        }
        p_sc.control_signs = p.control_signs;
        if (ci == ControlInterface::Position) {
            p_sc.set_boundary(0.0, sf.apply(p.v[0], -1, 1), sf.apply(p.a[0], -1, 2), sf.apply(p.pf - p.p[0], -1, 0), sf.apply(p.vf, -1, 1), sf.apply(p.af, -1, 2));
        } else {
            p_sc.set_boundary_for_velocity(0.0, sf.apply(p.v[0], -1, 1), sf.apply(p.a[0], -1, 2), sf.apply(p.vf, -1, 1), sf.apply(p.af, -1, 2));
        }
        double vMax_sc = inp.max_velocity[dof];
        double vMin_sc = inp_min_velocity[dof];
        if (ci == ControlInterface::Position) {
            if (!scale_limit_safe(inp.max_velocity[dof], sf, -1, 1, vMax_sc) || !scale_limit_safe(inp_min_velocity[dof], sf, -1, 1, vMin_sc)) {
                return false;
            }
        }
        double aMax_sc, aMin_sc, jMax_sc;
        if (!scale_limit_safe(inp.max_acceleration[dof], sf, -1, 2, aMax_sc)
            || !scale_limit_safe(inp_min_acceleration[dof], sf, -1, 2, aMin_sc)
            || !scale_limit_safe(inp.max_jerk[dof], sf, -1, 3, jMax_sc)) {
            return false;
        }
        const int t_exp_ctrl = !std::isinf(inp.max_jerk[dof]) ? 3 : (!std::isinf(inp.max_acceleration[dof]) ? 2 : 1);
        if (!run_check(p_sc, sf.apply(t_profile, 0, -1), sf.apply(phase_control_up, -1, t_exp_ctrl), sf.apply(phase_control_down, -1, t_exp_ctrl), vMax_sc, vMin_sc, aMax_sc, aMin_sc, jMax_sc)) {
            return false;
        }
        Profile cand;
        if (!unscale_and_verify_profile(p_sc, p, cand, dof, get_dof_limits(dof, inp), S, tau, t_profile)) {
            return false;
        }
        p = cand;
        return true;
    }

    //! Attempt phase synchronization in an isolated stack frame (keeps temporary Profiles off calculate()'s stack)
    enum class PhaseSyncStatus { NotApplied, AppliedContinue, AppliedDone };

    RUCKIG_NOINLINE PhaseSyncStatus try_phase_synchronization(
        const InputParameter<DOFs, CustomVector>& inp,
        StandardVector<Profile, DOFs>& profiles,
        double t_sync,
        double t_tol,
        std::optional<size_t> limiting_dof,
        bool& limiting_dof_solved
    ) {
        size_t num_phase_dofs {0};
        bool all_sync_are_phase {true};
        size_t first_phase_dof {0};
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!inp.enabled[dof] || inp_per_dof_synchronization[dof] == Synchronization::None) {
                continue;
            }
            if (inp_per_dof_synchronization[dof] == Synchronization::Phase) {
                if (num_phase_dofs == 0) {
                    first_phase_dof = dof;
                }
                ++num_phase_dofs;
            } else {
                all_sync_are_phase = false;
            }
        }

        if (num_phase_dofs < 2) {
            return PhaseSyncStatus::NotApplied;
        }

        const ControlInterface phase_ci = inp_per_dof_control_interface[first_phase_dof];
        const bool phase_is_pos = (phase_ci == ControlInterface::Position);
        const bool phase_inf_j = std::isinf(inp.max_jerk[first_phase_dof]);
        const bool phase_inf_a = std::isinf(inp.max_acceleration[first_phase_dof]);
        const double ref_brake_dur = blocks[first_phase_dof].p_min.brake.duration;
        const double ref_accel_dur = blocks[first_phase_dof].p_min.accel.duration;

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!inp.enabled[dof] || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                continue;
            }
            if (inp_per_dof_control_interface[dof] != phase_ci
                || std::isinf(inp.max_jerk[dof]) != phase_inf_j
                || std::isinf(inp.max_acceleration[dof]) != phase_inf_a
                || std::abs(blocks[dof].p_min.brake.duration - ref_brake_dur) > t_tol
                || std::abs(blocks[dof].p_min.accel.duration - ref_accel_dur) > t_tol) {
                return PhaseSyncStatus::NotApplied;
            }
        }

        const bool limiting_is_phase = (limiting_dof && inp_per_dof_synchronization[*limiting_dof] == Synchronization::Phase);

        auto try_apply_anchor = [&](size_t anchor_dof, const Profile& p_anchor) -> bool {
            double ctrl_up {0.0}, ctrl_down {0.0};
            if (!extract_phase_control(inp, p_anchor, anchor_dof, ctrl_up, ctrl_down)
                || !is_input_collinear(inp, 1.0, anchor_dof)) {
                return false;
            }

            // Always validate anchor_dof itself against inp's original (un-tightened) limits into a scratch Profile
            Profile p_anchor_cand;
            p_anchor_cand.set_boundary(blocks[anchor_dof].p_min);
            const double t_profile_anchor_check = t_sync - p_anchor_cand.brake.duration - p_anchor_cand.accel.duration;
            p_anchor_cand.t = p_anchor.t;
            p_anchor_cand.control_signs = p_anchor.control_signs;
            if (!check_phase_profile(anchor_dof, inp, p_anchor_cand, t_profile_anchor_check, ctrl_up, ctrl_down)
                || std::abs(p_anchor_cand.t_sum.back() + p_anchor_cand.brake.duration + p_anchor_cand.accel.duration - t_sync) > 1e-9 * std::max(1.0, t_sync)) {
                return false;
            }
            p_anchor_cand.limits = p_anchor.limits;

            // Verify brake sub-segments are proportional whenever any Phase DoF has a brake trajectory
            const BrakeProfile& b_ref = p_anchor_cand.brake;
            auto brake_collinear = [&](size_t dof, const BrakeProfile& b_dof, double r) -> bool {
                if (b_ref.duration == 0.0 && b_dof.duration == 0.0) {
                    return true;
                }
                for (size_t k = 0; k < 2; ++k) {
                    if (std::abs(b_dof.t[k] - b_ref.t[k]) > t_tol) {
                        return false;
                    }
                    if (b_ref.t[k] > t_tol || b_dof.t[k] > t_tol) {
                        if (!phase_inf_j) {
                            const double j_tol = 1e-9 * std::max(std::abs(inp.max_jerk[dof]), std::abs(r * inp.max_jerk[anchor_dof]));
                            if (std::abs(b_dof.j[k] - r * b_ref.j[k]) > j_tol) {
                                return false;
                            }
                        } else if (!phase_inf_a) {
                            const double a_ref_lim = std::max(std::abs(inp.max_acceleration[anchor_dof]), std::abs(inp_min_acceleration[anchor_dof]));
                            const double a_dof_lim = std::max(std::abs(inp.max_acceleration[dof]), std::abs(inp_min_acceleration[dof]));
                            const double a_tol = 1e-9 * std::max(a_dof_lim, std::abs(r) * a_ref_lim);
                            if (std::abs(b_dof.a[k] - r * b_ref.a[k]) > a_tol) {
                                return false;
                            }
                        }
                    }
                }
                return true;
            };

            // Validate limiting_dof (if a Phase follower) into a scratch Profile first so we never clobber it on failure
            Profile p_lim_cand;
            bool has_lim_cand {false};
            if (limiting_is_phase && *limiting_dof != anchor_dof) {
                const size_t ldof = *limiting_dof;
                p_lim_cand.set_boundary(blocks[ldof].p_min);
                const double t_profile_lim = t_sync - p_lim_cand.brake.duration - p_lim_cand.accel.duration;
                p_lim_cand.t = p_anchor.t;
                p_lim_cand.control_signs = p_anchor.control_signs;
                const double r_lim = new_phase_control[ldof];
                if (!brake_collinear(ldof, p_lim_cand.brake, r_lim)
                    || !check_phase_profile(ldof, inp, p_lim_cand, t_profile_lim, ctrl_up * r_lim, ctrl_down * r_lim)
                    || std::abs(p_lim_cand.t_sum.back() + p_lim_cand.brake.duration + p_lim_cand.accel.duration - t_sync) > 1e-9 * std::max(1.0, t_sync)) {
                    return false;
                }
                p_lim_cand.limits = p_anchor.limits;
                has_lim_cand = true;
            }

            bool all_ok {true};
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!inp.enabled[dof] || dof == anchor_dof || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                    continue;
                }
                if (limiting_is_phase && dof == *limiting_dof) {
                    continue;
                }

                Profile& p = profiles[dof];
                cached_s2_valid[dof] = 0;
                p.set_boundary(blocks[dof].p_min);
                const double t_profile = t_sync - p.brake.duration - p.accel.duration;
                p.t = p_anchor.t;
                p.control_signs = p_anchor.control_signs;

                const double r = new_phase_control[dof];
                if (!brake_collinear(dof, p.brake, r)
                    || !check_phase_profile(dof, inp, p, t_profile, ctrl_up * r, ctrl_down * r)
                    || std::abs(p.t_sum.back() + p.brake.duration + p.accel.duration - t_sync) > 1e-9 * std::max(1.0, t_sync)) {
                    all_ok = false;
                    break;
                }
                p.limits = p_anchor.limits;
            }

            if (!all_ok) {
                for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                    if (!inp.enabled[dof] || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                        continue;
                    }
                    if (limiting_is_phase && dof == *limiting_dof) {
                        continue;
                    }
                    cached_s2_valid[dof] = 0;
                    profiles[dof].set_boundary(blocks[dof].p_min);
                }
                return false;
            }

            cached_s2_valid[anchor_dof] = 0;
            profiles[anchor_dof] = p_anchor_cand;
            if (has_lim_cand) {
                cached_s2_valid[*limiting_dof] = 0;
                profiles[*limiting_dof] = p_lim_cand;
            }
            if (limiting_is_phase) {
                limiting_dof_solved = true;
            }
            return true;
        };

        // Fast path: when limiting_dof is a Phase DoF already solved at exact t_sync, try it without Step 2
        if (limiting_is_phase) {
            const size_t lim_dof = *limiting_dof;
            const Profile& p_lim = profiles[lim_dof];
            const double p_lim_dur = p_lim.t_sum.back() + p_lim.brake.duration + p_lim.accel.duration;
            if (std::abs(t_sync - p_lim_dur) <= t_tol) {
                if (try_apply_anchor(lim_dof, p_lim)) {
                    return all_sync_are_phase ? PhaseSyncStatus::AppliedDone : PhaseSyncStatus::AppliedContinue;
                }
            }
        }

        // Canonical permutation-invariant anchor: Phase DoF with largest kinematic magnitude (ensures |r_d| <= 1)
        const bool has_vel = !phase_is_pos || !phase_inf_a;
        const bool has_acc = !phase_inf_j;
        size_t canon_anchor {first_phase_dof};
        double best_mag {-1.0};
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!inp.enabled[dof] || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                continue;
            }
            double mag {0.0};
            if (phase_is_pos) {
                mag = std::max(mag, std::abs(inp.target_position[dof] - inp.current_position[dof]));
            }
            if (has_vel) {
                mag = std::max({mag, std::abs(inp.current_velocity[dof]), std::abs(inp.target_velocity[dof])});
            }
            if (has_acc) {
                mag = std::max({mag, std::abs(inp.current_acceleration[dof]), std::abs(inp.target_acceleration[dof])});
            }
            if (mag > best_mag) {
                best_mag = mag;
                canon_anchor = dof;
            }
        }
        if (best_mag <= eps) {
            return PhaseSyncStatus::NotApplied;
        }

        if (!is_input_collinear(inp, 1.0, canon_anchor)) {
            return PhaseSyncStatus::NotApplied;
        }

        // Try exact Step 1 extremal profiles on canon_anchor when t_sync matches them
        if (std::abs(t_sync - blocks[canon_anchor].t_min) <= t_tol && (!limiting_is_phase || canon_anchor != *limiting_dof)) {
            if (try_apply_anchor(canon_anchor, blocks[canon_anchor].p_min)) {
                return all_sync_are_phase ? PhaseSyncStatus::AppliedDone : PhaseSyncStatus::AppliedContinue;
            }
        } else if (blocks[canon_anchor].a && std::abs(t_sync - blocks[canon_anchor].a->right) <= t_tol) {
            if (try_apply_anchor(canon_anchor, blocks[canon_anchor].a->profile)) {
                return all_sync_are_phase ? PhaseSyncStatus::AppliedDone : PhaseSyncStatus::AppliedContinue;
            }
        } else if (blocks[canon_anchor].b && std::abs(t_sync - blocks[canon_anchor].b->right) <= t_tol) {
            if (try_apply_anchor(canon_anchor, blocks[canon_anchor].b->profile)) {
                return all_sync_are_phase ? PhaseSyncStatus::AppliedDone : PhaseSyncStatus::AppliedContinue;
            }
        }

        // Compute effective collinear limits on canon_anchor by intersecting all Phase DoFs' limits scaled by 1 / r_d
        DofLimits eff = get_dof_limits(canon_anchor, inp);
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!inp.enabled[dof] || dof == canon_anchor || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                continue;
            }
            const double r = new_phase_control[dof];
            if (std::abs(r) <= eps) {
                continue;
            }
            if (r > 0.0) {
                if (phase_is_pos) {
                    if (!std::isinf(inp.max_velocity[dof])) {
                        eff.vMax = std::min(eff.vMax, inp.max_velocity[dof] / r);
                    }
                    if (!std::isinf(inp_min_velocity[dof])) {
                        eff.vMin = std::max(eff.vMin, inp_min_velocity[dof] / r);
                    }
                }
                if (!phase_inf_a) {
                    if (!std::isinf(inp.max_acceleration[dof])) {
                        eff.aMax = std::min(eff.aMax, inp.max_acceleration[dof] / r);
                    }
                    if (!std::isinf(inp_min_acceleration[dof])) {
                        eff.aMin = std::max(eff.aMin, inp_min_acceleration[dof] / r);
                    }
                }
                if (!phase_inf_j && !std::isinf(inp.max_jerk[dof])) {
                    eff.jMax = std::min(eff.jMax, inp.max_jerk[dof] / r);
                }
            } else {
                // Negative collinear ratio flips upper and lower bounds
                if (phase_is_pos) {
                    if (!std::isinf(inp_min_velocity[dof])) {
                        eff.vMax = std::min(eff.vMax, inp_min_velocity[dof] / r);
                    }
                    if (!std::isinf(inp.max_velocity[dof])) {
                        eff.vMin = std::max(eff.vMin, inp.max_velocity[dof] / r);
                    }
                }
                if (!phase_inf_a) {
                    if (!std::isinf(inp_min_acceleration[dof])) {
                        eff.aMax = std::min(eff.aMax, inp_min_acceleration[dof] / r);
                    }
                    if (!std::isinf(inp.max_acceleration[dof])) {
                        eff.aMin = std::max(eff.aMin, inp.max_acceleration[dof] / r);
                    }
                }
                if (!phase_inf_j && !std::isinf(inp.max_jerk[dof])) {
                    eff.jMax = std::min(eff.jMax, inp.max_jerk[dof] / (-r));
                }
            }
        }
        if (eff.vMax == 0.0) { eff.vMax = 0.0; }
        if (eff.vMin == 0.0) { eff.vMin = 0.0; }
        if (eff.aMax == 0.0) { eff.aMax = 0.0; }
        if (eff.aMin == 0.0) { eff.aMin = 0.0; }

        // Guard against degenerate zero effective limits that Step 2 cannot divide by
        if (phase_is_pos) {
            if (!phase_inf_j) {
                if (eff.jMax <= 0.0 || eff.aMax == 0.0 || eff.aMin == 0.0 || (eff.vMax == 0.0 && eff.vMin == 0.0)) {
                    return PhaseSyncStatus::NotApplied;
                }
            } else if (!phase_inf_a) {
                if ((eff.aMax == 0.0 && eff.aMin == 0.0) || (eff.vMax == 0.0 && eff.vMin == 0.0)) {
                    return PhaseSyncStatus::NotApplied;
                }
            } else {
                if (eff.vMax == 0.0 && eff.vMin == 0.0) {
                    return PhaseSyncStatus::NotApplied;
                }
            }
        } else {
            if (!phase_inf_j) {
                if (eff.jMax <= 0.0 || (eff.aMax == 0.0 && eff.aMin == 0.0)) {
                    return PhaseSyncStatus::NotApplied;
                }
            } else {
                if (eff.aMax == 0.0 && eff.aMin == 0.0) {
                    return PhaseSyncStatus::NotApplied;
                }
            }
        }

        Profile p_anchor_storage;
        p_anchor_storage.set_boundary(blocks[canon_anchor].p_min);
        const double t_profile_anchor = t_sync - p_anchor_storage.brake.duration - p_anchor_storage.accel.duration;
        // Do not let a tightened eff.jMax relax canon_anchor's physical initial-state velocity overshoot envelope
        if (phase_is_pos && !phase_inf_j && eff.jMax < inp.max_jerk[canon_anchor]) {
            const double j_orig = inp.max_jerk[canon_anchor];
            const double v0_b = p_anchor_storage.v[0];
            const double a0_b = p_anchor_storage.a[0];
            if (a0_b > 0.0 && std::isfinite(eff.vMax)) {
                const double v_init_max_eff = v0_b + 0.5 * a0_b * (a0_b / eff.jMax);
                const double v_init_max_orig = (j_orig > 0.0 && std::isfinite(j_orig)) ? (v0_b + 0.5 * a0_b * (a0_b / j_orig)) : v0_b;
                const double v_bound = std::max(eff.vMax, v_init_max_orig);
                if (v_init_max_eff > v_bound + 1e-12 * std::max(1.0, std::abs(v_bound))) {
                    return PhaseSyncStatus::NotApplied;
                }
            } else if (a0_b < 0.0 && std::isfinite(eff.vMin)) {
                const double v_init_min_eff = v0_b - 0.5 * a0_b * (a0_b / eff.jMax);
                const double v_init_min_orig = (j_orig > 0.0 && std::isfinite(j_orig)) ? (v0_b - 0.5 * a0_b * (a0_b / j_orig)) : v0_b;
                const double v_bound = std::min(eff.vMin, v_init_min_orig);
                if (v_init_min_eff < v_bound - 1e-12 * std::max(1.0, std::abs(v_bound))) {
                    return PhaseSyncStatus::NotApplied;
                }
            }
        }
        if (t_profile_anchor >= 0.0 && solve_step2_with_limits(canon_anchor, eff, p_anchor_storage, t_profile_anchor)) {
            if (try_apply_anchor(canon_anchor, p_anchor_storage)) {
                return all_sync_are_phase ? PhaseSyncStatus::AppliedDone : PhaseSyncStatus::AppliedContinue;
            }
        }

        return PhaseSyncStatus::NotApplied;
    }

    bool synchronize(std::optional<double> t_min, double& t_sync, std::optional<size_t>& limiting_dof, StandardVector<Profile, DOFs>& profiles, bool discrete_duration, double delta_time, const Vector<bool>& enabled) {
        if (degrees_of_freedom == 0) {
            return false;
        }
        // Check for (degrees_of_freedom == 1 && !t_min && !discrete_duration) is now outside

        // Possible t_syncs are the start times of the intervals and optional t_min
        bool any_interval {false};
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            // Ignore disabled DoFs and DoFs without synchronization here
            if (!enabled[dof] || inp_per_dof_synchronization[dof] == Synchronization::None) {
                possible_t_syncs[dof] = -1.0;
                possible_t_syncs[degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
                possible_t_syncs[2 * degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
                continue;
            }

            possible_t_syncs[dof] = blocks[dof].t_min;
            possible_t_syncs[degrees_of_freedom + dof] = blocks[dof].a ? blocks[dof].a->right : std::numeric_limits<double>::infinity();
            possible_t_syncs[2 * degrees_of_freedom + dof] = blocks[dof].b ? blocks[dof].b->right : std::numeric_limits<double>::infinity();
            any_interval |= blocks[dof].a || blocks[dof].b;
        }
        possible_t_syncs[3 * degrees_of_freedom] = t_min.value_or(std::numeric_limits<double>::infinity());
        any_interval |= t_min.has_value();

        if (discrete_duration) {
            for (auto& possible_t_sync: possible_t_syncs) {
                if (std::isinf(possible_t_sync) || possible_t_sync < 0.0) {
                    continue;
                }
                possible_t_sync = discretize_duration(possible_t_sync, delta_time);
            }
        }

        // Test them in sorted order
        auto idx_end = any_interval ? idx.end() : idx.begin() + static_cast<std::ptrdiff_t>(degrees_of_freedom);
        std::iota(idx.begin(), idx_end, 0);
        std::sort(idx.begin(), idx_end, [&](size_t i, size_t j) { return possible_t_syncs[i] < possible_t_syncs[j]; });

        // Start at last tmin (or worse)
        double t_min_req {0.0};
        if (t_min) {
            if (discrete_duration) {
                const double t_min_disc = possible_t_syncs[3 * degrees_of_freedom];
                const double t_min_tol = std::min(1e-3 * delta_time, 4.0 * eps * std::max(1.0, t_min_disc));
                t_min_req = std::max(0.0, t_min_disc - t_min_tol);
            } else {
                t_min_req = *t_min;
            }
        }
        for (auto i = idx.begin() + static_cast<std::ptrdiff_t>(degrees_of_freedom - 1); i != idx_end; ++i) {
            const double possible_t_sync = possible_t_syncs[*i];
            if (possible_t_sync < 0.0 || possible_t_sync < t_min_req || std::isinf(possible_t_sync)) {
                continue;
            }

            bool is_blocked {false};
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!enabled[dof] || inp_per_dof_synchronization[dof] == Synchronization::None) {
                    continue; // inner dof loop
                }
                if (is_blocked_for_sync(blocks[dof], possible_t_sync, discrete_duration)) {
                    is_blocked = true;
                    break; // inner dof loop
                }
            }
            if (is_blocked) {
                continue;
            }

            t_sync = possible_t_sync;
            if (*i == 3*degrees_of_freedom) { // Optional t_min
                limiting_dof = std::nullopt;
                return true;
            }

            const auto div = std::div(static_cast<long>(*i), static_cast<long>(degrees_of_freedom));
            limiting_dof = static_cast<size_t>(div.rem);
            cached_s2_valid[limiting_dof.value()] = 0;
            switch (div.quot) {
                case 0: {
                    profiles[limiting_dof.value()] = blocks[limiting_dof.value()].p_min;
                } break;
                case 1: {
                    profiles[limiting_dof.value()] = blocks[limiting_dof.value()].a->profile;
                } break;
                case 2: {
                    profiles[limiting_dof.value()] = blocks[limiting_dof.value()].b->profile;
                } break;
            }
            return true;
        }

        return false;
    }

    inline void init_scratch_buffers() {
        if (!cached_s1_key.empty()) {
            std::memset(cached_s1_key.data(), 0, cached_s1_key.size() * sizeof(DofStep1Key));
        }
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            Profile& p = work_profiles[dof];
            p.brake.duration = 0.0;
            p.brake.t = {0.0, 0.0};
            p.brake.j = {0.0, 0.0};
            p.brake.a = {0.0, 0.0};
            p.brake.v = {0.0, 0.0};
            p.brake.p = {0.0, 0.0};
            p.accel.duration = 0.0;
            p.accel.t = {0.0, 0.0};
            p.accel.j = {0.0, 0.0};
            p.accel.a = {0.0, 0.0};
            p.accel.v = {0.0, 0.0};
            p.accel.p = {0.0, 0.0};
        }
    }

public:
    size_t degrees_of_freedom;

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit TargetCalculator(): degrees_of_freedom(DOFs) {
        cached_s1_valid.fill(0);
        cached_s2_valid.fill(0);
        s1_hit_this_call.fill(0);
        init_scratch_buffers();
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit TargetCalculator(size_t dofs): degrees_of_freedom(dofs) {
        blocks.resize(dofs);
        work_profiles.resize(dofs);
        inp_min_velocity.resize(dofs);
        inp_min_acceleration.resize(dofs);
        spatial_scale.resize(dofs);
        time_scale.resize(dofs);
        inp_per_dof_control_interface.resize(dofs);
        inp_per_dof_synchronization.resize(dofs);
        cached_s1_key.resize(dofs);
        cached_s1_valid.resize(dofs, 0);
        cached_s1_spatial_scale.resize(dofs, 1.0);
        cached_s1_time_scale.resize(dofs, 1.0);
        cached_s2_t_profile.resize(dofs, 0.0);
        cached_s2_valid.resize(dofs, 0);
        s1_hit_this_call.resize(dofs, 0);
        new_phase_control.resize(dofs);
        pd.resize(dofs);
        possible_t_syncs.resize(3*dofs+1);
        idx.resize(3*dofs+1);
        init_scratch_buffers();
    }

    //! Reset cached per-DoF Step 1 / Step 2 results
    void reset() {
        std::fill(cached_s1_valid.begin(), cached_s1_valid.end(), uint8_t{0});
        std::fill(cached_s2_valid.begin(), cached_s2_valid.end(), uint8_t{0});
        std::fill(s1_hit_this_call.begin(), s1_hit_this_call.end(), uint8_t{0});
    }

    //! Calculate the time-optimal state-to-state trajectory
    template<bool throw_error>
    Result calculate(const InputParameter<DOFs, CustomVector>& inp, Trajectory<DOFs, CustomVector>& traj, double delta_time, bool& was_interrupted) {
        was_interrupted = false;

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            auto& p = work_profiles[dof];

            inp_min_velocity[dof] = inp.min_velocity ? inp.min_velocity.value()[dof] : -inp.max_velocity[dof];
            inp_min_acceleration[dof] = inp.min_acceleration ? inp.min_acceleration.value()[dof] : -inp.max_acceleration[dof];
            inp_per_dof_control_interface[dof] = inp.per_dof_control_interface ? inp.per_dof_control_interface.value()[dof] : inp.control_interface;
            inp_per_dof_synchronization[dof] = inp.per_dof_synchronization ? inp.per_dof_synchronization.value()[dof] : inp.synchronization;

            if (!inp.enabled[dof]) {
                cached_s1_valid[dof] = 0;
                cached_s2_valid[dof] = 0;
                s1_hit_this_call[dof] = 0;
                p.t = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                p.t_sum = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                p.j = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                p.p.fill(inp.current_position[dof]);
                p.v.fill(inp.current_velocity[dof]);
                p.a.fill(inp.current_acceleration[dof]);
                p.pf = inp.current_position[dof];
                p.vf = inp.current_velocity[dof];
                p.af = inp.current_acceleration[dof];
                p.brake.duration = 0.0;
                p.brake.t = {0.0, 0.0};
                p.brake.j = {0.0, 0.0};
                p.brake.a = {0.0, 0.0};
                p.brake.v = {0.0, 0.0};
                p.brake.p = {0.0, 0.0};
                p.accel.duration = 0.0;
                p.accel.t = {0.0, 0.0};
                p.accel.j = {0.0, 0.0};
                p.accel.a = {0.0, 0.0};
                p.accel.v = {0.0, 0.0};
                p.accel.p = {0.0, 0.0};
                p.direction = Profile::Direction::UP;
                p.limits = Profile::ReachedLimits::NONE;
                p.control_signs = Profile::ControlSigns::UDDU;
                blocks[dof].p_min = p;
                blocks[dof].t_min = 0.0;
                blocks[dof].a = std::nullopt;
                blocks[dof].b = std::nullopt;
                spatial_scale[dof] = 1.0;
                time_scale[dof] = 1.0;
                continue;
            }

            DofStep1Key s1_key;
            std::memset(&s1_key, 0, sizeof(s1_key));
            s1_key.p0 = inp.current_position[dof];
            s1_key.v0 = inp.current_velocity[dof];
            s1_key.a0 = inp.current_acceleration[dof];
            s1_key.pf = inp.target_position[dof];
            s1_key.vf = inp.target_velocity[dof];
            s1_key.af = inp.target_acceleration[dof];
            s1_key.v_max = inp.max_velocity[dof];
            s1_key.v_min = inp_min_velocity[dof];
            s1_key.a_max = inp.max_acceleration[dof];
            s1_key.a_min = inp_min_acceleration[dof];
            s1_key.j_max = inp.max_jerk[dof];
            s1_key.ci = static_cast<uint8_t>(inp_per_dof_control_interface[dof]);
            s1_key.enabled = 1;

            if (cached_s1_valid[dof] && std::memcmp(&s1_key, &cached_s1_key[dof], sizeof(DofStep1Key)) == 0) {
                spatial_scale[dof] = cached_s1_spatial_scale[dof];
                time_scale[dof] = cached_s1_time_scale[dof];
                if constexpr (return_error_at_maximal_duration) {
                    if (!(blocks[dof].p_min.brake.duration <= 7.6e3) || !(blocks[dof].t_min <= 7.6e3)) {
                        cached_s1_valid[dof] = 0;
                        cached_s2_valid[dof] = 0;
                        s1_hit_this_call[dof] = 0;
                        return Result::ErrorTrajectoryDuration;
                    }
                }
                if (!cached_s2_valid[dof]) {
                    p.set_boundary(blocks[dof].p_min);
                }
                s1_hit_this_call[dof] = 1;
                continue;
            }

            s1_hit_this_call[dof] = 0;
            cached_s1_valid[dof] = 0;
            cached_s2_valid[dof] = 0;

            compute_scales(dof, inp, spatial_scale[dof], time_scale[dof]);

            // Calculate brake (if input exceeds or will exceed limits)
            p.accel.duration = 0.0;
            switch (inp_per_dof_control_interface[dof]) {
                case ControlInterface::Position: {
                    if (!std::isinf(inp.max_jerk[dof])) {
                        p.brake.get_position_brake_trajectory(inp.current_velocity[dof], inp.current_acceleration[dof], inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                        // p.accel.get_position_brake_trajectory(inp.target_velocity[dof], inp.target_acceleration[dof], inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                    } else if (!std::isinf(inp.max_acceleration[dof])) {
                        p.brake.get_second_order_position_brake_trajectory(inp.current_velocity[dof], inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof]);
                        // p.accel.get_second_order_position_brake_trajectory(inp.target_velocity[dof], inp.target_acceleration[dof], inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof]);
                    } else {
                        p.brake.duration = 0.0;
                        p.brake.t = {0.0, 0.0};
                        p.brake.j = {0.0, 0.0};
                        p.brake.a = {0.0, 0.0};
                        p.brake.v = {0.0, 0.0};
                        p.brake.p = {0.0, 0.0};
                    }
                    p.set_boundary(inp.current_position[dof], inp.current_velocity[dof], inp.current_acceleration[dof], inp.target_position[dof], inp.target_velocity[dof], inp.target_acceleration[dof]);
                } break;
                case ControlInterface::Velocity: {
                    if (!std::isinf(inp.max_jerk[dof])) {
                        p.brake.get_velocity_brake_trajectory(inp.current_acceleration[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                        // p.accel.get_velocity_brake_trajectory(inp.target_acceleration[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                    } else {
                        p.brake.get_second_order_velocity_brake_trajectory();
                        p.brake.duration = 0.0;
                        p.brake.t = {0.0, 0.0};
                        p.brake.j = {0.0, 0.0};
                        p.brake.a = {0.0, 0.0};
                        p.brake.v = {0.0, 0.0};
                        p.brake.p = {0.0, 0.0};
                        // p.accel.get_second_order_velocity_brake_trajectory();
                    }
                    p.set_boundary_for_velocity(inp.current_position[dof], inp.current_velocity[dof], inp.current_acceleration[dof], inp.target_velocity[dof], inp.target_acceleration[dof]);
                } break;
            }

            // Finalize pre & post-trajectories
            if (!std::isinf(inp.max_jerk[dof])) {
                p.brake.finalize(p.p[0], p.v[0], p.a[0]);
                // p.accel.finalize(p.pf, p.vf, p.af);
            } else if (!std::isinf(inp.max_acceleration[dof])) {
                p.brake.finalize_second_order(p.p[0], p.v[0], p.a[0]);
                // p.accel.finalize_second_order(p.pf, p.vf, p.af);
            }

            if constexpr (return_error_at_maximal_duration) {
                if (!(p.brake.duration <= 7.6e3)) {
                    return Result::ErrorTrajectoryDuration;
                }
            }
            if (!std::isfinite(p.brake.duration)) {
                return Result::ErrorTrajectoryDuration;
            }
            if ((inp_per_dof_control_interface[dof] == ControlInterface::Position && !std::isfinite(p.p[0])) || !std::isfinite(p.v[0]) || !std::isfinite(p.a[0])) {
                return Result::ErrorExecutionTimeCalculation;
            }

            const bool has_zero_limits = is_dof_zero_limited(dof, inp);
            const bool strictly_zero_limited = is_dof_strictly_zero_limited(dof, inp);
            const bool found_profile = solve_step1(dof, inp, p, blocks[dof], strictly_zero_limited);

            if (!found_profile) {
                if (has_zero_limits) {
                    if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("zero limits conflict in step 1, dof: " + std::to_string(dof) + " input: " + inp.to_string());
#else
                        static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                    }
                    return Result::ErrorZeroLimits;

                } else {
                    if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("error in step 1, dof: " + std::to_string(dof) + " input: " + inp.to_string());
#else
                        static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                    }
                    return Result::ErrorExecutionTimeCalculation;
                }
            }

            if constexpr (return_error_at_maximal_duration) {
                if (!(blocks[dof].t_min <= 7.6e3)) {
                    return Result::ErrorTrajectoryDuration;
                }
            }

            std::memcpy(&cached_s1_key[dof], &s1_key, sizeof(DofStep1Key));
            cached_s1_spatial_scale[dof] = spatial_scale[dof];
            cached_s1_time_scale[dof] = time_scale[dof];
            cached_s1_valid[dof] = 1;

            // std::cout << dof << " profile step1: " << blocks[dof].to_string() << std::endl;
        }

        const bool discrete_duration = (inp.duration_discretization == DurationDiscretization::Discrete);
        if (degrees_of_freedom == 1 && !inp.minimum_duration && !discrete_duration) {
            if (!inp.enabled[0]) {
                commit_trajectory(traj, 0.0);
                return Result::Working;
            }
            const double total_duration = blocks[0].t_min;
            if constexpr (return_error_at_maximal_duration) {
                if (!(total_duration <= 7.6e3)) {
                    return Result::ErrorTrajectoryDuration;
                }
            }
            cached_s2_valid[0] = 0;
            work_profiles[0] = blocks[0].p_min;
            commit_trajectory(traj, total_duration);
            return Result::Working;
        }

        bool has_sync_dof {false};
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (inp.enabled[dof] && inp_per_dof_synchronization[dof] != Synchronization::None) {
                has_sync_dof = true;
                break;
            }
        }

        for (size_t resync_attempt = 0; resync_attempt <= degrees_of_freedom; ++resync_attempt) {
            double t_sync {0.0};
            std::optional<size_t> limiting_dof; // The DoF that doesn't need step 2
            if (has_sync_dof) {
                const bool found_synchronization = synchronize(inp.minimum_duration, t_sync, limiting_dof, work_profiles, discrete_duration, delta_time, inp.enabled);
                if (!found_synchronization) {
                    bool has_zero_limits = false;
                    for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                        if (inp.enabled[dof] && is_dof_zero_limited(dof, inp)) {
                            has_zero_limits = true;
                            break;
                        }
                    }

                    if (has_zero_limits) {
                        if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("zero limits conflict with other degrees of freedom in time synchronization " + std::to_string(t_sync));
#else
                            static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                        }
                        return Result::ErrorZeroLimits;

                    } else {
                        if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                            throw RuckigError("error in time synchronization: " + std::to_string(t_sync));
#else
                            static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                        }
                        return Result::ErrorSynchronizationCalculation;
                    }
                }
            } else {
                t_sync = inp.minimum_duration.value_or(0.0);
                if (discrete_duration) {
                    t_sync = discretize_duration(t_sync, delta_time);
                }
            }

            double total_duration = t_sync;
            if constexpr (return_error_at_maximal_duration) {
                if (!(total_duration <= 7.6e3)) {
                    return Result::ErrorTrajectoryDuration;
                }
            }

            // None Synchronization (handled independently without overwriting t_sync or limiting_dof)
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (inp.enabled[dof] && inp_per_dof_synchronization[dof] == Synchronization::None) {
                    if (!discrete_duration) {
                        cached_s2_valid[dof] = 0;
                        work_profiles[dof] = blocks[dof].p_min;
                        if (blocks[dof].t_min > total_duration) {
                            total_duration = blocks[dof].t_min;
                        }
                    } else {
                        bool solved_none {false};
                        double t_dof {std::numeric_limits<double>::infinity()};
                        for (int none_attempt = 0; none_attempt < 2 && !solved_none; ++none_attempt) {
                            std::array<double, 3> cand_t {
                                discretize_duration(blocks[dof].t_min, delta_time),
                                blocks[dof].a ? discretize_duration(blocks[dof].a->right, delta_time) : std::numeric_limits<double>::infinity(),
                                blocks[dof].b ? discretize_duration(blocks[dof].b->right, delta_time) : std::numeric_limits<double>::infinity()
                            };
                            std::sort(cand_t.begin(), cand_t.end());
                            t_dof = std::numeric_limits<double>::infinity();
                            for (double tc : cand_t) {
                                if (!std::isinf(tc) && !is_blocked_for_sync(blocks[dof], tc, true)) {
                                    t_dof = tc;
                                    break;
                                }
                            }
                            if (std::isinf(t_dof)) {
                                if (is_dof_zero_limited(dof, inp)) {
                                    if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                                        throw RuckigError("zero limits conflict in discrete duration for dof: " + std::to_string(dof));
#else
                                        static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                                    }
                                    return Result::ErrorZeroLimits;
                                }
                                if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                                    throw RuckigError("error in discrete duration for dof: " + std::to_string(dof));
#else
                                    static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                                }
                                return Result::ErrorSynchronizationCalculation;
                            }

                            if constexpr (return_error_at_maximal_duration) {
                                if (!(t_dof <= 7.6e3)) {
                                    return Result::ErrorTrajectoryDuration;
                                }
                            }

                            Profile& p = work_profiles[dof];
                            const double t_tol_dof = 4 * eps * std::max(1.0, t_dof);
                            if (std::abs(t_dof - blocks[dof].t_min) <= t_tol_dof) {
                                cached_s2_valid[dof] = 0;
                                p = blocks[dof].p_min;
                                solved_none = true;
                            } else if (blocks[dof].a && std::abs(t_dof - blocks[dof].a->right) <= t_tol_dof) {
                                cached_s2_valid[dof] = 0;
                                p = blocks[dof].a->profile;
                                solved_none = true;
                            } else if (blocks[dof].b && std::abs(t_dof - blocks[dof].b->right) <= t_tol_dof) {
                                cached_s2_valid[dof] = 0;
                                p = blocks[dof].b->profile;
                                solved_none = true;
                            } else {
                                const double t_profile_dof = t_dof - blocks[dof].p_min.brake.duration - blocks[dof].p_min.accel.duration;
                                if (s1_hit_this_call[dof] && cached_s2_valid[dof]
                                    && std::memcmp(&t_profile_dof, &cached_s2_t_profile[dof], sizeof(double)) == 0) {
                                    solved_none = true;
                                } else {
                                    cached_s2_valid[dof] = 0;
                                    p.set_boundary(blocks[dof].p_min);
                                    if (solve_step2(dof, inp, p, t_profile_dof)) {
                                        if (cached_s1_valid[dof]) {
                                            cached_s2_t_profile[dof] = t_profile_dof;
                                            cached_s2_valid[dof] = 1;
                                        }
                                        solved_none = true;
                                    } else if (none_attempt == 0 && !is_dof_strictly_zero_limited(dof, inp) && (!blocks[dof].a || !blocks[dof].b)) {
                                        cached_s1_valid[dof] = 0;
                                        cached_s2_valid[dof] = 0;
                                        s1_hit_this_call[dof] = 0;
                                        p.set_boundary(blocks[dof].p_min);
                                        if (refine_step1_block(dof, inp, p, blocks[dof], t_dof, true)) {
                                            p.set_boundary(blocks[dof].p_min);
                                        } else {
                                            if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                                                throw RuckigError("error in step 2 in dof: " + std::to_string(dof) + " for t sync: " + std::to_string(t_dof) + " input: " + inp.to_string());
#else
                                                static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                                            }
                                            return Result::ErrorSynchronizationCalculation;
                                        }
                                    } else {
                                        if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                                            throw RuckigError("error in step 2 in dof: " + std::to_string(dof) + " for t sync: " + std::to_string(t_dof) + " input: " + inp.to_string());
#else
                                            static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                                        }
                                        return Result::ErrorSynchronizationCalculation;
                                    }
                                }
                            }
                        }
                        if (t_dof > total_duration) {
                            total_duration = t_dof;
                        }
                    }
                }
            }

            if constexpr (return_error_at_maximal_duration) {
                if (!(total_duration <= 7.6e3)) {
                    return Result::ErrorTrajectoryDuration;
                }
            }

            if (total_duration == 0.0) {
                // Copy all profiles for end state
                for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                    if (inp.enabled[dof]) {
                        cached_s2_valid[dof] = 0;
                        work_profiles[dof] = blocks[dof].p_min;
                    }
                }
                commit_trajectory(traj, 0.0);
                return Result::Working;
            }

            if (!has_sync_dof) {
                commit_trajectory(traj, total_duration);
                return Result::Working;
            }

            const double t_tol = 4 * eps * std::max(1.0, t_sync);
            bool limiting_dof_solved {false};
            bool phase_synchronized {false};

            // Phase Synchronization
            const PhaseSyncStatus phase_status = try_phase_synchronization(inp, work_profiles, t_sync, t_tol, limiting_dof, limiting_dof_solved);
            if (phase_status == PhaseSyncStatus::AppliedDone) {
                commit_trajectory(traj, total_duration);
                return Result::Working;
            } else if (phase_status == PhaseSyncStatus::AppliedContinue) {
                phase_synchronized = true;
            }

            // Time Synchronization
            bool need_resync {false};
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!inp.enabled[dof] || inp_per_dof_synchronization[dof] == Synchronization::None) {
                    continue;
                }
                if (phase_synchronized && inp_per_dof_synchronization[dof] == Synchronization::Phase) {
                    continue;
                }
                if (dof == limiting_dof && (!discrete_duration || limiting_dof_solved)) {
                    continue;
                }

                Profile& p = work_profiles[dof];

                double t_target = t_sync;
                if (inp_per_dof_synchronization[dof] == Synchronization::TimeIfNecessary
                    && std::abs(inp.target_velocity[dof]) < eps && std::abs(inp.target_acceleration[dof]) < eps) {
                    t_target = blocks[dof].t_min;
                    if (inp.minimum_duration) {
                        t_target = std::max(t_target, *inp.minimum_duration);
                    }
                    if (discrete_duration) {
                        t_target = discretize_duration(t_target, delta_time);
                    }
                    if (is_blocked_for_sync(blocks[dof], t_target, discrete_duration)) {
                        t_target = t_sync;
                    }
                }

                // Check if the target duration matches an extremal profile calculated in step 1
                // (blocks[dof].t_min, a->right, b->right all include brake and accel durations)
                const double t_tol_dof = 4 * eps * std::max(1.0, t_target);
                if (std::abs(t_target - blocks[dof].t_min) <= t_tol_dof) {
                    cached_s2_valid[dof] = 0;
                    p = blocks[dof].p_min;
                    continue;
                } else if (blocks[dof].a && std::abs(t_target - blocks[dof].a->right) <= t_tol_dof) {
                    cached_s2_valid[dof] = 0;
                    p = blocks[dof].a->profile;
                    continue;
                } else if (blocks[dof].b && std::abs(t_target - blocks[dof].b->right) <= t_tol_dof) {
                    cached_s2_valid[dof] = 0;
                    p = blocks[dof].b->profile;
                    continue;
                }

                const double t_profile = t_target - blocks[dof].p_min.brake.duration - blocks[dof].p_min.accel.duration;
                bool found_time_synchronization {false};
                if (s1_hit_this_call[dof] && cached_s2_valid[dof]
                    && std::memcmp(&t_profile, &cached_s2_t_profile[dof], sizeof(double)) == 0) {
                    found_time_synchronization = true;
                } else {
                    cached_s2_valid[dof] = 0;
                    p.set_boundary(blocks[dof].p_min);
                    found_time_synchronization = solve_step2(dof, inp, p, t_profile);
                    if (found_time_synchronization) {
                        if (cached_s1_valid[dof]) {
                            cached_s2_t_profile[dof] = t_profile;
                            cached_s2_valid[dof] = 1;
                        }
                    }
                }
                if (!found_time_synchronization) {
                    if (resync_attempt < degrees_of_freedom && !is_dof_strictly_zero_limited(dof, inp)
                        && (!blocks[dof].a || !blocks[dof].b)) {
                        cached_s1_valid[dof] = 0;
                        cached_s2_valid[dof] = 0;
                        s1_hit_this_call[dof] = 0;
                        p.set_boundary(blocks[dof].p_min);
                        if (refine_step1_block(dof, inp, p, blocks[dof], t_target, discrete_duration)) {
                            std::fill(cached_s2_valid.begin(), cached_s2_valid.end(), uint8_t{0});
                            for (size_t d = 0; d < degrees_of_freedom; ++d) {
                                if (inp.enabled[d]) {
                                    work_profiles[d].set_boundary(blocks[d].p_min);
                                }
                            }
                            need_resync = true;
                            break;
                        }
                    }
                    if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
                        throw RuckigError("error in step 2 in dof: " + std::to_string(dof) + " for t sync: " + std::to_string(t_target) + " input: " + inp.to_string());
#else
                        static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
                    }
                    return Result::ErrorSynchronizationCalculation;
                }
                // std::cout << dof << " profile step2: " << p.to_string() << std::endl;
            }

            if (!need_resync) {
                commit_trajectory(traj, total_duration);
                return Result::Working;
            }
        }

        if constexpr (throw_error) {
#if RUCKIG_HAS_EXCEPTIONS
            throw RuckigError("error in step 2 resync loop exhausted for input: " + inp.to_string());
#else
            static_assert(!throw_error, "Ruckig: throw_error=true requires C++ exceptions");
#endif
        }
        return Result::ErrorSynchronizationCalculation;
    }

    //! Continue the trajectory calculation
    template<bool throw_error>
    Result continue_calculation(const InputParameter<DOFs, CustomVector>&, Trajectory<DOFs, CustomVector>&, double, bool&) {
        return Result::Error;
    }
};

} // namespace ruckig

#undef RUCKIG_NOINLINE
