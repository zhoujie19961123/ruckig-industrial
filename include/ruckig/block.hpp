#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <string>

#include <ruckig/profile.hpp>


namespace ruckig {

//! Which times are possible for synchronization?
class Block {
    template<size_t N>
    inline static void remove_profile(std::array<Profile, N>& valid_profiles, size_t& valid_profile_counter, size_t index) {
        for (size_t i = index; i < valid_profile_counter - 1; ++i) {
            valid_profiles[i] = valid_profiles[i + 1];
        }
        valid_profile_counter -= 1;
    }

public:
    struct Interval {
        double left, right; // [s]
        Profile profile; // Profile corresponding to right (end) time

        explicit Interval(double left, double right): left(left), right(right) { }

        explicit Interval(const Profile& profile_left, const Profile& profile_right) {
            const double left_duration = profile_left.t_sum.back() + profile_left.brake.duration + profile_left.accel.duration;
            const double right_duration = profile_right.t_sum.back() + profile_right.brake.duration + profile_right.accel.duration;
            if (left_duration < right_duration) {
                left = left_duration;
                right = right_duration;
                profile = profile_right;
            } else {
                left = right_duration;
                right = left_duration;
                profile = profile_left;
            }
        };
    };

    void set_min_profile(const Profile& profile) {
        p_min = profile;
        t_min = p_min.t_sum.back() + p_min.brake.duration + p_min.accel.duration;
        a = std::nullopt;
        b = std::nullopt;
    }

    Profile p_min; // Save min profile so that it doesn't need to be recalculated in Step2
    double t_min; // [s]

    // Max. 2 intervals can be blocked: called a and b with corresponding profiles, order does not matter
    std::optional<Interval> a, b;

    inline static double dedup_time_tol(double t_a, double t_b, double t_scale = 0.0) {
        return 1e-9 * std::max({t_scale, t_a, t_b});
    }

    template<size_t N>
    inline static double profile_time_scale(const std::array<Profile, N>& valid_profiles, size_t count) {
        double t_max {0.0};
        for (size_t k = 0; k < count; ++k) {
            t_max = std::max(t_max, valid_profiles[k].t_sum.back());
        }
        return t_max;
    }

    template<size_t N>
    static bool pair_count5_intervals(const std::array<Profile, N>& valid_profiles, size_t idx_min, std::optional<Interval>& out_a, std::optional<Interval>& out_b) {
        const size_t idx_else_1 = (idx_min + 1) % 5;
        const size_t idx_else_2 = (idx_min + 2) % 5;
        const size_t idx_else_3 = (idx_min + 3) % 5;
        const size_t idx_else_4 = (idx_min + 4) % 5;

        const size_t non_min_up = static_cast<size_t>(valid_profiles[idx_else_1].direction == Profile::Direction::UP)
            + static_cast<size_t>(valid_profiles[idx_else_2].direction == Profile::Direction::UP)
            + static_cast<size_t>(valid_profiles[idx_else_3].direction == Profile::Direction::UP)
            + static_cast<size_t>(valid_profiles[idx_else_4].direction == Profile::Direction::UP);
        if (non_min_up % 2 == 1) {
            return false;
        }

        Interval iv_a(0.0, 0.0);
        Interval iv_b(0.0, 0.0);
        if (non_min_up == 0 || non_min_up == 4) {
            std::array<size_t, 4> rem {idx_else_1, idx_else_2, idx_else_3, idx_else_4};
            std::sort(rem.begin(), rem.end(), [&](size_t lhs, size_t rhs) {
                return valid_profiles[lhs].t_sum.back() < valid_profiles[rhs].t_sum.back();
            });
            iv_a = Interval(valid_profiles[rem[0]], valid_profiles[rem[1]]);
            iv_b = Interval(valid_profiles[rem[2]], valid_profiles[rem[3]]);
        } else if (valid_profiles[idx_else_1].direction == valid_profiles[idx_else_2].direction) {
            iv_a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_2]);
            iv_b = Interval(valid_profiles[idx_else_3], valid_profiles[idx_else_4]);
        } else if (valid_profiles[idx_else_1].direction == valid_profiles[idx_else_3].direction) {
            iv_a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_3]);
            iv_b = Interval(valid_profiles[idx_else_2], valid_profiles[idx_else_4]);
        } else {
            iv_a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_4]);
            iv_b = Interval(valid_profiles[idx_else_2], valid_profiles[idx_else_3]);
        }

        if (iv_b.left < iv_a.left || (iv_b.left == iv_a.left && iv_b.right < iv_a.right)) {
            std::swap(iv_a, iv_b);
        }

        const double t_min_val = valid_profiles[idx_min].t_sum.back() + valid_profiles[idx_min].brake.duration + valid_profiles[idx_min].accel.duration;
        if (iv_a.left < t_min_val && iv_a.right >= t_min_val) {
            iv_a.left = t_min_val;
        }
        if (iv_b.left < t_min_val && iv_b.right >= t_min_val) {
            iv_b.left = t_min_val;
        }

        if (iv_b.left < iv_a.right) {
            const double overlap = iv_a.right - iv_b.left;
            const double t_scale = std::max(profile_time_scale<N>(valid_profiles, 5), t_min_val);
            const double tol = dedup_time_tol(iv_a.right, iv_b.left, t_scale);
            if (overlap > tol) {
                return false;
            }
            iv_b.left = std::min(iv_b.right, iv_a.right);
        }

        out_a = iv_a;
        out_b = iv_b;
        return true;
    }

    template<size_t N>
    static size_t choose_count5_min_idx(const std::array<Profile, N>& valid_profiles) {
        std::array<size_t, 5> ord {0, 1, 2, 3, 4};
        std::sort(ord.begin(), ord.end(), [&](size_t lhs, size_t rhs) {
            return valid_profiles[lhs].t_sum.back() < valid_profiles[rhs].t_sum.back();
        });

        size_t non_min_up {0};
        for (size_t k = 1; k < 5; ++k) {
            if (valid_profiles[ord[k]].direction == Profile::Direction::UP) {
                ++non_min_up;
            }
        }
        if (non_min_up % 2 == 0) {
            return ord[0];
        }

        // If the minimum cluster contains an opposite-direction profile within tolerance
        // (e.g. a.left jittered slightly below t_min), pick the representative yielding even parity.
        const double t0 = valid_profiles[ord[0]].t_sum.back();
        const double t_scale = valid_profiles[ord[4]].t_sum.back();
        for (size_t k = 1; k < 5; ++k) {
            const double tk = valid_profiles[ord[k]].t_sum.back();
            const double tol = dedup_time_tol(t0, tk, t_scale);
            if (std::abs(tk - t0) > tol) {
                break;
            }
            if (valid_profiles[ord[k]].direction != valid_profiles[ord[0]].direction) {
                return ord[k];
            }
        }
        return ord[0];
    }

    //! Check whether a count==3 profile set contains an opposite-direction seam duplicate
    template<size_t N>
    static bool has_count3_mixed_seam(const std::array<Profile, N>& valid_profiles) {
        const double t_scale = profile_time_scale<N>(valid_profiles, 3);
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = i + 1; j < 3; ++j) {
                if (valid_profiles[i].direction == valid_profiles[j].direction) {
                    continue;
                }
                const double ti = valid_profiles[i].t_sum.back();
                const double tj = valid_profiles[j].t_sum.back();
                const double tol = dedup_time_tol(ti, tj, t_scale);
                if (std::abs(ti - tj) <= tol) {
                    return true;
                }
            }
        }
        return false;
    }

    //! Check whether a count==5 profile set still contains spurious seam/excess duplicates
    //! (odd non-min direction parity, overlapping direction-paired intervals, >=2 mixed-direction
    //! seam duplicates, duplicated t_min with >=2 total duplicates, or reduction from count>5 onto
    //! <=3 distinct timestamps), while preserving legitimate single-touching boundaries (4 clusters,
    //! even parity, disjoint intervals) and dual tangency folds.
    template<size_t N>
    static bool needs_count5_deduplication(const std::array<Profile, N>& valid_profiles, bool collapse_3_clusters) {
        std::array<size_t, 5> ord {0, 1, 2, 3, 4};
        std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) {
            return valid_profiles[a].t_sum.back() < valid_profiles[b].t_sum.back();
        });

        const size_t idx_min = choose_count5_min_idx<N>(valid_profiles);
        std::optional<Interval> test_a, test_b;
        if (!pair_count5_intervals<N>(valid_profiles, idx_min, test_a, test_b)) {
            return true;
        }

        size_t num_clusters {0};
        size_t min_cluster_size {0};
        size_t mixed_redundant {0};
        const double t_scale = valid_profiles[ord[4]].t_sum.back();
        size_t i {0};
        while (i < 5) {
            const bool first_cluster = (i == 0);
            bool has_up = (valid_profiles[ord[i]].direction == Profile::Direction::UP);
            bool has_down = !has_up;
            size_t j = i + 1;
            while (j < 5) {
                const double t_prev = valid_profiles[ord[j - 1]].t_sum.back();
                const double t_cur = valid_profiles[ord[j]].t_sum.back();
                const double tol = dedup_time_tol(t_prev, t_cur, t_scale);
                if (std::abs(t_cur - t_prev) > tol) {
                    break;
                }
                if (valid_profiles[ord[j]].direction == Profile::Direction::UP) {
                    has_up = true;
                } else {
                    has_down = true;
                }
                ++j;
            }
            const size_t csize = j - i;
            if (first_cluster) {
                min_cluster_size = csize;
            }
            if (has_up && has_down && csize >= 2) {
                mixed_redundant += (csize - 1);
            }
            ++num_clusters;
            i = j;
        }

        const size_t total_redundant = 5 - num_clusters;
        return mixed_redundant >= 2
            || (min_cluster_size >= 2 && total_redundant >= 2)
            || (collapse_3_clusters && num_clusters <= 3 && total_redundant >= 2);
    }

    struct ClusterStats {
        size_t num_clusters {0};
        size_t min_cluster_size {0};
    };

    template<size_t N>
    static ClusterStats analyze_time_clusters(const std::array<Profile, N>& valid_profiles, size_t count) {
        if (count == 0) {
            return {};
        }
        std::array<double, N> ts;
        for (size_t k = 0; k < count; ++k) {
            ts[k] = valid_profiles[k].t_sum.back();
        }
        std::sort(ts.begin(), ts.begin() + static_cast<std::ptrdiff_t>(count));
        size_t clusters {1};
        size_t min_size {1};
        bool in_first {true};
        const double t_scale = ts[count - 1];
        for (size_t k = 1; k < count; ++k) {
            const double tol = dedup_time_tol(ts[k - 1], ts[k], t_scale);
            if (std::abs(ts[k] - ts[k - 1]) > tol) {
                ++clusters;
                in_first = false;
            } else if (in_first) {
                ++min_size;
            }
        }
        return {clusters, min_size};
    }

    //! Deduplicate excess/even numerical duplicate profiles in-place (zero heap allocation).
    //! Preserves direction parity of non-minimal profiles so Block::calculate_block(5) pairs
    //! same-direction endpoints without creating overlapping intervals.
    template<size_t N>
    static void deduplicate_even_profiles(std::array<Profile, N>& valid_profiles, size_t& count) {
        const bool started_over_5 = (count > 5);
        const ClusterStats init_stats = started_over_5 ? analyze_time_clusters<N>(valid_profiles, count) : ClusterStats{};
        const bool collapse_3_clusters = started_over_5 && init_stats.num_clusters == 3 && init_stats.min_cluster_size >= 2;
        const bool allow_pair_cancel = !collapse_3_clusters;
        bool cancelled_seam_pair {false};
        while (count > 5 || (count >= 4 && count % 2 == 0) || (count == 5 && needs_count5_deduplication<N>(valid_profiles, collapse_3_clusters)) || (count == 3 && has_count3_mixed_seam<N>(valid_profiles))) {
            size_t idx_min = 0;
            double t_scale = valid_profiles[0].t_sum.back();
            for (size_t k = 1; k < count; ++k) {
                const double tk = valid_profiles[k].t_sum.back();
                if (tk < valid_profiles[idx_min].t_sum.back()) {
                    idx_min = k;
                }
                if (tk > t_scale) {
                    t_scale = tk;
                }
            }
            const double t_min_val = valid_profiles[idx_min].t_sum.back();
            auto in_min_cluster = [&](size_t k) {
                const double tk = valid_profiles[k].t_sum.back();
                const double tol = dedup_time_tol(t_min_val, tk, t_scale);
                return std::abs(tk - t_min_val) <= tol;
            };
            size_t min_cluster_size {0};
            for (size_t k = 0; k < count; ++k) {
                if (in_min_cluster(k)) {
                    ++min_cluster_size;
                }
            }

            size_t best_i {count};
            size_t best_j {count};
            double best_diff {std::numeric_limits<double>::infinity()};

            // Prefer collapsing an opposite-direction duplicate at t_min first so a real t_min
            // stays singular even if a non-min seam happens to have a slightly smaller diff.
            for (size_t i = 0; i < count; ++i) {
                for (size_t j = i + 1; j < count; ++j) {
                    if (!in_min_cluster(i) && !in_min_cluster(j)) {
                        continue;
                    }
                    if (valid_profiles[i].direction == valid_profiles[j].direction) {
                        continue;
                    }
                    const double ti = valid_profiles[i].t_sum.back();
                    const double tj = valid_profiles[j].t_sum.back();
                    const double diff = std::abs(ti - tj);
                    const double tol = dedup_time_tol(ti, tj, t_scale);
                    if (diff <= tol && diff < best_diff) {
                        best_diff = diff;
                        best_i = i;
                        best_j = j;
                    }
                }
            }

            // For even count > 5 with singular t_min, peel a same-direction duplicate from a
            // non-min cluster of size >= 3 before splitting a clean size-2 seam pair.
            if (best_j == count && count > 5 && (count % 2 == 0) && init_stats.min_cluster_size == 1) {
                std::array<size_t, N> ord {};
                for (size_t k = 0; k < count; ++k) {
                    ord[k] = k;
                }
                std::sort(ord.begin(), ord.begin() + static_cast<std::ptrdiff_t>(count), [&](size_t lhs, size_t rhs) {
                    return valid_profiles[lhs].t_sum.back() < valid_profiles[rhs].t_sum.back();
                });
                size_t non_min_up {0}, non_min_down {0};
                for (size_t k = 0; k < count; ++k) {
                    if (k == idx_min) {
                        continue;
                    }
                    if (valid_profiles[k].direction == Profile::Direction::UP) {
                        ++non_min_up;
                    } else {
                        ++non_min_down;
                    }
                }
                size_t remove_dup_idx {count};
                size_t cs {0};
                while (cs < count) {
                    size_t ce = cs + 1;
                    while (ce < count) {
                        const double t_prev = valid_profiles[ord[ce - 1]].t_sum.back();
                        const double t_cur = valid_profiles[ord[ce]].t_sum.back();
                        const double tol = dedup_time_tol(t_prev, t_cur, t_scale);
                        if (std::abs(t_cur - t_prev) > tol) {
                            break;
                        }
                        ++ce;
                    }
                    if (ce - cs >= 3 && !in_min_cluster(ord[cs])) {
                        size_t up_idx {count}, down_idx {count};
                        size_t up_cnt {0}, down_cnt {0};
                        for (size_t m = cs; m < ce; ++m) {
                            const size_t idx = ord[m];
                            if (valid_profiles[idx].direction == Profile::Direction::UP) {
                                up_idx = idx;
                                ++up_cnt;
                            } else {
                                down_idx = idx;
                                ++down_cnt;
                            }
                        }
                        if (up_cnt >= 2 && (non_min_up % 2 == 1 || down_cnt < 2)) {
                            remove_dup_idx = up_idx;
                            break;
                        }
                        if (down_cnt >= 2) {
                            remove_dup_idx = down_idx;
                            break;
                        }
                    }
                    cs = ce;
                }
                if (remove_dup_idx < count) {
                    remove_profile<N>(valid_profiles, count, remove_dup_idx);
                    continue;
                }
            }

            // Next prefer removing an opposite-direction seam duplicate (e.g. UP_ACC0 / DOWN_ACC1)
            if (best_j == count) {
                for (size_t i = 0; i < count; ++i) {
                    for (size_t j = i + 1; j < count; ++j) {
                        if (valid_profiles[i].direction == valid_profiles[j].direction) {
                            continue;
                        }
                        const double ti = valid_profiles[i].t_sum.back();
                        const double tj = valid_profiles[j].t_sum.back();
                        const double diff = std::abs(ti - tj);
                        const double tol = dedup_time_tol(ti, tj, t_scale);
                        if (diff <= tol && diff < best_diff) {
                            best_diff = diff;
                            best_i = i;
                            best_j = j;
                        }
                    }
                }
            }

            // Fallback: check same-direction identical duplicates (not used for count==3)
            if (best_j == count && count != 3) {
                for (size_t i = 0; i < count; ++i) {
                    for (size_t j = i + 1; j < count; ++j) {
                        const double ti = valid_profiles[i].t_sum.back();
                        const double tj = valid_profiles[j].t_sum.back();
                        const double diff = std::abs(ti - tj);
                        const double tol = dedup_time_tol(ti, tj, t_scale);
                        if (diff <= tol && diff < best_diff) {
                            best_diff = diff;
                            best_i = i;
                            best_j = j;
                        }
                    }
                }
            }

            if (best_j == count) {
                break;
            }

            // Decide whether to cancel a non-min opposite-direction seam pair as a degenerate 2-root crossing,
            // or remove a single duplicate member.
            size_t remove_idx = best_j;

            if (best_i == idx_min) {
                remove_idx = best_j;
            } else if (best_j == idx_min) {
                remove_idx = best_i;
            } else if (valid_profiles[best_i].direction != valid_profiles[best_j].direction) {
                // Keep direction parity of non-min profiles even so calculate_block(5) pairs same-direction intervals
                size_t dir_i_other {0};
                size_t dir_j_other {0};
                for (size_t k = 0; k < count; ++k) {
                    if (k == idx_min) {
                        continue;
                    }
                    if (valid_profiles[k].direction == valid_profiles[best_i].direction) {
                        ++dir_i_other;
                    } else {
                        ++dir_j_other;
                    }
                }
                const bool i_odd = (dir_i_other % 2 == 1);
                const bool j_odd = (dir_j_other % 2 == 1);
                if (allow_pair_cancel && !in_min_cluster(best_i) && !in_min_cluster(best_j)
                    && ((count >= 7 && (count % 2 == 1) && i_odd == j_odd)
                        || (count == 5 && (!i_odd && !j_odd))
                        || (count == 5 && cancelled_seam_pair && i_odd == j_odd)
                        || (count == 3 && cancelled_seam_pair))) {
                    // best_i < best_j by loop construction: erase higher index first
                    remove_profile<N>(valid_profiles, count, best_j);
                    remove_profile<N>(valid_profiles, count, best_i);
                    cancelled_seam_pair = true;
                    continue;
                }
                if (count == 5 && min_cluster_size == 1 && i_odd && j_odd) {
                    // Illegal 3+1 odd non-min parity with singular t_min: remove the minority
                    // direction (leaving 3+0 same-direction non-min profiles) and stop so
                    // count==4 cannot silently consume a separate same-direction fold into 3.
                    remove_idx = (dir_i_other < dir_j_other) ? best_i : best_j;
                    remove_profile<N>(valid_profiles, count, remove_idx);
                    break;
                }
                if (i_odd && !j_odd) {
                    remove_idx = best_i;
                } else if (j_odd && !i_odd) {
                    remove_idx = best_j;
                } else {
                    remove_idx = (valid_profiles[best_i].t_sum.back() <= valid_profiles[best_j].t_sum.back()) ? best_j : best_i;
                }
            } else {
                remove_idx = (valid_profiles[best_i].t_sum.back() <= valid_profiles[best_j].t_sum.back()) ? best_j : best_i;
            }

            remove_profile<N>(valid_profiles, count, remove_idx);
        }
    }

    template<size_t N, bool numerical_robust = true>
    static bool calculate_block(Block& block, std::array<Profile, N>& valid_profiles, size_t valid_profile_counter) {
        // std::cout << "---\n " << valid_profile_counter << std::endl;
        // for (size_t i = 0; i < valid_profile_counter; ++i) {
        //     std::cout << valid_profiles[i].t_sum.back() << " " << valid_profiles[i].to_string() << std::endl;
        // }

        if (valid_profile_counter == 1) {
            block.set_min_profile(valid_profiles[0]);
            return true;

        } else if (valid_profile_counter == 2) {
            const double t0 = valid_profiles[0].t_sum.back();
            const double t1 = valid_profiles[1].t_sum.back();
            if (std::abs(t0 - t1) <= 8 * std::numeric_limits<double>::epsilon() * std::max(t0, t1)) {
                block.set_min_profile(valid_profiles[0]);
                return true;
            }

            if constexpr (numerical_robust) {
                const size_t idx_min = (t0 < t1) ? 0 : 1;
                const size_t idx_else_1 = (idx_min + 1) % 2;

                block.set_min_profile(valid_profiles[idx_min]);
                block.a = Interval(valid_profiles[idx_min], valid_profiles[idx_else_1]);
                return true;
            }

        // Only happens due to numerical issues
        } else if (valid_profile_counter == 4) {
            std::sort(valid_profiles.begin(), valid_profiles.begin() + 4, [](const Profile& lhs, const Profile& rhs) {
                return lhs.t_sum.back() < rhs.t_sum.back();
            });
            // Find "identical" profiles using scale-aware relative tolerance
            const double t0 = valid_profiles[0].t_sum.back();
            const double t1 = valid_profiles[1].t_sum.back();
            const double t2 = valid_profiles[2].t_sum.back();
            const double t3 = valid_profiles[3].t_sum.back();
            const double t_scale = t3;
            constexpr double eps = std::numeric_limits<double>::epsilon();
            if (std::abs(t0 - t1) <= 32 * eps * t_scale && valid_profiles[0].direction != valid_profiles[1].direction) {
                remove_profile<N>(valid_profiles, valid_profile_counter, 1);
            } else if (std::abs(t1 - t2) <= 32 * eps * t_scale && valid_profiles[1].direction != valid_profiles[2].direction) {
                remove_profile<N>(valid_profiles, valid_profile_counter, 2);
            } else if (std::abs(t2 - t3) <= 256 * eps * t_scale && valid_profiles[2].direction != valid_profiles[3].direction) {
                remove_profile<N>(valid_profiles, valid_profile_counter, 3);
            } else if (std::abs(t0 - t3) <= 256 * eps * t_scale && valid_profiles[0].direction != valid_profiles[3].direction) {
                remove_profile<N>(valid_profiles, valid_profile_counter, 3);
            } else {
                return false;
            }

        } else if (valid_profile_counter % 2 == 0) {
            return false;
        }

        // Find index of fastest profile (for count==5, allow min-cluster representative that preserves even parity)
        size_t idx_min {0};
        if (valid_profile_counter == 5) {
            idx_min = choose_count5_min_idx<N>(valid_profiles);
        } else {
            const auto idx_min_it = std::min_element(valid_profiles.cbegin(), valid_profiles.cbegin() + static_cast<std::ptrdiff_t>(valid_profile_counter), [](const Profile& a, const Profile& b) { return a.t_sum.back() < b.t_sum.back(); });
            idx_min = static_cast<size_t>(std::distance(valid_profiles.cbegin(), idx_min_it));
        }

        block.set_min_profile(valid_profiles[idx_min]);

        if (valid_profile_counter == 3) {
            const size_t idx_else_1 = (idx_min + 1) % 3;
            const size_t idx_else_2 = (idx_min + 2) % 3;

            block.a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_2]);
            return true;

        } else if (valid_profile_counter == 5) {
            return pair_count5_intervals<N>(valid_profiles, idx_min, block.a, block.b);
        }

        return false;
    }

    inline bool is_blocked(double t) const {
        return (t < t_min) || (a && a->left < t && t < a->right) || (b && b->left < t && t < b->right);
    }

    const Profile& get_profile(double t) const {
        const Interval* best_iv = nullptr;
        if (a && std::isfinite(a->right) && t >= a->right) {
            best_iv = &(*a);
        }
        if (b && std::isfinite(b->right) && t >= b->right && (!best_iv || b->right >= best_iv->right)) {
            best_iv = &(*b);
        }
        return best_iv ? best_iv->profile : p_min;
    }

    std::string to_string() const {
        std::string result = "[" + std::to_string(t_min) + " ";
        if (a) {
            result += std::to_string(a->left) + "] [" + std::to_string(a->right) + " ";
        }
        if (b) {
            result += std::to_string(b->left) + "] [" + std::to_string(b->right) + " ";
        }
        return result + "-";
    }
};

} // namespace ruckig
