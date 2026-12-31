#pragma once

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <limits>


namespace ruckig {

template<typename T>
inline T pow2(T v) {
    return v * v;
}


namespace roots {

// Use own set class on stack for real-time capability
template<typename T, size_t N>
class Set {
protected:
    using Container = typename std::array<T, N>;
    using iterator = typename Container::iterator;

    Container data;
    size_t size {0};

public:
    // Sort when accessing the elements
    const iterator begin() {
        std::sort(data.begin(), data.begin() + size);
        return data.begin();
    }

    const iterator end() {
        return data.begin() + size;
    }

    void insert(T value) {
        data[size] = value;
        ++size;
    }
};


// Set that only inserts positive values
template<typename T, size_t N>
class PositiveSet: public Set<T, N> {
public:
    void insert(T value) {
        if (value >= 0) {
            Set<T, N>::insert(value);
        }
    }
};


//! Calculate all roots of a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 3> solve_cubic(double a, double b, double c, double d) {
    PositiveSet<double, 3> roots;

    const double aa = std::abs(a);
    const double ba = std::abs(b);
    const double ca = std::abs(c);
    const double da = std::abs(d);
    if (!(aa <= 1e4 && ba <= 1e4 && ca <= 1e4 && da <= 1e4 && (aa >= 1e-4 || ba >= 1e-4 || ca >= 1e-4 || da >= 1e-4))) {
        if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d)) {
            return roots;
        }
        const double max_c = std::max({aa, ba, ca, da});
        if (max_c == 0.0) {
            roots.insert(0.0);
            return roots;
        }
        if (max_c < 1e-4 || max_c > 1e4) {
            int ce {0};
            std::frexp(max_c, &ce);
            a = std::ldexp(a, -ce);
            b = std::ldexp(b, -ce);
            c = std::ldexp(c, -ce);
            d = std::ldexp(d, -ce);
        }
    }

    const double a1 = std::abs(a);
    const double b1 = std::abs(b);
    const double c1 = std::abs(c);
    const double d1 = std::abs(d);
    int x_exp {0};
    if (a1 >= DBL_EPSILON) {
        if (!(b1 <= 1e2 * a1 && c1 <= 1e4 * a1 && d1 <= 1e6 * a1 && (b1 >= 1e-2 * a1 || c1 >= 1e-4 * a1 || d1 >= 1e-6 * a1))) {
            const double s = std::max({b1 / a1, std::sqrt(c1 / a1), std::cbrt(d1 / a1)});
            if (s == 0.0) {
                roots.insert(0.0);
                return roots;
            }
            if (std::isfinite(s) && (s < 1e-2 || s > 1e2)) {
                std::frexp(s, &x_exp);
                x_exp = std::min(std::max(x_exp, -250), 250);
                b = std::ldexp(b, -x_exp);
                c = std::ldexp(c, -2 * x_exp);
                d = std::ldexp(d, -3 * x_exp);
            }
        }
    } else if (b1 >= DBL_EPSILON) {
        if (!(c1 <= 1e2 * b1 && d1 <= 1e4 * b1 && (c1 >= 1e-2 * b1 || d1 >= 1e-4 * b1))) {
            const double s = std::max(c1 / b1, std::sqrt(d1 / b1));
            if (s == 0.0) {
                roots.insert(0.0);
                return roots;
            }
            if (std::isfinite(s) && (s < 1e-2 || s > 1e2)) {
                std::frexp(s, &x_exp);
                x_exp = std::min(std::max(x_exp, -250), 250);
                c = std::ldexp(c, -x_exp);
                d = std::ldexp(d, -2 * x_exp);
            }
        }
    }

    auto insert_root = [&](double u) {
        const double x = (x_exp == 0) ? u : std::ldexp(u, x_exp);
        if (std::isfinite(x)) {
            roots.insert(x);
        }
    };

    if (std::abs(d) < DBL_EPSILON) {
        // First solution is x = 0
        roots.insert(0.0);

        // Converting to a quadratic equation
        d = c;
        c = b;
        b = a;
        a = 0.0;
    }

    if (std::abs(a) < DBL_EPSILON) {
        if (std::abs(b) < DBL_EPSILON) {
            // Linear equation
            if (std::abs(c) > DBL_EPSILON) {
                insert_root(-d / c);
            }

        } else {
            // Quadratic equation
            const double discriminant = c * c - 4 * b * d;
            const double disc_eps = 16.0 * DBL_EPSILON * (c * c + 4.0 * std::abs(b * d));
            if (discriminant >= -disc_eps) {
                const double inv2b = 1.0 / (2 * b);
                const double y = std::sqrt(std::max(0.0, discriminant));
                insert_root((-c + y) * inv2b);
                insert_root((-c - y) * inv2b);
            }
        }

    } else {
        // Cubic equation
        const double inva = 1.0 / a;
        const double invaa = inva * inva;
        const double bb = b * b;
        const double bover3a = b * inva / 3;
        const double p = (a * c - bb / 3) * invaa;
        const double halfq = (2 * bb * b - 9 * a * b * c + 27 * a * a * d) / 54 * invaa * inva;
        const double p3_over_27 = p * p * p / 27;
        const double halfq2 = halfq * halfq;
        const double yy = p3_over_27 + halfq2;
        const double yy_eps = std::max(std::numeric_limits<double>::min(), 16.0 * DBL_EPSILON * (std::abs(p3_over_27) + halfq2));

        constexpr double cos120 = -0.50;
        constexpr double sin120 = 0.866025403784438646764;

        if (yy > yy_eps) {
            // Sqrt is positive: one real solution
            const double y = std::sqrt(yy);
            const double uuu = -halfq + y;
            const double vvv = -halfq - y;
            const double www = std::abs(uuu) > std::abs(vvv) ? uuu : vvv;
            const double w = std::cbrt(www);
            insert_root(w - p / (3 * w) - bover3a);
        } else if (yy < -yy_eps) {
            // Sqrt is negative: three real solutions
            const double x = -halfq;
            const double y = std::sqrt(-yy);
            // Convert to polar form without scale-dependent x threshold
            const double theta = std::atan2(y, x) / 3;
            const double r = 2 * std::cbrt(std::hypot(x, y));
            // Convert to complex coordinate
            const double ux = std::cos(theta) * r;
            const double uyi = std::sin(theta) * r;

            insert_root(ux - bover3a);
            insert_root(ux * cos120 - uyi * sin120 - bover3a);
            insert_root(ux * cos120 + uyi * sin120 - bover3a);
        } else {
            // Sqrt is zero: two real solutions
            const double www = -halfq;
            const double w = 2 * std::cbrt(www);

            insert_root(w - bover3a);
            insert_root(w * cos120 - bover3a);
        }
    }
    return roots;
}

// Solve resolvent eqaution of corresponding Quartic equation
// The input x must be of length 3
// Number of zeros are returned
inline int solve_resolvent(std::array<double, 3>& x, double a, double b, double c) {
    constexpr double cos120 = -0.50;
    constexpr double sin120 = 0.866025403784438646764;

    a /= 3;
    const double a2 = a * a;
    double q = a2 - b / 3;
    const double r = (a * (2 * a2 - b) + c) / 2;
    const double r2 = r * r;
    const double q3 = q * q * q;

    if (r2 < q3) {
        const double qsqrt = std::sqrt(q);
        const double t = std::min(std::max(r / (q * qsqrt), -1.0), 1.0);
        q = -2 * qsqrt;

        const double theta = std::acos(t) / 3;
        const double ux = std::cos(theta) * q;
        const double uyi = std::sin(theta) * q;
        x[0] = ux - a;
        x[1] = ux * cos120 - uyi * sin120 - a;
        x[2] = ux * cos120 + uyi * sin120 - a;
        return 3;

    } else {
        double A = -std::cbrt(std::abs(r) + std::sqrt(r2 - q3));
        if (r < 0.0) {
            A = -A;
        }
        const double B = (0.0 == A ? 0.0 : q / A);

        x[0] = (A + B) - a;
        x[1] = -(A + B) / 2 - a;
        x[2] = std::sqrt(3) * (A - B) / 2;
        if (std::abs(x[2]) < DBL_EPSILON) {
            x[2] = x[1];
            return 2;
        }

        return 1;
    }
}

//! Calculate all roots of the monic quartic equation: x^4 + a*x^3 + b*x^2 + c*x + d = 0 (unit-scale core)
inline PositiveSet<double, 4> solve_quart_monic_unit(double a, double b, double c, double d) {
    PositiveSet<double, 4> roots;

    if (std::abs(d) < DBL_EPSILON) {
        if (std::abs(c) < DBL_EPSILON) {
            roots.insert(0.0);

            const double D = a * a - 4 * b;
            if (std::abs(D) < DBL_EPSILON) {
                roots.insert(-a / 2);
            } else if (D > 0.0) {
                const double sqrtD = std::sqrt(D);
                roots.insert((-a - sqrtD) / 2);
                roots.insert((-a + sqrtD) / 2);
            }
            return roots;
        }

        if (std::abs(a) < DBL_EPSILON && std::abs(b) < DBL_EPSILON) {
            roots.insert(0.0);
            roots.insert(-std::cbrt(c));
            return roots;
        }
    }

    // Exact scale-invariant quadruple-root check: (x + a/4)^4
    {
        const double a2 = a * a;
        const double a3 = a2 * a;
        const double a4 = a2 * a2;
        const double b_dep = b - 0.375 * a2;
        const double c_dep = c - 0.5 * a * b + 0.125 * a3;
        const double d_dep = d - 0.25 * a * c + 0.0625 * a2 * b - (3.0 / 256.0) * a4;
        const double b_sc = std::abs(b) + a2;
        const double c_sc = std::abs(c) + std::abs(a * b) + std::abs(a3);
        const double d_sc = std::abs(d) + std::abs(a * c) + a2 * std::abs(b) + a4;
        if (std::abs(b_dep) <= 32.0 * DBL_EPSILON * b_sc
            && std::abs(c_dep) <= 32.0 * DBL_EPSILON * c_sc
            && std::abs(d_dep) <= 32.0 * DBL_EPSILON * d_sc) {
            roots.insert(-0.25 * a);
            return roots;
        }
    }

    const double a3 = -b;
    const double b3 = std::fma(a, c, -4.0 * d);
    const double c3 = std::fma(std::fma(-a, a, 4.0 * b), d, -c * c);

    std::array<double, 3> x3;
    const int number_zeroes = solve_resolvent(x3, a3, b3, c3);

    double y = x3[0];
    // Choosing Y with maximal absolute value.
    if (number_zeroes != 1) {
        if (std::abs(x3[1]) > std::abs(y)) {
            y = x3[1];
        }
        if (std::abs(x3[2]) > std::abs(y)) {
            y = x3[2];
        }
    }

    // Polish resolvent cubic root y^3 + a3*y^2 + b3*y + c3 = 0
    for (int iter = 0; iter < 2; ++iter) {
        const double gy = std::fma(std::fma(y + a3, y, b3), y, c3);
        const double dgy = std::fma(3.0 * y + 2.0 * a3, y, b3);
        const double dgy_sc = 3.0 * y * y + 2.0 * std::abs(a3 * y) + std::abs(b3);
        if (!std::isfinite(gy) || std::abs(dgy) <= 16.0 * DBL_EPSILON * dgy_sc) {
            break;
        }
        const double y_new = y - gy / dgy;
        if (!std::isfinite(y_new) || y_new == y) {
            break;
        }
        y = y_new;
    }

    double q1, q2, p1, p2;

    double D = std::fma(y, y, -4.0 * d);
    const double eps_d1 = std::max(std::numeric_limits<double>::min(), 32.0 * DBL_EPSILON * (y * y + 4.0 * std::abs(d)));
    if (std::abs(D) <= eps_d1) {
        q1 = q2 = y / 2;
        D = std::fma(a, a, -4.0 * (b - y));
        const double eps_d2 = std::max(std::numeric_limits<double>::min(), 32.0 * DBL_EPSILON * (a * a + 4.0 * std::abs(b - y)));
        if (std::abs(D) <= eps_d2) {
            p1 = p2 = a / 2;
        } else if (D > 0.0) {
            const double sqrtD = std::sqrt(D);
            p1 = (a + sqrtD) / 2;
            p2 = (a - sqrtD) / 2;
        } else {
            return roots;
        }
    } else if (D > 0.0) {
        const double sqrtD = std::sqrt(D);
        q1 = (y + sqrtD) / 2;
        q2 = (y - sqrtD) / 2;
        p1 = std::fma(a, q1, -c) / (q1 - q2);
        p2 = std::fma(-a, q2, c) / (q1 - q2);
    } else {
        return roots;
    }

    D = std::fma(p1, p1, -4.0 * q1);
    const double s_p1 = std::max(std::numeric_limits<double>::min(), p1 * p1 + 4.0 * std::abs(q1));
    if (D > 16.0 * DBL_EPSILON * s_p1) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p1 - sqrtD) / 2);
        roots.insert((-p1 + sqrtD) / 2);
    } else if (D >= -32.0 * DBL_EPSILON * s_p1) {
        roots.insert(-p1 / 2);
    }

    D = std::fma(p2, p2, -4.0 * q2);
    const double s_p2 = std::max(std::numeric_limits<double>::min(), p2 * p2 + 4.0 * std::abs(q2));
    if (D > 16.0 * DBL_EPSILON * s_p2) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p2 - sqrtD) / 2);
        roots.insert((-p2 + sqrtD) / 2);
    } else if (D >= -32.0 * DBL_EPSILON * s_p2) {
        roots.insert(-p2 / 2);
    }

    return roots;
}

//! Calculate all roots of the monic quartic equation: x^4 + a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 4> solve_quart_monic(double a, double b, double c, double d) {
    // Fast unit-scale check without sqrt/cbrt/frexp (NaN, Inf, zero all take the slow path)
    const double aa = std::abs(a);
    const double ba = std::abs(b);
    const double ca = std::abs(c);
    const double da = std::abs(d);
    if (aa <= 1e2 && ba <= 1e4 && ca <= 1e6 && da <= 1e8 && (aa >= 1e-2 || ba >= 1e-4 || ca >= 1e-6 || da >= 1e-8)) {
        return solve_quart_monic_unit(a, b, c, d);
    }

    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d)) {
        return {};
    }

    const double s = std::max({aa, std::sqrt(ba), std::cbrt(ca), std::sqrt(std::sqrt(da))});
    if (s == 0.0) {
        PositiveSet<double, 4> roots;
        roots.insert(0.0);
        return roots;
    }
    if (!std::isfinite(s)) {
        return {};
    }

    int k {0};
    std::frexp(s, &k);
    k = std::min(std::max(k, -200), 200);
    const double as = std::ldexp(a, -k);
    const double bs = std::ldexp(b, -2 * k);
    const double cs = std::ldexp(c, -3 * k);
    const double ds = std::ldexp(d, -4 * k);
    if (!std::isfinite(as) || !std::isfinite(bs) || !std::isfinite(cs) || !std::isfinite(ds)) {
        return {};
    }

    auto unit = solve_quart_monic_unit(as, bs, cs, ds);
    PositiveSet<double, 4> roots;
    for (const double u : unit) {
        const double x = std::ldexp(u, k);
        if (std::isfinite(x)) {
            roots.insert(x);
        }
    }
    return roots;
}

//! Calculate the quartic equation: x^4 + b*x^3 + c*x^2 + d*x + e = 0
inline PositiveSet<double, 4> solve_quart_monic(const std::array<double, 4>& polynom) {
    return solve_quart_monic(polynom[0], polynom[1], polynom[2], polynom[3]);
}


//! Evaluate a polynomial of order N at x
template<size_t N>
inline double poly_eval(const std::array<double, N>& p, double x) {
    double retVal = 0.0;
    if constexpr (N == 0) {
        return retVal;
    }

    if (std::abs(x) < DBL_EPSILON) {
        retVal = p[N - 1];
    } else if (x == 1.0) {
        for (size_t i = N; i-- > 0;) {
            retVal += p[i];
        }
    } else {
        double xn = 1.0;

        for (size_t i = N; i-- > 0;) {
            retVal += p[i] * xn;
            xn *= x;
        }
    }

    return retVal;
}

// Calculate the derivative poly coefficients of a given poly
template<size_t N>
inline std::array<double, N-1> poly_derivative(const std::array<double, N>& coeffs) {
    std::array<double, N-1> deriv;
    for (size_t i = 0; i < N - 1; ++i) {
        deriv[i] = static_cast<double>(N - 1 - i) * coeffs[i];
    }
    return deriv;
}

template<size_t N>
inline std::array<double, N-1> poly_monic_derivative(const std::array<double, N>& monic_coeffs) {
    std::array<double, N-1> deriv;
    deriv[0] = 1.0;
    for (size_t i = 1; i < N - 1; ++i) {
        deriv[i] = static_cast<double>(N - 1 - i) * monic_coeffs[i] / static_cast<double>(N - 1);
    }
    return deriv;
}

// Safe Newton Method
constexpr double tolerance {1e-14};

// Calculate a single zero of polynom p(x) inside [lbound, ubound]
// Requirements: p(lbound)*p(ubound) < 0, lbound < ubound
template<size_t N, size_t maxIts = 128>
inline double shrink_interval(const std::array<double, N>& p, double l, double h) {
    const double fl = poly_eval(p, l);
    const double fh = poly_eval(p, h);
    if (fl == 0.0) {
        return l;
    }
    if (fh == 0.0) {
        return h;
    }
    if (fl > 0.0) {
        std::swap(l, h);
    }

    double rts = (l + h) / 2;
    double dxold = std::abs(h - l);
    double dx = dxold;
    const auto deriv = poly_derivative(p);
    double f = poly_eval(p, rts);
    double df = poly_eval(deriv, rts);
    double temp;
    for (size_t j = 0; j < maxIts; j++) {
        if (df == 0.0 || (((rts - h) * df - f) * ((rts - l) * df - f) > 0.0) || (std::abs(2 * f) > std::abs(dxold * df))) {
            dxold = dx;
            dx = (h - l) / 2;
            rts = l + dx;
            if (l == rts) {
                break;
            }
        } else {
            dxold = dx;
            dx = f / df;
            temp = rts;
            rts -= dx;
            if (temp == rts) {
                break;
            }
        }

        if (std::abs(dx) < tolerance) {
            break;
        }

        f = poly_eval(p, rts);
        df = poly_eval(deriv, rts);
        if (f < 0.0) {
            l = rts;
        } else {
            h = rts;
        }
    }

    return rts;
}

} // namespace roots

} // namespace ruckig
