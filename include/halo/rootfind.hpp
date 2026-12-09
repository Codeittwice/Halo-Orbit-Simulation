// rootfind.hpp: bracketing root finder (bisection). Slow but cannot fail once a sign
// change is bracketed; speed does not matter at the sizes used here.
#pragma once

#include <algorithm>
#include <cmath>
#include <optional>

namespace halo {

// Root of f in [lo, hi] given f(lo) and f(hi) of opposite sign; nullopt if not bracketed
// or if f returns NaN at an end point. Stops when the interval is below tol or after max_iter.
template <class F>
std::optional<double> bisect(F&& f, double lo, double hi, double tol = 1e-15, int max_iter = 200) {
    double flo = f(lo), fhi = f(hi);
    if (std::isnan(flo) || std::isnan(fhi)) return std::nullopt;
    if (flo == 0.0) return lo;
    if (fhi == 0.0) return hi;
    if ((flo > 0.0) == (fhi > 0.0)) return std::nullopt;
    for (int i = 0; i < max_iter && std::abs(hi - lo) > tol * std::max(1.0, std::abs(lo)); ++i) {
        const double mid = 0.5 * (lo + hi);
        const double fm = f(mid);
        if (std::isnan(fm)) return std::nullopt;
        if ((fm > 0.0) == (flo > 0.0)) { lo = mid; flo = fm; } else { hi = mid; fhi = fm; }
    }
    return 0.5 * (lo + hi);
}

}  // namespace halo
