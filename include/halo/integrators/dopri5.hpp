// dopri5.hpp: adaptive Dormand-Prince 5(4) (PLAN section 3.3). The workhorse for
// general orbits. Seven stages give a 5th-order solution and an embedded 4th-order
// one; their difference is the error estimate used for step-size control.
// Tolerances (rtol, atol) come from the config, no magic numbers.
//
// The scaled error is  err = sqrt(mean_i (e_i / (atol + rtol max(|y_i|, |y_new_i|)))^2);
// the driver accepts a step when err <= 1.
#pragma once

#include <algorithm>
#include <cmath>
#include <string_view>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"

namespace halo {

struct DOPRI5 {
    static constexpr bool adaptive = true;
    static constexpr double step_exponent = 1.0 / 5.0;  // 1 / (embedded order 4 + 1)

    double rtol = 1e-10;
    double atol = 1e-12;

    std::string_view name() const { return "dopri5"; }

    // Config block: {"type":"dopri5", "rtol":..., "atol":...}
    static DOPRI5 from_json(const nlohmann::json& j) {
        DOPRI5 d;
        d.rtol = j.value("rtol", d.rtol);
        d.atol = j.value("atol", d.atol);
        return d;
    }

    template <class F>
    StepResult step(F&& f, const Vec8& y, double h) const {
        // Butcher tableau of Dormand and Prince (1980).
        const Vec8 k1 = f(y);
        const Vec8 k2 = f(Vec8(y + h * (1.0 / 5.0) * k1));
        const Vec8 k3 = f(Vec8(y + h * (3.0 / 40.0 * k1 + 9.0 / 40.0 * k2)));
        const Vec8 k4 = f(Vec8(y + h * (44.0 / 45.0 * k1 - 56.0 / 15.0 * k2 + 32.0 / 9.0 * k3)));
        const Vec8 k5 = f(Vec8(y + h * (19372.0 / 6561.0 * k1 - 25360.0 / 2187.0 * k2 +
                                        64448.0 / 6561.0 * k3 - 212.0 / 729.0 * k4)));
        const Vec8 k6 = f(Vec8(y + h * (9017.0 / 3168.0 * k1 - 355.0 / 33.0 * k2 +
                                        46732.0 / 5247.0 * k3 + 49.0 / 176.0 * k4 -
                                        5103.0 / 18656.0 * k5)));
        // 5th-order solution (also the 7th stage's argument: "first same as last").
        const Vec8 y_new = y + h * (35.0 / 384.0 * k1 + 500.0 / 1113.0 * k3 + 125.0 / 192.0 * k4 -
                                    2187.0 / 6784.0 * k5 + 11.0 / 84.0 * k6);
        const Vec8 k7 = f(y_new);

        // error = h * sum (b_i - b*_i) k_i, the difference of the 5th and 4th order solutions
        const Vec8 e = h * (71.0 / 57600.0 * k1 - 71.0 / 16695.0 * k3 + 71.0 / 1920.0 * k4 -
                            17253.0 / 339200.0 * k5 + 22.0 / 525.0 * k6 - 1.0 / 40.0 * k7);

        StepResult r;
        r.y = y_new;
        double sum = 0.0;
        for (int i = 0; i < 8; ++i) {
            const double scale = atol + rtol * std::max(std::abs(y(i)), std::abs(y_new(i)));
            const double q = e(i) / scale;
            sum += q * q;
        }
        r.err = std::sqrt(sum / 8.0);
        r.ok = y_new.allFinite() && std::isfinite(r.err);
        return r;
    }
};

}  // namespace halo
