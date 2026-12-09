// gauss_legendre.hpp: the implicit 2-stage Gauss-Legendre method, order 4 (PLAN section 3.3).
//
// It is SYMPLECTIC for Hamiltonian systems: H has no secular drift, it only
// oscillates with bounded amplitude (quadratic invariants would be exact, H is not quadratic). That is why it is used for
// long-time stability runs. Fixed step.
//
//   k1 = f(y + h (a11 k1 + a12 k2))
//   k2 = f(y + h (a21 k1 + a22 k2))
//   y_new = y + h/2 (k1 + k2)
//   a11 = a22 = 1/4,  a12 = 1/4 - sqrt(3)/6,  a21 = 1/4 + sqrt(3)/6
//
// The implicit stage equations are solved by fixed-point iteration (no Jacobian needed);
// this converges when h times the Lipschitz constant of f is small, which is the case for
// the step sizes used here. If it does not converge the step reports ok = false.
#pragma once

#include <algorithm>
#include <cmath>
#include <string_view>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"

namespace halo {

struct GaussLegendre {
    static constexpr bool adaptive = false;
    static constexpr double step_exponent = 0.0;

    double tol = 1e-14;  // fixed-point stopping tolerance on the stage slopes (relative)
    int max_iter = 100;

    std::string_view name() const { return "gauss_legendre"; }

    static GaussLegendre from_json(const nlohmann::json& j) {
        GaussLegendre g;
        g.tol = j.value("tol", g.tol);
        g.max_iter = j.value("max_iter", g.max_iter);
        return g;
    }

    template <class F>
    StepResult step(F&& f, const Vec8& y, double h) const {
        const double s3 = std::sqrt(3.0);
        const double a11 = 0.25, a22 = 0.25;
        const double a12 = 0.25 - s3 / 6.0, a21 = 0.25 + s3 / 6.0;

        Vec8 k1 = f(y), k2 = k1;  // start the iteration from the explicit slope
        bool converged = false;
        for (int it = 0; it < max_iter; ++it) {
            const Vec8 n1 = f(Vec8(y + h * (a11 * k1 + a12 * k2)));
            const Vec8 n2 = f(Vec8(y + h * (a21 * k1 + a22 * k2)));
            const double change = std::max((n1 - k1).cwiseAbs().maxCoeff(),
                                           (n2 - k2).cwiseAbs().maxCoeff());
            const double scale = 1.0 + std::max(n1.cwiseAbs().maxCoeff(), n2.cwiseAbs().maxCoeff());
            k1 = n1;
            k2 = n2;
            if (!std::isfinite(change)) break;
            if (change <= tol * scale) {
                converged = true;
                break;
            }
        }
        StepResult r;
        r.y = y + 0.5 * h * (k1 + k2);
        r.err = 0.0;
        r.ok = converged && r.y.allFinite();
        return r;
    }
};

}  // namespace halo
