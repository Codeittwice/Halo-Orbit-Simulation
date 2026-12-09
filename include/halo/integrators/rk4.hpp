// rk4.hpp: the classic fixed-step fourth-order Runge-Kutta method (a learning task, PLAN section 3.3).
//
// For dy/dlambda = f(y), one step of size h:
//   k1 = f(y)
//   k2 = f(y + h/2 k1)
//   k3 = f(y + h/2 k2)
//   k4 = f(y + h   k3)
//   y_new = y + h/6 (k1 + 2 k2 + 2 k3 + k4)
// Global error ~ h^4. It is NOT symplectic: for a Hamiltonian system the energy
// drifts steadily (secular drift). Good for teaching and quick looks.
// See docs/explain/integrators.md.
#pragma once

#include <string_view>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"

namespace halo {

struct RK4 {
    static constexpr bool adaptive = false;
    static constexpr double step_exponent = 0.0;  // unused: fixed step

    std::string_view name() const { return "rk4"; }
    static RK4 from_json(const nlohmann::json&) { return RK4{}; }

    template <class F>
    StepResult step(F&& f, const Vec8& y, double h) const {
        const Vec8 k1 = f(y);
        const Vec8 k2 = f(Vec8(y + 0.5 * h * k1));
        const Vec8 k3 = f(Vec8(y + 0.5 * h * k2));
        const Vec8 k4 = f(Vec8(y + h * k3));
        StepResult r;
        r.y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        r.err = 0.0;
        r.ok = r.y.allFinite();
        return r;
    }
};

}  // namespace halo
