// halo_finder.hpp: stationary points of E_eff(r, theta; L, q) (PLAN section 4).
//
//  1. Grid scan of E_eff (log-spaced r); forbidden cells (D < 0) are NaN and excluded.
//  2. Seeds: grid cells lower than all 8 neighbours, plus cells where |grad E_eff| is a local
//     minimum (so saddles and maxima are caught too).
//  3. Refine with damped Newton on grad E_eff = 0 (dual-number Hessian, box constraint),
//     to |grad| < grad_tol; deduplicate roots closer than dedupe_tol.
//  4. Classify by the Hessian eigenvalues (min / max / saddle); tag equatorial or halo.
//  5. analyze(): validate with R, R', Theta, Theta' (Carter, if the model has it) and the flow
//     Jacobian (stability.hpp); report E, K, E^2 < 1, frequencies.
//
// Only theta in [theta_min, pi/2] is searched; the mirror point pi - theta is the same orbit.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/effective_potential.hpp"
#include "halo/invariants.hpp"
#include "halo/stability.hpp"

namespace halo {

constexpr double kHalfPiConst = 1.5707963267948966;

struct SearchConfig {
    double r_min = 0.05, r_max = 20.0;
    int Nr = 200, Ntheta = 100;
    double theta_min = 0.05;       // theta_max is pi/2 (mirror symmetry)
    double grad_tol = 1e-12;       // Newton stopping tolerance on |grad E_eff|
    int newton_max_iter = 100;
    double dedupe_tol = 1e-6;      // roots closer than this (in r and theta) are one root
    double equatorial_tol = 1e-8;  // |theta - pi/2| below this is "equatorial"
    int max_halvings = 30;         // line-search damping steps
    double armijo = 1e-4;          // sufficient-decrease constant of the line search
    double max_position_uncertainty = 1e-3;  // cap on the flat-valley position uncertainty (see position_uncertainty)
};

inline SearchConfig search_config_from_json(const nlohmann::json& j) {
    SearchConfig c;
    c.r_min = j.value("r_min", c.r_min);
    c.r_max = j.value("r_max", c.r_max);
    c.Nr = j.value("Nr", c.Nr);
    c.Ntheta = j.value("Ntheta", c.Ntheta);
    c.theta_min = j.value("theta_min", c.theta_min);
    c.grad_tol = j.value("grad_tol", c.grad_tol);
    c.newton_max_iter = j.value("newton_max_iter", c.newton_max_iter);
    c.dedupe_tol = j.value("dedupe_tol", c.dedupe_tol);
    c.equatorial_tol = j.value("equatorial_tol", c.equatorial_tol);
    c.max_halvings = j.value("max_halvings", c.max_halvings);
    c.armijo = j.value("armijo", c.armijo);
    c.max_position_uncertainty = j.value("max_position_uncertainty", c.max_position_uncertainty);
    return c;
}

enum class PointType { Minimum, Maximum, Saddle, Degenerate };

inline const char* to_string(PointType t) {
    switch (t) {
        case PointType::Minimum: return "min";
        case PointType::Maximum: return "max";
        case PointType::Saddle: return "saddle";
        case PointType::Degenerate: return "degenerate";
    }
    return "?";
}

struct StationaryPoint {
    double r = 0, theta = 0, E = 0;
    double grad_norm = 0;
    double eig1 = 0, eig2 = 0;  // Hessian eigenvalues, eig1 <= eig2
    PointType type = PointType::Degenerate;
    bool equatorial = false;
    int newton_iters = 0;
};

// Eigenvalues of the symmetric 2x2 Hessian, ascending.
inline void hessian_eigenvalues(const EffHessian& h, double& e1, double& e2) {
    const double mean = 0.5 * (h.rr + h.thetatheta);
    const double rad = std::hypot(0.5 * (h.rr - h.thetatheta), h.rtheta);
    e1 = mean - rad;
    e2 = mean + rad;
}

inline PointType classify(double e1, double e2, double degenerate_tol) {
    const double scale = std::max(std::abs(e1), std::abs(e2));
    if (std::abs(e1) <= degenerate_tol * scale || std::abs(e2) <= degenerate_tol * scale) return PointType::Degenerate;
    if (e1 > 0.0) return PointType::Minimum;
    if (e2 < 0.0) return PointType::Maximum;
    return PointType::Saddle;
}

// Newton iterates, recorded for the "--trace" animation. Each entry: (r, theta, |grad|).
struct NewtonTrace {
    std::vector<std::array<double, 3>> steps;
};

// A root of grad = 0 found to |grad| < grad_tol is only known to about grad_tol / (smallest |Hessian eigenvalue|):
// in a flat valley (eigenvalue ~ 1e-10) that is far larger than the fixed 1e-6 / 1e-8 tolerances, so repeated
// Newton runs land at visibly different points of the SAME orbit (found at r ~ 4e3 by the M8 scan: 25 "roots").
// Returned in coordinate units (absolute); callers cap it at max_position_uncertainty (times r for the r direction)
// so genuinely separate roots stay separate.
inline double position_uncertainty(const StationaryPoint& p, const SearchConfig& cfg) {
    const double emin = std::min(std::abs(p.eig1), std::abs(p.eig2));
    return emin > 0.0 ? 10.0 * cfg.grad_tol / emin : std::numeric_limits<double>::infinity();
}

// Damped Newton from (r, theta) on grad E_eff = 0 inside the box. Returns the point if converged.
template <class Sp, class Fl>
std::optional<StationaryPoint> newton_refine(const System<Sp, Fl>& sys, double L, double r, double theta,
                                             const SearchConfig& cfg, NewtonTrace* trace = nullptr) {
    const auto clamp_box = [&](double& rr, double& tt) {
        rr = std::clamp(rr, cfg.r_min, cfg.r_max);
        tt = std::clamp(tt, cfg.theta_min, kHalfPiConst);
    };
    EffGradient g = gradient_E_eff(sys, L, r, theta);
    double gn = std::hypot(g.r, g.theta);
    if (!std::isfinite(gn)) return std::nullopt;
    if (trace) trace->steps.push_back({r, theta, gn});
    int it = 0;
    for (; it < cfg.newton_max_iter && gn >= cfg.grad_tol; ++it) {
        const EffHessian h = hessian_E_eff(sys, L, r, theta);
        const double det = h.rr * h.thetatheta - h.rtheta * h.rtheta;
        if (!std::isfinite(det) || det == 0.0) return std::nullopt;
        // delta = -H^{-1} g
        double dr = -(h.thetatheta * g.r - h.rtheta * g.theta) / det;
        double dth = -(-h.rtheta * g.r + h.rr * g.theta) / det;
        double alpha = 1.0;
        bool accepted = false;
        for (int k = 0; k <= cfg.max_halvings; ++k, alpha *= 0.5) {
            double rn = r + alpha * dr, tn = theta + alpha * dth;
            clamp_box(rn, tn);
            const EffGradient gnew = gradient_E_eff(sys, L, rn, tn);
            const double gnn = std::hypot(gnew.r, gnew.theta);
            if (std::isfinite(gnn) && gnn < (1.0 - cfg.armijo * alpha) * gn) {
                r = rn; theta = tn; g = gnew; gn = gnn;
                accepted = true;
                break;
            }
        }
        if (!accepted) return std::nullopt;  // stuck (e.g. against the box wall)
        if (trace) trace->steps.push_back({r, theta, gn});
    }
    if (gn >= cfg.grad_tol) return std::nullopt;
    StationaryPoint p;
    p.r = r; p.theta = theta; p.grad_norm = gn; p.newton_iters = it;
    p.E = E_eff<double>(sys, L, r, theta);
    hessian_eigenvalues(hessian_E_eff(sys, L, r, theta), p.eig1, p.eig2);
    p.type = classify(p.eig1, p.eig2, 1e-10);
    p.equatorial = std::abs(theta - kHalfPiConst) < std::max(cfg.equatorial_tol, std::min(position_uncertainty(p, cfg), cfg.max_position_uncertainty));
    return p;
}

// Steps 1-4: all stationary points of E_eff in the search box.
template <class Sp, class Fl>
std::vector<StationaryPoint> find_stationary_points(const System<Sp, Fl>& sys, double L, const SearchConfig& cfg,
                                                    std::vector<NewtonTrace>* traces = nullptr) {
    const int Nr = cfg.Nr, Nt = cfg.Ntheta;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> rs(Nr), ts(Nt), E(static_cast<std::size_t>(Nr) * Nt, nan), G(E.size(), nan);
    for (int i = 0; i < Nr; ++i) rs[i] = cfg.r_min * std::pow(cfg.r_max / cfg.r_min, double(i) / (Nr - 1));
    for (int j = 0; j < Nt; ++j) ts[j] = cfg.theta_min + (kHalfPiConst - cfg.theta_min) * j / (Nt - 1);
    const auto at = [&](std::vector<double>& v, int i, int j) -> double& { return v[static_cast<std::size_t>(i) * Nt + j]; };
    for (int i = 0; i < Nr; ++i)
        for (int j = 0; j < Nt; ++j) {
            at(E, i, j) = E_eff<double>(sys, L, rs[i], ts[j]);
            if (!std::isnan(at(E, i, j))) {
                const EffGradient g = gradient_E_eff(sys, L, rs[i], ts[j]);
                at(G, i, j) = std::hypot(g.r, g.theta);
            }
        }
    // value of a neighbour; the equator column mirrors j = Nt - 2 (E_eff is symmetric about pi/2)
    const auto nb = [&](std::vector<double>& v, int i, int j) -> double {
        if (j == Nt) j = Nt - 2;
        return at(v, i, j);
    };
    std::vector<std::pair<double, double>> seeds;
    for (int i = 1; i < Nr - 1; ++i)
        for (int j = 1; j < Nt; ++j) {
            for (auto* field : {&E, &G}) {
                const double c = at(*field, i, j);
                if (std::isnan(c)) continue;
                bool lowest = true;
                for (int di = -1; di <= 1 && lowest; ++di)
                    for (int dj = -1; dj <= 1; ++dj) {
                        if (di == 0 && dj == 0) continue;
                        const double n = nb(*field, i + di, j + dj);
                        if (std::isnan(n) || n <= c) { lowest = false; break; }
                    }
                if (lowest) seeds.emplace_back(rs[i], ts[j]);
            }
        }
    std::vector<StationaryPoint> found;
    for (const auto& [r0, t0] : seeds) {
        NewtonTrace tr;
        const auto p = newton_refine(sys, L, r0, t0, cfg, traces ? &tr : nullptr);
        if (traces) traces->push_back(std::move(tr));
        if (!p) continue;
        const bool dup = std::any_of(found.begin(), found.end(), [&](const StationaryPoint& q) {
            const double u = std::max(position_uncertainty(q, cfg), position_uncertainty(*p, cfg));
            const double tol_r = std::max(cfg.dedupe_tol * std::max(1.0, p->r), std::min(u, cfg.max_position_uncertainty * p->r));
            const double tol_t = std::max(cfg.dedupe_tol, std::min(u, cfg.max_position_uncertainty));
            return std::abs(q.r - p->r) < tol_r && std::abs(q.theta - p->theta) < tol_t;
        });
        if (!dup) found.push_back(*p);
    }
    std::sort(found.begin(), found.end(), [](const auto& a, const auto& b) { return a.r < b.r; });
    return found;
}

// ---- Step 5: validation and reporting -----------------------------------------------------

struct HaloReport {
    StationaryPoint point;
    double K = std::numeric_limits<double>::quiet_NaN();
    bool E2_lt_1 = false;   // E^2 < 1 (the criterion of Li et al.; NOT meaningful for E < 0)
    bool E_lt_mu = false;   // E < mu: the particle is gravitationally/electrically bound (cannot escape to infinity)
    double residual_R = std::numeric_limits<double>::quiet_NaN();       // normalised |R(r0)|    (identity: arithmetic check only)
    double residual_dR = std::numeric_limits<double>::quiet_NaN();      // normalised |R'(r0)|
    double residual_Theta = std::numeric_limits<double>::quiet_NaN();   // normalised |Theta(theta0)| (identity)
    double residual_dTheta = std::numeric_limits<double>::quiet_NaN();  // normalised |Theta'(theta0)|
    double residual_max = std::numeric_limits<double>::quiet_NaN();
    Epicyclic epicyclic;
    double p_t_upper = std::numeric_limits<double>::quiet_NaN();  // p^t = sqrt(D): dt/dlambda
};

template <class Sp, class Fl>
HaloReport analyze(const System<Sp, Fl>& sys, double L, const StationaryPoint& p, double re_tol = 1e-8) {
    HaloReport rep;
    rep.point = p;
    rep.E2_lt_1 = p.E * p.E < 1.0;
    rep.E_lt_mu = p.E < sys.mu;
    rep.p_t_upper = p_upper_t(sys, L, p.E, p.r, p.theta);
    State<double> s;
    s.x = {0.0, p.r, p.theta, 0.0};
    s.p = {-p.E, 0.0, 0.0, L};
    const Vec8 y = pack(s);
    const Invariants inv = invariants(sys, y);
    rep.K = inv.K;
    if constexpr (HasCarter<Sp>) {
        using D = Dual<double>;
        const D Ed(inv.E), Ld(inv.L), Kd(inv.K);
        const D R = sys.spacetime.template R<D>(variable(p.r), Ed, Ld, Kd, sys.q, sys.mu);
        const D Th = sys.spacetime.template Theta<D>(variable(p.theta), Ed, Ld, Kd, sys.mu);
        // Normalise by the size of the cancelling terms (see tests/test_integrators.cpp)
        const double w = (p.r * p.r + 0.0) * inv.E;  // order-of-magnitude scale (r^2 E); a^2 is added below if available
        const double SR = 1.0 + w * w + std::abs(inv.K) * p.r * p.r;
        const double ST = 1.0 + std::abs(inv.K) + inv.L * inv.L / std::pow(std::sin(p.theta), 2);
        rep.residual_R = std::abs(R.v) / SR;
        rep.residual_dR = std::abs(R.d) / (SR * (1.0 + 1.0 / std::max(p.r, 1e-3)));
        rep.residual_Theta = std::abs(Th.v) / ST;
        rep.residual_dTheta = std::abs(Th.d) / (ST * (1.0 + 1.0 / std::sin(p.theta)));
        // R(r0) = 0 and Theta(theta0) = 0 hold by construction (K is built from p_theta = 0 and E from
        // E_eff, which solves the mass shell): they only test the arithmetic. The INDEPENDENT checks are
        // R'(r0) = 0 and Theta'(theta0) = 0 (they encode the force balance), so residual_max uses only those.
        rep.residual_max = std::max(rep.residual_dR, rep.residual_dTheta);
    }
    rep.epicyclic = epicyclic_frequencies(sys, p.r, p.theta, p.E, L, re_tol);
    return rep;
}

}  // namespace halo
