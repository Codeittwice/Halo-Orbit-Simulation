// scan.hpp: config-driven parameter sweep helpers (PLAN section 4d, M8).
//
// A sweep varies any numeric config entry by its dotted path ("spacetime.a", "particle.qt", ...).
// Each variable maps a unit-cube coordinate u in [0,1] to a value with a scaling:
//   lin    : lo + (hi - lo) u
//   log    : lo (hi/lo)^u                              (lo > 0)
//   symlog : sign(u - 1/2) * lo (hi/lo)^|2u - 1|       (both signs, log in the magnitude, lo > 0)
//   linlog : u < 1/2: lin from lo to knee; u >= 1/2: log from knee to hi   (e.g. a in [0, 1000], knee 1)
// "scale_by_charge": the value is multiplied by max(1, |qt Q|, a) (PLAN 4d scaling of L).
// Points come from a seeded Latin-hypercube sample, so index i is reproducible (resume, refinement).
#pragma once

#include <algorithm>
#include <cmath>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/confirm.hpp"
#include "halo/force_balance.hpp"
#include "halo/halo_finder.hpp"
#include "halo/registry.hpp"

namespace halo {

enum class Scale { Lin, Log, SymLog, LinLog };

struct SweepVar {
    std::string path;
    double lo = 0, hi = 1, knee = 1;
    Scale scale = Scale::Lin;
    bool scale_by_charge = false;
};

inline Scale scale_from_string(const std::string& s) {
    if (s == "lin") return Scale::Lin;
    if (s == "log") return Scale::Log;
    if (s == "symlog") return Scale::SymLog;
    if (s == "linlog") return Scale::LinLog;
    throw std::runtime_error("unknown scale '" + s + "' (lin, log, symlog, linlog)");
}

inline std::vector<SweepVar> sweep_vars_from_json(const nlohmann::json& arr) {
    std::vector<SweepVar> v;
    for (const auto& j : arr) {
        SweepVar s;
        s.path = j.at("path").get<std::string>();
        s.lo = j.at("min").get<double>();
        s.hi = j.at("max").get<double>();
        s.knee = j.value("knee", 1.0);
        s.scale = scale_from_string(j.value("scale", "lin"));
        s.scale_by_charge = j.value("scale_by_charge", false);
        if ((s.scale == Scale::Log || s.scale == Scale::SymLog) && !(s.lo > 0.0))
            throw std::runtime_error("log/symlog variable '" + s.path + "' needs min > 0 (it is the smallest magnitude)");
        v.push_back(s);
    }
    return v;
}

inline double value_from_unit(const SweepVar& v, double u) {
    switch (v.scale) {
        case Scale::Lin: return v.lo + (v.hi - v.lo) * u;
        case Scale::Log: return v.lo * std::pow(v.hi / v.lo, u);
        case Scale::SymLog: {
            const double w = std::abs(2.0 * u - 1.0);
            return (u < 0.5 ? -1.0 : 1.0) * v.lo * std::pow(v.hi / v.lo, w);
        }
        case Scale::LinLog:
            return u < 0.5 ? v.lo + (v.knee - v.lo) * 2.0 * u : v.knee * std::pow(v.hi / v.knee, 2.0 * u - 1.0);
    }
    return v.lo;
}

// Seeded Latin hypercube: n points in d dimensions, one per stratum in every dimension.
inline std::vector<std::vector<double>> latin_hypercube(int n, int d, unsigned long long seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<std::vector<double>> pts(n, std::vector<double>(d));
    for (int k = 0; k < d; ++k) {
        std::vector<int> perm(n);
        for (int i = 0; i < n; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), rng);
        for (int i = 0; i < n; ++i) pts[i][k] = (perm[i] + u01(rng)) / n;
    }
    return pts;
}

// Set a numeric entry by dotted path, creating objects on the way.
inline void set_path(nlohmann::json& j, const std::string& path, double value) {
    nlohmann::json* cur = &j;
    std::stringstream ss(path);
    std::string key, next;
    std::getline(ss, key, '.');
    while (std::getline(ss, next, '.')) {
        cur = &(*cur)[key];
        key = next;
    }
    (*cur)[key] = value;
}

inline double get_path(const nlohmann::json& j, const std::string& path, double dflt = 0.0) {
    const nlohmann::json* cur = &j;
    std::stringstream ss(path);
    std::string key;
    while (std::getline(ss, key, '.')) {
        if (!cur->is_object() || !cur->contains(key)) return dflt;
        cur = &(*cur)[key];
    }
    return cur->is_number() ? cur->get<double>() : dflt;
}

// Build the config of one point. `values` are the final values of the variables (L already scaled).
// Search box: outside the outer horizon for a black hole (outside_horizon), and r range scaled with the
// size of the parameters (scale_r) because for large a, Q the structure lives at r ~ a, Q.
inline nlohmann::json build_point_config(const nlohmann::json& base, const std::vector<SweepVar>& vars,
                                         const std::vector<double>& values) {
    nlohmann::json cfg = base;
    for (std::size_t k = 0; k < vars.size(); ++k) set_path(cfg, vars[k].path, values[k]);
    const double M = get_path(cfg, "spacetime.M", 1.0), a = get_path(cfg, "spacetime.a"), Q = get_path(cfg, "spacetime.Q");
    nlohmann::json& s = cfg["search"];
    if (base.value("scan", nlohmann::json::object()).value("scale_r", true)) {
        const double f = std::max({1.0, std::abs(a), std::abs(Q)});
        s["r_max"] = s.value("r_max", 20.0) * f;
        s["r_min"] = s.value("r_min", 0.05) * (f > 1.0 ? std::sqrt(f) : 1.0);
    }
    if (base.value("scan", nlohmann::json::object()).value("outside_horizon", true)) {
        const double disc = M * M - a * a - Q * Q;
        if (disc >= 0.0) s["r_min"] = std::max(s.value("r_min", 0.05), 1.02 * (M + std::sqrt(disc)));
    }
    return cfg;
}

// Values of the variables for point `i` of a sample (u: unit coordinates), L scaling applied.
inline std::vector<double> values_from_unit(const nlohmann::json& base, const std::vector<SweepVar>& vars,
                                            const std::vector<double>& u) {
    std::vector<double> v(vars.size());
    for (std::size_t k = 0; k < vars.size(); ++k) v[k] = value_from_unit(vars[k], u[k]);
    double qt = get_path(base, "particle.qt"), Q = get_path(base, "spacetime.Q"), a = get_path(base, "spacetime.a");
    for (std::size_t k = 0; k < vars.size(); ++k) {
        if (vars[k].path == "particle.qt") qt = v[k];
        if (vars[k].path == "spacetime.Q") Q = v[k];
        if (vars[k].path == "spacetime.a") a = v[k];
    }
    for (std::size_t k = 0; k < vars.size(); ++k)
        if (vars[k].scale_by_charge) v[k] *= std::max({1.0, std::abs(qt * Q), std::abs(a)});
    return v;
}

struct FoundPoint {
    StationaryPoint pt;
    HaloReport rep;
    bool halo = false, stable_min = false;  // off-equator; minimum with a purely imaginary flow spectrum
};

// Run the halo finder (PLAN section 4) at one config; every stationary point is returned.
inline std::vector<FoundPoint> evaluate_point(const nlohmann::json& cfg) {
    const nlohmann::json& jst = cfg.at("spacetime");
    const auto spacetime = make_spacetime(jst);
    const auto field = make_field(inherit_params(cfg.at("field"), jst));
    const ParticleParams part = particle_params_from_json(cfg.at("particle"));
    const SearchConfig scfg = search_config_from_json(cfg.value("search", nlohmann::json::object()));
    std::vector<FoundPoint> out;
    std::visit(
        [&](const auto& sp, const auto& fl) {
            const auto sys = make_system(sp, fl, part.qt, part.mu);
            for (const StationaryPoint& p : find_stationary_points(sys, part.L, scfg)) {
                FoundPoint f;
                f.pt = p;
                f.rep = analyze(sys, part.L, p);
                f.halo = !p.equatorial;
                f.stable_min = p.type == PointType::Minimum && f.rep.epicyclic.purely_imaginary;
                out.push_back(f);
            }
        },
        spacetime, field);
    return out;
}

// Signature (PLAN 4d step 4): sorted tokens "type:eq|halo:E<mu|E>=mu" (minima carry a trailing '+' when linearly stable).
inline std::string signature_of(const std::vector<FoundPoint>& pts) {
    std::vector<std::string> tok;
    for (const FoundPoint& f : pts) {
        std::string t = to_string(f.pt.type);
        t += f.halo ? ":halo" : ":eq";
        t += f.rep.E_lt_mu ? ":E<mu" : ":E>=mu";  // E < mu: bound. (E^2 < 1 is wrong for E < -mu.) E2_lt_1 stays a catalogue column.
        if (f.stable_min) t += "+";
        tok.push_back(t);
    }
    std::sort(tok.begin(), tok.end());
    if (tok.empty()) return "none";
    std::string s;
    for (std::size_t i = 0; i < tok.size(); ++i) s += (i ? "|" : "") + tok[i];
    return s;
}

inline bool has_stable_halo(const std::vector<FoundPoint>& pts) {
    for (const FoundPoint& f : pts)
        if (f.halo && f.stable_min) return true;
    return false;
}

}  // namespace halo
