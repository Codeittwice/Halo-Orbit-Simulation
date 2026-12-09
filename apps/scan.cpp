// scan: full parameter sweep (PLAN section 4d, M8).
//
//   scan <config.json> [--time N]                      time N points, extrapolate (the runtime gate), write nothing
//   scan <config.json>                                  stage 1: LHS sample, resumable, OpenMP if available
//   scan <config.json> --refine summary.csv out.csv     stage 2: bisect between halo / no-halo neighbours
//   scan <config.json> --novelty summary.csv catalogue.csv report.md
//
// Config: base run config (spacetime, field, particle, search) plus
//   "sweep": {"n": 1000, "seed": 1, "variables": [{"path","min","max","scale","knee","scale_by_charge"}, ...]}
//   "scan":  {"scale_r": true, "outside_horizon": true}
//   "output": {"summary": "...csv", "catalogue": "...csv"}
// Stage 1 writes one summary row per point and every stationary point to the catalogue; a killed run
// resumes by skipping the indices already in the summary.
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <nlohmann/json.hpp>

#include "halo/io.hpp"
#include "halo/scan.hpp"

using namespace halo;
using nlohmann::json;

namespace {

std::string short_name(const std::string& path) { return path.substr(path.rfind('.') == std::string::npos ? 0 : path.rfind('.') + 1); }

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

struct Table {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    int col(const std::string& n) const {
        for (std::size_t i = 0; i < header.size(); ++i)
            if (header[i] == n) return static_cast<int>(i);
        throw std::runtime_error("column '" + n + "' missing");
    }
    double d(const std::vector<std::string>& r, const std::string& n) const { return std::stod(r[col(n)]); }
};

Table read_table(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    Table t;
    std::string line;
    bool first = true;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::vector<std::string> f;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) f.push_back(cell);
        if (first) { t.header = f; first = false; } else t.rows.push_back(f);
    }
    return t;
}

std::string join(const std::vector<std::string>& v) {
    std::string s;
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? "," : "") + v[i];
    return s;
}

struct Setup {
    json cfg;
    std::vector<SweepVar> vars;
    std::vector<std::string> names;
    std::vector<std::vector<double>> unit;
    int n = 0;
};

Setup make_setup(const json& cfg) {
    Setup s;
    s.cfg = cfg;
    const json& sw = cfg.at("sweep");
    s.vars = sweep_vars_from_json(sw.at("variables"));
    s.n = sw.at("n").get<int>();
    for (const auto& v : s.vars) s.names.push_back(short_name(v.path));
    s.unit = latin_hypercube(s.n, static_cast<int>(s.vars.size()), sw.value("seed", 1ULL));
    return s;
}

// One point -> (summary row, catalogue rows)
struct PointOutput {
    std::string summary;
    std::vector<std::string> catalogue;
    bool has_halo = false;
};

PointOutput run_point(const Setup& S, int i, const std::vector<double>& values) {
    PointOutput out;
    std::vector<std::string> head = {std::to_string(i)};
    for (double v : values) head.push_back(num(v));
    std::string status = "ok";
    std::vector<FoundPoint> pts;
    try {
        pts = evaluate_point(build_point_config(S.cfg, S.vars, values));
    } catch (const std::exception& e) {
        status = std::string("error:") + e.what();
        std::replace(status.begin(), status.end(), ',', ';');
    }
    int n_halo_min = 0, n_halo_all = 0, n_eq_min = 0;
    double min_E = std::numeric_limits<double>::quiet_NaN();
    for (const FoundPoint& f : pts) {
        if (f.halo) ++n_halo_all;
        if (f.halo && f.stable_min) {
            ++n_halo_min;
            min_E = std::isnan(min_E) ? f.pt.E : std::min(min_E, f.pt.E);
        }
        if (!f.halo && f.pt.type == PointType::Minimum) ++n_eq_min;
        std::vector<std::string> row = head;
        for (double v : {f.pt.r, f.pt.theta, f.pt.E, f.rep.K, static_cast<double>(static_cast<int>(f.pt.type)),
                         f.pt.equatorial ? 1.0 : 0.0, f.rep.epicyclic.purely_imaginary ? 1.0 : 0.0,
                         f.rep.E2_lt_1 ? 1.0 : 0.0, f.rep.E_lt_mu ? 1.0 : 0.0, f.pt.eig1, f.pt.eig2,
                         f.rep.epicyclic.omega_r / f.rep.p_t_upper, f.rep.epicyclic.omega_theta / f.rep.p_t_upper})
            row.push_back(num(v));
        out.catalogue.push_back(join(row));
    }
    std::vector<std::string> row = head;
    for (double v : {static_cast<double>(pts.size()), static_cast<double>(n_halo_min), static_cast<double>(n_halo_all),
                     static_cast<double>(n_eq_min), n_halo_min > 0 ? 1.0 : 0.0, min_E})
        row.push_back(num(v));
    row.push_back(signature_of(pts));
    row.push_back(status);
    out.summary = join(row);
    out.has_halo = n_halo_min > 0;
    return out;
}

std::vector<std::string> summary_columns(const Setup& S) {
    std::vector<std::string> c = {"index"};
    for (const auto& n : S.names) c.push_back(n);
    for (const char* n : {"n_points", "n_halo_min", "n_halo_all", "n_eq_min", "has_halo", "min_E_halo", "signature", "status"}) c.push_back(n);
    return c;
}
std::vector<std::string> catalogue_columns(const Setup& S) {
    std::vector<std::string> c = {"index"};
    for (const auto& n : S.names) c.push_back(n);
    for (const char* n : {"r0", "theta0", "E", "K", "type", "equatorial", "stable_J", "E2_lt_1", "E_lt_mu", "hess_eig1", "hess_eig2", "omega_r_t", "omega_theta_t"}) c.push_back(n);
    return c;
}

void ensure_dir(const std::string& p) {
    if (const auto parent = std::filesystem::path(p).parent_path(); !parent.empty()) std::filesystem::create_directories(parent);
}

// ---- stage 1 ---------------------------------------------------------------------------------
int stage1(const Setup& S, const std::string& cfg_path) {
    const std::string sum_path = S.cfg.at("output").at("summary").get<std::string>();
    const std::string cat_path = S.cfg.at("output").at("catalogue").get<std::string>();
    ensure_dir(sum_path);
    ensure_dir(cat_path);
    std::set<int> done;
    if (std::filesystem::exists(sum_path)) {
        for (const auto& r : read_table(sum_path).rows) done.insert(std::stoi(r[0]));
        std::cout << "resuming: " << done.size() << " of " << S.n << " points already done\n";
    } else {
        std::ofstream(sum_path) << join(summary_columns(S)) << "\n";
        std::ofstream(cat_path) << join(catalogue_columns(S)) << "\n";
        write_sidecar(sum_path, "scan_summary", summary_columns(S), S.cfg, {{"points", S.n}});
        write_sidecar(cat_path, "scan_catalogue", catalogue_columns(S), S.cfg, {{"points", S.n}});
    }
    if (!std::filesystem::exists(cat_path)) std::ofstream(cat_path) << join(catalogue_columns(S)) << "\n";
    std::vector<int> todo;
    for (int i = 0; i < S.n; ++i) if (!done.count(i)) todo.push_back(i);
    std::ofstream sum(sum_path, std::ios::app), cat(cat_path, std::ios::app);
    long finished = 0, halos = 0;
    const auto t0 = std::chrono::steady_clock::now();
#pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < static_cast<int>(todo.size()); ++k) {
        const int i = todo[k];
        const PointOutput o = run_point(S, i, values_from_unit(S.cfg, S.vars, S.unit[i]));
#pragma omp critical(scan_write)
        {
            for (const auto& c : o.catalogue) cat << c << "\n";
            cat.flush();
            sum << o.summary << "\n";
            sum.flush();  // the summary row marks the point as complete
            ++finished;
            halos += o.has_halo;
            if (finished % 100 == 0)
                std::cout << finished << "/" << todo.size() << " done, stable halos at " << halos << " points\n" << std::flush;
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "stage 1: " << finished << " points in " << secs << " s, stable halo at " << halos << " of them -> " << sum_path << "\n";
    (void)cfg_path;
    return 0;
}

// ---- runtime gate ------------------------------------------------------------------------------
int time_points(const Setup& S, int N) {
    const int n = std::min(N, S.n);
    const auto t0 = std::chrono::steady_clock::now();
    long halos = 0;
    for (int i = 0; i < n; ++i) halos += run_point(S, i, values_from_unit(S.cfg, S.vars, S.unit[i])).has_halo;
    const double per = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / n;
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    std::cout << "timed " << n << " points serially: " << per << " s per point, stable halos at " << halos << "\n"
              << "extrapolation for " << S.n << " points: " << per * S.n << " s serial = " << per * S.n / 3600.0 << " h; with "
              << threads << " thread(s) ~ " << per * S.n / threads / 3600.0 << " h (ideal scaling)\n"
              << "for 1e5 points: " << per * 1e5 / 3600.0 << " h serial, " << per * 1e5 / threads / 3600.0 << " h on " << threads << " thread(s)\n";
    return 0;
}

// ---- stage 2: boundary refinement ------------------------------------------------------------------
int refine(const Setup& S, const std::string& sum_path, const std::string& out_path) {
    const Table sum = read_table(sum_path);
    std::vector<int> yes, no;
    for (const auto& r : sum.rows) {
        if (r[sum.col("status")] != "ok") continue;
        (sum.d(r, "has_halo") > 0.5 ? yes : no).push_back(std::stoi(r[0]));
    }
    std::cout << "stage 2: " << yes.size() << " halo points, " << no.size() << " without\n";
    const auto dist = [&](int i, int j) {
        double s = 0;
        for (std::size_t k = 0; k < S.vars.size(); ++k) s += (S.unit[i][k] - S.unit[j][k]) * (S.unit[i][k] - S.unit[j][k]);
        return s;
    };
    std::vector<std::string> cols = {"yes_index", "no_index", "width"};
    for (const auto& n : S.names) cols.push_back(n);
    ensure_dir(out_path);
    std::ofstream out(out_path);
    out << join(cols) << "\n";
    const int max_pairs = S.cfg.at("sweep").value("refine_max_pairs", 200);
    long boundaries = 0;
    const int stride = std::max<int>(1, static_cast<int>(yes.size()) / std::max(1, max_pairs));
    for (std::size_t a = 0; a < yes.size(); a += stride) {
        const int i = yes[a];
        int best = -1;
        double bd = 1e300;
        for (int j : no) if (dist(i, j) < bd) { bd = dist(i, j); best = j; }
        if (best < 0) continue;
        std::vector<double> lo = S.unit[i], hi = S.unit[best];  // lo has a halo, hi has none
        const auto has = [&](const std::vector<double>& u) {
            return has_stable_halo(evaluate_point(build_point_config(S.cfg, S.vars, values_from_unit(S.cfg, S.vars, u))));
        };
        double width = std::sqrt(bd);
        for (int it = 0; it < 60 && width > 1e-4; ++it) {  // 1e-4 in the (scaled) unit coordinates
            std::vector<double> mid(lo.size());
            for (std::size_t k = 0; k < lo.size(); ++k) mid[k] = 0.5 * (lo[k] + hi[k]);
            (has(mid) ? lo : hi) = mid;
            width *= 0.5;
        }
        const auto vals = values_from_unit(S.cfg, S.vars, lo);
        std::vector<std::string> row = {std::to_string(i), std::to_string(best), num(width)};
        for (double v : vals) row.push_back(num(v));
        out << join(row) << "\n";
        ++boundaries;
    }
    std::cout << "located " << boundaries << " boundary points (width <= 1e-4 in scaled coordinates) -> " << out_path << "\n";
    return 0;
}

// ---- novelty report ---------------------------------------------------------------------------------
struct Check { bool ok = false, inconclusive = false; std::string note; };

Check validate(const json& cfg, double r0, double theta0) {
    const json& jst = cfg.at("spacetime");
    const auto spacetime = make_spacetime(jst);
    const auto field = make_field(inherit_params(cfg.at("field"), jst));
    const ParticleParams part = particle_params_from_json(cfg.at("particle"));
    const SearchConfig scfg = search_config_from_json(cfg.value("search", json::object()));
    Check c;
    std::visit(
        [&](const auto& sp, const auto& fl) {
            const auto sys = make_system(sp, fl, part.qt, part.mu);
            for (const StationaryPoint& p : find_stationary_points(sys, part.L, scfg)) {
                if (std::abs(p.r - r0) > 1e-6 * std::max(1.0, r0) || std::abs(p.theta - theta0) > 1e-6) continue;
                const HaloReport rep = analyze(sys, part.L, p);
                const double w = omega_from_E_L(sys, part.L, p.E, p.r, p.theta);
                const BalanceTerms t = balance_terms(sp, fl, p.r, p.theta, w, part.qt);
                const double scale = std::abs(t.grav_r) + std::abs(t.lorentz_r) + std::abs(t.grav_theta) + std::abs(t.lorentz_theta);
                const bool fb = t.timelike && scale > 0 && std::abs(t.A_r()) / scale < 1e-8 && std::abs(t.A_theta()) / scale < 1e-8;
                ConfirmConfig cc;
                cc.n_periods = 200;
                const ConfirmResult cr = confirm_orbit(sys, part.L, p, rep.epicyclic, cc);
                const bool dyn = cr.bounded && !(cr.rel_err_1 > 0.01) && !(cr.rel_err_2 > 0.01);
                c.ok = fb && dyn;
                c.inconclusive = fb && cr.reason == StopReason::SolverFailed;  // integrator gave up even after step refinement: no verdict
                std::ostringstream n;
                n << "force balance " << (fb ? "pass" : "FAIL") << " (|A_r|/scale " << std::abs(t.A_r()) / std::max(scale, 1e-300)
                  << "), dynamic confirm " << (dyn ? "pass" : "FAIL") << " (bounded=" << cr.bounded << ", FFT rel err " << cr.rel_err_1 << ", " << cr.rel_err_2 << ")";
                c.note = n.str();
                return;
            }
            c.note = "point not re-found";
        },
        spacetime, field);
    return c;
}

int novelty(const Setup& S, const std::string& sum_path, const std::string& cat_path, const std::string& md_path) {
    const Table sum = read_table(sum_path), cat = read_table(cat_path);
    struct Cand { int index; std::vector<double> values; double r0, theta0, E; };
    std::map<std::string, std::vector<Cand>> found;
    std::map<std::string, long> counts;
    const auto add = [&](const std::string& cat_name, const std::vector<std::string>& r) {
        for (const Cand& old : found[cat_name]) if (old.index == std::stoi(r[0])) return;  // one entry per parameter point
        ++counts[cat_name];
        Cand c;
        c.index = std::stoi(r[0]);
        for (const auto& n : S.names) c.values.push_back(cat.d(r, n));
        c.r0 = cat.d(r, "r0"); c.theta0 = cat.d(r, "theta0"); c.E = cat.d(r, "E");
        found[cat_name].push_back(c);
    };
    std::map<int, int> halo_count;
    for (const auto& r : cat.rows) {
        if (cat.d(r, "equatorial") > 0.5 || static_cast<int>(cat.d(r, "type")) != 0 || cat.d(r, "stable_J") < 0.5) continue;
        // near-degenerate minima (smallest Hessian eigenvalue ~ 0: flat valley, roots not isolated) are numerical
        // artefacts of the finder, not orbits: counted separately and excluded.
        if (cat.d(r, "hess_eig1") < 1e-6) { ++counts["EXCLUDED near-degenerate minima (hess_eig1 < 1e-6)"]; continue; }
        halo_count[std::stoi(r[0])]++;
        if (cat.d(r, "E_lt_mu") < 0.5) add("stable halo with E >= mu (energetically unbound; E^2 >= 1 with E > 0)", r);
        const bool has_q = std::find(S.names.begin(), S.names.end(), "qt") != S.names.end() && std::find(S.names.begin(), S.names.end(), "Q") != S.names.end();
        if (has_q && cat.d(r, "qt") * cat.d(r, "Q") > 0) add("stable halo for REPULSIVE charge (qQ > 0)", r);
        if (std::find(S.names.begin(), S.names.end(), "L") != S.names.end() && cat.d(r, "L") < 0) add("stable halo with retrograde L (L < 0)", r);
    }
    for (const auto& [idx, n] : halo_count)
        if (n >= 2)
            for (const auto& r : cat.rows)
                if (std::stoi(r[0]) == idx && cat.d(r, "equatorial") < 0.5 && static_cast<int>(cat.d(r, "type")) == 0 && cat.d(r, "stable_J") > 0.5) { add("more than one stable halo at the same parameters", r); break; }
    const int max_ex = S.cfg.at("sweep").value("novelty_examples", 5);
    ensure_dir(md_path);
    std::ofstream md(md_path);
    md << "# Novelty report\n\nGenerated by `scan --novelty` from `" << sum_path << "` and `" << cat_path << "` (" << sum.rows.size()
       << " parameter points). A candidate counts only if the force-balance check (PLAN 4b) AND a dynamic confirmation (200 periods) pass; failures are listed as bug reports, not results.\n\n";
    for (const auto& [name, list] : found) {
        md << "## " << name << "\n\nCount in catalogue: " << counts[name] << ". Examples checked (up to " << max_ex << "):\n\n";
        int shown = 0;
        for (const Cand& c : list) {
            if (shown++ >= max_ex) break;
            const Check chk = validate(build_point_config(S.cfg, S.vars, c.values), c.r0, c.theta0);
            md << "- index " << c.index << ": ";
            for (std::size_t k = 0; k < S.names.size(); ++k) md << S.names[k] << "=" << c.values[k] << " ";
            md << "-> r0=" << c.r0 << ", theta0=" << c.theta0 * 57.29577951308232 << " deg, E=" << c.E << ". " << (chk.ok ? "**CONFIRMED**" : (chk.inconclusive ? "**INCONCLUSIVE** (force balance passes; the Gauss-Legendre solve failed even after 4 step halvings)" : "**FAILED CHECK (bug report)**")) << " " << chk.note << "\n";
        }
        md << "\n";
    }
    if (found.empty()) md << "No candidate in any category.\n\n";
    md << "## Not covered\n\n- halo at r < 0 (needs M9)\n- halo with Delta < 0 inside it (search is outside the horizon)\n- signatures not seen in Kovar et al. Figs. 4-7 (needs the paper's list; compare the `signature` column of the summary by hand)\n";
    std::cout << "novelty report -> " << md_path << " (" << found.size() << " categories with candidates)\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) { std::cerr << "usage: scan <config.json> [--time N | --refine summary out | --novelty summary catalogue report.md]\n"; return 2; }
        const Setup S = make_setup(read_json_file(argv[1]));
        const std::string mode = argc >= 3 ? argv[2] : "";
        if (mode == "--time" && argc >= 4) return time_points(S, std::stoi(argv[3]));
        if (mode == "--refine" && argc >= 5) return refine(S, argv[3], argv[4]);
        if (mode == "--novelty" && argc >= 6) return novelty(S, argv[3], argv[4], argv[5]);
        if (!mode.empty()) { std::cerr << "scan: unknown or incomplete option " << mode << "\n"; return 2; }
        return stage1(S, argv[1]);
    } catch (const std::exception& e) {
        std::cerr << "scan: " << e.what() << "\n";
        return 1;
    }
}
