// halo_gui: native research application for the Kerr-Newman halo-orbit simulator.
//
// Dear ImGui + ImPlot window on top of the validated C++ core (gui/compute.hpp only calls the core).
// Tabs: Landscape (E_eff map + stationary points), Points (table, Newton trace), Confirm (dynamic
// confirmation with FFT), Integrator (any integrator, drift of the invariants, Poincare section),
// Scan (bifurcation diagrams over any parameter), Help.
//
//   halo_gui                       open the window
//   halo_gui --selftest out.txt    headless check against the reference numbers (no window)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <mutex>
#include <string>

#include "compute.hpp"

#include <GLFW/glfw3.h>
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "implot.h"

#ifndef GL_CLAMP_TO_EDGE
#define GL_CLAMP_TO_EDGE 0x812F
#endif

namespace {

using namespace gui;

// ---- small helpers -----------------------------------------------------------------------------

const double kZero = 0.0, kFifty = 50.0, kHundred = 100.0;
constexpr ImVec4 kGreen{0.30f, 0.76f, 0.54f, 1.0f}, kRed{1.0f, 0.42f, 0.42f, 1.0f}, kYellow{0.95f, 0.76f, 0.31f, 1.0f},
    kGrey{0.65f, 0.65f, 0.65f, 1.0f}, kWhite{1, 1, 1, 1};

ImVec4 type_color(halo::PointType t) {
    switch (t) {
        case halo::PointType::Minimum: return kGreen;
        case halo::PointType::Maximum: return kRed;
        case halo::PointType::Saddle: return kYellow;
        default: return kGrey;
    }
}

void help_marker(const char* text) {
    ImGui::SameLine();
    ImGui::TextDisabled("(?)");
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", text);
}

// Drag (fine, click-and-drag) or Ctrl+click to type. Returns true on change.
bool dd(const char* label, double* v, double speed, double lo, double hi, const char* fmt, const char* tip) {
    const bool ch = ImGui::DragScalar(label, ImGuiDataType_Double, &v[0], static_cast<float>(speed), &lo, &hi, fmt);
    if (tip) help_marker(tip);
    return ch;
}
bool inp(const char* label, double* v, const char* fmt, const char* tip) {
    const bool ch = ImGui::InputDouble(label, v, 0.0, 0.0, fmt);
    if (tip) help_marker(tip);
    return ch;
}
bool inpi(const char* label, int* v, const char* tip) {
    const bool ch = ImGui::InputInt(label, v, 0, 0);
    if (tip) help_marker(tip);
    return ch;
}

std::string timestamp() {
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y%m%d_%H%M%S", &tm);
    return buf;
}

std::array<float, 3> viridis(double t) {
    static const float c[5][3] = {{68, 1, 84}, {59, 82, 139}, {33, 145, 140}, {94, 201, 98}, {253, 231, 37}};
    t = std::clamp(t, 0.0, 1.0) * 4.0;
    const int i = std::min(3, static_cast<int>(t));
    const float f = static_cast<float>(t - i);
    return {c[i][0] + (c[i + 1][0] - c[i][0]) * f, c[i][1] + (c[i + 1][1] - c[i][1]) * f,
            c[i][2] + (c[i + 1][2] - c[i][2]) * f};
}

// ---- the application state ---------------------------------------------------------------------

struct App {
    Params P;
    bool auto_update = true, dirty = true, force = false, show_trace = false, show_orbit_track = true;
    double view_R = 3.0;
    int land_n = 320;
    double pct_lo = 2.0, pct_hi = 90.0;

    FinderResult fr;
    Landscape ls;
    unsigned tex = 0;
    double e_lo = 0, e_hi = 1;
    bool tex_dirty = true;
    int sel = -1;

    Task<ConfirmOut> confirm_task;
    ConfirmOut conf;
    bool have_conf = false;

    OrbitIn oin;
    Task<OrbitOut> orbit_task;
    OrbitOut orb;
    bool have_orb = false;
    bool log_drift = true;

    ScanIn sin;
    Task<ScanOut> scan_task;
    ScanOut scan;
    bool have_scan = false;
    int scan_y = 0;  // 0 theta (deg), 1 r, 2 E

    char cfg_path[260] = "configs/m6_halo_L05.json";
    std::string status;

    // ---- actions ----
    void refresh() {
        fr = run_finder(P, show_trace);
        ls = run_landscape(P, view_R, land_n);
        tex_dirty = true;
        sel = -1;
        for (int i = 0; i < static_cast<int>(fr.reps.size()); ++i)
            if (fr.reps[i].point.type == halo::PointType::Minimum && !fr.reps[i].point.equatorial) { sel = i; break; }
        if (sel < 0 && !fr.reps.empty()) sel = 0;
        if (!fr.error.empty()) status = "finder: " + fr.error;
        else if (!ls.error.empty()) status = "landscape: " + ls.error;
        else status = "ok";
        dirty = false;
        force = false;
    }
    void rebuild_texture() {
        if (ls.n == 0) return;
        std::vector<float> fin;
        for (float e : ls.E) if (std::isfinite(e)) fin.push_back(e);
        std::sort(fin.begin(), fin.end());
        if (fin.empty()) { e_lo = 0; e_hi = 1; }
        else {
            e_lo = fin[static_cast<std::size_t>(pct_lo / 100.0 * (fin.size() - 1))];
            e_hi = fin[static_cast<std::size_t>(pct_hi / 100.0 * (fin.size() - 1))];
        }
        std::vector<unsigned char> rgba(ls.E.size() * 4);
        for (std::size_t i = 0; i < ls.E.size(); ++i) {
            if (!std::isfinite(ls.E[i])) { rgba[4 * i] = 36; rgba[4 * i + 1] = 38; rgba[4 * i + 2] = 44; }
            else {
                const auto c = viridis((ls.E[i] - e_lo) / std::max(1e-300, e_hi - e_lo));
                rgba[4 * i] = static_cast<unsigned char>(c[0]); rgba[4 * i + 1] = static_cast<unsigned char>(c[1]);
                rgba[4 * i + 2] = static_cast<unsigned char>(c[2]);
            }
            rgba[4 * i + 3] = 255;
        }
        if (!tex) glGenTextures(1, &tex);
        glBindTexture(GL_TEXTURE_2D, tex);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, ls.n, ls.n, 0, GL_RGBA, GL_UNSIGNED_BYTE, rgba.data());
        tex_dirty = false;
    }
    void poll_tasks() {
        ConfirmOut c;
        if (confirm_task.poll(c)) { conf = std::move(c); have_conf = true; status = conf.error.empty() ? "confirm finished" : "confirm: " + conf.error; }
        OrbitOut o;
        if (orbit_task.poll(o)) { orb = std::move(o); have_orb = true; status = orb.error.empty() ? "orbit finished" : "orbit: " + orb.error; }
        ScanOut s;
        if (scan_task.poll(s)) { scan = std::move(s); have_scan = true; status = scan.error.empty() ? "scan finished" : "scan: " + scan.error; }
    }
    const halo::HaloReport* selected() const {
        return sel >= 0 && sel < static_cast<int>(fr.reps.size()) ? &fr.reps[static_cast<std::size_t>(sel)] : nullptr;
    }
    static std::string out_path(const std::string& stem) {
        std::filesystem::create_directories("data/gui");
        return "data/gui/" + stem + "_" + timestamp() + ".csv";
    }

    // ---- exports (CSV + JSON sidecar with config and git hash) ----
    void export_points() {
        try {
            const std::string path = out_path("points");
            const std::vector<std::string> cols = {"r0", "theta0", "E", "E_lt_mu", "type", "equatorial", "hess_eig1",
                                                    "hess_eig2", "omega_r", "omega_theta", "residual_max", "grad_norm"};
            halo::CsvWriter csv(path, cols);
            for (const auto& r : fr.reps) {
                const auto& p = r.point;
                csv.row({p.r, p.theta, p.E, r.E_lt_mu ? 1.0 : 0.0, static_cast<double>(static_cast<int>(p.type)),
                         p.equatorial ? 1.0 : 0.0, p.eig1, p.eig2, r.epicyclic.omega_r, r.epicyclic.omega_theta,
                         r.residual_max, p.grad_norm});
            }
            halo::write_sidecar(path, "halo_gui.points", cols, to_config(P),
                                {{"type_codes", {{"0", "min"}, {"1", "max"}, {"2", "saddle"}, {"3", "degenerate"}}}});
            status = "wrote " + path;
        } catch (const std::exception& e) { status = std::string("export failed: ") + e.what(); }
    }
    void export_orbit() {
        try {
            const std::string path = out_path("orbit");
            const std::vector<std::string> cols = {"lambda", "r", "theta", "dH", "dE", "dL", "dK"};
            halo::CsvWriter csv(path, cols);
            for (std::size_t k = 0; k < orb.lambda.size(); ++k)
                csv.row({orb.lambda[k], orb.r[k], orb.theta[k], orb.dH[k], orb.dE[k], orb.dL[k], orb.dK[k]});
            json cfg = to_config(P);
            cfg["initial"] = {{"r", oin.r}, {"theta", oin.theta}, {"p_r", oin.p_r}, {"p_theta", oin.p_theta}, {"L", oin.L}};
            cfg["integrator"] = {{"type", oin.integrator}, {"h", oin.h}, {"rtol", oin.rtol}, {"atol", oin.atol},
                                 {"lambda_max", oin.lambda_max}};
            halo::write_sidecar(path, "halo_gui.orbit", cols, cfg,
                                {{"stop_reason", orb.stop}, {"steps", orb.steps}, {"wall_seconds", orb.wall}});
            status = "wrote " + path;
        } catch (const std::exception& e) { status = std::string("export failed: ") + e.what(); }
    }
    void export_scan() {
        try {
            const std::string path = out_path("scan");
            const std::vector<std::string> cols = {"x", "r", "theta", "E", "type", "equatorial", "hess_eig1", "hess_eig2"};
            halo::CsvWriter csv(path, cols);
            for (const auto& s : scan.pts)
                csv.row({s.x, s.r, s.theta, s.E, static_cast<double>(s.type), s.equatorial ? 1.0 : 0.0, s.eig1, s.eig2});
            halo::write_sidecar(path, "halo_gui.scan", cols, to_config(P),
                                {{"scanned", kScanNames[sin.param]}, {"lo", sin.lo}, {"hi", sin.hi}, {"n", sin.n},
                                 {"type_codes", {{"0", "min"}, {"1", "max"}, {"2", "saddle"}, {"3", "degenerate"}}}});
            status = "wrote " + path;
        } catch (const std::exception& e) { status = std::string("export failed: ") + e.what(); }
    }
    void save_config() {
        try {
            std::filesystem::create_directories("data/gui");
            const std::string path = "data/gui/config_" + timestamp() + ".json";
            halo::write_json_file(path, to_config(P));
            status = "wrote " + path;
        } catch (const std::exception& e) { status = std::string("save failed: ") + e.what(); }
    }
    void load_config() {
        try {
            P = params_from_config(halo::read_json_file(cfg_path));
            dirty = true;
            status = std::string("loaded ") + cfg_path;
        } catch (const std::exception& e) { status = std::string("load failed: ") + e.what(); }
    }
    void preset(int k) {
        Params q;
        if (k == 1) q.L = 1.0;
        if (k == 2) { q.model = 1; q.a = 0.0; q.Q = 0.0; q.P = 0.6; q.qt = -1.0; q.L = 0.0; q.search.r_min = 0.8; q.search.r_max = 30.0; q.search.theta_min = 0.05; view_R = 20; }
        if (k == 3) { q.a = 0.5; q.Q = 0.0; q.qt = 0.0; q.L = 3.5; q.search.r_min = 1.5; q.search.r_max = 20; view_R = 12; }
        if (k == 0) view_R = 3;
        P = q;
        dirty = true;
    }

    // ---- UI: parameter panel ----
    void panel_params() {
        ImGui::PushItemWidth(170);
        bool ch = false;
        ImGui::SeparatorText("Presets");
        if (ImGui::Button("Halo (L=0.5)")) preset(0);
        ImGui::SameLine(); if (ImGui::Button("L=1 (no halo)")) preset(1);
        if (ImGui::Button("Dyonic P=0.6")) preset(2);
        ImGui::SameLine(); if (ImGui::Button("Neutral Kerr")) preset(3);

        ImGui::SeparatorText("Model");
        const char* models[] = {"Kerr-Newman (electric charge)", "Dyonic Kerr-Newman (adds P)"};
        ch |= ImGui::Combo("##model", &P.model, models, 2);
        ch |= dd("a (spin)", &P.a, 0.005, 0.0, 3.0, "%.5f", "Spin per unit mass M. a^2 + Q^2 + P^2 > 1 means a naked singularity (no horizon).");
        ch |= dd("Q (charge)", &P.Q, 0.005, 0.0, 3.0, "%.5f", "Electric charge of the central object.");
        if (P.model == 1) ch |= dd("P (magnetic)", &P.P, 0.005, 0.0, 3.0, "%.5f", "Magnetic charge (dyonic model only).");
        ImGui::SeparatorText("Particle");
        ch |= dd("q~ = q/m", &P.qt, 0.02, -30.0, 30.0, "%.4f", "Charge-to-mass ratio. Negative = attracted to positive Q.");
        ch |= dd("L", &P.L, 0.005, -30.0, 30.0, "%.5f", "Conserved angular momentum about the axis (sign = direction).");
        ch |= inp("mu (mass)", &P.mu, "%.4g", "Rest mass; the equations scale with it, leave at 1.");

        if (ImGui::CollapsingHeader("Search / Newton settings")) {
            ch |= inp("r_min", &P.search.r_min, "%.4g", "Inner edge of the search box (outside any horizon).");
            ch |= inp("r_max", &P.search.r_max, "%.4g", "Outer edge of the search box.");
            ch |= inp("theta_min", &P.search.theta_min, "%.4g", "Search stays this far from the axis (theta in [theta_min, pi/2]; the mirror point is the same orbit).");
            ch |= inpi("Nr (grid)", &P.search.Nr, "Log-spaced radial seed grid points.");
            ch |= inpi("Ntheta (grid)", &P.search.Ntheta, "Polar seed grid points.");
            ch |= inp("grad_tol", &P.search.grad_tol, "%.2e", "Newton stops when |grad E_eff| is below this.");
            ch |= inpi("newton_max_iter", &P.search.newton_max_iter, "Iteration cap per seed.");
            ch |= inp("dedupe_tol", &P.search.dedupe_tol, "%.2e", "Roots closer than this are one root.");
            ch |= inp("equatorial_tol", &P.search.equatorial_tol, "%.2e", "|theta - pi/2| below this counts as equatorial.");
            ch |= inpi("max_halvings", &P.search.max_halvings, "Damped-Newton line-search halvings.");
            ch |= inp("armijo", &P.search.armijo, "%.2e", "Sufficient-decrease constant of the line search.");
        }
        if (ImGui::CollapsingHeader("Confirmation settings")) {
            inp("delta", &P.confirm.delta, "%.2e", "Size of the initial kick in p_r and p_theta.");
            inp("n_periods", &P.confirm.n_periods, "%.4g", "Run length in periods of the slowest mode.");
            inp("steps_per_period", &P.confirm.steps_per_period, "%.4g", "Gauss-Legendre steps per period of the fastest mode.");
            inpi("samples_per_period", &P.confirm.samples_per_period, "Recorded samples per fastest period (FFT resolution).");
            inp("growth_allowed", &P.confirm.growth_allowed, "%.3g", "Bounded if late amplitude <= this multiple of the early one.");
            inp("diverge_dev", &P.confirm.diverge_dev, "%.3g", "Stop (diverged) when |dr| or |dtheta| exceeds this.");
        }
        ImGui::SeparatorText("View");
        ch |= ImGui::Checkbox("Newton trace (slower)", &show_trace);
        if (dd("view radius", &view_R, 0.05, 0.5, 60.0, "%.2f", "Half-width of the meridional (rho, z) picture.")) dirty = true;
        inpi("landscape resolution", &land_n, "Pixels per side of the E_eff picture (higher = slower).");
        land_n = std::clamp(land_n, 64, 900);
        ImGui::Checkbox("auto-update on release", &auto_update);
        if (ImGui::Button("Recompute now", ImVec2(-1, 0))) force = true;
        ImGui::SeparatorText("Files");
        ImGui::InputText("##cfg", cfg_path, sizeof cfg_path);
        if (ImGui::Button("Load config")) load_config();
        ImGui::SameLine();
        if (ImGui::Button("Save config")) save_config();
        ImGui::PopItemWidth();
        if (ch) dirty = true;
    }

    // ---- UI: landscape ----
    void tab_landscape() {
        if (tex_dirty) rebuild_texture();
        ImGui::SetNextItemWidth(120);
        if (ImGui::SliderScalar("colour low %", ImGuiDataType_Double, &pct_lo, &kZero, &kFifty, "%.0f")) tex_dirty = true;
        ImGui::SameLine(); ImGui::SetNextItemWidth(120);
        if (ImGui::SliderScalar("high %", ImGuiDataType_Double, &pct_hi, &kFifty, &kHundred, "%.0f")) tex_dirty = true;
        ImGui::SameLine();
        ImGui::TextDisabled("E_eff colour range %.3f .. %.3f; dark grey = forbidden (D<0)", e_lo, e_hi);
        const double R = ls.R > 0 ? ls.R : view_R;
        if (ImPlot::BeginPlot("##land", ImVec2(-1, -1), ImPlotFlags_Equal)) {
            ImPlot::SetupAxes("rho  (distance from the spin axis)", "z  (along the spin axis)");
            ImPlot::SetupAxisLimits(ImAxis_X1, -R, R, ImPlotCond_Once);
            ImPlot::SetupAxisLimits(ImAxis_Y1, -R, R, ImPlotCond_Once);
            if (tex) ImPlot::PlotImage("E_eff", static_cast<ImTextureID>(static_cast<intptr_t>(tex)), ImPlotPoint(-R, -R), ImPlotPoint(R, R));
            if (P.a > 0) {
                const double ring_x[2] = {-P.a, P.a}, ring_z[2] = {0, 0};
                ImPlot::SetNextMarkerStyle(ImPlotMarker_Diamond, 6, kWhite, 1.0f, kWhite);
                ImPlot::PlotScatter("ring singularity", ring_x, ring_z, 2);
            }
            for (int t = 0; t < 4; ++t)
                for (int eq = 0; eq < 2; ++eq) {
                    std::vector<double> xs, zs;
                    for (const auto& r : fr.reps) {
                        const auto& p = r.point;
                        if (static_cast<int>(p.type) != t || p.equatorial != (eq == 1)) continue;
                        const auto m = polar_to_meridional(P.a, p.r, p.theta);
                        xs.push_back(m[0]); zs.push_back(m[1]);
                        xs.push_back(-m[0]); zs.push_back(m[1]);
                        if (P.model == 0 && !p.equatorial) {  // mirror theta -> pi - theta (not valid for the dyonic field)
                            xs.push_back(m[0]); zs.push_back(-m[1]);
                            xs.push_back(-m[0]); zs.push_back(-m[1]);
                        }
                    }
                    if (xs.empty()) continue;
                    static const char* tn[] = {"minimum", "maximum", "saddle", "degenerate"};
                    const std::string name = std::string(tn[t]) + (eq ? " (equatorial)" : " (HALO)");
                    ImPlot::SetNextMarkerStyle(eq ? ImPlotMarker_Square : ImPlotMarker_Circle, 7,
                                               type_color(static_cast<halo::PointType>(t)), 1.5f, ImVec4(0, 0, 0, 1));
                    ImPlot::PlotScatter(name.c_str(), xs.data(), zs.data(), static_cast<int>(xs.size()));
                }
            if (const auto* s = selected()) {
                const auto m = polar_to_meridional(P.a, s->point.r, s->point.theta);
                const double x[2] = {m[0], -m[0]}, z[2] = {m[1], m[1]};
                ImPlot::SetNextMarkerStyle(ImPlotMarker_Circle, 13, ImVec4(0, 0, 0, 0), 2.5f, kWhite);
                ImPlot::PlotScatter("selected", x, z, 2);
            }
            if (show_trace) {
                for (std::size_t k = 0; k < fr.traces.size(); ++k) {
                    std::vector<double> xs, zs;
                    for (const auto& st : fr.traces[k].steps) { const auto m = polar_to_meridional(P.a, st[0], st[1]); xs.push_back(m[0]); zs.push_back(m[1]); }
                    if (xs.size() > 1) { ImPlot::SetNextLineStyle(ImVec4(1, 1, 1, 0.5f), 1.0f); ImPlot::PlotLine(("##tr" + std::to_string(k)).c_str(), xs.data(), zs.data(), static_cast<int>(xs.size())); }
                }
            }
            if (show_orbit_track && have_orb && !orb.r.empty()) {
                std::vector<double> xs, zs;
                for (std::size_t k = 0; k < orb.r.size(); ++k) { const auto m = polar_to_meridional(P.a, orb.r[k], orb.theta[k]); xs.push_back(m[0]); zs.push_back(m[1]); }
                ImPlot::SetNextLineStyle(ImVec4(1, 0.4f, 1, 0.9f), 1.5f);
                ImPlot::PlotLine("integrated orbit", xs.data(), zs.data(), static_cast<int>(xs.size()));
            }
            ImPlot::EndPlot();
        }
    }

    // ---- UI: points table ----
    void tab_points() {
        ImGui::Text("%zu stationary points in %.1f ms (grid %d x %d)", fr.reps.size(), fr.ms, P.search.Nr, P.search.Ntheta);
        ImGui::SameLine(); if (ImGui::Button("Export CSV")) export_points();
        if (!fr.error.empty()) ImGui::TextColored(kRed, "%s", fr.error.c_str());
        if (ImGui::BeginTable("pts", 12, ImGuiTableFlags_RowBg | ImGuiTableFlags_Borders | ImGuiTableFlags_ScrollY | ImGuiTableFlags_Resizable, ImVec2(0, 260))) {
            const char* h[] = {"#", "type", "where", "r", "theta [deg]", "E", "E<mu", "hess eig1", "hess eig2", "omega_r", "omega_theta", "residual"};
            for (const char* c : h) ImGui::TableSetupColumn(c);
            ImGui::TableSetupScrollFreeze(0, 1);
            ImGui::TableHeadersRow();
            for (int i = 0; i < static_cast<int>(fr.reps.size()); ++i) {
                const auto& r = fr.reps[static_cast<std::size_t>(i)];
                const auto& p = r.point;
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                if (ImGui::Selectable(std::to_string(i).c_str(), sel == i, ImGuiSelectableFlags_SpanAllColumns)) sel = i;
                ImGui::TableSetColumnIndex(1); ImGui::TextColored(type_color(p.type), "%s", halo::to_string(p.type));
                ImGui::TableSetColumnIndex(2); ImGui::TextUnformatted(p.equatorial ? "equatorial" : "HALO");
                ImGui::TableSetColumnIndex(3); ImGui::Text("%.6f", p.r);
                ImGui::TableSetColumnIndex(4); ImGui::Text("%.4f", p.theta * 180.0 / kPi);
                ImGui::TableSetColumnIndex(5); ImGui::Text("%.6f", p.E);
                ImGui::TableSetColumnIndex(6); ImGui::TextUnformatted(r.E_lt_mu ? "bound" : "no");
                ImGui::TableSetColumnIndex(7); ImGui::Text("%.3e", p.eig1);
                ImGui::TableSetColumnIndex(8); ImGui::Text("%.3e", p.eig2);
                ImGui::TableSetColumnIndex(9); ImGui::Text("%.5g", r.epicyclic.omega_r);
                ImGui::TableSetColumnIndex(10); ImGui::Text("%.5g", r.epicyclic.omega_theta);
                ImGui::TableSetColumnIndex(11); ImGui::Text("%.1e", r.residual_max);
            }
            ImGui::EndTable();
        }
        if (const auto* s = selected()) {
            ImGui::SeparatorText("Selected point");
            ImGui::Text("r0 = %.10f   theta0 = %.10f rad   E = %.10f   K = %.6g", s->point.r, s->point.theta, s->point.E, s->K);
            ImGui::Text("|grad E_eff| = %.2e after %d Newton iterations", s->point.grad_norm, s->point.newton_iters);
            ImGui::Text("p^t = dt/dlambda = %.6f   omega (coordinate time): r %.5g, theta %.5g", s->p_t_upper,
                        s->epicyclic.omega_r / s->p_t_upper, s->epicyclic.omega_theta / s->p_t_upper);
            ImGui::Text("flow-Jacobian max|Re lambda| = %.2e  (%s)", s->epicyclic.max_abs_re,
                        s->epicyclic.purely_imaginary ? "purely imaginary: linearly stable" : "has a real part: unstable");
            ImGui::Text("E^2 < 1: %s   (not meaningful for E < 0; use E < mu: %s)", s->E2_lt_1 ? "yes" : "no", s->E_lt_mu ? "bound" : "not bound");
        }
        if (show_trace && !fr.traces.empty() && ImPlot::BeginPlot("Newton convergence: |grad E_eff| per iteration", ImVec2(-1, 220))) {
            ImPlot::SetupAxes("iteration", "|grad E_eff|");
            ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
            for (std::size_t k = 0; k < fr.traces.size(); ++k) {
                std::vector<double> it, g;
                for (std::size_t j = 0; j < fr.traces[k].steps.size(); ++j) { it.push_back(static_cast<double>(j)); g.push_back(std::max(1e-300, fr.traces[k].steps[j][2])); }
                if (it.size() > 1) ImPlot::PlotLine(("##s" + std::to_string(k)).c_str(), it.data(), g.data(), static_cast<int>(it.size()));
            }
            ImPlot::EndPlot();
        }
    }

    // ---- UI: confirm ----
    void tab_confirm() {
        const auto* s = selected();
        ImGui::TextWrapped("Kick the selected stationary point by delta in p_r and p_theta and integrate with the 2-stage Gauss-Legendre (symplectic) method for many periods. A stable orbit stays within O(delta) and its FFT peaks sit at the flow-Jacobian frequencies; an unstable one grows exponentially.");
        if (!s) { ImGui::TextDisabled("select a point in the Points tab first"); return; }
        if (confirm_task.running()) { ImGui::ProgressBar(static_cast<float>(confirm_task.progress.load()), ImVec2(200, 0)); ImGui::SameLine(); ImGui::TextUnformatted("running..."); }
        else if (ImGui::Button("Run confirmation on selected point")) { Params pc = P; halo::HaloReport rep = *s; confirm_task.start([pc, rep](std::atomic<bool>& c, std::atomic<double>& pr) { return run_confirm(pc, rep, c, pr); }); }
        if (!have_conf) return;
        if (!conf.error.empty()) { ImGui::TextColored(kRed, "%s", conf.error.c_str()); return; }
        const auto& c = conf.c;
        ImGui::TextColored(c.diverged ? kRed : (c.bounded ? kGreen : kYellow), "%s", c.diverged ? "DIVERGED (unstable)" : (c.bounded ? "bounded (stable)" : "NOT bounded"));
        ImGui::Text("max|dr| = %.3e   max|dtheta| = %.3e   lambda_end = %.1f   steps = %ld   stop: %s", c.max_dr, c.max_dtheta, c.lambda_end, c.steps, std::string(halo::to_string(c.reason)).c_str());
        ImGui::Text("FFT vs Jacobian: omega_1 %.6g (rel err %.2e), omega_2 %.6g (rel err %.2e); measured growth rate %.3g vs Jacobian %.3g",
                    c.fft_omega_1, c.rel_err_1, c.fft_omega_2, c.rel_err_2, c.growth_rate, conf.ep.max_abs_re);
        if (ImPlot::BeginPlot("deviation from the circular orbit", ImVec2(-1, 230))) {
            ImPlot::SetupAxes("lambda (affine time)", "deviation");
            std::vector<double> dr(c.r.size()), dt(c.theta.size());
            for (std::size_t k = 0; k < c.r.size(); ++k) { dr[k] = c.r[k] - conf.r0; dt[k] = c.theta[k] - conf.th0; }
            ImPlot::PlotLine("r - r0", c.lambda.data(), dr.data(), static_cast<int>(dr.size()));
            ImPlot::PlotLine("theta - theta0", c.lambda.data(), dt.data(), static_cast<int>(dt.size()));
            ImPlot::EndPlot();
        }
        if (!conf.om_r.empty() && ImPlot::BeginPlot("FFT amplitude spectrum", ImVec2(-1, 230))) {
            ImPlot::SetupAxes("omega", "amplitude");
            ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
            const double wmax = 3.0 * std::max({std::isfinite(conf.ep.omega_r) ? conf.ep.omega_r : 0.0, std::isfinite(conf.ep.omega_theta) ? conf.ep.omega_theta : 0.0, 1e-3});
            ImPlot::SetupAxisLimits(ImAxis_X1, 0, wmax, ImPlotCond_Once);
            const auto upto = [&](const std::vector<double>& om, const std::vector<double>& mag, std::vector<double>& xo, std::vector<double>& yo) {
                for (std::size_t k = 0; k < om.size() && om[k] <= wmax; ++k) { xo.push_back(om[k]); yo.push_back(std::max(mag[k], 1e-300)); }
            };
            std::vector<double> xr, mr, xt, mt;
            upto(conf.om_r, conf.mag_r, xr, mr);
            upto(conf.om_th, conf.mag_th, xt, mt);
            ImPlot::PlotLine("r(lambda)", xr.data(), mr.data(), static_cast<int>(mr.size()));
            ImPlot::PlotLine("theta(lambda)", xt.data(), mt.data(), static_cast<int>(mt.size()));
            const double wj[2] = {conf.ep.omega_r, conf.ep.omega_theta};
            ImPlot::PlotInfLines("Jacobian omega_r, omega_theta", wj, 2);
            ImPlot::EndPlot();
        }
    }

    // ---- UI: integrator ----
    void tab_integrator() {
        ImGui::TextWrapped("Integrate any orbit with the integrator of your choice and watch how well the conserved quantities (H, E, L, Carter K) are kept. Use it to compare RK4 / DOPRI5 / Gauss-Legendre, tune h and tolerances, and look at Poincare sections.");
        ImGui::PushItemWidth(150);
        const char* ints[] = {"rk4", "dopri5", "gauss_legendre"};
        int cur = oin.integrator == "rk4" ? 0 : oin.integrator == "dopri5" ? 1 : 2;
        if (ImGui::Combo("integrator", &cur, ints, 3)) oin.integrator = ints[cur];
        ImGui::SameLine(); inp("h", &oin.h, "%.4g", "Fixed step (RK4, Gauss-Legendre) or initial step (DOPRI5), in affine time.");
        ImGui::SameLine(); inp("lambda_max", &oin.lambda_max, "%.6g", "Run length (affine time).");
        if (oin.integrator == "dopri5") { inp("rtol", &oin.rtol, "%.1e", "DOPRI5 relative tolerance."); ImGui::SameLine(); inp("atol", &oin.atol, "%.1e", "DOPRI5 absolute tolerance."); }
        inp("r", &oin.r, "%.8f", nullptr); ImGui::SameLine(); inp("theta", &oin.theta, "%.8f", nullptr);
        ImGui::SameLine(); inp("p_r", &oin.p_r, "%.3e", nullptr); ImGui::SameLine(); inp("p_theta", &oin.p_theta, "%.3e", nullptr);
        inp("L (orbit)", &oin.L, "%.6f", "Angular momentum of this orbit (starts at the particle L).");
        ImGui::SameLine(); inpi("output_every", &oin.output_every, "Keep every n-th step for plots.");
        oin.output_every = std::max(1, oin.output_every);
        ImGui::PopItemWidth();
        if (const auto* s = selected()) {
            if (ImGui::Button("Load from selected point")) { oin.r = s->point.r; oin.theta = s->point.theta; oin.L = P.L; oin.p_r = P.confirm.delta * 1e3; oin.p_theta = 0; }
            ImGui::SameLine();
        }
        if (orbit_task.running()) {
            ImGui::ProgressBar(static_cast<float>(orbit_task.progress.load()), ImVec2(200, 0)); ImGui::SameLine();
            if (ImGui::Button("Cancel")) orbit_task.cancel = true;
        } else if (ImGui::Button("Integrate")) {
            Params pc = P; OrbitIn oc = oin;
            orbit_task.start([pc, oc](std::atomic<bool>& c, std::atomic<double>& pr) { return run_orbit(pc, oc, c, pr); });
        }
        ImGui::SameLine(); ImGui::Checkbox("draw track in Landscape", &show_orbit_track);
        if (!have_orb) return;
        if (!orb.error.empty()) { ImGui::TextColored(kRed, "%s", orb.error.c_str()); return; }
        ImGui::Text("stop: %s   steps %ld (rejected %ld)   wall %.2f s   E = %.8f   K = %.6g", orb.stop.c_str(), orb.steps, orb.rejected, orb.wall, orb.E, orb.K);
        ImGui::SameLine(); if (ImGui::Button("Export CSV##orb")) export_orbit();
        const float hh = (ImGui::GetContentRegionAvail().y - 20) / 2.0f;
        const float half = ImGui::GetContentRegionAvail().x / 2.0f;
        if (ImPlot::BeginPlot("r(lambda) and theta(lambda), relative to the start", ImVec2(half - 4, hh))) {
            ImPlot::SetupAxes("lambda", "deviation from the starting point");
            std::vector<double> dr(orb.r.size()), dth(orb.theta.size());
            for (std::size_t k = 0; k < dr.size(); ++k) { dr[k] = orb.r[k] - orb.r[0]; dth[k] = orb.theta[k] - orb.theta[0]; }
            ImPlot::PlotLine("r - r(0)", orb.lambda.data(), dr.data(), static_cast<int>(dr.size()));
            ImPlot::PlotLine("theta - theta(0)", orb.lambda.data(), dth.data(), static_cast<int>(dth.size()));
            ImPlot::EndPlot();
        }
        ImGui::SameLine();
        if (ImPlot::BeginPlot("drift of conserved quantities", ImVec2(half - 4, hh))) {
            ImPlot::SetupAxes("lambda", "|X - X0| / max(1,|X0|)");
            if (log_drift) ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
            const auto fl = [](std::vector<double> v) { for (double& x : v) x = std::max(x, 1e-18); return v; };
            const auto h = fl(orb.dH), e = fl(orb.dE), l = fl(orb.dL), k = fl(orb.dK);
            const int n = static_cast<int>(orb.lambda.size());
            ImPlot::PlotLine("H (mass shell)", orb.lambda.data(), h.data(), n);
            ImPlot::PlotLine("E", orb.lambda.data(), e.data(), n);
            ImPlot::PlotLine("L", orb.lambda.data(), l.data(), n);
            ImPlot::PlotLine("K (Carter)", orb.lambda.data(), k.data(), n);
            ImPlot::EndPlot();
        }
        if (ImPlot::BeginPlot("Poincare section (r, p_r): upward crossings of theta = starting theta", ImVec2(half - 4, hh))) {
            ImPlot::SetupAxes("r", "p_r");
            std::vector<double> x, y;
            for (const auto& q : orb.poincare) { x.push_back(q[0]); y.push_back(q[1]); }
            if (!x.empty()) ImPlot::PlotScatter("crossings", x.data(), y.data(), static_cast<int>(x.size()));
            ImPlot::EndPlot();
        }
        ImGui::SameLine();
        if (ImPlot::BeginPlot("meridional track", ImVec2(half - 4, hh), ImPlotFlags_Equal)) {
            ImPlot::SetupAxes("rho", "z");
            std::vector<double> x, z;
            for (std::size_t k = 0; k < orb.r.size(); ++k) { const auto m = polar_to_meridional(P.a, orb.r[k], orb.theta[k]); x.push_back(m[0]); z.push_back(m[1]); }
            ImPlot::PlotLine("orbit", x.data(), z.data(), static_cast<int>(x.size()));
            ImPlot::EndPlot();
        }
        ImGui::Checkbox("log drift axis", &log_drift);
    }

    // ---- UI: scan ----
    void tab_scan() {
        ImGui::TextWrapped("Repeat the stationary-point search while one parameter varies. Where a green halo branch leaves the equator is a bifurcation (the origin of halo orbits). Uses every CPU thread; the other parameters and search settings come from the left panel.");
        ImGui::PushItemWidth(190);
        ImGui::Combo("scan", &sin.param, kScanNames, 5);
        ImGui::SameLine(); inp("from", &sin.lo, "%.5g", nullptr);
        ImGui::SameLine(); inp("to", &sin.hi, "%.5g", nullptr);
        ImGui::SameLine(); inpi("points", &sin.n, nullptr);
        sin.n = std::clamp(sin.n, 2, 5000);
        ImGui::PopItemWidth();
        if (scan_task.running()) {
            ImGui::ProgressBar(static_cast<float>(scan_task.progress.load()), ImVec2(240, 0)); ImGui::SameLine();
            if (ImGui::Button("Cancel##scan")) scan_task.cancel = true;
        } else if (ImGui::Button("Run scan")) {
            Params pc = P; ScanIn sc = sin;
            scan_task.start([pc, sc](std::atomic<bool>& c, std::atomic<double>& pr) { return run_scan(pc, sc, c, pr); });
        }
        if (!have_scan) return;
        if (!scan.error.empty()) ImGui::TextColored(kRed, "%s", scan.error.c_str());
        ImGui::SameLine(); if (ImGui::Button("Export CSV##scan")) export_scan();
        ImGui::Text("%zu stationary points, %d of %d parameter values have a halo minimum, %.0f ms", scan.pts.size(), scan.points_with_halo_min, sin.n, scan.ms);
        const char* ys[] = {"theta [deg]", "r", "E"};
        ImGui::SetNextItemWidth(120); ImGui::Combo("vertical axis", &scan_y, ys, 3);
        if (ImPlot::BeginPlot("##scan", ImVec2(-1, -1))) {
            ImPlot::SetupAxes(kScanNames[sin.param], ys[scan_y]);
            for (int t = 0; t < 3; ++t)
                for (int eq = 0; eq < 2; ++eq) {
                    std::vector<double> x, y;
                    for (const auto& s : scan.pts) {
                        if (s.type != t || s.equatorial != (eq == 1)) continue;
                        x.push_back(s.x);
                        y.push_back(scan_y == 0 ? s.theta * 180.0 / kPi : scan_y == 1 ? s.r : s.E);
                    }
                    if (x.empty()) continue;
                    static const char* tn[] = {"minimum", "maximum", "saddle"};
                    const std::string name = std::string(tn[t]) + (eq ? " (equatorial)" : " (HALO)");
                    ImPlot::SetNextMarkerStyle(eq ? ImPlotMarker_Square : ImPlotMarker_Circle, 4, type_color(static_cast<halo::PointType>(t)), 1.0f, type_color(static_cast<halo::PointType>(t)));
                    ImPlot::PlotScatter(name.c_str(), x.data(), y.data(), static_cast<int>(x.size()));
                }
            ImPlot::EndPlot();
        }
    }

    void tab_help() {
        ImGui::TextWrapped(
            "WHAT THIS IS\n"
            "A charged particle (charge-to-mass q~, angular momentum L) moves around a Kerr-Newman object (spin a, charge Q, optionally magnetic charge P). "
            "Axisymmetry and stationarity leave an effective potential E_eff(r, theta; L): a circular orbit sits at a stationary point of E_eff. "
            "A minimum is linearly stable. A halo orbit is a stable minimum OFF the equatorial plane (theta != pi/2).\n\n"
            "LANDSCAPE: E_eff over the meridional (rho, z) plane (right half mirrored). Dark grey = forbidden. Circles = off-plane (halo) points, squares = equatorial points; "
            "green minimum, red maximum, yellow saddle.\n\n"
            "POINTS: every stationary point found by grid seeding + damped Newton (dual-number gradient/Hessian, no finite differences), with Hessian eigenvalues, epicyclic frequencies "
            "from the flow Jacobian, the E < mu bound test and the Carter-constant residual. Tick 'Newton trace' to see every iterate and the convergence plot.\n\n"
            "CONFIRM: kicks the selected point and integrates with Gauss-Legendre; compares FFT peaks with the Jacobian frequencies (independent check of the linear analysis).\n\n"
            "INTEGRATOR: free orbit integration with RK4 / DOPRI5 / Gauss-Legendre and the drift of H, E, L, K; Poincare section.\n\n"
            "SCAN: bifurcation diagrams over L, q~, a, Q or P.\n\n"
            "REPRODUCIBILITY: every Export writes a CSV plus a JSON sidecar with the full configuration, git commit and column list under data/gui/. "
            "'Save config' writes a JSON that the command-line tools (halo, orbit) read too.\n\n"
            "LIMITS: the finder searches theta in [theta_min, pi/2] and mirrors (valid for the electric field, not for the dyonic one; known open item). "
            "Convention is 'internal' (a, Q as in the code); the Kovar 2008 conversion is still an open user gate. These are numerical candidates, not published results.");
    }
};

void run_selftest(const char* out_path) {
    std::ofstream out(out_path);
    App app;
    app.fr = run_finder(app.P, true);
    bool ok = app.fr.error.empty();
    out << "selftest: finder " << app.fr.reps.size() << " points, " << app.fr.ms << " ms, error='" << app.fr.error << "'\n";
    bool found_halo = false, found_saddle = false;
    for (const auto& r : app.fr.reps) {
        out << "  " << halo::to_string(r.point.type) << (r.point.equatorial ? " eq" : " halo") << " r=" << r.point.r
            << " theta=" << r.point.theta << " E=" << r.point.E << " omega_r=" << r.epicyclic.omega_r
            << " omega_theta=" << r.epicyclic.omega_theta << " residual=" << r.residual_max << "\n";
        if (r.point.type == halo::PointType::Minimum && !r.point.equatorial && std::abs(r.point.r - 1.11193) < 2e-5 &&
            std::abs(r.point.theta - 0.692663) < 2e-6 && std::abs(r.point.E + 1.87231) < 2e-5) found_halo = true;
        if (r.point.type == halo::PointType::Saddle && r.point.equatorial && std::abs(r.point.r - 1.12458) < 2e-5 &&
            std::abs(r.point.E + 1.83388) < 2e-5) found_saddle = true;
    }
    out << "halo minimum matches reference (r=1.11193 theta=0.692663 E=-1.87231): " << (found_halo ? "yes" : "NO") << "\n";
    out << "equatorial saddle matches reference (r=1.12458 E=-1.83388): " << (found_saddle ? "yes" : "NO") << "\n";
    ok = ok && found_halo && found_saddle;
    Params p1 = app.P;
    p1.L = 1.0;
    const FinderResult f1 = run_finder(p1, false);
    bool l1_ok = false;
    for (const auto& r : f1.reps)
        if (r.point.type == halo::PointType::Minimum && r.point.equatorial && std::abs(r.point.r - 1.22195) < 2e-5 && std::abs(r.point.E + 1.54522) < 2e-5) l1_ok = true;
    bool l1_halo = false;
    for (const auto& r : f1.reps) if (!r.point.equatorial && r.point.type == halo::PointType::Minimum) l1_halo = true;
    out << "L=1 equatorial minimum matches reference (r=1.22195 E=-1.54522): " << (l1_ok ? "yes" : "NO") << ", halo minimum present: " << (l1_halo ? "YES (unexpected)" : "no") << "\n";
    ok = ok && l1_ok && !l1_halo;
    for (const auto& r : app.fr.reps)
        if (r.point.type == halo::PointType::Minimum && !r.point.equatorial) {
            std::atomic<bool> c{false};
            std::atomic<double> pr{0};
            const ConfirmOut co = run_confirm(app.P, r, c, pr);
            out << "confirm: error='" << co.error << "' bounded=" << co.c.bounded << " max_dr=" << co.c.max_dr
                << " fft rel err " << co.c.rel_err_1 << ", " << co.c.rel_err_2 << "\n";
            ok = ok && co.error.empty() && co.c.bounded && co.c.rel_err_1 < 0.01 && co.c.rel_err_2 < 0.01;
            break;
        }
    // free integration: every integrator, drift of the mass shell and Poincare section
    for (const char* name : {"rk4", "dopri5", "gauss_legendre"}) {
        OrbitIn oi;
        oi.integrator = name;
        oi.r = 1.11193468; oi.theta = 0.69266334; oi.p_r = 1e-2; oi.p_theta = 1e-2; oi.L = 0.5;
        oi.h = std::string(name) == "rk4" ? 0.005 : 0.02;
        oi.lambda_max = 500;
        std::atomic<bool> c{false};
        std::atomic<double> pr{0};
        const OrbitOut o = run_orbit(app.P, oi, c, pr);
        double max_dH = 0, max_dE = 0, max_dK = 0;
        for (double v : o.dH) max_dH = std::max(max_dH, v);
        for (double v : o.dE) max_dE = std::max(max_dE, v);
        for (double v : o.dK) max_dK = std::max(max_dK, v);
        out << "orbit " << name << ": error='" << o.error << "' stop=" << o.stop << " steps=" << o.steps << " rejected=" << o.rejected
            << " max dH=" << max_dH << " dE=" << max_dE << " dK=" << max_dK << " poincare crossings=" << o.poincare.size() << "\n";
        ok = ok && o.error.empty() && o.stop == "max_lambda" && max_dH < 1e-9 && max_dK < 1e-6 && !o.poincare.empty();
    }
    out << (ok ? "SELFTEST PASSED\n" : "SELFTEST FAILED\n");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc >= 3 && std::string(argv[1]) == "--selftest") {
        run_selftest(argv[2]);
        return 0;
    }
    int start_tab = -1;  // --tab N (0 landscape ... 5 help): open that tab and, for 2..4, start its computation (used for screenshots)
    for (int i = 1; i + 1 < argc; ++i) if (std::string(argv[i]) == "--tab") start_tab = std::atoi(argv[i + 1]);
    if (!glfwInit()) return 1;
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);  // needed on macOS, harmless elsewhere
    const GLFWvidmode* mode = glfwGetVideoMode(glfwGetPrimaryMonitor());
    const int win_w = mode ? static_cast<int>(mode->width * 0.9) : 1600, win_h = mode ? static_cast<int>(mode->height * 0.88) : 950;
    GLFWwindow* window = glfwCreateWindow(win_w, win_h, "Halo orbit research app: Kerr-Newman", nullptr, nullptr);
    if (!window) { glfwTerminate(); return 1; }
    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;
    float sx = 1.0f, sy = 1.0f;
    glfwGetWindowContentScale(window, &sx, &sy);
    ImFontConfig fc;
    fc.SizePixels = 15.0f * sx;
    io.Fonts->AddFontDefault(&fc);
    ImGui::StyleColorsDark();
    ImGui::GetStyle().ScaleAllSizes(sx);
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init("#version 330");

    App app;
    long frame = 0;
    while (!glfwWindowShouldClose(window)) {
        ++frame;
        glfwPollEvents();
        app.poll_tasks();
        if (frame == 3 && start_tab >= 2 && start_tab <= 4) {
            app.refresh();
            if (start_tab == 2 && app.selected()) { Params pc = app.P; halo::HaloReport rep = *app.selected(); app.confirm_task.start([pc, rep](std::atomic<bool>& c, std::atomic<double>& pr) { return run_confirm(pc, rep, c, pr); }); }
            if (start_tab == 3) { if (const auto* s = app.selected()) { app.oin.r = s->point.r; app.oin.theta = s->point.theta; } app.oin.p_r = 1e-2; Params pc = app.P; OrbitIn oc = app.oin; app.orbit_task.start([pc, oc](std::atomic<bool>& c, std::atomic<double>& pr) { return run_orbit(pc, oc, c, pr); }); }
            if (start_tab == 4) { Params pc = app.P; ScanIn sc = app.sin; app.scan_task.start([pc, sc](std::atomic<bool>& c, std::atomic<double>& pr) { return run_scan(pc, sc, c, pr); }); }
        }
        if (app.force || (app.dirty && app.auto_update && !ImGui::IsAnyItemActive() && !ImGui::IsMouseDown(0))) app.refresh();
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();
        const ImGuiViewport* vp = ImGui::GetMainViewport();
        ImGui::SetNextWindowPos(vp->WorkPos);
        ImGui::SetNextWindowSize(vp->WorkSize);
        ImGui::Begin("main", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoBringToFrontOnFocus);
        ImGui::BeginChild("params", ImVec2(360 * sx, -ImGui::GetFrameHeightWithSpacing()), ImGuiChildFlags_Borders);
        app.panel_params();
        ImGui::EndChild();
        ImGui::SameLine();
        ImGui::BeginChild("main_area", ImVec2(0, -ImGui::GetFrameHeightWithSpacing()));
        if (ImGui::BeginTabBar("tabs")) {
            if (ImGui::BeginTabItem("Landscape", nullptr, frame < 6 && start_tab == 0 ? ImGuiTabItemFlags_SetSelected : 0)) { app.tab_landscape(); ImGui::EndTabItem(); }
            if (ImGui::BeginTabItem("Points", nullptr, frame < 6 && start_tab == 1 ? ImGuiTabItemFlags_SetSelected : 0)) { app.tab_points(); ImGui::EndTabItem(); }
            if (ImGui::BeginTabItem("Confirm", nullptr, frame < 6 && start_tab == 2 ? ImGuiTabItemFlags_SetSelected : 0)) { app.tab_confirm(); ImGui::EndTabItem(); }
            if (ImGui::BeginTabItem("Integrator", nullptr, frame < 6 && start_tab == 3 ? ImGuiTabItemFlags_SetSelected : 0)) { app.tab_integrator(); ImGui::EndTabItem(); }
            if (ImGui::BeginTabItem("Scan", nullptr, frame < 6 && start_tab == 4 ? ImGuiTabItemFlags_SetSelected : 0)) { app.tab_scan(); ImGui::EndTabItem(); }
            if (ImGui::BeginTabItem("Help", nullptr, frame < 6 && start_tab == 5 ? ImGuiTabItemFlags_SetSelected : 0)) { app.tab_help(); ImGui::EndTabItem(); }
            ImGui::EndTabBar();
        }
        ImGui::EndChild();
        if (frame == 20 && start_tab >= 0) { int ww, wh, fw, fh; glfwGetWindowSize(window, &ww, &wh); glfwGetFramebufferSize(window, &fw, &fh);
            std::ofstream d("build/guidbg.txt"); d << "win " << ww << "x" << wh << " fb " << fw << "x" << fh << " scale " << sx << " display " << ImGui::GetIO().DisplaySize.x << "x" << ImGui::GetIO().DisplaySize.y
            << " fbscale " << ImGui::GetIO().DisplayFramebufferScale.x << " conf samples " << app.conf.c.lambda.size() << " last lambda " << (app.conf.c.lambda.empty() ? 0.0 : app.conf.c.lambda.back()) << " om_r.n " << app.conf.om_r.size() << " om_r.back " << (app.conf.om_r.empty() ? 0.0 : app.conf.om_r.back()) << "\n"; }
        ImGui::TextDisabled("status: %s   |   build %s", app.status.c_str(), HALO_GIT_HASH);
        ImGui::End();
        ImGui::Render();
        int w, h;
        glfwGetFramebufferSize(window, &w, &h);
        glViewport(0, 0, w, h);
        glClearColor(0.08f, 0.08f, 0.09f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        glfwSwapBuffers(window);
    }
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImPlot::DestroyContext();
    ImGui::DestroyContext();
    glfwDestroyWindow(window);
    glfwTerminate();
    return 0;
}
