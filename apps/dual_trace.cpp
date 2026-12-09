// dual_trace: show how a derivative travels through ONE expression, node by
// node (PLAN section 4c-bis, catalogue F: "dual numbers: computational graph").
//
// Expression: Sigma = r^2 + a^2 cos^2(theta)   (PLAN section 1.2)
// Every intermediate result is a Dual<double>; its (v, d) is printed as JSON.
// The final node is cross-checked against KerrNewman::Sigma<Dual>.
//
//   dual_trace <a> <r> <theta> <wrt: r|theta> [out.json]
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/dual.hpp"
#include "halo/spacetimes/kerr_newman.hpp"

namespace {

using halo::Dual;
using nlohmann::json;

struct Trace {
    json nodes = json::array();
    int next_id = 0;

    // Record a node and return its id.
    int add(const std::string& label, const std::string& op, std::vector<int> inputs,
            const Dual<double>& value) {
        const int id = next_id++;
        nodes.push_back({{"id", id}, {"label", label}, {"op", op}, {"inputs", inputs},
                         {"v", value.v}, {"d", value.d}});
        return id;
    }
};

}  // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "usage: dual_trace <a> <r> <theta> <wrt: r|theta> [out.json]\n";
        return 2;
    }
    double a = 0.0, r = 0.0, theta = 0.0;
    try {
        a = std::stod(argv[1]);
        r = std::stod(argv[2]);
        theta = std::stod(argv[3]);
    } catch (const std::exception&) {
        std::cerr << "dual_trace: <a> <r> <theta> must be numbers\n";
        return 2;
    }
    const std::string wrt = argv[4];
    if (wrt != "r" && wrt != "theta") {
        std::cerr << "dual_trace: <wrt> must be r or theta\n";
        return 2;
    }

    // Seed the chosen variable with derivative 1, the other with 0.
    const Dual<double> R = (wrt == "r") ? halo::variable(r) : Dual<double>(r);
    const Dual<double> TH = (wrt == "theta") ? halo::variable(theta) : Dual<double>(theta);
    const Dual<double> A2(a * a);  // constant

    // Sigma = r*r + ((a^2 * cos(theta)) * cos(theta)), one operation per node.
    // The multiplication ORDER matches KerrNewman::Sigma exactly (left to right):
    // floating-point multiplication is not associative, and the cross-check below
    // compares bit for bit.
    using halo::cos;
    Trace t;
    const auto nR = t.add("r", "variable", {}, R);
    const auto nTH = t.add("theta", "variable", {}, TH);
    const auto nA2 = t.add("a^2", "constant", {}, A2);
    const Dual<double> r2 = R * R;
    const auto nr2 = t.add("r*r", "mul", {nR, nR}, r2);
    const Dual<double> c = cos(TH);
    const auto nc = t.add("cos(theta)", "cos", {nTH}, c);
    const Dual<double> a2c = A2 * c;
    const auto na2c = t.add("a^2 cos", "mul", {nA2, nc}, a2c);
    const Dual<double> a2c2 = a2c * c;
    const auto na2c2 = t.add("a^2 cos^2", "mul", {na2c, nc}, a2c2);
    const Dual<double> sigma = r2 + a2c2;
    t.add("Sigma", "add", {nr2, na2c2}, sigma);

    // Cross-check against the library function used by the real code.
    const halo::KerrNewman kn(halo::SpacetimeParams{1.0, a, 0.0});
    const Dual<double> lib = kn.Sigma<Dual<double>>(R, TH);

    json out;
    out["schema_version"] = 1;
    out["expression"] = "Sigma = r^2 + a^2 cos^2(theta)";
    out["wrt"] = wrt;
    out["a"] = a;
    out["r"] = r;
    out["theta"] = theta;
    out["nodes"] = t.nodes;
    out["matches_library"] = (lib.v == sigma.v) && (lib.d == sigma.d);

    std::cout << std::setprecision(17);
    if (argc >= 6) {
        std::ofstream file(argv[5]);
        if (!file) {
            std::cerr << "dual_trace: cannot write " << argv[5] << "\n";
            return 1;
        }
        file << std::setprecision(17) << out.dump(2) << "\n";
    } else {
        std::cout << out.dump(2) << "\n";
    }
    return out["matches_library"].get<bool>() ? 0 : 1;
}
