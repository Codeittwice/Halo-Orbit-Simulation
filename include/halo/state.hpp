// state.hpp: the 8D phase-space state of a charged test particle (PLAN section 3.3).
//
//   y = (t, r, theta, phi,  p_t, p_r, p_theta, p_phi)
//        x^0 .. x^3         p_0 .. p_3          (p_mu are covariant canonical momenta)
//
// p_t and p_phi are kept as variables on purpose: their conservation is a free
// sanity test of every integrator.
#pragma once

#include <array>

#include "halo/concepts.hpp"

namespace halo {

template <class Scalar = double>
struct State {
    std::array<Scalar, 4> x{};  // t, r, theta, phi
    std::array<Scalar, 4> p{};  // p_t, p_r, p_theta, p_phi
};

// Flat 8-vector <-> State. Index layout: y[0..3] = x, y[4..7] = p.
inline Vec8 pack(const State<double>& s) {
    Vec8 y;
    for (int i = 0; i < 4; ++i) {
        y(i) = s.x[i];
        y(4 + i) = s.p[i];
    }
    return y;
}

inline State<double> unpack(const Vec8& y) {
    State<double> s;
    for (int i = 0; i < 4; ++i) {
        s.x[i] = y(i);
        s.p[i] = y(4 + i);
    }
    return s;
}

}  // namespace halo
