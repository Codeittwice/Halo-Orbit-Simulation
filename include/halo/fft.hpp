// fft.hpp: a small in-repo radix-2 FFT and spectral peak finder (PLAN section 4 step 7, M6).
// No extra dependency. Used to read the oscillation frequencies of r(lambda), theta(lambda).
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

namespace halo {

constexpr double kTwoPi = 6.283185307179586476925286766559;

// In-place iterative radix-2 Cooley-Tukey FFT; a.size() must be a power of two.
inline void fft_inplace(std::vector<std::complex<double>>& a) {
    const std::size_t n = a.size();
    for (std::size_t i = 1, j = 0; i < n; ++i) {  // bit-reversal permutation
        std::size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (std::size_t len = 2; len <= n; len <<= 1) {
        const double ang = -kTwoPi / static_cast<double>(len);
        const std::complex<double> wl(std::cos(ang), std::sin(ang));
        for (std::size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (std::size_t k = 0; k < len / 2; ++k) {
                const auto u = a[i + k], v = a[i + k + len / 2] * w;
                a[i + k] = u + v;
                a[i + k + len / 2] = u - v;
                w *= wl;
            }
        }
    }
}

// Amplitude spectrum of uniformly sampled data (dt apart): mean removed, Hann window, zero-padded
// to a power of two >= pad_factor * size. omega[k] = 2 pi k / (N dt).
struct Spectrum {
    std::vector<double> omega, magnitude;
};

inline Spectrum amplitude_spectrum(const std::vector<double>& x, double dt, int pad_factor = 4) {
    const std::size_t n = x.size();
    double mean = 0.0;
    for (double v : x) mean += v;
    mean /= static_cast<double>(n);
    std::size_t N = 1;
    while (N < pad_factor * n) N <<= 1;
    std::vector<std::complex<double>> a(N, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const double hann = 0.5 * (1.0 - std::cos(kTwoPi * static_cast<double>(i) / static_cast<double>(n - 1)));
        a[i] = (x[i] - mean) * hann;
    }
    fft_inplace(a);
    Spectrum s;
    for (std::size_t k = 0; k <= N / 2; ++k) {
        s.omega.push_back(kTwoPi * static_cast<double>(k) / (static_cast<double>(N) * dt));
        s.magnitude.push_back(std::abs(a[k]));
    }
    return s;
}

// Largest peak with omega in [lo, hi], refined by parabolic interpolation of log-magnitude.
// Also returns the median magnitude in the window (to judge whether the peak is real).
struct Peak {
    double omega = std::numeric_limits<double>::quiet_NaN();
    double magnitude = 0.0, median = 0.0;
};

inline Peak find_peak(const Spectrum& s, double lo, double hi) {
    Peak p;
    std::size_t best = 0;
    bool any = false;
    std::vector<double> window;
    for (std::size_t k = 1; k + 1 < s.omega.size(); ++k) {
        if (s.omega[k] < lo || s.omega[k] > hi) continue;
        window.push_back(s.magnitude[k]);
        if (!any || s.magnitude[k] > s.magnitude[best]) { best = k; any = true; }
    }
    if (!any) return p;
    std::nth_element(window.begin(), window.begin() + window.size() / 2, window.end());
    p.median = window[window.size() / 2];
    p.magnitude = s.magnitude[best];
    const double ym = std::log(s.magnitude[best - 1] + 1e-300), y0 = std::log(s.magnitude[best] + 1e-300),
                 yp = std::log(s.magnitude[best + 1] + 1e-300);
    const double denom = ym - 2 * y0 + yp;
    const double delta = denom != 0.0 ? 0.5 * (ym - yp) / denom : 0.0;
    p.omega = s.omega[best] + delta * (s.omega[best + 1] - s.omega[best]);
    return p;
}

}  // namespace halo
