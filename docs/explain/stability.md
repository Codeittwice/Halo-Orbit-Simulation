# Dynamic confirmation (M6)

Code: `include/halo/confirm.hpp`, `fft.hpp`; run `halo <config> --confirm [--confirm-orbit orbit.csv]`.

A stationary point of E_eff with a positive-definite Hessian is only *linearly* stable on paper. M6 checks it by
integration: start at (r0, theta0), perturb p_r and p_theta by 1e-6, re-solve p_t onto the mass shell (same L), and
integrate with the symplectic Gauss-Legendre method (no numerical damping or growth) for 1000 periods of the slowest mode.

- **Stable orbit:** deviations stay O(delta); the FFT of r(lambda), theta(lambda) (in-repo radix-2 FFT, Hann window,
  zero padding, parabolic peak refinement) peaks at the Jacobian frequencies omega_r, omega_theta.
- **Unstable orbit (negative control):** the deviation grows like exp(gamma lambda); the run stops once it exceeds
  `diverge_dev`, and gamma (fit between 1e3 and 1e5 times delta) is compared with the Jacobian's largest Re(eigenvalue).

Results are in `docs/validation_log.md` (M6).
