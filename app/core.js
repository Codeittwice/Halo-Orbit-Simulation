// core.js: the Kerr-Newman (and dyonic) effective-potential physics in plain JavaScript.
// A faithful port of include/halo/{spacetimes/kerr_newman,fields/kn_charge,fields/kn_dyonic,effective_potential,halo_finder}.hpp
// (PLAN sections 1.2, 1.4, 4). Derivatives here are central finite differences (the C++ uses dual numbers);
// this page is for exploring, the C++ programs are the validated reference.
"use strict";

function makeSystem(p) {
  // p: {a, Q, P, qt, L, mu, M}
  return { a: p.a, Q: p.Q, P: p.P || 0, qt: p.qt, L: p.L, mu: p.mu || 1, M: p.M || 1 };
}

// inverse metric and potential at (r, theta)
function fields(S, r, th) {
  const s = Math.sin(th), c = Math.cos(th), s2 = s * s;
  const a = S.a, Qe2 = S.Q * S.Q + S.P * S.P;
  const sig = r * r + a * a * c * c;
  const delta = r * r - 2 * S.M * r + a * a + Qe2;
  const tm = 2 * S.M * r - Qe2;
  const r2a2 = r * r + a * a;
  const sd = sig * delta;
  return {
    gtt: -(r2a2 * r2a2 - delta * a * a * s2) / sd,          // g^tt
    gtp: -(a * tm) / sd,                                    // g^t phi
    gpp: (delta - a * a * s2) / (sd * s2),                  // g^phi phi
    grr: delta / sig,                                       // g^rr
    gthth: 1 / sig,                                         // g^theta theta
    At: -(S.Q * r + S.P * a * c) / sig,                     // A_t
    Ap: (S.Q * r * a * s2 + S.P * r2a2 * c) / sig,          // A_phi
    delta, sig,
  };
}

// E_eff(r, theta; L), PLAN 1.4. NaN where D < 0.
function Eeff(S, r, th) {
  const f = fields(S, r, th), q = S.qt * S.mu;
  const piphi = S.L - q * f.Ap, b = f.gtp * piphi;
  const D = b * b - f.gtt * (f.gpp * piphi * piphi + S.mu * S.mu);
  if (!(D >= 0)) return NaN;
  return -q * f.At - (Math.sqrt(D) - b) / f.gtt;
}

function gradE(S, r, th) {
  const hr = 1e-6 * Math.max(1, r), ht = 1e-6;
  return [(Eeff(S, r + hr, th) - Eeff(S, r - hr, th)) / (2 * hr),
          (Eeff(S, r, th + ht) - Eeff(S, r, th - ht)) / (2 * ht)];
}

function hessE(S, r, th) {
  const hr = 1e-4 * Math.max(1, r), ht = 1e-4;
  const e0 = Eeff(S, r, th);
  const err = Eeff(S, r + hr, th) - 2 * e0 + Eeff(S, r - hr, th);
  const ett = Eeff(S, r, th + ht) - 2 * e0 + Eeff(S, r, th - ht);
  const ert = (Eeff(S, r + hr, th + ht) - Eeff(S, r + hr, th - ht) - Eeff(S, r - hr, th + ht) + Eeff(S, r - hr, th - ht)) / 4;
  return { rr: err / (hr * hr), rt: ert / (hr * ht), tt: ett / (ht * ht) };
}

function eig2(h) {
  const mean = 0.5 * (h.rr + h.tt), rad = Math.hypot(0.5 * (h.rr - h.tt), h.rt);
  return [mean - rad, mean + rad];
}

function classify(e1, e2) {
  const scale = Math.max(Math.abs(e1), Math.abs(e2));
  if (Math.abs(e1) <= 1e-9 * scale) return "degenerate";
  if (e1 > 0) return "min";
  if (e2 < 0) return "max";
  return "saddle";
}

// damped Newton on grad E = 0 inside the box (halo_finder.hpp newton_refine)
function newton(S, r, th, box) {
  const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
  let g = gradE(S, r, th), gn = Math.hypot(g[0], g[1]);
  if (!isFinite(gn)) return null;
  for (let it = 0; it < 80 && gn >= 1e-8; it++) {
    const h = hessE(S, r, th), det = h.rr * h.tt - h.rt * h.rt;
    if (!isFinite(det) || det === 0) return null;
    const dr = -(h.tt * g[0] - h.rt * g[1]) / det, dt = -(-h.rt * g[0] + h.rr * g[1]) / det;
    let alpha = 1, ok = false;
    for (let k = 0; k < 30; k++, alpha *= 0.5) {
      const rn = clamp(r + alpha * dr, box.rmin, box.rmax), tn = clamp(th + alpha * dt, box.tmin, Math.PI - box.tmin);
      const gnew = gradE(S, rn, tn), gnn = Math.hypot(gnew[0], gnew[1]);
      if (isFinite(gnn) && gnn < (1 - 1e-4 * alpha) * gn) { r = rn; th = tn; g = gnew; gn = gnn; ok = true; break; }
    }
    if (!ok) return null;
  }
  if (gn >= 1e-8) return null;
  const e = eig2(hessE(S, r, th));
  return { r, theta: th, E: Eeff(S, r, th), e1: e[0], e2: e[1], type: classify(e[0], e[1]),
           equatorial: Math.abs(th - Math.PI / 2) < 1e-6, grad: gn };
}

// all stationary points in the box; theta over the FULL range (works for fields without mirror symmetry)
function findPoints(S, box, Nr = 120, Nt = 91) {
  const rs = [], ts = [];
  for (let i = 0; i < Nr; i++) rs.push(box.rmin * Math.pow(box.rmax / box.rmin, i / (Nr - 1)));
  for (let j = 0; j < Nt; j++) ts.push(box.tmin + (Math.PI - 2 * box.tmin) * j / (Nt - 1));
  const E = new Float64Array(Nr * Nt), G = new Float64Array(Nr * Nt);
  for (let i = 0; i < Nr; i++) for (let j = 0; j < Nt; j++) {
    const e = Eeff(S, rs[i], ts[j]); E[i * Nt + j] = e;
    if (isFinite(e)) { const g = gradE(S, rs[i], ts[j]); G[i * Nt + j] = Math.hypot(g[0], g[1]); } else G[i * Nt + j] = NaN;
  }
  const seeds = [];
  for (const F of [E, G]) for (let i = 1; i < Nr - 1; i++) for (let j = 1; j < Nt - 1; j++) {
    const c = F[i * Nt + j]; if (!isFinite(c)) continue;
    let low = true;
    for (let di = -1; di <= 1 && low; di++) for (let dj = -1; dj <= 1; dj++) {
      if (!di && !dj) continue;
      const n = F[(i + di) * Nt + j + dj]; if (!isFinite(n) || n <= c) { low = false; break; }
    }
    if (low) seeds.push([rs[i], ts[j]]);
  }
  const found = [];
  for (const [r0, t0] of seeds) {
    const p = newton(S, r0, t0, box); if (!p) continue;
    if (!found.some(q => Math.abs(q.r - p.r) < 1e-5 * Math.max(1, p.r) && Math.abs(q.theta - p.theta) < 1e-5)) found.push(p);
  }
  found.sort((x, y) => x.r - y.r);
  return found;
}

// ---- orbit integration (reduced flow on (r, theta, p_r, p_theta) at fixed E, L) -----------------
function Hfun(S, E, r, th, pr, pth) {
  const f = fields(S, r, th), q = S.qt * S.mu;
  const pit = -E - q * f.At, piph = S.L - q * f.Ap;
  return 0.5 * (f.gtt * pit * pit + 2 * f.gtp * pit * piph + f.gpp * piph * piph + f.grr * pr * pr + f.gthth * pth * pth);
}

function flow(S, E, y) {
  const [r, th, pr, pth] = y, f = fields(S, r, th);
  const hr = 1e-6 * Math.max(1, r), ht = 1e-6;
  const dHr = (Hfun(S, E, r + hr, th, pr, pth) - Hfun(S, E, r - hr, th, pr, pth)) / (2 * hr);
  const dHt = (Hfun(S, E, r, th + ht, pr, pth) - Hfun(S, E, r, th - ht, pr, pth)) / (2 * ht);
  return [f.grr * pr, f.gthth * pth, -dHr, -dHt];
}

// RK4 from a stationary point with p_r perturbed; returns samples and the mass-shell drift
function simulate(S, pt, opts) {
  const { steps = 20000, h = 0.02, dpr = 1e-3, dpth = 0, every = 4 } = opts || {};
  let y = [pt.r, pt.theta, dpr, dpth];
  const E = pt.E, H0 = Hfun(S, E, y[0], y[1], y[2], y[3]);
  const out = [[y[0], y[1], 0]]; let maxdr = 0, maxdt = 0, drift = 0, ok = true;
  const add = (a, b, s) => a.map((v, i) => v + s * b[i]);
  for (let n = 1; n <= steps; n++) {
    const k1 = flow(S, E, y), k2 = flow(S, E, add(y, k1, h / 2)), k3 = flow(S, E, add(y, k2, h / 2)), k4 = flow(S, E, add(y, k3, h));
    y = y.map((v, i) => v + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
    if (!y.every(isFinite) || y[0] <= 0) { ok = false; break; }
    maxdr = Math.max(maxdr, Math.abs(y[0] - pt.r)); maxdt = Math.max(maxdt, Math.abs(y[1] - pt.theta));
    drift = Math.max(drift, Math.abs(Hfun(S, E, y[0], y[1], y[2], y[3]) - H0));
    if (n % every === 0) out.push([y[0], y[1], n * h]);
  }
  return { samples: out, maxdr, maxdt, drift, ok };
}

// oblate spheroidal map to the meridional plane
function toMeridional(a, r, th) { return [Math.sqrt(r * r + a * a) * Math.sin(th), r * Math.cos(th)]; }
function fromMeridional(a, rho, z) {
  const t = rho * rho + z * z - a * a, r2 = 0.5 * (t + Math.sqrt(t * t + 4 * a * a * z * z)), r = Math.sqrt(r2);
  return [r, Math.acos(Math.max(-1, Math.min(1, z / r)))];
}

if (typeof module !== "undefined") module.exports = { makeSystem, Eeff, gradE, hessE, newton, findPoints, simulate, toMeridional, fromMeridional, eig2 };
