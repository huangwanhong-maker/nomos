// Several populations, each revising by its own protocol: the multi-population mean dynamic, its rest points and recurrent states
// reached from many starting profiles, and the regimes into which a society's conduct settles with the shares of starts each draws
// (decision 0022).
//
// Populations p = 1, …, P of mass one each (a population's mass enters its payoffs, not its state); population p plays n_p strategies, its
// state x^p lies on the simplex X_p, and a population game gives each strategy of each population its payoff F^p_i(x), x = (x^1, …, x^P)
// ∈ X = Π_p X_p (Sandholm 2010, §2.1). Population p revises by a protocol ρ^p at the rate λ_p > 0 of its agents' clocks, and the
// multi-population mean dynamic is
//
//     ẋ^p_i = λ_p ( Σ_j x^p_j ρ^p_ji(F^p(x), x^p) − x^p_i Σ_j ρ^p_ij(F^p(x), x^p) )      (Sandholm 2010, eq. 4.7)
//
// each population's field that of decision 0017 evaluated at its own payoffs. The rates change no rest point (a rest point of each
// population's field, whatever its speed) and may change which rest point a start reaches.
//
// What conduct settles into is computed, not assumed: from each of a set of starting profiles (a grid on X, uniform draws on it, or
// profiles a caller declares, such as the conduct a law finds in place) the dynamic is run until its field is below a tolerance or a
// horizon passes. The end states are grouped by distance into regimes: a regime is a rest point reached (with whether it is a Nash
// equilibrium and whether it returns after small perturbations), or, for starts that do not settle, a recurrent regime represented by its
// time average over the last half of the horizon with the range it moves over. Each regime carries the share of starts it draws: its
// basin's share of the starts, an estimate of the basin's measure when the starts are uniform and an exact count when they are declared.
//
// Remark. Which regime a society settles in can depend on where it starts: history matters wherever there are several regimes (David
// 1985; Arthur 1989; Young 1998, ch. 1). A share is a property of the declared set of starts, not a probability of the world.
//
// Accuracy: the classical Runge–Kutta method with a declared step, each population's state clipped to its simplex and renormalised after
// each step (removing rounding only). Best response is a differential inclusion; its trajectory takes the uniform law on ties. A regime's
// stability is tested by perturbation (a declared number of tangent perturbations of a declared size, each run back), not by the spectrum
// of the Jacobian, which a best response does not have; a rest point on the boundary of a face may be stable within the face and not
// outside it, and the perturbations go in every direction of X.
//
// Source: W. H. Sandholm, Population Games and Evolutionary Dynamics, MIT Press 2010, ch. 2–5; J. Hofbauer and K. Sigmund, Evolutionary
// Games and Population Dynamics, Cambridge 1998, §10–11 (bimatrix games: the replicator's constant of motion in matching pennies);
// R. D. McKelvey and T. R. Palfrey, "Quantal response equilibria for normal form games", Games Econ. Behav. 10 (1995) 6–38 (the logit's
// rest points); H. P. Young, Individual Strategy and Social Structure, Princeton 1998; P. A. David, "Clio and the economics of QWERTY",
// Am. Econ. Rev. 75 (1985) 332–337; W. B. Arthur, "Competing technologies, increasing returns, and lock-in by historical events", Econ. J.
// 99 (1989) 116–131.

#pragma once

#include <nomos/games/dynamics.hpp>

#include <calx/random/stream.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace nomos::games::populations {

using dynamics::Protocol;
using State = dynamics::State;
using Profile = std::vector<State>;                         // a state for each population
using Payoffs = std::vector<std::vector<double>>;           // F^p_i(x)
using Game = std::function<Payoffs(const Profile&)>;

namespace detail {
inline void require(bool ok, const std::string& what) {
  if (!ok) throw std::invalid_argument("nomos::games::populations: " + what);
}
}  // namespace detail

// How each population revises.
struct Revision {
  std::vector<Protocol> protocols;  // one for each population
  std::vector<double> rates;        // λ_p; empty means one for every population
  double eta = 0.1;                 // the logit's noise level, where a population revises by logit
};

inline std::size_t populations(const Revision& r) { return r.protocols.size(); }

inline void check_profile(const Profile& x, std::size_t P = 0) {
  detail::require(!x.empty(), "a profile has at least one population");
  if (P) detail::require(x.size() == P, "a state for every population");
  for (const auto& s : x) {
    detail::require(!s.empty(), "a population plays at least one strategy");
    double t = 0;
    for (double v : s) detail::require(v >= -1e-12, "shares are not negative"), t += v;
    detail::require(std::abs(t - 1) <= 1e-9, "each population's shares sum to one");
  }
}

// The field at x: each population's field (decision 0017's closed forms) at its own payoffs, times its rate.
inline Profile field(const Revision& r, const Game& F, const Profile& x) {
  const std::size_t P = populations(r);
  detail::require(P == x.size(), "a protocol for every population");
  detail::require(r.rates.empty() || r.rates.size() == P, "a rate for every population, or none");
  const auto f = F(x);
  detail::require(f.size() == P, "the game gives payoffs to every population");
  Profile v(P);
  for (std::size_t p = 0; p < P; p++) {
    detail::require(f[p].size() == x[p].size(), "the game gives a payoff for every strategy of population " + std::to_string(p));
    const auto& fp = f[p];
    const dynamics::Game constant = [&fp](const State&) { return fp; };
    v[p] = dynamics::field(r.protocols[p], constant, x[p], r.eta);
    const double lambda = r.rates.empty() ? 1.0 : r.rates[p];
    for (auto& c : v[p]) c *= lambda;
  }
  return v;
}

inline double speed(const Profile& v) {
  double m = 0;
  for (const auto& s : v)
    for (double c : s) m = std::max(m, std::abs(c));
  return m;
}

inline double distance(const Profile& a, const Profile& b) {
  double m = 0;
  for (std::size_t p = 0; p < a.size(); p++)
    for (std::size_t i = 0; i < a[p].size(); i++) m = std::max(m, std::abs(a[p][i] - b[p][i]));
  return m;
}

namespace detail {
inline Profile add(const Profile& a, const Profile& b, double c) {
  Profile y = a;
  for (std::size_t p = 0; p < a.size(); p++)
    for (std::size_t i = 0; i < a[p].size(); i++) y[p][i] += c * b[p][i];
  return y;
}
inline void project(Profile& x) {
  for (auto& s : x) {
    double t = 0;
    for (auto& v : s) v = std::max(0.0, v), t += v;
    for (auto& v : s) v /= t;
  }
}
}  // namespace detail

// One step of the classical Runge–Kutta method, each population kept on its simplex.
inline Profile step(const Revision& r, const Game& F, const Profile& x, double h) {
  const auto k1 = field(r, F, x), k2 = field(r, F, detail::add(x, k1, h / 2)), k3 = field(r, F, detail::add(x, k2, h / 2)),
             k4 = field(r, F, detail::add(x, k3, h));
  Profile y = x;
  for (std::size_t p = 0; p < x.size(); p++)
    for (std::size_t i = 0; i < x[p].size(); i++) y[p][i] += h / 6 * (k1[p][i] + 2 * k2[p][i] + 2 * k3[p][i] + k4[p][i]);
  detail::project(y);
  return y;
}

struct Trajectory {
  std::vector<double> t;
  std::vector<Profile> x;
};

inline Trajectory trajectory(const Revision& r, const Game& F, Profile x, double T, double h, std::size_t every = 1) {
  check_profile(x, populations(r));
  detail::require(T >= 0 && h > 0 && every > 0, "a horizon not negative, a positive step and a positive stride");
  const std::size_t steps = static_cast<std::size_t>(std::ceil(T / h - 1e-9));
  Trajectory out;
  out.t.push_back(0), out.x.push_back(x);
  for (std::size_t s = 1; s <= steps; s++) {
    x = step(r, F, x, h);
    if (s % every == 0 || s == steps) out.t.push_back(s * h), out.x.push_back(x);
  }
  return out;
}

// Where a start goes: run until the field's largest component is below `tol` (a rest point) or the horizon passes (not settled), keeping
// the time average and the range of the last half of the run.
struct Settling {
  Profile end;
  bool settled = false;
  double time = 0;
  Profile average;    // over the last half of the run
  double spread = 0;  // the largest range of any share over the last half
};

struct Options {
  double horizon = 200;
  double step = 0.05;
  double tol = 1e-7;        // the field's largest component at a rest point
  double group = 1e-3;      // end states within this distance (largest share difference) are one regime
  std::size_t perturbations = 8;
  double size = 1e-3;       // of each perturbation, in the largest share moved
  std::uint64_t seed = 20261205;
};

inline Settling settle(const Revision& r, const Game& F, Profile x, const Options& o = {}) {
  check_profile(x, populations(r));
  detail::require(o.horizon > 0 && o.step > 0 && o.tol > 0, "a positive horizon, step and tolerance");
  const std::size_t steps = static_cast<std::size_t>(std::ceil(o.horizon / o.step)), half = steps / 2;
  Settling out;
  Profile lo = x, hi = x, sum = x;
  for (auto& s : sum)
    for (auto& v : s) v = 0;
  std::size_t counted = 0;
  for (std::size_t s = 1; s <= steps; s++) {
    if (speed(field(r, F, x)) <= o.tol) {
      out.settled = true, out.time = (s - 1) * o.step;
      break;
    }
    x = step(r, F, x, o.step);
    if (s == half) lo = x, hi = x;
    if (s >= half) {
      for (std::size_t p = 0; p < x.size(); p++)
        for (std::size_t i = 0; i < x[p].size(); i++)
          sum[p][i] += x[p][i], lo[p][i] = std::min(lo[p][i], x[p][i]), hi[p][i] = std::max(hi[p][i], x[p][i]);
      counted++;
    }
    out.time = s * o.step;
  }
  out.end = x;
  if (out.settled || counted == 0) {
    out.average = x;
  } else {
    out.average = sum;
    for (auto& s : out.average)
      for (auto& v : s) v /= static_cast<double>(counted);
    out.spread = distance(lo, hi);
  }
  return out;
}

// Whether every strategy in use in every population earns that population's best payoff, within `tol`.
inline bool is_nash(const Game& F, const Profile& x, double tol = 1e-6) {
  const auto f = F(x);
  for (std::size_t p = 0; p < x.size(); p++) {
    const double m = *std::max_element(f[p].begin(), f[p].end());
    for (std::size_t i = 0; i < x[p].size(); i++)
      if (x[p][i] > tol && f[p][i] < m - tol) return false;
  }
  return true;
}

// Starting profiles: a grid on each simplex (the shares multiples of 1/k; with `interior`, only those with every share positive), its
// product over the populations; uniform draws on X (each simplex by normalised exponential spacings).
inline std::vector<State> simplex_grid(std::size_t n, std::size_t k, bool interior = false) {
  detail::require(n >= 1 && k >= 1, "at least one strategy and one division");
  std::vector<State> out;
  std::vector<std::size_t> c(n, 0);
  std::function<void(std::size_t, std::size_t)> rec = [&](std::size_t i, std::size_t left) {
    if (i + 1 == n) {
      c[i] = left;
      if (interior && std::any_of(c.begin(), c.end(), [](std::size_t v) { return v == 0; })) return;
      State s(n);
      for (std::size_t j = 0; j < n; j++) s[j] = static_cast<double>(c[j]) / static_cast<double>(k);
      out.push_back(s);
      return;
    }
    for (std::size_t v = 0; v <= left; v++) c[i] = v, rec(i + 1, left - v);
  };
  rec(0, k);
  return out;
}

inline std::vector<Profile> product_grid(const std::vector<std::size_t>& sizes, std::size_t k, bool interior = false) {
  std::vector<Profile> out{Profile{}};
  for (std::size_t n : sizes) {
    const auto g = simplex_grid(n, k, interior);
    std::vector<Profile> next;
    for (const auto& x : out)
      for (const auto& s : g) {
        auto y = x;
        y.push_back(s);
        next.push_back(std::move(y));
      }
    out = std::move(next);
  }
  return out;
}

inline std::vector<Profile> uniform_profiles(const std::vector<std::size_t>& sizes, std::size_t count, std::uint64_t seed) {
  calx::random::Stream g(seed, 0x504F5055u, static_cast<std::uint32_t>(sizes.size()), 22);
  std::vector<Profile> out(count);
  for (auto& x : out)
    for (std::size_t n : sizes) {
      State s(n);
      double t = 0;
      for (auto& v : s) v = g.exponential(), t += v;
      for (auto& v : s) v /= t;
      x.push_back(s);
    }
  return out;
}

// A regime: where some starts settle, or, for starts that do not, what they recur over.
struct Regime {
  std::string kind;          // "rest point" or "recurrent"
  Profile state;             // the rest point, or the time average
  double spread = 0;         // for a recurrent regime, the range it moves over
  std::vector<std::size_t> starts;  // the indices of the starts it draws
  double share = 0;          // starts drawn / starts
  bool nash = false;         // of the state
  bool stable = false;       // every perturbation returned (rest points only)
  std::size_t returned = 0;  // perturbations that returned
};

struct Regimes {
  std::vector<Regime> regimes;
  std::vector<std::size_t> of;  // the regime of each start
  std::size_t starts = 0;
};

// A tangent perturbation of x: within each population, a random move of the given size that keeps the shares on the simplex.
inline Profile perturb(const Profile& x, double size, calx::random::Stream& g) {
  Profile y = x;
  for (auto& s : y) {
    const std::size_t n = s.size();
    if (n < 2) continue;
    State d(n);
    double mean = 0;
    for (auto& v : d) v = g.uniform(-1, 1), mean += v;
    mean /= static_cast<double>(n);
    double m = 0;
    for (auto& v : d) v -= mean, m = std::max(m, std::abs(v));
    if (m <= 0) continue;
    for (std::size_t i = 0; i < n; i++) s[i] += size * d[i] / m;
  }
  detail::project(y);
  return y;
}

inline Regimes regimes(const Revision& r, const Game& F, const std::vector<Profile>& starts, const Options& o = {}) {
  detail::require(!starts.empty(), "at least one start");
  Regimes out;
  out.starts = starts.size();
  out.of.assign(starts.size(), 0);
  for (std::size_t k = 0; k < starts.size(); k++) {
    const auto s = settle(r, F, starts[k], o);
    const std::string kind = s.settled ? "rest point" : "recurrent";
    const Profile& rep = s.settled ? s.end : s.average;
    std::size_t at = out.regimes.size();
    for (std::size_t j = 0; j < out.regimes.size(); j++)
      if (out.regimes[j].kind == kind && distance(out.regimes[j].state, rep) <= (kind == "rest point" ? o.group : std::max(o.group, 10 * o.group))) {
        at = j;
        break;
      }
    if (at == out.regimes.size()) {
      Regime g;
      g.kind = kind, g.state = rep, g.spread = s.spread;
      out.regimes.push_back(g);
    } else if (kind == "recurrent") {
      out.regimes[at].spread = std::max(out.regimes[at].spread, s.spread);
    }
    out.regimes[at].starts.push_back(k);
    out.of[k] = at;
  }
  calx::random::Stream g(o.seed, 0x53544142u, 0, 22);
  Options back = o;
  back.horizon = std::max(o.horizon, 50.0);
  for (auto& reg : out.regimes) {
    reg.share = static_cast<double>(reg.starts.size()) / static_cast<double>(out.starts);
    reg.nash = is_nash(F, reg.state, std::max(1e-6, 10 * o.group));
    if (reg.kind != "rest point") continue;
    for (std::size_t t = 0; t < o.perturbations; t++) {
      const auto s = settle(r, F, perturb(reg.state, o.size, g), back);
      if (s.settled && distance(s.end, reg.state) <= std::max(o.group, 10 * o.size)) reg.returned++;
    }
    reg.stable = reg.returned == o.perturbations;
  }
  return out;
}

// A bimatrix game as a two-population game: population 1 earns A x², population 2 earns Bᵀ x¹ (A, B indexed by the rows' and the
// columns' strategies).
inline Game bimatrix(const dynamics::Matrix& A, const dynamics::Matrix& B) {
  detail::require(!A.empty() && A.size() == B.size() && A[0].size() == B[0].size(), "two payoff matrices of one shape");
  return [A, B](const Profile& x) {
    const std::size_t m = A.size(), n = A[0].size();
    Payoffs f(2);
    f[0].assign(m, 0.0), f[1].assign(n, 0.0);
    for (std::size_t i = 0; i < m; i++)
      for (std::size_t j = 0; j < n; j++) f[0][i] += A[i][j] * x[1][j], f[1][j] += B[i][j] * x[0][i];
    return f;
  };
}

}  // namespace nomos::games::populations
