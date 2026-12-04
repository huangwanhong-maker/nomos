// Checks of nomos/games/populations: several populations, each revising by its own protocol (decision 0022).
//
// One population through the multi-population field is decision 0017's field, for every protocol. A rate scales its population's field
// and leaves every rest point a rest point. Symmetric coordination between two populations under the replicator: on the interior grid of
// 19 × 19 starts, the two strict equilibria each draw 171, the 19 starts on the anti-diagonal (invariant under (x, y) ↦ (1 − y, 1 − x))
// reach the mixed equilibrium, which is Nash and not stable. Asymmetric coordination under best response: every start's regime agrees
// with the closed form (which threshold is crossed first), away from the boundary. Prisoner's dilemma: one regime, mutual defection,
// stable, from every draw. Matching pennies under the replicator: the constant of motion Σ x*ᵢ log xᵢ + Σ y*ⱼ log yⱼ kept, no start settles,
// every time average near the equilibrium (Hofbauer and Sigmund 1998, §11.2); under the logit dynamic every start settles at the centre.
// The logit's rest points of a random bimatrix game are quantal response equilibria. Three populations: shares kept on each simplex,
// majority coordination's two corners drawing equal shares by symmetry. Declared starts: each start's regime and exact counts. Rates
// change basins and not rest points. Refusals.

#include <nomos/games/populations.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

using namespace nomos::games;
using namespace nomos::games::populations;

namespace {
template <class F>
bool refused(F f) {
  try {
    f();
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}

const Regime* near(const Regimes& R, const Profile& x, double tol = 1e-3) {
  for (const auto& g : R.regimes)
    if (distance(g.state, x) <= tol) return &g;
  return nullptr;
}
}  // namespace

int main() {
  calx::verification::Suite s;
  calx::random::Stream g(20261205, 1, 2, 3);

  {
    double worst = 0;
    const std::vector<Protocol> all{Protocol::replicator, Protocol::best_response, Protocol::logit, Protocol::bnn, Protocol::smith};
    for (int t = 0; t < 40; t++) {
      dynamics::Matrix A(3, std::vector<double>(3));
      for (auto& r : A)
        for (auto& v : r) v = g.uniform(-1, 1);
      const auto F1 = dynamics::linear(A);
      const Game F = [&](const Profile& x) { return Payoffs{F1(x[0])}; };
      const auto x = uniform_profiles({3}, 1, 100 + t)[0];
      for (auto p : all) {
        const auto a = field(Revision{{p}, {}, 0.2}, F, x)[0], b = dynamics::field(p, F1, x[0], 0.2);
        for (std::size_t i = 0; i < 3; i++) worst = std::max(worst, std::abs(a[i] - b[i]));
      }
    }
    s.require("one population through the multi-population field is decision 0017's field, for every protocol", worst <= 1e-14, std::to_string(worst));
  }

  const Game coordination = bimatrix({{1, 0}, {0, 1}}, {{1, 0}, {0, 1}});
  {
    const Revision rep{{Protocol::replicator, Protocol::replicator}, {}, 0.1};
    const auto starts = product_grid({2, 2}, 20, true);
    const auto R = regimes(rep, coordination, starts);
    const auto* AA = near(R, {{1, 0}, {1, 0}});
    const auto* BB = near(R, {{0, 1}, {0, 1}});
    const auto* mix = near(R, {{0.5, 0.5}, {0.5, 0.5}});
    s.require("symmetric coordination, replicator: 361 interior starts; the strict equilibria draw 171 each and are stable",
              starts.size() == 361 && AA && BB && AA->starts.size() == 171 && BB->starts.size() == 171 && AA->stable && BB->stable && AA->nash && BB->nash,
              std::to_string(R.regimes.size()) + " regimes");
    s.require("the 19 starts on the invariant anti-diagonal reach the mixed equilibrium, Nash and not stable",
              mix && mix->starts.size() == 19 && mix->nash && !mix->stable && R.regimes.size() == 3);
    const Revision fast{{Protocol::replicator, Protocol::replicator}, {1, 5}, 0.1};
    double worst = 0;
    for (const auto& reg : R.regimes) worst = std::max(worst, speed(field(fast, coordination, reg.state)));
    const auto Rf = regimes(fast, coordination, starts);
    const auto* AAf = near(Rf, {{1, 0}, {1, 0}});
    s.require("rates (1, 5) leave every rest point a rest point (the field at most the largest rate times the tolerance) and change the basins",
              worst <= 5e-7 && AAf && AAf->starts.size() != 171,
              std::to_string(AAf ? AAf->starts.size() : 0));
  }

  {
    // Population 1 prefers A iff y > 1/3; population 2 prefers A iff x > 3/4. Under best response, from a start in a mixed quadrant, the
    // first threshold crossed decides: x moves as x₀e^{−t} or 1 − (1 − x₀)e^{−t}, y likewise.
    const Game F = bimatrix({{2, 0}, {0, 1}}, {{1, 0}, {0, 3}});
    const double xs = 0.75, ys = 1.0 / 3.0;
    const Revision br{{Protocol::best_response, Protocol::best_response}, {}, 0.1};
    Options o;
    o.step = 0.005, o.horizon = 60, o.perturbations = 0;
    const auto starts = product_grid({2, 2}, 40, true);
    std::size_t agree = 0, judged = 0, toA = 0;
    for (const auto& x : starts) {
      const double x0 = x[0][0], y0 = x[1][0];
      if (std::abs(x0 - xs) < 1e-9 || std::abs(y0 - ys) < 1e-9) continue;
      bool expectA;
      double margin = 1;
      if (x0 > xs && y0 > ys) expectA = true;
      else if (x0 < xs && y0 < ys) expectA = false;
      else if (x0 > xs) {  // y < y*: x falls, y rises
        const double t1 = std::log(x0 / xs), t2 = std::log((1 - y0) / (1 - ys));
        expectA = t2 < t1, margin = std::abs(t1 - t2);
      } else {  // x < x*, y > y*: x rises, y falls
        const double t1 = std::log((1 - x0) / (1 - xs)), t2 = std::log(y0 / ys);
        expectA = t1 < t2, margin = std::abs(t1 - t2);
      }
      if (margin < 0.05) continue;
      judged++;
      const auto end = settle(br, F, x, o).end;
      const bool gotA = end[0][0] > 0.99 && end[1][0] > 0.99, gotB = end[0][0] < 0.01 && end[1][0] < 0.01;
      if ((expectA && gotA) || (!expectA && gotB)) agree++;
      toA += expectA;
    }
    s.require("asymmetric coordination, best response: every start's regime is the closed form's (the first threshold crossed decides)",
              judged > 1300 && agree == judged, std::to_string(agree) + " of " + std::to_string(judged) + ", " + std::to_string(toA) + " to (A, A)");
  }

  {
    const Game pd = bimatrix({{3, 0}, {5, 1}}, {{3, 5}, {0, 1}});
    const Revision rep{{Protocol::replicator, Protocol::replicator}, {}, 0.1};
    const auto R = regimes(rep, pd, uniform_profiles({2, 2}, 60, 7));
    s.require("prisoner's dilemma: one regime, mutual defection, Nash and stable, drawing every start",
              R.regimes.size() == 1 && distance(R.regimes[0].state, {{0, 1}, {0, 1}}) <= 1e-3 && R.regimes[0].share == 1 && R.regimes[0].nash && R.regimes[0].stable);
  }

  {
    const Game pennies = bimatrix({{1, -1}, {-1, 1}}, {{-1, 1}, {1, -1}});
    const Revision rep{{Protocol::replicator, Protocol::replicator}, {}, 0.1};
    auto H = [](const Profile& x) { return 0.5 * (std::log(x[0][0]) + std::log(x[0][1]) + std::log(x[1][0]) + std::log(x[1][1])); };
    const Profile x0{{0.8, 0.2}, {0.4, 0.6}};
    const auto tr = trajectory(rep, pennies, x0, 50, 0.01, 100);
    double drift = 0;
    for (const auto& x : tr.x) drift = std::max(drift, std::abs(H(x) - H(x0)));
    s.require("matching pennies, replicator: the constant of motion kept along an orbit (Hofbauer and Sigmund 1998, §11.2)", drift <= 1e-7, std::to_string(drift));
    const auto starts = uniform_profiles({2, 2}, 20, 11);
    Options o;
    o.perturbations = 0;
    const auto R = regimes(rep, pennies, starts, o);
    bool none = true, centred = true;
    for (const auto& reg : R.regimes) none = none && reg.kind == "recurrent", centred = centred && distance(reg.state, {{0.5, 0.5}, {0.5, 0.5}}) <= 0.06;
    s.require("no start settles; every regime is recurrent with its time average near the equilibrium", none && centred, std::to_string(R.regimes.size()) + " regimes");
    const Revision logit{{Protocol::logit, Protocol::logit}, {}, 0.3};
    const auto L = regimes(logit, pennies, starts);
    s.require("under the logit dynamic every start settles at the centre, which is stable", L.regimes.size() == 1 && L.regimes[0].kind == "rest point" &&
                                                                                          distance(L.regimes[0].state, {{0.5, 0.5}, {0.5, 0.5}}) <= 1e-5 && L.regimes[0].stable);
  }

  {
    double worst = 0;
    for (int t = 0; t < 10; t++) {
      dynamics::Matrix A(3, std::vector<double>(3)), B(3, std::vector<double>(3));
      for (auto& r : A)
        for (auto& v : r) v = g.uniform();
      for (auto& r : B)
        for (auto& v : r) v = g.uniform();
      const Game F = bimatrix(A, B);
      const Revision logit{{Protocol::logit, Protocol::logit}, {}, 1.0};
      Options o;
      o.tol = 1e-10;
      const auto st = settle(logit, F, uniform_profiles({3, 3}, 1, 200 + t)[0], o);
      const auto f = F(st.end);
      for (std::size_t p = 0; p < 2; p++) {
        const auto c = dynamics::logit_choice(f[p], 1.0);
        for (std::size_t i = 0; i < 3; i++) worst = std::max(worst, std::abs(c[i] - st.end[p][i]));
      }
    }
    s.require("the logit's rest points are quantal response equilibria: each population's state its logit choice", worst <= 1e-8, std::to_string(worst));
  }

  {
    const Game majority = [](const Profile& x) {
      Payoffs f(3, std::vector<double>(2));
      for (std::size_t p = 0; p < 3; p++) {
        double a = 0;
        for (std::size_t q = 0; q < 3; q++)
          if (q != p) a += x[q][0];
        f[p] = {a, 2 - a};
      }
      return f;
    };
    const Revision rep{{Protocol::replicator, Protocol::replicator, Protocol::replicator}, {}, 0.1};
    const auto tr = trajectory(rep, majority, {{0.3, 0.7}, {0.9, 0.1}, {0.55, 0.45}}, 20, 0.05);
    bool kept = true;
    for (const auto& x : tr.x)
      for (const auto& st : x) kept = kept && std::abs(st[0] + st[1] - 1) <= 1e-12 && st[0] >= 0 && st[1] >= 0;
    // The complement x ↦ 1 − x exchanges the two corners' basins; a start fixed by it composed with a transposition (x_k = 1/2 and
    // x_i + x_j = 1) lies on the separatrix, which rounding leaves along the unstable direction (eigenvalue 1 at the centre), so those 25
    // are not judged. Every other start reaching one corner has its complement reaching the other.
    const auto starts = product_grid({2, 2, 2}, 10, true);
    const auto R = regimes(rep, majority, starts);
    const auto* A = near(R, {{1, 0}, {1, 0}, {1, 0}});
    const auto* B = near(R, {{0, 1}, {0, 1}, {0, 1}});
    bool others = true;
    for (const auto& reg : R.regimes)
      if (&reg != A && &reg != B) others = others && !reg.stable;
    auto key = [](const Profile& x) {
      int k = 0;
      for (const auto& st : x) k = 10 * k + static_cast<int>(std::lround(10 * st[0]));
      return k;
    };
    std::vector<std::size_t> at(1000, 0);
    for (std::size_t i = 0; i < starts.size(); i++) at[key(starts[i])] = i;
    std::size_t judged = 0, paired = 0, nA = 0, nB = 0;
    for (std::size_t i = 0; i < starts.size(); i++) {
      const auto& x = starts[i];
      const int a = std::lround(10 * x[0][0]), b = std::lround(10 * x[1][0]), c = std::lround(10 * x[2][0]);
      if ((a == 5 && b + c == 10) || (b == 5 && a + c == 10) || (c == 5 && a + b == 10)) continue;
      judged++;
      const std::size_t j = at[100 * (10 - a) + 10 * (10 - b) + (10 - c)];
      const bool toA = A && R.of[i] == static_cast<std::size_t>(A - R.regimes.data()), toB = B && R.of[i] == static_cast<std::size_t>(B - R.regimes.data());
      const bool partnerA = A && R.of[j] == static_cast<std::size_t>(A - R.regimes.data()), partnerB = B && R.of[j] == static_cast<std::size_t>(B - R.regimes.data());
      nA += toA, nB += toB;
      if ((toA && partnerB) || (toB && partnerA)) paired++;
    }
    s.require("three populations: shares kept on each simplex; majority coordination's corners stable and drawing complementary starts, every other regime unstable",
              kept && A && B && A->stable && B->stable && others && judged == 704 && paired == judged && nA == nB,
              std::to_string(nA) + " and " + std::to_string(nB) + " of " + std::to_string(judged) + " judged, " + std::to_string(paired) + " paired");
  }

  {
    const Revision rep{{Protocol::replicator, Protocol::replicator}, {}, 0.1};
    const std::vector<Profile> declared{{{0.9, 0.1}, {0.8, 0.2}}, {{0.1, 0.9}, {0.3, 0.7}}, {{0.7, 0.3}, {0.6, 0.4}}};
    const auto R = regimes(rep, coordination, declared);
    s.require("declared starts: each start's regime, the shares exact counts", R.regimes.size() == 2 && R.of[0] == R.of[2] && R.of[0] != R.of[1] &&
                                                                                 std::abs(R.regimes[R.of[0]].share - 2.0 / 3.0) < 1e-15);
  }

  {
    const Revision rep{{Protocol::replicator, Protocol::replicator}, {}, 0.1};
    s.require("refusals: shares not summing to one; a protocol missing; rates for some populations; payoffs for too few strategies",
              refused([&] { settle(rep, coordination, {{0.5, 0.6}, {0.5, 0.5}}); }) &&
                  refused([&] { field(Revision{{Protocol::replicator}, {}, 0.1}, coordination, {{0.5, 0.5}, {0.5, 0.5}}); }) &&
                  refused([&] { field(Revision{{Protocol::replicator, Protocol::smith}, {1}, 0.1}, coordination, {{0.5, 0.5}, {0.5, 0.5}}); }) &&
                  refused([&] { field(rep, coordination, {{0.2, 0.3, 0.5}, {0.5, 0.5}}); }));
  }

  return s.done();
}
