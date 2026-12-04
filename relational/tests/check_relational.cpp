// Checks of nomos/relational: the statistics of a history counted by hand in one mode and in two; every fault of a record named;
// the partial likelihood as the sum, event by event, of each event's share of the rates of its risk set; the rates recovered from
// events simulated with them, on the whole risk set and on sampled ones; decay by a half-life; ranks under the uniform rate equal
// to their expectation; a risk set that changes in time honoured by the design and by simulation; events at one instant sharing
// their history; designs reproducible from their seed.

#include <nomos/relational/events.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <string>
#include <vector>

using namespace nomos::relational;

namespace {

bool has(const std::vector<std::string>& v, const std::string& part) {
  for (const auto& x : v)
    if (x.find(part) != std::string::npos) return true;
  return false;
}

}  // namespace

int main() {
  calx::verification::Suite s;

  // ---- statistics by hand, one mode ----
  {
    const RiskSet rs = RiskSet::one_mode(3);
    Specification spec{{"inertia", "reciprocity", "activity", "popularity", "recency", "transitivity"}, {}, true};
    History h(rs, spec);
    const std::vector<Event> ev = {{1, 0, 1}, {2, 1, 0}, {3, 0, 2}, {4, 2, 1}};
    for (const auto& e : ev) { h.advance(e.time); h.add(e); }
    s.check("one mode: inertia(0, 1) = log 2, one event 0 → 1", h.value("inertia", 0, 1) - std::log(2.0), 1e-15);
    s.check("one mode: reciprocity(1, 0) = log 2, one event 0 → 1", h.value("reciprocity", 1, 0) - std::log(2.0), 1e-15);
    s.check("one mode: activity(0) = log 3, two events sent", h.value("activity", 0, 2) - std::log(3.0), 1e-15);
    s.check("one mode: popularity(1) = log 3, received from 0 and 2", h.value("popularity", 0, 1) - std::log(3.0), 1e-15);
    s.check("one mode: recency(0, 1) = 1/2, 2 being the most recent receiver", h.value("recency", 0, 1) - 0.5, 1e-15);
    s.check("one mode: recency(0, 2) = 1", h.value("recency", 0, 2) - 1.0, 1e-15);
    s.check("one mode: recency(1, 2) = 0, never", h.value("recency", 1, 2), 0);
    s.check("one mode: transitivity(0, 1) = log 2, the two-path 0 → 2 → 1", h.value("transitivity", 0, 1) - std::log(2.0), 1e-15);
    s.check("one mode: transitivity(1, 2) = log 2, the two-path 1 → 0 → 2", h.value("transitivity", 1, 2) - std::log(2.0), 1e-15);
    s.check("one mode: transitivity(1, 0) = log 1 = 0, no two-path", h.value("transitivity", 1, 0), 1e-15);
  }

  // ---- statistics by hand, two modes: closure as four-cycles ----
  {
    const RiskSet rs = RiskSet::two_mode(3, 3);
    Specification spec{{"closure"}, {}, false};
    History h(rs, spec);
    for (const Event& e : std::vector<Event>{{1, 0, 0}, {2, 1, 0}, {3, 1, 1}, {4, 2, 2}}) { h.advance(e.time); h.add(e); }
    s.check("two modes: closure(0, 1) = 1, sender 1 acted toward 1 and shares receiver 0 with 0", h.value("closure", 0, 1) - 1, 0);
    s.check("two modes: closure(0, 2) = 0, sender 2 shares nothing with 0", h.value("closure", 0, 2), 0);
    s.check("two modes: closure(2, 0) = 0, neither 0 nor 1 shares a receiver with 2", h.value("closure", 2, 0), 0);
    s.check("two modes: closure(1, 0) = 0, sender 0 shares with 1 only receiver 0 itself, no four-cycle", h.value("closure", 1, 0), 0);
  }

  // ---- every fault named ----
  {
    RiskSet rs = RiskSet::two_mode(2, 2);
    rs.receiver_from = {0, 10};
    const std::vector<Event> ev = {{5, 0, 1}, {3, 1, 0}};
    Specification spec{{"reciprocity", "transitivity", "nonsense"}, {{Covariate::Of::dyad, "d", {1, 2, 3}}}, true};
    const auto p = problems(ev, rs, spec);
    s.require("faults: an unknown statistic named", has(p, "no statistic is called nonsense"));
    s.require("faults: reciprocity refused in two modes", has(p, "reciprocity needs one mode"));
    s.require("faults: transitivity refused in two modes", has(p, "transitivity needs one mode"));
    s.require("faults: a covariate of the wrong length", has(p, "covariate d has 3 values for 4"));
    s.require("faults: an event before its predecessor", has(p, "event 1 comes before"));
    s.require("faults: a receiver not yet at risk", has(p, "event 0 joins a dyad not at risk"));
    const auto q = problems({{1, 1, 1}}, RiskSet::one_mode(3), Specification{{"inertia"}, {}});
    s.require("faults: a self-loop in one mode is not at risk", has(q, "not at risk"));
    bool threw = false;
    try { (void)design(ev, rs, spec); } catch (const std::invalid_argument&) { threw = true; }
    s.require("faults: a design refuses a record with faults", threw);
  }

  // ---- the partial likelihood, event by event ----
  {
    const RiskSet rs = RiskSet::one_mode(4);
    Specification spec{{"inertia", "reciprocity", "popularity"}, {}, true};
    const std::vector<Event> ev = {{1, 0, 1}, {2, 1, 0}, {3, 0, 1}, {4, 2, 1}, {5, 3, 0}, {6, 1, 2}};
    const std::vector<double> beta = {0.7, 1.1, -0.4};
    const Design d = design(ev, rs, spec);
    const double ll = nomos::econometrics::detail_choice::log_likelihood(d.data, beta);
    double by_hand = 0;
    History h(rs, spec);
    std::vector<double> row;
    for (const auto& e : ev) {
      h.advance(e.time);
      double z = 0, own = 0;
      for (const auto& [a, b] : at_risk(rs, e.time)) {
        h.row(a, b, row);
        const double v = std::exp(beta[0] * row[0] + beta[1] * row[1] + beta[2] * row[2]);
        z += v;
        if (a == e.sender && b == e.receiver) own = v;
      }
      by_hand += std::log(own / z);
      h.add(e);
    }
    s.require("likelihood: one situation an event, twelve dyads each", d.data.situations() == 6 && d.data.X.rows == 72);
    s.check("likelihood: the conditional logit's equals the sum of each event's share of the rates", ll - by_hand, 1e-12);
  }

  // ---- rates recovered from simulated events ----
  {
    const std::size_t S = 12, R = 15;
    RiskSet rs = RiskSet::two_mode(S, R);
    calx::random::Stream rng(7, 1, 2, 3);
    std::vector<double> dist(S * R);
    for (double& v : dist) v = rng.uniform(0.0, 3.0);
    Specification spec{{"inertia", "popularity"}, {{Covariate::Of::dyad, "distance", dist}}, true};
    const std::vector<double> truth = {1.2, 0.6, -1.0};
    const auto ev = simulate(rs, spec, truth, 1500, 11);
    s.require("simulation: 1,500 events in order of time", ev.size() == 1500 && std::is_sorted(ev.begin(), ev.end(), [](const Event& a, const Event& b) { return a.time < b.time; }));
    s.require("simulation: reproducible from its seed", simulate(rs, spec, truth, 50, 11).back().receiver == simulate(rs, spec, truth, 50, 11).back().receiver);
    const Fit full = fit(ev, rs, spec);
    bool within = true;
    double worst = 0;
    for (std::size_t k = 0; k < 3; k++) {
      const double z = std::fabs(full.choice.beta[k] - truth[k]) / full.choice.se[k];
      worst = std::max(worst, z);
      within = within && z < 3.5;
    }
    s.require("recovery, whole risk set: each rate within 3.5 standard errors of the truth", within, "worst " + std::to_string(worst) + " s.e.");
    s.require("recovery, whole risk set: 180 alternatives an event", full.largest_risk_set == 180 && full.rows == 1500 * 180);
    const Fit sampled = fit(ev, rs, spec, 20, 5);
    bool within_s = true, agree = true;
    double worst_s = 0;
    for (std::size_t k = 0; k < 3; k++) {
      const double z = std::fabs(sampled.choice.beta[k] - truth[k]) / sampled.choice.se[k];
      worst_s = std::max(worst_s, z);
      within_s = within_s && z < 3.5;
      agree = agree && std::fabs(sampled.choice.beta[k] - full.choice.beta[k]) < 3 * std::hypot(sampled.choice.se[k], full.choice.se[k]);
    }
    s.require("recovery, sampled risk sets of 20: each rate within 3.5 standard errors", within_s, "worst " + std::to_string(worst_s) + " s.e.");
    s.require("recovery: sampled and whole risk sets agree within their errors", agree);
    s.require("recovery: sampling widens the errors", sampled.choice.se[2] > full.choice.se[2]);
    s.require("recovery: 21 rows an event when sampled", sampled.rows == 1500 * 21);
    const Design a = design(ev, rs, spec, 20, 5, 0, 40), b = design(ev, rs, spec, 20, 5, 0, 40), c = design(ev, rs, spec, 20, 6, 0, 40);
    s.require("sampling: the same seed draws the same alternatives", a.data.X.a == b.data.X.a);
    s.require("sampling: another seed draws others", a.data.X.a != c.data.X.a);
    bool distinct = true;
    for (std::size_t sit = 0; sit < a.data.situations(); sit++) {
      std::set<std::vector<double>> rows;
      for (std::size_t r = a.data.start[sit]; r < a.data.start[sit + 1]; r++)
        rows.insert(std::vector<double>(a.data.X.a.begin() + static_cast<long>(r * 3), a.data.X.a.begin() + static_cast<long>(r * 3 + 3)));
      distinct = distinct && rows.size() == 21;
    }
    s.require("sampling: alternatives drawn without replacement (distinct rows of distinct distances)", distinct);

    // Held-out ranks: the true rates rank the last 300 events far above the uniform rate.
    const Ranking rk = assess(ev, rs, spec, truth, 1200);
    s.require("assessment: 300 events ranked", rk.rank.size() == 300);
    s.require("assessment: the true rates' mean reciprocal rank above twice the uniform's", rk.mean_reciprocal_rank > 2 * rk.uniform_reciprocal_rank,
              std::to_string(rk.mean_reciprocal_rank) + " against " + std::to_string(rk.uniform_reciprocal_rank));
    const Ranking flat = assess(ev, rs, spec, {0, 0, 0}, 1200);
    s.check("assessment: under rates all equal every event stands at the mid-rank (N + 1)/2", flat.mean_rank - flat.uniform_mean_rank, 1e-12);
    s.check("assessment: and its expected reciprocal rank is the uniform rate's, H_N / N", flat.mean_reciprocal_rank - flat.uniform_reciprocal_rank, 1e-12);
  }

  // ---- decay by a half-life ----
  {
    const RiskSet rs = RiskSet::two_mode(1, 2);
    Specification spec{{"inertia"}, {}, false, 2.0};
    History h(rs, spec);
    h.advance(0);
    h.add({0, 0, 0, 1});
    h.advance(2);
    s.check("decay: a count halves in one half-life", h.count(0, 0) - 0.5, 1e-15);
    h.advance(6);
    s.check("decay: and is an eighth after three", h.count(0, 0) - 0.125, 1e-15);
  }

  // ---- a risk set that changes in time ----
  {
    RiskSet rs = RiskSet::two_mode(3, 3);
    rs.receiver_from = {0, 0, 10};
    Specification spec{{"inertia"}, {}};
    const auto ev = simulate(rs, spec, {0.5}, 200, 3, {}, 0);
    bool early = true;
    for (const auto& e : ev)
      if (e.time < 10 && e.receiver == 2) early = false;
    s.require("time: no event toward a receiver before it is at risk", early);
    RiskSet leave = RiskSet::two_mode(3, 3);
    leave.sender_until = {4, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    leave.receiver_until = {std::numeric_limits<double>::infinity(), 6, std::numeric_limits<double>::infinity()};
    bool kept = true;
    for (std::uint64_t seed = 1; seed <= 200; seed++)
      for (const auto& e : simulate(leave, spec, {0.5}, 60, seed, {}, 0))
        kept = kept && !(e.sender == 0 && e.time >= 4) && !(e.receiver == 1 && e.time >= 6);
    s.require("time: in 200 draws no sender acts, and no receiver is chosen, after it has left", kept);
    const Design d = design({{1, 0, 0}, {11, 0, 2}}, rs, spec);
    s.require("time: six alternatives before the receiver arrives, nine after", d.data.start[1] - d.data.start[0] == 6 && d.data.start[2] - d.data.start[1] == 9);
  }

  // ---- events at one instant share their history ----
  {
    const RiskSet rs = RiskSet::one_mode(3);
    Specification spec{{"inertia"}, {}, false};
    const Design d = design({{1, 0, 1}, {1, 0, 1}, {2, 0, 1}}, rs, spec);
    s.check("instants: the second event at t = 1 does not see the first", d.data.X(d.data.chosen[1], 0), 0);
    s.check("instants: the event at t = 2 sees both", d.data.X(d.data.chosen[2], 0) - 2, 0);
  }

  return s.done();
}
