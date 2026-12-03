// Constraints found in a record, not declared to it (decision 0021).
//
// A norm that is written nowhere can be found only as a regularity in what agents do. The candidates are constraints whose situation
// is a conjunction of at most two literals over declared situation features and whose requirement is one value of a declared
// requirement feature. Searching many candidates finds some by chance, so the record is split in two, and a candidate found in one part
// is believed only if the other part, which played no part in finding it, confirms it (the discipline of a holdout; the needs domain of
// the infrastructure keeps the same):
//
//   found       on the discovery part (by default the first half of the record, in its order), a candidate whose situation holds for
//               at least a declared number of acts done, whose compliance reaches the declared level, and whose requirement holds more
//               often in the situation than among the acts done elsewhere that carry its feature (a lift above one); a candidate is
//               dropped when one with a more general situation and the same requirement is also found, since the general one
//               accounts for it;
//   confirmed   on the confirmation part, two one-sided tests, each at the level: that compliance exceeds the declared level (an exact
//               binomial test, tyche) and that the requirement holds more often in the situation than elsewhere (the pooled z test of
//               two shares, tyche). The candidate's p-value is the larger of the two, which is a valid test of their conjunction (an
//               intersection-union test; Berger 1982, Technometrics 24, 295–300). Holm's step-down adjustment (tyche) is made over
//               every candidate found, so that the chance of confirming any constraint that does not hold is at most the level.
//
// What is confirmed is a regularity with its lift: a candidate for a norm. Whether it is violable, answered, written or enforced is
// the profile's to say (levels.hpp).

#pragma once

#include <nomos/norms/levels.hpp>

#include <tyche/probability/distributions.hpp>
#include <tyche/testing/multiple.hpp>

#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace nomos::norms {

struct Search {
  std::vector<std::string> situation_features;
  std::vector<std::string> requirement_features;
  std::size_t depth = 2;          // the most literals in a situation (1 or 2)
  std::size_t least_support = 10; // the fewest acts done in the situation, on the discovery part
  double regular_at = 0.8;        // the level compliance must reach
  double split = 0.5;             // the share of the record (by its order) in the discovery part
  double level = 0.05;            // the family-wise level of confirmation
};

struct Found {
  Constraint constraint;
  long long found_n = 0, found_k = 0;          // on the discovery part: acts done in the situation, and complying
  double found_lift = 0;
  long long confirm_n = 0, confirm_k = 0;      // on the confirmation part
  double confirm_base = 0;                     // the requirement's rate elsewhere on the confirmation part
  double p_level = 1, p_lift = 1, p = 1, adjusted = 1;
  bool confirmed = false;
};

namespace detail {

struct Counts {
  long long n = 0, k = 0, base_n = 0, base_k = 0;
};

inline Counts counts(const std::vector<const Event*>& part, const Constraint& c) {
  Counts out;
  for (const Event* e : part) {
    if (c.under(*e)) {
      out.n++;
      out.k += c.complies(*e);
    } else if (e->features.count(c.required.feature)) {
      out.base_n++;
      out.base_k += c.complies(*e);
    }
  }
  return out;
}

}  // namespace detail

inline std::vector<Found> discover(const Record& r, const Search& s) {
  const std::size_t cut = static_cast<std::size_t>(s.split * static_cast<double>(r.events.size()));
  std::vector<const Event*> discovery, confirmation;
  for (std::size_t i = 0; i < r.events.size(); i++) {  // by position, which need not be the index (a record cut from a larger one)
    const Event& e = r.events[i];
    if (!e.done()) continue;
    (i < cut ? discovery : confirmation).push_back(&e);
  }
  const std::set<std::string> sit(s.situation_features.begin(), s.situation_features.end());
  // the literals of the discovery part over the situation features
  std::map<Literal, long long> literal_support;
  for (const Event* e : discovery)
    for (const auto& f : s.situation_features) {
      const auto it = e->features.find(f);
      if (it == e->features.end()) continue;
      for (const auto& v : it->second) literal_support[{f, v}]++;
    }
  std::vector<Pattern> situations;
  std::vector<Literal> literals;
  for (const auto& [l, n] : literal_support)
    if (n >= static_cast<long long>(s.least_support)) literals.push_back(l), situations.push_back(Pattern{l});
  if (s.depth >= 2)
    for (std::size_t i = 0; i < literals.size(); i++)
      for (std::size_t j = i + 1; j < literals.size(); j++) {
        if (literals[i].feature == literals[j].feature) continue;
        Pattern pat{literals[i], literals[j]};
        long long n = 0;
        for (const Event* e : discovery) n += pat.holds(*e);
        if (n >= static_cast<long long>(s.least_support)) situations.push_back(pat);
      }
  // candidates found on the discovery part
  std::vector<Found> found;
  for (const auto& pat : situations) {
    std::set<std::string> in_situation;
    for (const auto& l : pat.all) in_situation.insert(l.feature);
    for (const auto& g : s.requirement_features) {
      if (in_situation.count(g)) continue;
      std::set<std::string> values;
      for (const Event* e : discovery)
        if (pat.holds(*e)) {
          const auto it = e->features.find(g);
          if (it != e->features.end()) values.insert(it->second.begin(), it->second.end());
        }
      for (const auto& v : values) {
        Constraint c;
        c.situation = pat;
        c.required = Requirement{g, {v}, false};
        c.id = c.text();
        const auto k = detail::counts(discovery, c);
        if (k.n < static_cast<long long>(s.least_support)) continue;
        const double rate = static_cast<double>(k.k) / static_cast<double>(k.n);
        const double base = k.base_n > 0 ? static_cast<double>(k.base_k) / static_cast<double>(k.base_n) : 0;
        if (rate < s.regular_at || !(rate > base)) continue;
        Found f;
        f.constraint = c;
        f.found_n = k.n, f.found_k = k.k;
        f.found_lift = base > 0 ? rate / base : std::numeric_limits<double>::infinity();
        found.push_back(f);
      }
    }
  }
  // a candidate accounted for by a more general one is dropped
  std::vector<Found> kept;
  for (const auto& f : found) {
    bool general = false;
    for (const auto& g : found)
      if (&g != &f && g.constraint.required == f.constraint.required && f.constraint.situation.includes(g.constraint.situation) &&
          !(g.constraint.situation == f.constraint.situation))
        general = true;
    if (!general) kept.push_back(f);
  }
  // confirmation
  std::vector<double> ps;
  for (auto& f : kept) {
    const auto k = detail::counts(confirmation, f.constraint);
    f.confirm_n = k.n, f.confirm_k = k.k;
    f.confirm_base = k.base_n > 0 ? static_cast<double>(k.base_k) / static_cast<double>(k.base_n) : 0;
    if (k.n > 0) {
      tyche::probability::Binomial b;
      b.n = k.n, b.p = s.regular_at;
      f.p_level = k.k == 0 ? 1.0 : b.survival(k.k - 1);  // P(X ≥ k)
      if (k.base_n > 0) {
        const auto d = tyche::testing::share_difference(static_cast<double>(k.k), static_cast<double>(k.n), static_cast<double>(k.base_k),
                                                        static_cast<double>(k.base_n));
        if (std::isnan(d.p_value)) f.p_lift = d.difference > 0 ? 0.0 : 1.0;  // no variation in either share
        else f.p_lift = d.difference > 0 ? d.p_value / 2 : 1 - d.p_value / 2;
      } else {
        f.p_lift = 1;  // nothing elsewhere to compare with
      }
    }
    f.p = std::max(f.p_level, f.p_lift);
    ps.push_back(f.p);
  }
  if (!ps.empty()) {
    const auto adj = tyche::testing::holm(ps);
    for (std::size_t i = 0; i < kept.size(); i++) kept[i].adjusted = adj[i], kept[i].confirmed = adj[i] <= s.level;
  }
  std::sort(kept.begin(), kept.end(), [](const Found& a, const Found& b) { return a.adjusted != b.adjusted ? a.adjusted < b.adjusted : a.constraint.id < b.constraint.id; });
  return kept;
}

}  // namespace nomos::norms
