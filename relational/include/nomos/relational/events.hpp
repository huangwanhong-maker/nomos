// Relational events: who relates to whom, or to what, and when, read as a sequence whose next event depends on those before it
// (nomos's decision 0023).
//
// THE RECORD. Events e_k = (t_k, s_k, r_k, w_k), a sender s acting toward a receiver r at time t, ordered by time. In one mode the
// senders and receivers are one set (people writing to people) and no one acts toward themselves; in two modes they are two sets
// (people and the works of art they say they love). A sender or receiver may be at risk only within declared times (a work put up
// in a year, a person arriving). Events at one instant share their history: each sees the events strictly before it.
//
// THE MODEL (Butts 2008, "A relational event framework for social action", Sociological Methodology 38, 155–200, doi
// 10.1111/j.1467-9531.2008.00203.x). Each dyad (s, r) at risk at t has the rate λ(s, r, t) = exp(β·x(s, r, H_t)), where x are
// statistics of the history H_t before t. Given that an event happens at t_k, the probability that it is (s_k, r_k) is
//   λ(s_k, r_k) / Σ_{(s, r) ∈ R(t_k)} λ(s, r),
// so that the partial likelihood (Cox 1975) of the order of events is a conditional logit (McFadden 1974) with one situation per
// event and the risk set R(t_k) as its alternatives: nomos's econometrics' `conditional_logit` fits it. Where the risk set is large,
// each event's alternatives are the event and m dyads drawn uniformly from the rest of its risk set (case–control sampling of the
// risk set); a conditional logit on uniformly sampled alternatives is consistent (McFadden 1978, "Modelling the choice of
// residential location", in Karlqvist et al. (eds.), Spatial Interaction Theory and Planning Models, 75–96; Vu, Pattison and
// Robins 2015, Social Networks 43, 84–96; Lerner and Lomi 2020, Network Science 8(1), 9–33). The rate's level is not identified
// by the order alone; what is estimated is how the statistics shift it.
//
// THE STATISTICS, each of the history strictly before t, counts optionally decayed with a half-life (Brandes, Lerner and Snijders
// 2009) and entered as log(1 + value) when asked:
//   inertia(s, r)         the weight of past events s → r;
//   reciprocity(s, r)     of past events r → s (one mode);
//   activity(s)           of past events sent by s;
//   popularity(r)         of past events received by r;
//   recency(s, r)         1/k when r is the k-th most recent receiver of s's events, 0 when s never acted toward r;
//   transitivity(s, r)    Σ_j min(n(s → j), n(j → r)) over j ≠ s, r (one mode: two-paths);
//   closure(s, r)         the number of other senders who acted toward r and share with s a receiver other than r (two modes:
//                         four-cycles s - j - o - r with j ≠ r, after Lerner and Lomi 2020; of whether, not of how often);
//   a covariate           a declared value of the dyad (a distance, a shared language), of the sender or of the receiver.
//
// WHAT IS ASSESSED. A model is held to the events it was not fitted on: for each, the rank of the event among its whole risk set
// by the fitted rate (ties at the mid-rank), against the rank under the uniform rate ((|R| + 1)/2 on average); the mean reciprocal
// rank and the share of events ranked within the first k, both as expected when ties are broken at random, which is how the
// uniform rate's are read (H_N / N), so that a model and the uniform rate are scored alike. A model fitted to simulated events recovers the rates it was simulated
// with (the checks).

#pragma once

#include <nomos/econometrics/conditional_logit.hpp>

#include <calx/random/stream.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nomos::relational {

struct Event {
  double time = 0;
  std::size_t sender = 0, receiver = 0;
  double weight = 1;
};

enum class Mode { one, two };

// Who may act toward whom, and when: a sender or receiver is at risk on [from, until); empty vectors put everyone at risk always.
struct RiskSet {
  Mode mode = Mode::two;
  std::size_t senders = 0, receivers = 0;  // in one mode receivers = senders
  std::vector<double> sender_from, sender_until, receiver_from, receiver_until;

  static RiskSet one_mode(std::size_t n) { return {Mode::one, n, n, {}, {}, {}, {}}; }
  static RiskSet two_mode(std::size_t senders, std::size_t receivers) { return {Mode::two, senders, receivers, {}, {}, {}, {}}; }

  bool sender_at(std::size_t s, double t) const {
    return (sender_from.empty() || sender_from[s] <= t) && (sender_until.empty() || t < sender_until[s]);
  }
  bool receiver_at(std::size_t r, double t) const {
    return (receiver_from.empty() || receiver_from[r] <= t) && (receiver_until.empty() || t < receiver_until[r]);
  }
  bool at_risk(std::size_t s, std::size_t r, double t) const {
    if (s >= senders || r >= receivers) return false;
    if (mode == Mode::one && s == r) return false;
    return sender_at(s, t) && receiver_at(r, t);
  }
  std::size_t dyads() const { return mode == Mode::one ? senders * (senders - (senders ? 1 : 0)) : senders * receivers; }
};

// A declared value: of the dyad (a senders × receivers table), of the sender, or of the receiver.
struct Covariate {
  enum class Of { dyad, sender, receiver } of = Of::dyad;
  std::string name;
  std::vector<double> values;  // dyad: row-major senders × receivers; sender: per sender; receiver: per receiver
};

struct Specification {
  std::vector<std::string> statistics;  // among: inertia, reciprocity, activity, popularity, recency, transitivity, closure
  std::vector<Covariate> covariates;
  bool log_counts = true;                                      // inertia, reciprocity, activity, popularity, transitivity, closure
  double half_life = std::numeric_limits<double>::infinity();  // of the counts; infinite: no decay
};

namespace detail {
inline void require(bool ok, const std::string& what) {
  if (!ok) throw std::invalid_argument("nomos::relational: " + what);
}
inline const std::vector<std::string>& known() {
  static const std::vector<std::string> k = {"inertia", "reciprocity", "activity", "popularity", "recency", "transitivity", "closure"};
  return k;
}
}  // namespace detail

// The names of a specification's columns, in order: its statistics, then its covariates.
inline std::vector<std::string> names(const Specification& spec) {
  std::vector<std::string> out = spec.statistics;
  for (const auto& c : spec.covariates) out.push_back(c.name);
  return out;
}

// Every way a record, a risk set and a specification fail together, each named; empty when they fit.
inline std::vector<std::string> problems(const std::vector<Event>& events, const RiskSet& rs, const Specification& spec) {
  std::vector<std::string> out;
  if (rs.mode == Mode::one && rs.receivers != rs.senders) out.push_back("in one mode the receivers are the senders");
  for (const auto& [v, n, what] : {std::tuple{&rs.sender_from, rs.senders, "sender_from"}, std::tuple{&rs.sender_until, rs.senders, "sender_until"},
                                  std::tuple{&rs.receiver_from, rs.receivers, "receiver_from"}, std::tuple{&rs.receiver_until, rs.receivers, "receiver_until"}})
    if (!v->empty() && v->size() != n) out.push_back(std::string(what) + " has " + std::to_string(v->size()) + " values for " + std::to_string(n));
  for (const auto& s : spec.statistics) {
    if (std::find(detail::known().begin(), detail::known().end(), s) == detail::known().end()) out.push_back("no statistic is called " + s);
    if (s == "reciprocity" && rs.mode == Mode::two) out.push_back("reciprocity needs one mode: in two modes no receiver acts");
    if (s == "transitivity" && rs.mode == Mode::two) out.push_back("transitivity needs one mode; closure is its counterpart in two");
    if (s == "closure" && rs.mode == Mode::one) out.push_back("closure is of two modes; transitivity is its counterpart in one");
  }
  for (const auto& c : spec.covariates) {
    const std::size_t want = c.of == Covariate::Of::dyad ? rs.senders * rs.receivers : c.of == Covariate::Of::sender ? rs.senders : rs.receivers;
    if (c.values.size() != want) out.push_back("the covariate " + c.name + " has " + std::to_string(c.values.size()) + " values for " + std::to_string(want));
  }
  if (!(spec.half_life > 0)) out.push_back("a half-life must be positive (infinite for none)");
  for (std::size_t k = 0; k < events.size(); k++) {
    const auto& e = events[k];
    if (k && e.time < events[k - 1].time) out.push_back("event " + std::to_string(k) + " comes before the one preceding it");
    if (!(e.weight > 0) || !std::isfinite(e.weight)) out.push_back("event " + std::to_string(k) + " has no positive weight");
    if (!rs.at_risk(e.sender, e.receiver, e.time)) out.push_back("event " + std::to_string(k) + " joins a dyad not at risk at its time");
  }
  return out;
}

// The history before an instant, kept as counts so that each statistic of a dyad costs little.
class History {
 public:
  History(const RiskSet& rs, const Specification& spec) : rs_(rs), spec_(spec), S_(rs.senders), R_(rs.receivers) {
    n_.assign(S_ * R_, 0.0);
    out_.assign(S_, 0.0);
    in_.assign(R_, 0.0);
    ever_.assign(S_ * R_, 0);
    common_.assign(S_ * S_, 0);
    recent_.assign(S_, {});
  }

  // Brings the decayed counts to time t (no change when there is no decay).
  void advance(double t) {
    if (std::isfinite(spec_.half_life) && t > now_) {
      const double f = std::exp(-std::log(2.0) * (t - now_) / spec_.half_life);
      for (double& v : n_) v *= f;
      for (double& v : out_) v *= f;
      for (double& v : in_) v *= f;
    }
    now_ = std::max(now_, t);
  }

  // Adds an event at the present time (advance first).
  void add(const Event& e) {
    const std::size_t s = e.sender, r = e.receiver;
    n_[s * R_ + r] += e.weight;
    out_[s] += e.weight;
    in_[r] += e.weight;
    auto& list = recent_[s];
    list.erase(std::remove(list.begin(), list.end(), r), list.end());
    list.insert(list.begin(), r);
    if (!ever_[s * R_ + r]) {
      ever_[s * R_ + r] = 1;
      if (rs_.mode == Mode::two)
        for (std::size_t o = 0; o < S_; o++)
          if (o != s && ever_[o * R_ + r]) { common_[s * S_ + o]++; common_[o * S_ + s]++; }
    }
  }

  double count(std::size_t s, std::size_t r) const { return n_[s * R_ + r]; }

  // One statistic of a dyad.
  double value(const std::string& stat, std::size_t s, std::size_t r) const {
    const auto counted = [&](double v) { return spec_.log_counts ? std::log1p(v) : v; };
    if (stat == "inertia") return counted(n_[s * R_ + r]);
    if (stat == "reciprocity") return counted(n_[r * R_ + s]);
    if (stat == "activity") return counted(out_[s]);
    if (stat == "popularity") return counted(in_[r]);
    if (stat == "recency") {
      const auto& list = recent_[s];
      for (std::size_t k = 0; k < list.size(); k++)
        if (list[k] == r) return 1.0 / static_cast<double>(k + 1);
      return 0.0;
    }
    if (stat == "transitivity") {
      double t = 0;
      for (std::size_t j = 0; j < S_; j++)
        if (j != s && j != r) t += std::min(n_[s * R_ + j], n_[j * R_ + r]);
      return counted(t);
    }
    if (stat == "closure") {
      double c = 0;
      for (std::size_t o = 0; o < S_; o++)
        if (o != s && ever_[o * R_ + r] && common_[s * S_ + o] - (ever_[s * R_ + r] ? 1 : 0) > 0) c += 1;  // a shared receiver other than r
      return counted(c);
    }
    throw std::invalid_argument("nomos::relational: no statistic is called " + stat);
  }

  // The row of a dyad: its statistics, then its covariates.
  void row(std::size_t s, std::size_t r, std::vector<double>& out) const {
    out.clear();
    for (const auto& st : spec_.statistics) out.push_back(value(st, s, r));
    for (const auto& c : spec_.covariates)
      out.push_back(c.of == Covariate::Of::dyad ? c.values[s * R_ + r] : c.of == Covariate::Of::sender ? c.values[s] : c.values[r]);
  }

 private:
  const RiskSet& rs_;
  const Specification& spec_;
  std::size_t S_, R_;
  double now_ = -std::numeric_limits<double>::infinity();
  std::vector<double> n_, out_, in_;
  std::vector<char> ever_;
  std::vector<int> common_;
  std::vector<std::vector<std::size_t>> recent_;
};

// The dyads at risk at t, in a fixed order (sender, then receiver).
inline std::vector<std::pair<std::size_t, std::size_t>> at_risk(const RiskSet& rs, double t) {
  std::vector<std::pair<std::size_t, std::size_t>> out;
  for (std::size_t s = 0; s < rs.senders; s++)
    if (rs.sender_at(s, t))
      for (std::size_t r = 0; r < rs.receivers; r++)
        if (rs.at_risk(s, r, t)) out.push_back({s, r});
  return out;
}

// The conditional logit's data for the events [first, last): one situation an event, its alternatives the event and, when
// `sample` > 0, that many other dyads of its risk set drawn without replacement (all of them when fewer), else the whole risk set.
// Events before `first` enter the history only.
struct Design {
  econometrics::ChoiceData data;
  std::vector<std::string> names;
  std::vector<std::size_t> event;  // per situation, the event it is
  std::size_t largest_risk_set = 0;
};

inline Design design(const std::vector<Event>& events, const RiskSet& rs, const Specification& spec, std::size_t sample = 0,
                     std::uint64_t seed = 1, std::size_t first = 0, std::size_t last = static_cast<std::size_t>(-1)) {
  const auto faults = problems(events, rs, spec);
  detail::require(faults.empty(), faults.empty() ? "" : faults.front());
  last = std::min(last, events.size());
  Design d;
  d.names = names(spec);
  const std::size_t K = d.names.size();
  detail::require(K > 0, "a specification with at least one statistic or covariate");
  History h(rs, spec);
  calx::random::Stream rng(seed, 0x52454d00u, 1, 0);  // "REM"
  std::vector<std::vector<double>> rows;
  std::vector<double> row;
  d.data.start.push_back(0);
  std::size_t k = 0;
  while (k < events.size()) {
    const double t = events[k].time;
    std::size_t j = k;
    while (j < events.size() && events[j].time == t) j++;
    h.advance(t);
    if (k < last && j > first) {
      const auto risk = at_risk(rs, t);
      d.largest_risk_set = std::max(d.largest_risk_set, risk.size());
      for (std::size_t e = std::max(k, first); e < std::min(j, last); e++) {
        detail::require(risk.size() >= 2, "event " + std::to_string(e) + " has a risk set of fewer than two dyads");
        const auto& ev = events[e];
        std::vector<std::pair<std::size_t, std::size_t>> alts;
        alts.push_back({ev.sender, ev.receiver});
        if (sample == 0 || sample >= risk.size() - 1) {
          for (const auto& dy : risk)
            if (dy.first != ev.sender || dy.second != ev.receiver) alts.push_back(dy);
        } else {
          // Floyd's algorithm over the indices of the risk set other than the event's.
          std::size_t own = 0;
          for (std::size_t i = 0; i < risk.size(); i++)
            if (risk[i].first == ev.sender && risk[i].second == ev.receiver) own = i;
          const std::size_t M = risk.size() - 1;
          std::vector<std::size_t> chosen;
          for (std::size_t i = M - sample; i < M; i++) {
            const std::size_t x = static_cast<std::size_t>(rng.below(i + 1));
            if (std::find(chosen.begin(), chosen.end(), x) == chosen.end()) chosen.push_back(x);
            else chosen.push_back(i);
          }
          std::sort(chosen.begin(), chosen.end());
          for (std::size_t c : chosen) alts.push_back(risk[c < own ? c : c + 1]);
        }
        const std::size_t base = rows.size();
        for (const auto& [s, r] : alts) {
          h.row(s, r, row);
          rows.push_back(row);
        }
        d.data.chosen.push_back(base);
        d.data.start.push_back(rows.size());
        d.event.push_back(e);
      }
    }
    for (std::size_t e = k; e < j; e++) h.add(events[e]);
    k = j;
  }
  d.data.X = econometrics::Rectangular(rows.size(), K);
  for (std::size_t i = 0; i < rows.size(); i++)
    for (std::size_t c = 0; c < K; c++) d.data.X(i, c) = rows[i][c];
  return d;
}

struct Fit {
  std::vector<std::string> names;
  econometrics::ChoiceFit choice;
  std::size_t events = 0, rows = 0, largest_risk_set = 0, sample = 0;
};

// Fits the model to the events [first, last) by the conditional logit (Newton's method from β = 0).
inline Fit fit(const std::vector<Event>& events, const RiskSet& rs, const Specification& spec, std::size_t sample = 0, std::uint64_t seed = 1,
               std::size_t first = 0, std::size_t last = static_cast<std::size_t>(-1)) {
  Design d = design(events, rs, spec, sample, seed, first, last);
  detail::require(d.data.situations() > 0, "no event to fit");
  Fit f;
  f.names = d.names;
  f.choice = econometrics::conditional_logit(d.data);
  f.events = d.data.situations();
  f.rows = d.data.X.rows;
  f.largest_risk_set = d.largest_risk_set;
  f.sample = sample;
  return f;
}

// How well rates rank the events [first, last) among their whole risk sets, the history running through every event.
struct Ranking {
  std::vector<double> rank;        // per event assessed: 1 is first; ties at the mid-rank
  std::vector<double> risk;        // per event assessed: the size of its risk set
  std::vector<double> above, tied; // per event assessed: the dyads scored above it, and those scored as it is (itself among them)
  double mean_reciprocal_rank = 0, uniform_reciprocal_rank = 0;
  double mean_rank = 0, uniform_mean_rank = 0;
  double within_1 = 0, within_5 = 0, within_10 = 0;  // shares of events ranked within the first k
};

inline Ranking assess(const std::vector<Event>& events, const RiskSet& rs, const Specification& spec, const std::vector<double>& beta,
                      std::size_t first, std::size_t last = static_cast<std::size_t>(-1)) {
  const auto faults = problems(events, rs, spec);
  detail::require(faults.empty(), faults.empty() ? "" : faults.front());
  detail::require(beta.size() == names(spec).size(), "a coefficient for each statistic and covariate");
  last = std::min(last, events.size());
  Ranking out;
  History h(rs, spec);
  std::vector<double> row;
  std::size_t k = 0;
  while (k < events.size()) {
    const double t = events[k].time;
    std::size_t j = k;
    while (j < events.size() && events[j].time == t) j++;
    h.advance(t);
    if (k < last && j > first) {
      const auto risk = at_risk(rs, t);
      std::vector<double> score(risk.size());
      for (std::size_t i = 0; i < risk.size(); i++) {
        h.row(risk[i].first, risk[i].second, row);
        double v = 0;
        for (std::size_t c = 0; c < row.size(); c++) v += beta[c] * row[c];
        score[i] = v;
      }
      for (std::size_t e = std::max(k, first); e < std::min(j, last); e++) {
        double own = 0;
        for (std::size_t i = 0; i < risk.size(); i++)
          if (risk[i].first == events[e].sender && risk[i].second == events[e].receiver) own = score[i];
        double above = 0, equal = 0;
        for (double v : score) {
          if (v > own + 1e-12) above += 1;
          else if (std::fabs(v - own) <= 1e-12) equal += 1;
        }
        out.rank.push_back(1 + above + (equal - 1) / 2);
        out.risk.push_back(static_cast<double>(risk.size()));
        out.above.push_back(above);
        out.tied.push_back(equal);
      }
    }
    for (std::size_t e = k; e < j; e++) h.add(events[e]);
    k = j;
  }
  const double n = static_cast<double>(out.rank.size());
  if (n > 0) {
    for (std::size_t i = 0; i < out.rank.size(); i++) {
      const double r = out.rank[i], N = out.risk[i], a = out.above[i], m = out.tied[i];
      // ties broken at random: the event's rank is a + j with j uniform on 1..m, so E[1/rank] = (1/m) Σ_j 1/(a + j)
      double expected = 0;
      for (std::size_t j = 1; j <= static_cast<std::size_t>(m); j++) expected += 1.0 / (a + static_cast<double>(j));
      out.mean_reciprocal_rank += expected / m / n;
      double harmonic = 0;  // under the uniform rate every dyad ties: E[1/rank] = H_N / N
      for (std::size_t q = 1; q <= static_cast<std::size_t>(N); q++) harmonic += 1.0 / static_cast<double>(q);
      out.uniform_reciprocal_rank += harmonic / N / n;
      out.mean_rank += r / n;
      out.uniform_mean_rank += (N + 1) / 2 / n;
      const auto within = [&](double k) { return std::clamp((k - a) / m, 0.0, 1.0); };  // P(rank ≤ k) with ties broken at random
      out.within_1 += within(1) / n;
      out.within_5 += within(5) / n;
      out.within_10 += within(10) / n;
    }
  }
  return out;
}

// Draws events from the model: from a history (the events given, kept), each next event a dyad drawn with probability
// proportional to its rate among those at risk, after an exponential wait of mean 1/Σλ. The rates are those at the last event or
// change of the risk set and are held until the next (with a half-life the statistics decay meanwhile, so the draw is then a
// step approximation). A wait that would pass a time at which a sender or receiver arrives or leaves stops there and is drawn
// again, the wait being memoryless, so no dyad acts outside its time at risk.
inline std::vector<Event> simulate(const RiskSet& rs, const Specification& spec, const std::vector<double>& beta, std::size_t n,
                                   std::uint64_t seed, std::vector<Event> history = {}, double start = 0) {
  detail::require(beta.size() == names(spec).size(), "a coefficient for each statistic and covariate");
  calx::random::Stream rng(seed, 0x52454d01u, 2, 0);
  History h(rs, spec);
  double t = history.empty() ? start : std::max(start, history.back().time);
  for (const auto& e : history) { h.advance(e.time); h.add(e); }
  std::vector<double> row;
  // the times at which the risk set changes
  std::vector<double> changes;
  for (const auto* v : {&rs.sender_from, &rs.sender_until, &rs.receiver_from, &rs.receiver_until})
    for (double x : *v)
      if (std::isfinite(x)) changes.push_back(x);
  std::sort(changes.begin(), changes.end());
  const auto next_change = [&](double now) {
    const auto it = std::upper_bound(changes.begin(), changes.end(), now);
    return it == changes.end() ? std::numeric_limits<double>::infinity() : *it;
  };
  for (std::size_t k = 0; k < n;) {
    const auto risk = at_risk(rs, t);
    const double change = next_change(t);
    if (risk.empty()) {
      detail::require(std::isfinite(change), "no dyad at risk at time " + std::to_string(t) + " or after");
      t = change;
      continue;
    }
    std::vector<double> rate(risk.size());
    double top = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < risk.size(); i++) {
      h.row(risk[i].first, risk[i].second, row);
      double v = 0;
      for (std::size_t c = 0; c < row.size(); c++) v += beta[c] * row[c];
      rate[i] = v;
      top = std::max(top, v);
    }
    double total = 0;
    for (double& v : rate) { v = std::exp(v - top); total += v; }
    const double wait = rng.exponential() / (total * std::exp(top));
    if (t + wait >= change) {  // the risk set changes first: stop there and draw again
      t = change;
      h.advance(t);
      continue;
    }
    t += wait;
    double u = rng.uniform() * total, acc = 0;
    std::size_t pick = risk.size() - 1;
    for (std::size_t i = 0; i < risk.size(); i++) {
      acc += rate[i];
      if (u < acc) { pick = i; break; }
    }
    const Event e{t, risk[pick].first, risk[pick].second, 1.0};
    h.advance(t);
    h.add(e);
    history.push_back(e);
    k++;
  }
  return history;
}

}  // namespace nomos::relational
