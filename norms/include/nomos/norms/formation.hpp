// How norms form among agents who start with none (decision 0021).
//
// The model separates three registers (after Huang's three-register formalism of norm formation, 2026, manuscript: the ontological,
// the relational and the manifest), each a part of the state, and lets the agents' own conduct couple them:
//
//   ground      the situations agents meet, each a symmetric game: payoff[x][y] to an agent playing x against one playing y. The
//               ground may change at declared periods (an environment that makes another action better).
//   relational  the record of what was done: in each situation, the last m acts done, each marked if it was sanctioned. An agent
//               who acts reads k of them at random (adaptive play: Young 1993, The evolution of conventions, Econometrica 61, 57–84),
//               and takes from them what others do (an empirical expectation) and what each action costs in sanctions.
//   manifest    carriers: in each situation at most one, prescribing an action, imposed at the start or articulated by a scribe and
//               adopted by the agents' vote.
//
// The agents are of declared kinds, which differ in how they couple the registers:
//
//   sample k           how much of the record they read;
//   error ε            how often they act at random;
//   carrier belief w   how much of their expectation of others they take from the carrier rather than from the record: q = (1 − w)
//                      f + w δ_c, f the frequencies they read and c the action the carrier prescribes (an agent that predicts conduct
//                      from texts, as a model trained on texts may, has w near one);
//   carrier motive λ   what complying with the carrier is worth to them for itself (a normative expectation held as one's own);
//   vengefulness v     the chance that, seeing an act that departs from what it takes to prevail, it sanctions the actor.
//
// In period t one agent acts in one situation. It reads its sample; its expected payoff for action x is Σ_y q(y) payoff[x][y] +
// λ [x = c] − s ŝ(x), with s the cost of a sanction and ŝ(x) the sanctioned share of x in its sample; it plays a best response (ties
// uniformly), or with chance ε an action drawn uniformly. Where enforcement is on and a carrier is in force, an act that does not comply
// is refused: it is recorded as a refused attempt and leaves no trace in what others read. An act done is seen by each vengeful agent
// with a declared chance, and sanctioned by it with chance v when it departs from what that agent takes to prevail (the carrier, for an
// agent that values compliance with it; otherwise the most frequent act in the situation's memory).
//
// Scribes are the interpreting subjects of the manifest register. Every declared number of periods a scribe reads the last acts done
// in each situation and scores each action by attunement · (its share there) + anchoring · [it is the carrier in force]. It proposes
// the best-scoring action when no carrier is in force and its share reaches the scribe's threshold, or, when one is in force, an
// action that scores above it with a share reaching the threshold. A proposal is put to every agent, who votes for it when it is a best
// response by the agent's own expectation over the whole memory; a declared quorum adopts it. An anchored scribe (high anchoring, low
// attunement) is a reader of its own archive more than of conduct.
//
// Every draw comes from calx streams keyed by what they are for: period t's choices from (seed, "act", t, 0), agent j's sanctioning
// of period t's act from (seed, "sanc", t, j). A run is therefore a function of its setting, and two settings that differ only in what
// no draw reads give the same conduct: a carrier to which no agent is coupled (w = λ = 0, no enforcement, no scribe, sanctioners not
// valuing it) leaves every act as it would be without it.
//
// The exact chain. With one situation, one kind, no carrier and no sanction, the memory is a Markov chain on the n^m sequences of acts,
// and its law is computed exactly: the stationary law by the GTH algorithm (physis). As ε → 0 the law concentrates on the conventions
// (the memories of one action) that are stochastically stable (Young 1993; Kandori, Mailath and Rob 1993, Econometrica 61, 29–56),
// and for two conventions A and B, π(A)/π(B) is of order ε^{r(B→A) − r(A→B)}, r(A→B) the least number of mistakes that makes B a best
// response to a sample: the least j with j acts of B among k read making B a best response. In a 2 × 2 coordination game the convention
// that is stochastically stable is the risk-dominant one.

#pragma once

#include <nomos/norms/record.hpp>

#include <calx/linalg/dense.hpp>
#include <calx/random/stream.hpp>
#include <physis/statistical_mechanics/master_equation.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nomos::norms::formation {

struct Game {
  std::vector<std::vector<double>> payoff;  // payoff[x][y] to an agent playing x against one playing y
  std::size_t actions() const { return payoff.size(); }
};

struct Kind {
  std::string name = "agent";
  std::size_t sample = 3;
  double error = 0.01;
  double carrier_belief = 0;
  double carrier_motive = 0;
  double vengefulness = 0;
};

struct Scribe {
  std::string name = "scribe";
  long long every = 50;
  std::size_t reads = 20;
  double threshold = 0.8;
  double attunement = 1;
  double anchoring = 0;
};

struct Change {
  long long at = 0;               // the period from which the ground is the new one
  std::vector<Game> situations;
};

struct Switch {
  long long at = 0;  // the period from which enforcement is `on`
  bool on = false;
};

struct Setting {
  std::vector<Game> situations;
  std::size_t memory = 10;
  std::vector<std::pair<Kind, std::size_t>> population;  // kinds and how many of each
  std::vector<Scribe> scribes;
  double quorum = 0.5;
  double sanction = 0;   // what a sanction costs its target
  double observe = 0;    // the chance a vengeful agent sees an act
  bool enforce = false;  // enforcement at the start
  std::vector<Switch> switches;
  std::map<std::size_t, std::size_t> imposed;  // situation -> the action of a carrier imposed at the start
  std::vector<Change> changes;
  long long periods = 1000;
  std::uint64_t seed = 1;
  std::vector<std::vector<std::size_t>> initial;  // the initial memory of each situation; drawn uniformly where not given
};

struct Inscription {
  std::size_t situation = 0, action = 0;
  long long from = 0, until = -1;  // record indexes: in force from the event `from`, up to and not including `until`
  long long period = 0;
  std::string how, by;             // imposed or adopted; the scribe that proposed it
};

struct Trace {
  long long period = 0;
  std::vector<std::vector<double>> shares;  // in each situation, each action's share of the memory
  std::vector<long long> carrier;           // in each situation, the action in force, or −1
  bool enforcing = false;
};

struct Run {
  Record record;
  std::vector<Inscription> inscriptions;
  std::vector<Trace> trace;      // one entry each `every` periods (and the last)
  long long refused = 0, sanctions = 0, proposals = 0, adopted = 0;
  std::vector<std::size_t> kinds;  // each agent's kind
};

namespace detail {

constexpr std::uint32_t tag(const char (&s)[5]) {
  return (static_cast<std::uint32_t>(s[0]) << 24) | (static_cast<std::uint32_t>(s[1]) << 16) | (static_cast<std::uint32_t>(s[2]) << 8) | static_cast<std::uint32_t>(s[3]);
}

struct Memory {
  std::deque<std::pair<std::size_t, bool>> acts;  // action, sanctioned
};

// An agent's expectation and its best responses, from counts read (`count[x]` acts of x read, `sanctioned[x]` of them sanctioned).
inline std::vector<std::size_t> best(const Game& g, const Kind& k, const std::vector<double>& count, const std::vector<double>& sanctioned, double read,
                                     std::optional<std::size_t> carrier, double sanction) {
  const std::size_t n = g.actions();
  std::vector<double> q(n, read > 0 ? 0.0 : 1.0 / static_cast<double>(n));
  if (read > 0)
    for (std::size_t y = 0; y < n; y++) q[y] = count[y] / read;
  if (carrier && k.carrier_belief > 0)
    for (std::size_t y = 0; y < n; y++) q[y] = (1 - k.carrier_belief) * q[y] + (y == *carrier ? k.carrier_belief : 0.0);
  std::vector<double> u(n, 0.0);
  for (std::size_t x = 0; x < n; x++) {
    for (std::size_t y = 0; y < n; y++) u[x] += q[y] * g.payoff[x][y];
    if (carrier && x == *carrier) u[x] += k.carrier_motive;
    if (sanction > 0 && count[x] > 0) u[x] -= sanction * sanctioned[x] / count[x];
  }
  double top = u[0];
  for (double v : u) top = std::max(top, v);
  std::vector<std::size_t> out;
  for (std::size_t x = 0; x < n; x++)
    if (u[x] >= top - 1e-12) out.push_back(x);
  return out;
}

inline std::optional<std::size_t> mode(const Memory& m, std::size_t n) {
  if (m.acts.empty()) return std::nullopt;
  std::vector<std::size_t> c(n, 0);
  for (const auto& [a, s] : m.acts) c[a]++;
  std::size_t top = 0;
  for (std::size_t x = 1; x < n; x++)
    if (c[x] > c[top]) top = x;
  for (std::size_t x = 0; x < n; x++)
    if (x != top && c[x] == c[top]) return std::nullopt;  // no single prevailing act
  return top;
}

inline Event act_event(long long t, const std::string& actor, std::size_t s, std::size_t x, std::optional<std::size_t> carrier, const std::string& kind, bool refused) {
  Event e;
  e.actor = actor, e.time = t, e.outcome = refused ? "refused" : "done";
  e.features["kind"] = {"act"};
  e.features["situation"] = {std::to_string(s)};
  e.features["action"] = {std::to_string(x)};
  e.features["carrier"] = {carrier ? std::to_string(*carrier) : "none"};
  e.features["subject"] = {kind};
  return e;
}

}  // namespace detail

inline std::string agent_name(std::size_t i) { return "agent " + std::to_string(i); }

// Runs a setting from its start for its periods. `every` is how often the trace is kept.
inline Run run(const Setting& set, long long every = 50) {
  using detail::tag;
  if (set.situations.empty()) throw std::invalid_argument("nomos::norms::formation::run: no situation");
  if (set.memory == 0) throw std::invalid_argument("nomos::norms::formation::run: a memory of nought");
  std::vector<Game> games = set.situations;
  const std::size_t S = games.size();
  for (const auto& g : games)
    if (g.actions() < 2) throw std::invalid_argument("nomos::norms::formation::run: a situation needs two actions or more");
  Run out;
  std::vector<Kind> kinds;
  for (std::size_t q = 0; q < set.population.size(); q++) {
    kinds.push_back(set.population[q].first);
    for (std::size_t c = 0; c < set.population[q].second; c++) out.kinds.push_back(q);
  }
  const std::size_t N = out.kinds.size();
  if (N == 0) throw std::invalid_argument("nomos::norms::formation::run: no agent");
  std::vector<detail::Memory> memory(S);
  std::vector<std::vector<std::size_t>> history(S);
  {
    calx::random::Stream init(set.seed, tag("init"), 0, 0);
    for (std::size_t s = 0; s < S; s++) {
      if (s < set.initial.size() && !set.initial[s].empty()) {
        for (std::size_t a : set.initial[s]) memory[s].acts.push_back({a, false});
      } else {
        for (std::size_t j = 0; j < set.memory; j++) memory[s].acts.push_back({static_cast<std::size_t>(init.below(games[s].actions())), false});
      }
      while (memory[s].acts.size() > set.memory) memory[s].acts.pop_front();
      for (const auto& [a, sn] : memory[s].acts) history[s].push_back(a);
    }
  }
  std::vector<std::optional<std::size_t>> carrier(S);
  std::vector<long long> open(S, -1);  // the index in out.inscriptions of each situation's carrier in force
  auto inscribe = [&](std::size_t s, std::size_t x, long long t, const std::string& how, const std::string& by) {
    if (open[s] >= 0) out.inscriptions[static_cast<std::size_t>(open[s])].until = static_cast<long long>(out.record.events.size());
    Event e;
    e.actor = by, e.time = t, e.outcome = "done";
    e.features["kind"] = {how == "imposed" ? "impose" : "adopt"};
    e.features["situation"] = {std::to_string(s)};
    e.features["prescribes"] = {std::to_string(x)};
    out.record.add(e);
    Inscription in{s, x, static_cast<long long>(out.record.events.size()) - 1, -1, t, how, by};
    out.inscriptions.push_back(in);
    open[s] = static_cast<long long>(out.inscriptions.size()) - 1;
    carrier[s] = x;
  };
  for (const auto& [s, x] : set.imposed) {
    if (s >= S || x >= games[s].actions()) throw std::invalid_argument("nomos::norms::formation::run: an imposed carrier outside the ground");
    inscribe(s, x, 0, "imposed", "outside");
  }
  bool enforcing = set.enforce;
  auto keep_trace = [&](long long t) {
    Trace tr;
    tr.period = t, tr.enforcing = enforcing;
    for (std::size_t s = 0; s < S; s++) {
      std::vector<double> sh(games[s].actions(), 0.0);
      for (const auto& [a, sn] : memory[s].acts) sh[a] += 1.0 / static_cast<double>(memory[s].acts.size());
      tr.shares.push_back(sh);
      tr.carrier.push_back(carrier[s] ? static_cast<long long>(*carrier[s]) : -1);
    }
    out.trace.push_back(tr);
  };
  keep_trace(0);
  for (long long t = 1; t <= set.periods; t++) {
    for (const auto& c : set.changes)
      if (c.at == t) {
        if (c.situations.size() != S) throw std::invalid_argument("nomos::norms::formation::run: a change of the ground must keep its situations");
        games = c.situations;
      }
    for (const auto& w : set.switches)
      if (w.at == t) enforcing = w.on;
    calx::random::Stream st(set.seed, tag("act "), static_cast<std::uint32_t>(t), 0);
    const std::size_t s = static_cast<std::size_t>(st.below(S));
    const std::size_t i = static_cast<std::size_t>(st.below(N));
    const Kind& k = kinds[out.kinds[i]];
    const Game& g = games[s];
    const std::size_t n = g.actions();
    // the sample: k distinct places of the memory, uniformly
    const std::size_t m = memory[s].acts.size();
    const std::size_t take = std::min(k.sample, m);
    std::vector<std::size_t> places(m);
    for (std::size_t j = 0; j < m; j++) places[j] = j;
    std::vector<double> count(n, 0.0), sanctioned(n, 0.0);
    for (std::size_t j = 0; j < take; j++) {
      const std::size_t r = j + static_cast<std::size_t>(st.below(m - j));
      std::swap(places[j], places[r]);
      const auto& [a, sn] = memory[s].acts[places[j]];
      count[a] += 1, sanctioned[a] += sn ? 1 : 0;
    }
    const auto bests = detail::best(g, k, count, sanctioned, static_cast<double>(take), carrier[s], set.sanction);
    std::size_t x = bests.size() == 1 ? bests[0] : bests[static_cast<std::size_t>(st.below(bests.size()))];
    if (st.uniform() < k.error) x = static_cast<std::size_t>(st.below(n));
    const bool refused = enforcing && carrier[s] && x != *carrier[s];
    const auto prevailing_before = detail::mode(memory[s], n);
    Event e = detail::act_event(t, agent_name(i), s, x, carrier[s], k.name, refused);
    out.record.add(e);
    if (refused) {
      out.refused++;
    } else {
      memory[s].acts.push_back({x, false});
      if (memory[s].acts.size() > set.memory) memory[s].acts.pop_front();
      history[s].push_back(x);
      // sanctions
      for (std::size_t j = 0; j < N; j++) {
        const Kind& kj = kinds[out.kinds[j]];
        if (j == i || kj.vengefulness <= 0) continue;
        calx::random::Stream sj(set.seed, tag("sanc"), static_cast<std::uint32_t>(t), static_cast<std::uint32_t>(j));
        const double seen = sj.uniform(), will = sj.uniform();
        if (seen >= set.observe) continue;
        std::optional<std::size_t> prevailing = (carrier[s] && kj.carrier_motive > 0) ? carrier[s] : prevailing_before;
        if (!prevailing || x == *prevailing || will >= kj.vengefulness) continue;
        Event sn;
        sn.actor = agent_name(j), sn.time = t, sn.outcome = "done";
        sn.targets = {agent_name(i)};
        sn.features["kind"] = {"sanction"};
        sn.features["situation"] = {std::to_string(s)};
        sn.features["subject"] = {kj.name};
        out.record.add(sn);
        memory[s].acts.back().second = true;
        out.sanctions++;
      }
    }
    // scribes
    for (const auto& sc : set.scribes) {
      if (sc.every <= 0 || t % sc.every != 0) continue;
      for (std::size_t z = 0; z < S; z++) {
        const auto& h = history[z];
        if (h.empty()) continue;
        const std::size_t nz = games[z].actions();
        const std::size_t from = h.size() > sc.reads ? h.size() - sc.reads : 0;
        std::vector<double> share(nz, 0.0);
        for (std::size_t j = from; j < h.size(); j++) share[h[j]] += 1.0 / static_cast<double>(h.size() - from);
        auto score = [&](std::size_t a) { return sc.attunement * share[a] + sc.anchoring * (carrier[z] && *carrier[z] == a ? 1.0 : 0.0); };
        std::size_t top = 0;
        for (std::size_t a = 1; a < nz; a++)
          if (score(a) > score(top)) top = a;
        const bool propose = carrier[z] ? (top != *carrier[z] && share[top] >= sc.threshold && score(top) > score(*carrier[z])) : share[top] >= sc.threshold;
        if (!propose) continue;
        out.proposals++;
        Event pe;
        pe.actor = sc.name, pe.time = t, pe.outcome = "done";
        pe.features["kind"] = {"propose"};
        pe.features["situation"] = {std::to_string(z)};
        pe.features["prescribes"] = {std::to_string(top)};
        out.record.add(pe);
        // the vote: each agent by its expectation over the whole memory
        std::size_t yes = 0;
        std::vector<double> count_z(nz, 0.0), sanc_z(nz, 0.0);
        for (const auto& [a, sn] : memory[z].acts) count_z[a] += 1, sanc_z[a] += sn ? 1 : 0;
        for (std::size_t j = 0; j < N; j++) {
          const auto b = detail::best(games[z], kinds[out.kinds[j]], count_z, sanc_z, static_cast<double>(memory[z].acts.size()), carrier[z], set.sanction);
          yes += std::find(b.begin(), b.end(), top) != b.end();
        }
        if (static_cast<double>(yes) >= set.quorum * static_cast<double>(N)) {
          out.adopted++;
          inscribe(z, top, t, "adopted", sc.name);
        } else {
          Event re;
          re.actor = "assembly", re.time = t, re.outcome = "done";
          re.features["kind"] = {"reject"};
          re.features["situation"] = {std::to_string(z)};
          re.features["prescribes"] = {std::to_string(top)};
          out.record.add(re);
        }
      }
    }
    if (t % every == 0 || t == set.periods) keep_trace(t);
  }
  return out;
}

// The carriers of a run, as levels.hpp reads them: each inscription read to state that, in its situation, the act is its action.
inline std::vector<Carrier> carriers(const Run& r) {
  std::vector<Carrier> out;
  for (std::size_t q = 0; q < r.inscriptions.size(); q++) {
    const auto& in = r.inscriptions[q];
    Carrier c;
    c.id = "carrier " + std::to_string(q);
    c.text = "in situation " + std::to_string(in.situation) + ", do " + std::to_string(in.action);
    c.from = in.from, c.until = in.until;
    c.readings.push_back(Constraint{c.text, Pattern{{"kind", "act"}, {"situation", std::to_string(in.situation)}}, Requirement{"action", {std::to_string(in.action)}, false}});
    out.push_back(c);
  }
  return out;
}

// The constraint "in situation s, do x", as levels.hpp reads it.
inline Constraint convention(std::size_t s, std::size_t x) {
  Constraint c;
  c.situation = Pattern{{"kind", "act"}, {"situation", std::to_string(s)}};
  c.required = Requirement{"action", {std::to_string(x)}, false};
  c.id = c.text();
  return c;
}

// ---- the exact chain ----

struct Chain {
  std::vector<std::vector<std::size_t>> states;  // each a memory: the last m acts, oldest first
  calx::linalg::Matrix p;                        // transition probabilities
  std::size_t index(const std::vector<std::size_t>& s) const {
    std::size_t n = 0;
    for (std::size_t a : s) n = n * actions + a;
    return n;
  }
  std::size_t actions = 2;
};

// The memory's chain for one situation, one kind (its sample, error, carrier belief and motive) and no sanction, with a carrier in
// force that is never revised and not enforced, or none. Refuses more than 4096 states.
inline Chain chain(const Game& g, const Kind& k, std::size_t m, std::optional<std::size_t> carrier = std::nullopt) {
  const std::size_t n = g.actions();
  std::size_t count = 1;
  for (std::size_t j = 0; j < m; j++) {
    count *= n;
    if (count > 4096) throw std::length_error("nomos::norms::formation::chain: more than 4096 memories");
  }
  if (k.sample == 0 || k.sample > m) throw std::invalid_argument("nomos::norms::formation::chain: a sample of 1 to m");
  Chain c;
  c.actions = n;
  c.p = calx::linalg::Matrix(count);
  for (std::size_t q = 0; q < count; q++) {
    std::vector<std::size_t> s(m);
    std::size_t v = q;
    for (std::size_t j = m; j-- > 0;) s[j] = v % n, v /= n;
    c.states.push_back(s);
  }
  // every subset of k places, by a mask
  std::vector<std::vector<std::size_t>> subsets;
  for (std::uint32_t mask = 0; mask < (1u << m); mask++)
    if (static_cast<std::size_t>(__builtin_popcount(mask)) == k.sample) {
      std::vector<std::size_t> ps;
      for (std::size_t j = 0; j < m; j++)
        if (mask & (1u << j)) ps.push_back(j);
      subsets.push_back(ps);
    }
  const double w = 1.0 / static_cast<double>(subsets.size());
  for (std::size_t q = 0; q < count; q++) {
    const auto& s = c.states[q];
    std::vector<double> next(n, 0.0);
    for (const auto& ps : subsets) {
      std::vector<double> cnt(n, 0.0), none(n, 0.0);
      for (std::size_t j : ps) cnt[s[j]] += 1;
      const auto b = detail::best(g, k, cnt, none, static_cast<double>(k.sample), carrier, 0);
      for (std::size_t x : b) next[x] += w / static_cast<double>(b.size());
    }
    for (std::size_t x = 0; x < n; x++) {
      const double pr = (1 - k.error) * next[x] + k.error / static_cast<double>(n);
      std::vector<std::size_t> t(s.begin() + 1, s.end());
      t.push_back(x);
      c.p(q, c.index(t)) += pr;
    }
  }
  return c;
}

// The chain's stationary law (GTH, physis); the chain must be irreducible (an error above nought).
inline std::vector<double> stationary(const Chain& c) { return physis::statistical_mechanics::stationary(c.p); }

// The least number of acts of `to` among those a kind reads, the rest being `from`, that makes `to` a best response for it: the
// resistance of the passage from the convention of `from` to that of `to` (only `from` and `to` read), with a carrier in force or none.
inline std::size_t resistance(const Game& g, const Kind& kind, std::size_t from, std::size_t to, std::optional<std::size_t> carrier = std::nullopt) {
  const std::size_t n = g.actions(), k = kind.sample;
  for (std::size_t j = 0; j <= k; j++) {
    std::vector<double> cnt(n, 0.0), none(n, 0.0);
    cnt[to] = static_cast<double>(j), cnt[from] = static_cast<double>(k - j);
    const auto b = detail::best(g, kind, cnt, none, static_cast<double>(k), carrier, 0);
    if (std::find(b.begin(), b.end(), to) != b.end()) return j;
  }
  return k + 1;
}

}  // namespace nomos::norms::formation
