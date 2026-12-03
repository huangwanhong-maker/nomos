// Checks of nomos/norms/formation.hpp: how norms form among agents who start with none.
//
// - The exact chain. In the stag hunt (stag 4 against stag, 0 against hare; hare 3 against either), read three acts at a time from a
//   memory of eight: the passage from stag to hare costs one mistake and back three (resistances 1 and 3); the stationary law
//   (GTH) concentrates on hare, the risk-dominant convention, as the error falls, and log(π(stag)/π(hare)) falls as 2 log ε, the
//   difference of the resistances, to within 0.1 between ε = 10⁻³ and 10⁻⁴. A game symmetric in its two actions gives its two
//   conventions equal mass.
// - A carrier valued for itself moves stochastic stability: with a carrier prescribing stag, agents who value compliance at 2 make
//   the passage to stag cost one mistake and away from it three, and the law concentrates on stag.
// - The simulator draws from that chain: with ε = 0.2 over 400,000 periods, the frequency of every memory lies within 0.01 of its
//   stationary mass (in total variation, within 0.05).
// - No carrier arises without an interpreting subject: with no scribe and none imposed, no carrier is ever in force.
// - A carrier no agent is coupled to changes nothing: every act is the act it would be without it.
// - Enforcement censors what agents read: a carrier prescribing stag, enforced against a memory of hare, is refused often at first;
//   as only stag can enter the memory, the agents come to play stag, and the profile marks it captured. When enforcement ends, conduct
//   returns to hare while the carrier stays in force: a zombie. Agents who value the carrier at 2 keep it followed.
// - A carrier imposed against conduct, unenforced and valued by no one, is a dead letter.
// - Bottom-up: with an attuned scribe the agents settle on a convention, the scribe proposes it, the agents adopt it, and it is
//   written and followed.
// - When the ground changes so that the other action pays, an anchored scribe keeps the old carrier (a zombie), and an attuned
//   scribe writes the new conduct.
// - Sanctions make the convention a tacit norm (its breaches answered); without vengeful agents it is a custom.

#include <nomos/norms/formation.hpp>
#include <nomos/norms/levels.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <map>
#include <string>
#include <vector>

using namespace nomos::norms;
using namespace nomos::norms::formation;

namespace {

Game stag_hunt() { return Game{{{4, 0}, {3, 3}}}; }
Game hare_pays() { return Game{{{1, 0}, {0, 4}}}; }  // action 1 now payoff- and risk-dominant: one act of it read makes it a best response

std::size_t all_of(const Chain& c, std::size_t a) {
  std::vector<std::size_t> s(c.states[0].size(), a);
  return c.index(s);
}

Options with_windows(std::size_t w = 4) {
  Options o;
  o.windows = w;
  return o;
}

}  // namespace

int main() {
  calx::verification::Suite s;

  // ---- the exact chain ----
  {
    Kind k;
    k.sample = 3;
    s.require("in the stag hunt read three at a time, leaving stag costs one mistake and leaving hare three",
              resistance(stag_hunt(), k, 0, 1) == 1 && resistance(stag_hunt(), k, 1, 0) == 3);
    double logratio[3], eps[3] = {1e-2, 1e-3, 1e-4};
    double hare_mass = 0;
    for (int q = 0; q < 3; q++) {
      k.error = eps[q];
      const auto c = chain(stag_hunt(), k, 8);
      const auto pi = stationary(c);
      logratio[q] = std::log(pi[all_of(c, 0)] / pi[all_of(c, 1)]);
      if (q == 2) hare_mass = pi[all_of(c, 1)];
    }
    const double slope = (logratio[2] - logratio[1]) / (std::log(eps[2]) - std::log(eps[1]));
    s.require("the law concentrates on hare, the risk-dominant convention (mass above 0.99 at ε = 10⁻⁴)", hare_mass > 0.99);
    s.require("log(π(stag)/π(hare)) falls as 2 log ε, the difference of the resistances", std::fabs(slope - 2.0) < 0.1);
    k.error = 0.01;
    const auto sym = chain(Game{{{1, 0}, {0, 1}}}, k, 8);
    const auto ps = stationary(sym);
    s.require("a game symmetric in its actions gives its two conventions equal mass", std::fabs(ps[all_of(sym, 0)] - ps[all_of(sym, 1)]) < 1e-12 * ps[all_of(sym, 0)] + 1e-15);
    Kind valuing = k;
    valuing.carrier_motive = 2;
    valuing.error = 1e-4;
    const auto cc = chain(stag_hunt(), valuing, 8, std::size_t{0});
    const auto pc = stationary(cc);
    s.require("agents valuing a carrier of stag at 2: reaching stag costs one mistake, leaving it three",
              resistance(stag_hunt(), valuing, 1, 0, std::size_t{0}) == 1 && resistance(stag_hunt(), valuing, 0, 1, std::size_t{0}) == 3);
    s.require("and the law concentrates on stag instead (mass above 0.99)", pc[all_of(cc, 0)] > 0.99);
  }

  // ---- the simulator draws from the chain ----
  {
    Kind k;
    k.sample = 3, k.error = 0.2;
    Setting set;
    set.situations = {stag_hunt()};
    set.memory = 6;
    set.population = {{k, 5}};
    set.periods = 400000;
    set.seed = 7;
    const auto c = chain(stag_hunt(), k, 6);
    const auto pi = stationary(c);
    // the memory after each period, rebuilt from the acts done
    const auto r = run(set, 1000000);
    std::vector<double> freq(c.states.size(), 0.0);
    std::vector<std::size_t> mem;
    // the initial memory, drawn as run draws it
    {
      calx::random::Stream init(set.seed, (static_cast<std::uint32_t>('i') << 24) | (static_cast<std::uint32_t>('n') << 16) | (static_cast<std::uint32_t>('i') << 8) | 't', 0, 0);
      for (std::size_t j = 0; j < 6; j++) mem.push_back(static_cast<std::size_t>(init.below(2)));
    }
    long long counted = 0;
    for (const auto& e : r.record.events) {
      if (e.value("kind") != "act" || !e.done()) continue;
      mem.erase(mem.begin());
      mem.push_back(static_cast<std::size_t>(std::stoul(e.value("action"))));
      freq[c.index(mem)] += 1, counted++;
    }
    double tv = 0, worst = 0;
    for (std::size_t q = 0; q < freq.size(); q++) {
      const double d = std::fabs(freq[q] / static_cast<double>(counted) - pi[q]);
      tv += d / 2, worst = std::max(worst, d);
    }
    s.require("with ε = 0.2 over 400,000 periods every memory's frequency lies within 0.01 of its stationary mass", worst < 0.01);
    s.require("and their total variation is below 0.05", tv < 0.05);
  }

  // ---- no carrier without an interpreting subject; a carrier no one is coupled to ----
  {
    Kind k;
    k.sample = 3, k.error = 0.05;
    Setting set;
    set.situations = {stag_hunt(), Game{{{2, 0, 0}, {0, 2, 0}, {0, 0, 2}}}};
    set.population = {{k, 12}};
    set.periods = 3000;
    const auto bare = run(set);
    bool none = bare.inscriptions.empty();
    for (const auto& e : bare.record.events) none = none && (e.value("kind") == "act");
    s.require("with no scribe and none imposed, no carrier is ever in force and every event is an act", none);
    Setting carried = set;
    carried.imposed = {{0, 0}, {1, 2}};
    const auto with = run(carried);
    std::vector<std::string> a, b;
    for (const auto& e : bare.record.events) a.push_back(e.actor + e.value("situation") + e.value("action") + e.outcome);
    for (const auto& e : with.record.events)
      if (e.value("kind") == "act") b.push_back(e.actor + e.value("situation") + e.value("action") + e.outcome);
    s.require("a carrier no agent is coupled to changes no act", a == b && !with.inscriptions.empty());
  }

  // ---- enforcement, capture, zombie, internalisation ----
  {
    Kind k;
    k.sample = 3, k.error = 0.05;
    Setting set;
    set.situations = {stag_hunt()};
    set.memory = 10;
    set.population = {{k, 20}};
    set.initial = {std::vector<std::size_t>(10, 1)};
    set.imposed = {{0, 0}};
    set.enforce = true;
    set.periods = 4000;
    const auto r = run(set);
    const auto p = profile(r.record, convention(0, 0), carriers(r), with_windows());
    s.require("a carrier of stag enforced against a memory of hare: every act done complies, attempts refused", p.violations == 0 && p.refused_violating > 0 && p.enforced);
    s.require("refused often at first and seldom at last, followed there: captured", p.marked("captured") && p.windows.front().refused_share > 0.2 && p.windows.back().refused_share < 0.1);
    Setting lifted = set;
    lifted.periods = 8000;
    lifted.switches = {{4001, false}};
    const auto rl = run(lifted);
    const auto pl = profile(rl.record, convention(0, 0), carriers(rl), with_windows());
    s.require("enforcement ended: conduct returns to hare while the carrier stays in force: a zombie", pl.marked("zombie") && pl.windows.back().compliance < 0.5);
    s.require("read in three registers, the capture runs from refused and written, pressed against (OM), to refused, kept and written (ORM); "
              "the zombie ends written alone (M)",
              p.windows.front().registers() == "OM" && p.windows.back().registers() == "ORM" && pl.windows.back().registers() == "M",
              p.windows.front().registers() + " → " + p.windows.back().registers() + "; " + pl.windows.back().registers());
    Setting valued = lifted;
    valued.population[0].first.carrier_motive = 2;
    const auto rv = run(valued);
    const auto pv = profile(rv.record, convention(0, 0), carriers(rv), with_windows());
    s.require("agents who value the carrier at 2 keep it followed when enforcement ends", !pv.marked("zombie") && pv.windows.back().compliance > 0.9);
    Setting dead = set;
    dead.enforce = false;
    const auto rd = run(dead);
    const auto pd = profile(rd.record, convention(0, 0), carriers(rd), with_windows());
    s.require("imposed against conduct, unenforced and valued by no one: a dead letter", pd.marked("dead letter") && !pd.regular);
  }

  // ---- bottom-up, the ground changing, anchored and attuned scribes ----
  {
    Kind k;
    k.sample = 3, k.error = 0.03;
    Setting set;
    set.situations = {Game{{{4, 0}, {0, 1}}}};  // stag pays and is risk-dominant: the agents settle on it
    set.memory = 10;
    set.population = {{k, 20}};
    Scribe attuned;
    attuned.every = 100, attuned.reads = 30, attuned.threshold = 0.8;
    set.scribes = {attuned};
    set.periods = 3000;
    const auto r = run(set);
    bool settled = !r.inscriptions.empty() && r.inscriptions.front().how == "adopted";
    const std::size_t written = settled ? r.inscriptions.back().action : 9;
    const auto p = profile(r.record, convention(0, written), carriers(r), with_windows());
    s.require("an attuned scribe writes the convention the agents settled on, and they adopt it", settled && r.adopted >= 1);
    s.require("it is written and followed", p.marked("written and followed"));
    Setting shift = set;
    shift.initial = {std::vector<std::size_t>(10, 0)};
    shift.changes = {{3001, {hare_pays()}}};
    shift.periods = 9000;
    Scribe anchored = attuned;
    anchored.anchoring = 2, anchored.name = "archivist";
    shift.scribes = {anchored};
    const auto ra = run(shift);
    const auto pa = profile(ra.record, convention(0, 0), carriers(ra), with_windows(6));
    s.require("the ground changes so that hare pays: an anchored scribe keeps the carrier of stag, which conduct has left: a zombie",
              ra.inscriptions.size() == 1 && ra.inscriptions[0].action == 0 && pa.marked("zombie"));
    shift.scribes = {attuned};
    const auto rt = run(shift);
    const auto pt = profile(rt.record, convention(0, 1), carriers(rt), with_windows(6));
    s.require("an attuned scribe writes the new conduct instead", rt.inscriptions.size() >= 2 && rt.inscriptions.back().action == 1 && pt.written);
  }

  // ---- sanctions ----
  {
    Kind k;
    k.sample = 3, k.error = 0.05;
    Kind elder = k;
    elder.name = "elder", elder.vengefulness = 1;
    Setting set;
    set.situations = {stag_hunt()};
    set.population = {{k, 15}, {elder, 5}};
    set.sanction = 2, set.observe = 0.5;
    set.initial = {std::vector<std::size_t>(10, 1)};
    set.periods = 4000;
    Options o = with_windows();
    o.response = Response{Pattern{{"kind", "sanction"}}, true, 6};
    const auto r = run(set);
    const auto p = profile(r.record, convention(0, 1), {}, o);
    s.require("vengeful agents answer departures from hare: the convention is a tacit norm", p.marked("tacit norm") && r.sanctions > 0);
    Setting plain = set;
    plain.population = {{k, 20}};
    const auto rp = run(plain);
    const auto pp = profile(rp.record, convention(0, 1), {}, o);
    s.require("without them it is a custom", pp.marked("custom") && !pp.marked("tacit norm"));
  }

  return s.done();
}
