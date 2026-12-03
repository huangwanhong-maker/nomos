// The profile of a constraint in a record: the facts that together say what kind of norm, if any, it is (decision 0021).
//
// Each fact is read from the record alone, and each varies independently of the others:
//
//   regular      among the acts done where the constraint applies, the share that complies, with Wilson's interval (tyche); regular
//                when the interval's lower bound reaches a declared level;
//   specific     the requirement holds more often where the constraint applies than among the acts done elsewhere that carry its
//                feature (the lift of an association rule; Agrawal, Imieliński and Swami 1993): the difference of the two shares with
//                Newcombe's interval, specific when its lower bound is above nought. A regularity that is not specific is as common
//                elsewhere, and a broader constraint states it better;
//   violable     some act done or attempted under it did not comply: without one, a constraint that binds cannot be told from what
//                every agent prefers anyway, or from what no agent can do;
//   enforced     the attempts that would have broken it were refused: the refused share of the attempts that did not comply;
//   pressed      refused attempts are a declared share of all attempts under it: an enforcement that conduct keeps running into;
//   answered     the acts that broke it were answered (a declared response, by another party, directed at the violator, within a
//                window) more often than compliant acts were: the difference of the two shares with Newcombe's interval (tyche),
//                answered when its lower bound is above nought (Bicchieri 2006: a social norm is one whose breach is expected to be
//                sanctioned; a convention needs no sanction, being kept by the expectations it coordinates);
//   written      a carrier read to state it is in force where it applies: the carrier states it (the same constraint), states
//                more (the constraint is narrower: a custom kept inside what the carrier allows) or less (broader);
//   invoked      acts cite a carrier that states it (a feature "cites" naming the carrier or the constraint);
//   in time      compliance and the refused share in successive windows of the attempts under it, with a trend: steady, rising,
//                falling or swinging; and each window's reading in three registers, ontological (refused), relational (kept by
//                what is done and not pressed against by what is tried) and manifest (stated by a carrier in force), so that the
//                course of a constraint is a word over the subsets of {O, R, M}.
//
// Marks name the combinations that the literature names, each from the facts above and nothing else:
//
//   as common elsewhere   regular, and not specific;
//   tacit norm        regular, violable, answered, written nowhere (a pre-symbolic norm: in Huang's three-register formalism, 2026,
//                     the relational register);
//   custom            regular, violable, unanswered in this record, written nowhere (a convention, or a habit);
//   never broken      regular and never violated: whether it binds cannot be told;
//   written and followed;
//   dead letter       written, applicable, neither followed nor enforced, and followed in none of its windows;
//   unexercised       nothing ever fell under it;
//   enforced          and, when pressed, "pressed against conduct";
//   captured          pressed in the first window, not in the last, and followed there: what was once refused is now done;
//   zombie            written, regular in an early window and not in the last: the writing outlived the conduct;
//   contested         its compliance swings between windows;
//   inside a rule     followed, not written as such, narrower than a carrier in force (a custom within what is allowed).
//
// Two propositions bound what a record can show. (P1, enforcement masks acceptance.) Where every non-complying attempt is refused,
// every act done complies, whatever the agents would have done; the refused attempts are the only events under the constraint that
// carry the agents' dispositions against it. (P2, the unbroken.) A constraint never violated in a record is consistent with any
// disposition of the agents toward it that never chose otherwise; the profile reports it as never broken and asserts no norm.

#pragma once

#include <nomos/norms/record.hpp>

#include <tyche/probability/proportions.hpp>
#include <tyche/testing/two_sample.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace nomos::norms {

struct Options {
  double confidence = 0.95;
  double regular_at = 0.8;    // the least lower bound of compliance for a regularity
  double enforced_at = 0.9;   // the least refused share of non-complying attempts for enforcement
  double pressed_at = 0.1;    // the least refused share of all attempts for "pressed"
  std::optional<Response> response;
  std::size_t windows = 4;
  std::size_t window_least = 5;  // the fewest attempts a window must hold for the trend to be read
  double step = 0.2;             // the least change between windows that counts in a trend
};

struct CarrierLink {
  std::string carrier;
  Relation relation = Relation::neither;
  double in_force = 0;  // the share of attempts under the constraint at which the carrier was in force
};

// A window of the attempts under a constraint, with its reading in three registers (Huang's three-register formalism, 2026): the
// ontological, when the attempts that would break it are refused (at least the enforced share of them, and some there are); the
// relational, when what is done is regular (the lower Wilson bound of its compliance at the regular level) and what is tried is not
// pressed against it; the manifest, when a carrier stating it, or more, or less, is in force at some attempt of the window.
struct Window {
  std::size_t attempts = 0, done = 0, complied = 0, refused = 0;
  double compliance = std::numeric_limits<double>::quiet_NaN();
  double refused_share = 0;  // of the non-complying among all attempts
  bool ontological = false, relational = false, manifest = false;
  // "O", "R", "M" for the registers that hold, joined in that order; "∅" when none does
  std::string registers() const {
    std::string out;
    if (ontological) out += "O";
    if (relational) out += "R";
    if (manifest) out += "M";
    return out.empty() ? "∅" : out;
  }
};

struct Profile {
  Constraint constraint;
  // counts
  long long applicable = 0, complied = 0, violations = 0, refused = 0, refused_violating = 0;
  // regular
  double compliance = std::numeric_limits<double>::quiet_NaN();
  double low = std::numeric_limits<double>::quiet_NaN(), high = std::numeric_limits<double>::quiet_NaN();
  double base = std::numeric_limits<double>::quiet_NaN();  // the requirement's rate among acts done elsewhere carrying its feature
  long long base_n = 0;
  double lift = std::numeric_limits<double>::quiet_NaN();
  bool regular = false;
  std::optional<bool> specific;  // absent when nothing elsewhere carries the requirement's feature
  // violable, enforced, pressed
  bool violable = false;
  std::optional<double> enforcement;
  bool enforced = false, pressed = false;
  // answered
  long long violations_answered = 0, compliant_answered = 0;
  std::optional<double> difference;  // the answered share after violations less that after compliant acts
  double difference_low = std::numeric_limits<double>::quiet_NaN();
  bool answered = false, response_declared = false;
  // written, invoked
  std::vector<CarrierLink> carriers;
  bool written = false;  // a carrier states it (the same constraint) where it applies
  long long invoked = 0;
  // in time
  std::vector<Window> windows;
  std::string trend = "insufficient";  // steady, rising, falling, swinging, insufficient
  std::vector<std::string> marks;
  bool marked(const std::string& m) const { return std::find(marks.begin(), marks.end(), m) != marks.end(); }
};

namespace detail {

inline std::string trend_of(const std::vector<double>& w, double step) {
  if (w.size() < 2) return "insufficient";
  for (double x : w)
    if (std::isnan(x)) return "insufficient";
  std::vector<double> d;
  for (std::size_t i = 1; i < w.size(); i++) d.push_back(w[i] - w[i - 1]);
  int changes = 0, last = 0;
  bool up = false, down = false;
  for (double x : d) {
    if (std::fabs(x) < step) continue;
    const int s = x > 0 ? 1 : -1;
    (s > 0 ? up : down) = true;
    if (last != 0 && s != last) changes++;
    last = s;
  }
  if (changes >= 2) return "swinging";
  if (w.back() - w.front() >= step && !down) return "rising";
  if (w.front() - w.back() >= step && !up) return "falling";
  if (changes >= 1) return "swinging";
  return "steady";
}

}  // namespace detail

// The profile of one constraint in a record, with the carriers declared for it.
inline Profile profile(const Record& r, const Constraint& c, const std::vector<Carrier>& carriers = {}, const Options& o = {}) {
  Profile p;
  p.constraint = c;
  std::vector<const Event*> attempts, violated, compliant;
  long long base_k = 0;
  for (const auto& e : r.events) {
    if (c.under(e)) {
      if (e.done()) {
        attempts.push_back(&e);
        p.applicable++;
        if (c.complies(e)) p.complied++, compliant.push_back(&e);
        else p.violations++, violated.push_back(&e);
      } else if (e.refused()) {
        attempts.push_back(&e);
        p.refused++;
        if (!c.complies(e)) p.refused_violating++;
      }
    } else if (e.done() && e.features.count(c.required.feature)) {
      p.base_n++;
      if (c.complies(e)) base_k++;
    }
  }
  // regular
  if (p.applicable > 0) {
    p.compliance = static_cast<double>(p.complied) / static_cast<double>(p.applicable);
    std::tie(p.low, p.high) = tyche::probability::wilson_interval(p.complied, p.applicable, o.confidence);
  }
  if (p.base_n > 0) {
    p.base = static_cast<double>(base_k) / static_cast<double>(p.base_n);
    if (p.applicable > 0 && p.base > 0) p.lift = p.compliance / p.base;
  }
  p.regular = p.applicable > 0 && p.low >= o.regular_at;
  if (p.applicable > 0 && p.base_n > 0) {
    const auto d = tyche::testing::share_difference(static_cast<double>(p.complied), static_cast<double>(p.applicable), static_cast<double>(base_k),
                                                    static_cast<double>(p.base_n), o.confidence);
    p.specific = d.low > 0;
  }
  // violable, enforced, pressed
  p.violable = p.violations + p.refused_violating > 0;
  if (p.violable) {
    p.enforcement = static_cast<double>(p.refused_violating) / static_cast<double>(p.violations + p.refused_violating);
    p.enforced = *p.enforcement >= o.enforced_at;
  }
  if (!attempts.empty()) p.pressed = static_cast<double>(p.refused_violating) / static_cast<double>(attempts.size()) >= o.pressed_at;
  // answered
  if (o.response) {
    p.response_declared = true;
    auto answered = [&](const Event* v) {
      // by position in the record, which need not be the event's index (a record cut to a span keeps the indexes of the whole)
      for (std::size_t j = static_cast<std::size_t>(v - r.events.data()) + 1; j < r.events.size() && r.events[j].index <= v->index + o.response->window; j++)
        if (o.response->answers(*v, r.events[j])) return true;
      return false;
    };
    for (const auto* v : violated) p.violations_answered += answered(v);
    for (const auto* v : compliant) p.compliant_answered += answered(v);
    if (!violated.empty() && !compliant.empty()) {
      const auto d = tyche::testing::share_difference(static_cast<double>(p.violations_answered), static_cast<double>(violated.size()),
                                                      static_cast<double>(p.compliant_answered), static_cast<double>(compliant.size()), o.confidence);
      p.difference = d.difference, p.difference_low = d.low;
      p.answered = d.low > 0;
    } else if (!violated.empty() && compliant.empty()) {
      const auto [l, u] = tyche::probability::wilson_interval(p.violations_answered, static_cast<long long>(violated.size()), o.confidence);
      p.difference = static_cast<double>(p.violations_answered) / static_cast<double>(violated.size()), p.difference_low = l;
      p.answered = l > 0;
      (void)u;
    }
  }
  // written, invoked
  std::set<std::string> stating;
  for (const auto& carrier : carriers) {
    for (const auto& reading : carrier.readings) {
      const Relation rel = relation(c, reading);
      if (rel == Relation::neither) continue;
      CarrierLink link{carrier.id, rel, 0};
      if (!attempts.empty()) {
        std::size_t n = 0;
        for (const auto* e : attempts) n += carrier.in_force_at(e->index);
        link.in_force = static_cast<double>(n) / static_cast<double>(attempts.size());
      }
      if (rel == Relation::same && link.in_force > 0) p.written = true, stating.insert(carrier.id);
      p.carriers.push_back(link);
    }
  }
  for (const auto& e : r.events) {
    const auto it = e.features.find("cites");
    if (it == e.features.end()) continue;
    bool cites = it->second.count(c.id) > 0;
    for (const auto& id : stating) cites = cites || it->second.count(id) > 0;
    p.invoked += cites;
  }
  // in time
  if (o.windows >= 2 && attempts.size() >= o.windows * o.window_least) {
    const std::size_t n = attempts.size();
    std::vector<double> comp;
    for (std::size_t w = 0; w < o.windows; w++) {
      Window win;
      for (std::size_t i = w * n / o.windows; i < (w + 1) * n / o.windows; i++) {
        const Event* e = attempts[i];
        win.attempts++;
        if (e->done()) win.done++, win.complied += c.complies(*e);
        else if (!c.complies(*e)) win.refused++;
      }
      if (win.done > 0) win.compliance = static_cast<double>(win.complied) / static_cast<double>(win.done);
      win.refused_share = static_cast<double>(win.refused) / static_cast<double>(win.attempts);
      // the window's registers
      const std::size_t breaking = (win.done - win.complied) + win.refused;
      win.ontological = breaking > 0 && static_cast<double>(win.refused) >= o.enforced_at * static_cast<double>(breaking);
      if (win.done > 0) {
        const auto [low, high] = tyche::probability::wilson_interval(static_cast<long long>(win.complied), static_cast<long long>(win.done), o.confidence);
        win.relational = low >= o.regular_at && win.refused_share < o.pressed_at;
        (void)high;
      }
      for (const auto& carrier : carriers) {
        bool linked = false;
        for (const auto& reading : carrier.readings) linked = linked || relation(c, reading) != Relation::neither;
        if (!linked) continue;
        for (std::size_t i = w * n / o.windows; i < (w + 1) * n / o.windows && !win.manifest; i++) win.manifest = carrier.in_force_at(attempts[i]->index);
        if (win.manifest) break;
      }
      comp.push_back(win.compliance);
      p.windows.push_back(win);
    }
    p.trend = detail::trend_of(comp, o.step);
  }
  // marks
  const bool narrower_in_force = std::any_of(p.carriers.begin(), p.carriers.end(), [](const CarrierLink& l) { return l.relation == Relation::narrower && l.in_force > 0; });
  if (p.applicable == 0 && p.refused == 0) p.marks.push_back("unexercised");
  if (p.regular && !p.violable) p.marks.push_back("never broken");
  if (p.regular && p.specific && !*p.specific) p.marks.push_back("as common elsewhere");
  if (p.enforced) p.marks.push_back("enforced");
  if (p.enforced && p.pressed) p.marks.push_back("pressed against conduct");
  if (p.regular && p.violable && p.answered && !p.written) p.marks.push_back("tacit norm");
  if (p.regular && p.violable && !p.answered && !p.written && !narrower_in_force) p.marks.push_back("custom");
  if (p.regular && !p.written && narrower_in_force) p.marks.push_back("inside a rule");
  if (p.written && p.regular) p.marks.push_back("written and followed");
  // A dead letter was never followed: where the windows are read, in none of them (one followed once and left is a zombie; one followed
  // by turns is contested).
  bool some_window_regular = false;
  for (const auto& w : p.windows) some_window_regular = some_window_regular || (w.done > 0 && w.compliance >= o.regular_at);
  if (p.written && p.applicable > 0 && !p.regular && !p.enforced && !some_window_regular) p.marks.push_back("dead letter");
  if (p.windows.size() >= 2) {
    const auto& first = p.windows.front();
    const auto& last = p.windows.back();
    const double least = static_cast<double>(o.pressed_at);
    if (first.refused_share >= least && last.refused_share < least && last.done > 0 && last.compliance >= o.regular_at) p.marks.push_back("captured");
    bool early_regular = false;
    for (std::size_t i = 0; i + 1 < p.windows.size(); i++) early_regular = early_regular || (p.windows[i].done > 0 && p.windows[i].compliance >= o.regular_at);
    if (p.written && early_regular && !(last.done > 0 && last.compliance >= o.regular_at)) p.marks.push_back("zombie");
  }
  if (p.trend == "swinging") p.marks.push_back("contested");
  return p;
}

inline std::vector<Profile> profiles(const Record& r, const std::vector<Constraint>& cs, const std::vector<Carrier>& carriers = {}, const Options& o = {}) {
  std::vector<Profile> out;
  for (const auto& c : cs) out.push_back(profile(r, c, carriers, o));
  return out;
}

}  // namespace nomos::norms
