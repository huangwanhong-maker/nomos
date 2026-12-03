// Records of conduct and the constraints read in them (decision 0021).
//
// A norm, in the sense this module computes with, is a constraint on the conduct of agents that their conduct could break and does
// not, for the most part, break: a regularity that holds where it applies, which is violable, and whose violations are answered
// (Lewis 1969, Convention; Ullmann-Margalit 1977, The Emergence of Norms; Bicchieri 2006, The Grammar of Society). Some such
// constraints are also written in a carrier that can be cited (a charter, a ruling, a sentence), and some are enforced by an operator
// that refuses the conduct that would break them (Hart 1961, The Concept of Law). Each is a separate fact about a record, and none
// follows from the others: a written rule may be followed by no one, and a followed rule may be written nowhere (Ostrom 2005,
// Understanding Institutional Diversity, on rules-in-form and rules-in-use).
//
// The record. An event is an act done, an attempt refused, or something observed. It has an actor, a time, the parties it is
// directed at, and features: a map from a name to a set of values (a kind of act, a group, an object, the positions the actor holds
// when it acts). A feature with several values is a set: an actor holding two positions has both.
//
// A constraint is a situation and a requirement. The situation is a conjunction of literals, each saying that a feature has a value;
// the requirement says that one named feature has one of a set of values (or, negated, none of them). An event falls under the
// constraint when its features satisfy the situation; it complies when they satisfy the requirement as well. A permission in a
// closed charter ("a steward may withdraw", and no one else) is the constraint {kind = withdraw} -> {position ∈ {steward}}; a
// prohibition ("a notary must never vote") is {kind = vote} -> {position ∉ {notary}}.
//
// A carrier is a written thing that can be cited, with the constraints it is read to state (its readings, several where its words
// admit several) and the stretch of the record in which it was in force. A response is the conduct that answers a violation: an
// event matching a declared pattern, directed at the violator by someone else, within a declared number of events.
//
// The relation between two constraints is decided from their forms alone: the same; narrower (every event under the first is under
// the second, and whatever complies with the first complies with the second); broader (the converse); or neither. A custom narrower
// than a written rule is followed inside what the rule allows, and is not stated by it.

#pragma once

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace nomos::norms {

using Features = std::map<std::string, std::set<std::string>>;

struct Event {
  std::size_t index = 0;            // its place in the record, from 0
  std::string actor;
  long long time = 0;
  std::string outcome = "done";     // done, refused or observed
  std::vector<std::string> targets;  // the parties it is directed at
  Features features;
  bool done() const { return outcome == "done"; }
  bool refused() const { return outcome == "refused"; }
  bool has(const std::string& feature, const std::string& value) const {
    const auto it = features.find(feature);
    return it != features.end() && it->second.count(value) > 0;
  }
  // The single value of a feature, or empty where it has none (or several: then the first in order).
  std::string value(const std::string& feature) const {
    const auto it = features.find(feature);
    return it == features.end() || it->second.empty() ? std::string() : *it->second.begin();
  }
};

struct Record {
  std::vector<Event> events;
  // Appends an event, numbering it.
  Event& add(Event e) {
    e.index = events.size();
    events.push_back(std::move(e));
    return events.back();
  }
};

struct Literal {
  std::string feature, value;
  bool operator==(const Literal&) const = default;
  auto operator<=>(const Literal&) const = default;
};

// A conjunction of literals, kept sorted so that two patterns of the same literals are equal.
struct Pattern {
  std::vector<Literal> all;
  Pattern() = default;
  Pattern(std::initializer_list<Literal> ls) : all(ls) { normalise(); }
  explicit Pattern(std::vector<Literal> ls) : all(std::move(ls)) { normalise(); }
  void normalise() {
    std::sort(all.begin(), all.end());
    all.erase(std::unique(all.begin(), all.end()), all.end());
  }
  bool holds(const Event& e) const {
    for (const auto& l : all)
      if (!e.has(l.feature, l.value)) return false;
    return true;
  }
  // Whether every literal of `other` is among these: this pattern is at least as specific.
  bool includes(const Pattern& other) const { return std::includes(all.begin(), all.end(), other.all.begin(), other.all.end()); }
  bool operator==(const Pattern&) const = default;
  std::string text() const {
    std::string t;
    for (const auto& l : all) t += (t.empty() ? "" : " and ") + l.feature + " = " + l.value;
    return t.empty() ? "anything" : t;
  }
};

struct Requirement {
  std::string feature;
  std::set<std::string> values;
  bool negated = false;  // none of the values, rather than one of them
  bool holds(const Event& e) const {
    const auto it = e.features.find(feature);
    bool any = false;
    if (it != e.features.end())
      for (const auto& v : values)
        if (it->second.count(v)) {
          any = true;
          break;
        }
    return negated ? !any : any;
  }
  bool operator==(const Requirement&) const = default;
  // Whether whatever satisfies this requirement satisfies `other` (on the same feature).
  bool implies(const Requirement& other) const {
    if (feature != other.feature) return false;
    if (!negated && !other.negated) return std::includes(other.values.begin(), other.values.end(), values.begin(), values.end());
    if (negated && other.negated) return std::includes(values.begin(), values.end(), other.values.begin(), other.values.end());
    // "One of V" does not imply "none of W" even when V and W are disjoint, since a feature may hold several values at once (an actor
    // holding two positions); and "none of V" never implies "one of W", the feature being open.
    return false;
  }
  std::string text() const {
    std::string t;
    for (const auto& v : values) t += (t.empty() ? "" : ", ") + v;
    if (values.size() == 1) return feature + (negated ? " is not " : " = ") + t;
    return feature + (negated ? " in none of {" : " in {") + t + "}";
  }
};

struct Constraint {
  std::string id;
  Pattern situation;
  Requirement required;
  bool under(const Event& e) const { return situation.holds(e); }
  bool complies(const Event& e) const { return required.holds(e); }
  std::string text() const { return "where " + situation.text() + ", " + required.text(); }
  bool same_form(const Constraint& o) const { return situation == o.situation && required == o.required; }
};

enum class Relation { same, narrower, broader, neither };

inline const char* word(Relation r) {
  switch (r) {
    case Relation::same: return "same";
    case Relation::narrower: return "narrower";
    case Relation::broader: return "broader";
    default: return "neither";
  }
}

// How `a` stands to `b`, from their forms: narrower when every event under `a` is under `b` (a's situation includes b's literals)
// and compliance with `a` implies compliance with `b`.
inline Relation relation(const Constraint& a, const Constraint& b) {
  if (a.same_form(b)) return Relation::same;
  if (a.situation.includes(b.situation) && a.required.implies(b.required)) return Relation::narrower;
  if (b.situation.includes(a.situation) && b.required.implies(a.required)) return Relation::broader;
  return Relation::neither;
}

// A written thing that can be cited, the constraints it is read to state, and where in the record it was in force: from the event
// `from` up to, and not including, `until` (indexes of the record; until = -1 for still in force).
struct Carrier {
  std::string id, text;
  std::vector<Constraint> readings;
  long long from = 0, until = -1;
  bool in_force_at(std::size_t index) const {
    const long long i = static_cast<long long>(index);
    return i >= from && (until < 0 || i < until);
  }
};

// The conduct that answers a violation: an event matching `pattern`, made by someone other than the violator, directed at the
// violator when `targeted`, within `window` events after it.
struct Response {
  Pattern pattern;
  bool targeted = true;
  std::size_t window = 20;
  bool answers(const Event& violation, const Event& later) const {
    if (later.index <= violation.index || later.index > violation.index + window) return false;
    if (later.actor == violation.actor || !pattern.holds(later)) return false;
    if (!targeted) return true;
    return std::find(later.targets.begin(), later.targets.end(), violation.actor) != later.targets.end();
  }
};

}  // namespace nomos::norms
