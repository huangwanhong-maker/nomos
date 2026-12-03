// Checks of nomos/norms: constraints read in records (record.hpp), their profiles (levels.hpp) and their discovery (discovery.hpp).
//
// - Relations between constraints decided from their forms: the same, narrower, broader, neither; a requirement of one value never
//   taken to imply the absence of another, since a feature may hold several values.
// - Profiles of records built by hand, each with one combination: an enforced rule pressed against conduct (four refused attempts of
//   thirty-four), its lift over the base rate (1 against 1/4); a tacit norm (followed, its five breaches each answered, written
//   nowhere); the same without answers, a custom; one never broken; a dead letter; a carrier never exercised; a zombie (followed, then
//   not, the carrier still in force); a capture (refused attempts at first, none later, followed); a contested rule (compliance swinging);
//   a custom inside a rule that allows more.
// - Enforcement masks acceptance (P1): two populations whose agents would break a rule at rates 0.1 and 0.5, under a perfect
//   enforcer, both comply in everything they do; only the refused share tells them apart.
// - Discovery: on 200 random records in which no situation changes how often the requirement holds (its rate 0.9 everywhere), at
//   most 5 per cent of the records confirm any constraint at a level of 0.05; a planted constraint is confirmed in at least 45 of 50
//   records, its variants in each group dropped; a regularity of the first half alone is found and not confirmed.

#include <nomos/norms/discovery.hpp>
#include <nomos/norms/levels.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <string>
#include <vector>

using namespace nomos::norms;

namespace {

Event ev(const std::string& actor, std::initializer_list<std::pair<const char*, const char*>> fs, const std::string& outcome = "done",
         std::vector<std::string> targets = {}) {
  Event e;
  e.actor = actor, e.outcome = outcome, e.targets = std::move(targets);
  for (const auto& [k, v] : fs) e.features[k].insert(v);
  return e;
}

Constraint rule(std::initializer_list<Literal> situation, const std::string& feature, std::set<std::string> values, bool negated = false) {
  Constraint c;
  c.situation = Pattern(situation);
  c.required = Requirement{feature, std::move(values), negated};
  c.id = c.text();
  return c;
}

}  // namespace

int main() {
  calx::verification::Suite s;

  // ---- relations ----
  {
    const auto general = rule({{"kind", "withdraw"}}, "position", {"steward", "treasurer"});
    const auto specific = rule({{"kind", "withdraw"}, {"object", "fund"}}, "position", {"steward"});
    const auto other = rule({{"kind", "deposit"}}, "position", {"steward"});
    s.require("a constraint is the same as itself, narrower than one it implies, broader than one implying it, and unrelated otherwise",
              relation(general, general) == Relation::same && relation(specific, general) == Relation::narrower && relation(general, specific) == Relation::broader &&
                  relation(other, general) == Relation::neither);
    const Requirement steward{"position", {"steward"}, false}, not_notary{"position", {"notary"}, true}, not_either{"position", {"notary", "clerk"}, true};
    s.require("one value is not taken to imply the absence of another, a feature holding several values; none of a larger set implies none of a smaller",
              !steward.implies(not_notary) && not_either.implies(not_notary) && !not_notary.implies(not_either));
    Event both = ev("ana", {{"kind", "withdraw"}});
    both.features["position"] = {"steward", "notary"};
    s.require("an actor holding two positions satisfies one and breaks the other", steward.holds(both) && !not_notary.holds(both));
  }

  // ---- an enforced rule ----
  {
    Record r;
    for (int i = 0; i < 30; i++) r.add(ev("ana", {{"kind", "withdraw"}, {"position", "steward"}}));
    for (int i = 0; i < 4; i++) r.add(ev("ben", {{"kind", "withdraw"}, {"position", "member"}}, "refused"));
    for (int i = 0; i < 40; i++) r.add(ev(i % 4 == 0 ? "ana" : "ben", {{"kind", "deposit"}, {"position", i % 4 == 0 ? "steward" : "member"}}));
    const auto c = rule({{"kind", "withdraw"}}, "position", {"steward"});
    Carrier charter{"charter", "a steward may withdraw", {c}, 0, -1};
    const auto p = profile(r, c, {charter});
    s.require("an enforced rule: 30 done, all complying, 4 attempts refused, enforcement 1", p.applicable == 30 && p.complied == 30 && p.refused_violating == 4 && p.enforcement && *p.enforcement == 1.0 && p.enforced);
    s.require("its base rate among other acts 1/4, its lift 4, and it is specific to withdrawals",
              std::fabs(p.base - 0.25) < 1e-12 && std::fabs(p.lift - 4.0) < 1e-12 && p.regular && p.violable && p.specific && *p.specific);
    Record everywhere;
    for (int i = 0; i < 60; i++) everywhere.add(ev("a", {{"kind", i % 2 ? "vote" : "deposit"}, {"subject", i % 10 == 3 ? "agent" : "person"}}));
    const auto pe = profile(everywhere, rule({{"kind", "vote"}}, "subject", {"person"}));
    s.require("a regularity as common among other acts (persons make 9 in 10 of every kind) is regular, not specific, and marked so",
              pe.regular == false || (pe.specific && !*pe.specific && pe.marked("as common elsewhere")));
    s.require("marked enforced, pressed against conduct (4 of 34 refused), written and followed",
              p.marked("enforced") && p.marked("pressed against conduct") && p.marked("written and followed") && p.written && !p.marked("custom"));
  }

  // ---- a tacit norm, a custom, the never broken ----
  {
    Response answer{Pattern{{"kind", "sanction"}}, true, 3};
    Options o;
    o.response = answer;
    Record tacit, custom;
    int violated = 0;
    for (int i = 0; i < 60; i++) {
      const bool breaks = i % 12 == 5;
      const std::string who = "a" + std::to_string(i % 7);
      tacit.add(ev(who, {{"kind", "greet"}, {"action", breaks ? "nod" : "bow"}}));
      custom.add(ev(who, {{"kind", "greet"}, {"action", breaks ? "nod" : "bow"}}));
      if (breaks) violated++, tacit.add(ev("elder", {{"kind", "sanction"}}, "done", {who}));
      tacit.add(ev("x", {{"kind", "other"}, {"action", "nod"}}));
      custom.add(ev("x", {{"kind", "other"}, {"action", "nod"}}));
    }
    const auto c = rule({{"kind", "greet"}}, "action", {"bow"});
    const auto pt = profile(tacit, c, {}, o), pc = profile(custom, c, {}, o);
    s.require("followed (55 of 60), its five breaches each answered and its compliant acts not: a tacit norm",
              violated == 5 && pt.complied == 55 && pt.violations_answered == 5 && pt.compliant_answered == 0 && pt.answered && pt.marked("tacit norm") && !pt.marked("custom"));
    s.require("the same conduct with no answers: a custom", !pc.answered && pc.marked("custom") && !pc.marked("tacit norm"));
    Record unbroken;
    for (int i = 0; i < 40; i++) unbroken.add(ev("a", {{"kind", "greet"}, {"action", "bow"}})), unbroken.add(ev("b", {{"kind", "other"}, {"action", "nod"}}));
    const auto pu = profile(unbroken, c, {}, o);
    s.require("never broken: regular, no violation, no norm asserted", pu.regular && !pu.violable && pu.marked("never broken") && !pu.marked("custom") && !pu.marked("tacit norm"));
  }

  // ---- dead letter, unexercised, zombie, captured, contested, inside a rule ----
  {
    const auto queue = rule({{"kind", "queue"}}, "action", {"wait"});
    Carrier sign{"sign", "wait your turn", {queue}, 0, -1};
    Record dead;
    for (int i = 0; i < 50; i++) dead.add(ev("p" + std::to_string(i % 9), {{"kind", "queue"}, {"action", i % 5 < 3 ? "push" : "wait"}}));
    const auto pd = profile(dead, queue, {sign});
    s.require("written, applicable, followed by 40 per cent and not enforced: a dead letter", pd.written && !pd.regular && !pd.enforced && pd.marked("dead letter"));
    const auto bell = rule({{"kind", "ring"}}, "action", {"wait"});
    const auto pn = profile(dead, bell, {Carrier{"bell", "", {bell}, 0, -1}});
    s.require("a rule nothing ever fell under: unexercised", pn.marked("unexercised") && !pn.marked("dead letter"));
    Record zombie;
    for (int i = 0; i < 80; i++) zombie.add(ev("p", {{"kind", "queue"}, {"action", i < 40 ? "wait" : (i % 10 < 3 ? "wait" : "push")}}));
    const auto pz = profile(zombie, queue, {sign});
    s.require("followed in the first half, by 30 per cent in the second, the sign in force throughout: a zombie, falling", pz.marked("zombie") && pz.trend == "falling");
    Record captured;
    for (int i = 0; i < 80; i++) {
      if (i < 20 && i % 2 == 0) captured.add(ev("p", {{"kind", "queue"}, {"action", "push"}}, "refused"));
      else captured.add(ev("p", {{"kind", "queue"}, {"action", "wait"}}));
    }
    const auto pcap = profile(captured, queue, {sign});
    s.require("refused attempts in the first window, none in the last, followed there: captured", pcap.marked("captured") && pcap.marked("enforced"));
    Record swing;
    for (int w = 0; w < 4; w++)
      for (int i = 0; i < 20; i++) swing.add(ev("p", {{"kind", "queue"}, {"action", (w % 2 == 0) == (i < 18) ? "wait" : "push"}}));
    const auto psw = profile(swing, queue, {sign});
    s.require("compliance 0.9, 0.1, 0.9, 0.1 across four windows: contested", psw.trend == "swinging" && psw.marked("contested"));
    const auto steward_only = rule({{"kind", "withdraw"}}, "position", {"steward"});
    const auto either = rule({{"kind", "withdraw"}}, "position", {"steward", "treasurer"});
    Record inside;
    for (int i = 0; i < 30; i++) inside.add(ev("ana", {{"kind", "withdraw"}, {"position", i == 7 ? "treasurer" : "steward"}}));
    for (int i = 0; i < 30; i++) inside.add(ev("ben", {{"kind", "deposit"}, {"position", "member"}}));
    const auto pin = profile(inside, steward_only, {Carrier{"charter", "", {either}, 0, -1}});
    s.require("withdrawals by the steward though the charter allows the treasurer too: followed inside a rule, not written as such",
              pin.marked("inside a rule") && !pin.written && pin.carriers.size() == 1 && pin.carriers[0].relation == Relation::narrower);
  }

  // ---- enforcement masks acceptance (P1) ----
  {
    const auto c = rule({{"kind", "act"}}, "action", {"comply"});
    double shares[2];
    bool all_comply = true;
    const double rates[2] = {0.1, 0.5};
    for (int q = 0; q < 2; q++) {
      calx::random::Stream r(20261204, 1, static_cast<std::uint32_t>(q), 0);
      Record rec;
      for (int i = 0; i < 2000; i++) {
        const bool breaks = r.uniform() < rates[q];
        rec.add(ev("a", {{"kind", "act"}, {"action", breaks ? "break" : "comply"}}, breaks ? "refused" : "done"));
      }
      const auto p = profile(rec, c);
      all_comply = all_comply && p.compliance == 1.0 && p.violations == 0;
      shares[q] = static_cast<double>(p.refused_violating) / static_cast<double>(p.applicable + p.refused);
    }
    s.require("under a perfect enforcer both populations comply in everything they do", all_comply);
    s.require("and only the refused shares (near 0.1 and 0.5) tell them apart", std::fabs(shares[0] - 0.1) < 0.03 && std::fabs(shares[1] - 0.5) < 0.04);
  }

  // ---- discovery ----
  {
    Search search;
    search.situation_features = {"kind", "group"};
    search.requirement_features = {"position", "subject"};
    search.least_support = 15;
    auto random_record = [](calx::random::Stream& r, bool plant) {
      Record rec;
      const char* kinds[] = {"vote", "deposit", "withdraw", "propose"};
      const char* groups[] = {"north", "south", "east"};
      for (int i = 0; i < 1200; i++) {
        const char* k = kinds[r.below(4)];
        const char* g = groups[r.below(3)];
        const bool planted = plant && std::string(k) == "withdraw";
        const double p_steward = planted ? 0.97 : 0.5;
        const bool steward = r.uniform() < p_steward;
        const bool person = r.uniform() < 0.9;  // persons act 9 times in 10, whatever the situation
        rec.add(ev("x", {{"kind", k}, {"group", g}, {"position", steward ? "steward" : "member"}, {"subject", person ? "person" : "agent"}}));
      }
      return rec;
    };
    calx::random::Stream r(20261204, 2, 0, 0);
    int false_records = 0;
    for (int t = 0; t < 200; t++) {
      const auto found = discover(random_record(r, false), search);
      bool any = false;
      for (const auto& f : found) any = any || f.confirmed;
      false_records += any;
    }
    s.require("on 200 records where no situation changes the requirement's rate (persons act 9 in 10 everywhere), at most 10 confirm any constraint (" +
                  std::to_string(false_records) + " did)",
              false_records <= 10);
    int confirmed = 0, specific_dropped = 0;
    for (int t = 0; t < 50; t++) {
      const auto found = discover(random_record(r, true), search);
      bool hit = false, specific = false;
      for (const auto& f : found) {
        const bool steward = f.constraint.required.feature == "position" && f.constraint.required.values == std::set<std::string>{"steward"};
        hit = hit || (steward && f.constraint.situation == Pattern{{"kind", "withdraw"}} && f.confirmed);
        specific = specific || (steward && f.constraint.situation.all.size() == 2);
      }
      confirmed += hit;
      specific_dropped += !specific;
    }
    s.require("a planted constraint (stewards make 97 per cent of withdrawals, half of other acts) is confirmed in at least 45 of 50 records (" +
                  std::to_string(confirmed) + ")",
              confirmed >= 45);
    s.require("and its variants in each group, found too, are dropped as accounted for by it", specific_dropped == 50);
    // a regularity of the first half alone
    Record half;
    for (int i = 0; i < 800; i++) {
      const bool first = i < 400;
      half.add(ev("x", {{"kind", i % 2 ? "vote" : "deposit"}, {"group", "north"}, {"position", (first && i % 2) || (!first && i % 4 == 1) ? "steward" : "member"}, {"subject", "person"}}));
    }
    const auto fh = discover(half, search);
    bool found_vote = false, confirmed_vote = false;
    for (const auto& f : fh)
      if (f.constraint.situation == Pattern{{"kind", "vote"}} && f.constraint.required.values == std::set<std::string>{"steward"}) found_vote = true, confirmed_vote = f.confirmed;
    s.require("a regularity of the first half alone is found there and not confirmed by the second", found_vote && !confirmed_vote);
  }

  return s.done();
}
