# norms

Status: **draft** (2026-12-04). Module `nomos::norms` ([decision 0021](../development/decisions/0021-norms-as-constraints.md)).

## 1. Concepts

A norm is a constraint on what agents do: in a situation, what is done should meet a requirement. Agents can break it, and their own conduct keeps it in place. This module holds no theory of where such constraints come from. It holds what a record of conduct can show of them, and one model in which they form.

- **A constraint** is a situation and a requirement over the features of acts. For example: where the kind is withdrawal, the actor's position is steward. Constraints are compared by implication (the same, narrower, broader, unrelated). A feature may hold several values, so one value is never taken to imply the absence of another.
- **A carrier** is a symbolised statement of a constraint, such as a charter's article, a posted rule or a text with its readings. It is in force over a span of the record. A charter is one kind of carrier, not the norm. A norm may have no carrier at all (a tacit norm or a custom). A carrier may state a constraint nobody keeps (a dead letter), or one that conduct has left (a zombie). Rules-in-form and rules-in-use are kept apart, as Ostrom asks.
- **The profile** of a constraint gathers the facts the record shows about it, each varying apart from the others:
  - whether it is **regular** (compliance with Wilson's interval);
  - whether it is **specific** (more common where it applies than elsewhere);
  - whether it is **violable** (some act broke it);
  - whether it is **enforced** (attempts to break it were refused) and **pressed** (refusals are frequent);
  - whether breaches were **answered** more often than compliant acts (Bicchieri's sanctions);
  - whether it is **written** (a carrier in force states it, or more, or less) and **invoked** (acts cite the carrier);
  - how compliance and refusal move across windows of time, and each window's reading in three registers: ontological (refused), relational (kept by what is done, not pressed against by what is tried) and manifest (stated by a carrier in force). A constraint's course is then a word over the subsets of {O, R, M}.

  Marks name the combinations the literature names: tacit norm, custom, never broken, as common elsewhere, written and followed, dead letter, unexercised, enforced, pressed against conduct, captured, zombie, contested, inside a rule.
- **Two propositions** bound what a record shows. (P1) Under perfect enforcement every act done complies, whatever the agents would have done; only the refused attempts carry their dispositions. (P2) A constraint never broken cannot be told from a preference that never chose otherwise. Such a constraint is reported as never broken, and no norm is asserted.
- **Discovery** finds constraints that no carrier states:
  - candidates are conjunctions of at most two literals in the situation and one value in the requirement;
  - they are found on the first part of the record and confirmed on the rest by an intersection–union test: an exact binomial test of compliance above the level, and a one-sided test of lift;
  - Holm's adjustment is made over every candidate found;
  - a candidate accounted for by a more general one is dropped.
- **Formation** is a model in which norms arise among agents who start with none. Its three registers follow Huang's three-register formalism (2026, manuscript):
  - **the ground:** the situations, each a symmetric game that may change at declared periods;
  - **the relational register:** the memory of acts done, each marked if it was sanctioned;
  - **the manifest register:** carriers, imposed or written by scribes and adopted by vote.

  Agents read a sample of the memory (Young's adaptive play). They are of declared kinds:
  - how much they read, and how often they err;
  - how far they predict others from the carrier rather than from conduct;
  - what complying is worth to them for itself;
  - how readily they sanction.

  Scribes are interpreting subjects: an attuned scribe writes what is done, an anchored one keeps what is written. Enforcement may be switched on and off, and the ground may change. Every run is recorded as a record that the profile reads.
- **The exact chain.** With one situation and one kind, the memory is a Markov chain on n^m sequences, and its stationary law is computed exactly. As errors vanish, the law concentrates on the stochastically stable conventions. A convention's resistance, the fewest mistakes that leave it, is computed with or without a carrier.

## 2. Content

- `record.hpp`: `Features`, `Event` (actor, time, outcome done, refused or observed, targets, features), `Record`; `Literal`, `Pattern`, `Requirement`, `Constraint`, `Relation`, `relation`, `word`; `Carrier` (text, readings, span in force); `Response` (what counts as answering a breach).
- `levels.hpp`: `Options`, `CarrierLink`, `Window`, `Profile`, `profile`, `profiles`.
- `discovery.hpp`: `Search`, `Found`, `discover`.
- `formation.hpp` (namespace `formation`): `Game`, `Kind`, `Scribe`, `Change`, `Switch`, `Setting`, `Inscription`, `Trace`, `Run`, `run`, `carriers` (a run's carriers for the profile), `convention`, `agent_name`; `Chain`, `chain`, `stationary`, `resistance`.

*Caveat.*
- A profile reads only what the record holds. A record that keeps no refused attempts cannot show enforcement; one that keeps no answers cannot show sanctions. Such a profile is silent, not negative.
- Discovery searches conjunctions of at most two literals. A norm whose situation needs three is found only as its broader parts, if at all.
- The exact chain is for small memories (at most 4,096 states).

## 3. Checks

44: 22 in `tests/check_norms.cpp` and 22 in `tests/check_formation.cpp`.

- **Constraints.** Implication between constraints, and features holding several values.
- **Profiles.**
  - An enforced rule has its counts, lift 4, specificity and marks (enforced, pressed, written and followed). A regularity as common elsewhere is marked so.
  - A tacit norm, a custom and the never broken are told apart by whether breaches are answered and whether there are any.
  - A dead letter, the unexercised, a zombie falling, the captured, the contested, and a custom inside a rule.
- **P1.** Two populations, one ten and one fifty per cent inclined to break a rule, comply in everything they do under a perfect enforcer. Only their refused shares tell them apart.
- **Discovery.**
  - On 200 records in which no situation changes a requirement's rate, at most 10 confirm any constraint (6 did).
  - A planted constraint is confirmed in at least 45 of 50 records (all 50), and its narrower variants are dropped.
  - A regularity of the first half alone is not confirmed by the second.
- **The exact chain.**
  - In the stag hunt read three at a time, the resistances are one and three. The law concentrates on hare, the risk-dominant convention. log(π(stag)/π(hare)) falls as 2 log ε.
  - A game symmetric in its actions gives its conventions equal mass.
  - A carrier of stag valued at 2 reverses the resistances and the law.
- **The simulator against the chain.** Over 400,000 periods every memory's frequency lies within 0.01 of its stationary mass.
- **Formation.**
  - Without a scribe no carrier arises. A carrier no agent is coupled to changes no act.
  - Enforcement against conduct is captured, and becomes a zombie when switched off. It stays followed when agents value the carrier. In registers, the capture runs from OM to ORM and the zombie ends at M.
  - A carrier imposed and unenforced is a dead letter.
  - An attuned scribe writes the convention the agents settled on, and it is adopted and followed.
  - When the ground changes, an anchored scribe keeps a zombie and an attuned one writes the new conduct.
  - Vengeful agents make a convention a tacit norm; without them it is a custom.

## 4. Dependencies

tyche's `probability` (Wilson's interval, the binomial law) and `testing` (shares compared, Holm); physis's `statistical_mechanics` (the stationary law by GTH); calx's `linalg` and `random` (keyed streams).

## 5. References

- **Norms as rules-in-use and in equilibrium.** Ostrom, *Understanding Institutional Diversity* (2005); Crawford and Ostrom (1995); Hindriks and Guala (2015), *Institutions, rules, and equilibria*, J. Inst. Econ. 11.
- **Norms as expectations.** Bicchieri, *The Grammar of Society* (2006); Lewis, *Convention* (1969); Hart, *The Concept of Law* (1961), on the internal point of view.
- **Formation.** Young (1993), *The evolution of conventions*, Econometrica 61, 57–84; Kandori, Mailath and Rob (1993), Econometrica 61, 29–56; Young, *Individual Strategy and Social Structure* (1998).
- **Registers.** Huang (2026), *A three-register operator formalism for initial manifesture norm formation*, manuscript.
- **Tests.** Berger (1982), Technometrics 24, 295–300 (intersection–union); Holm (1979); Newcombe (1998), on differences of proportions; Agrawal, Imieliński and Swami (1993), on lift.

## 6. Open Questions

- Sanctions are read from a declared response. Sanctions by withdrawal (no longer dealing with a violator) need a model of counterfactual dealings.
- Scribes write one action per situation. Carriers that state exceptions, or readings that disagree, need texts with open terms (apodeixis's derivability under interpretation).
- The chain is solved for one kind. The stochastic stability of a mixture of kinds, and with sanctions, is computed only by simulation.
