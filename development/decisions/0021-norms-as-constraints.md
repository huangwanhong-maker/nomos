# 0021. Norms as Constraints Read from a Record

- **Status:** Proposed (2026-12-04), awaiting the author's review.
- **Date:** 2026-12-04
- **Decided by:** the infrastructure's communities domain. Its author found that a charter is one model of a norm, not the norm: "norm just some constraints for agents' dynamics. But some stable recognized constraints, we symbolized and define it in natural language space, we may call it 'law', 'charter', etc." The author asked that the framework be made theoretically grounded and more general, without losing its specific realisations.

## 1. Context

The communities domain and the foundation beneath it (thesmos) represent a community's order by its charter. They decide each act by the charter's rules, so an act the charter forbids is refused, and nothing else counts as a norm. Three things are lost:

- the norms no one wrote down: a custom, a tacit norm kept by sanctions, a practice inside what a rule allows;
- the difference between what is written and what is done: a dead letter, a rule that conduct has left, a rule that was once refused against and is now followed;
- any way to ask how norms form among agents that start with none, which the author's three-register formalism (Huang 2026, manuscript) studies.

The social sciences hold a general account to draw on:

- Ostrom's rules-in-use against rules-in-form;
- Hindriks and Guala's rules as equilibria with their symbolic description;
- Bicchieri's empirical and normative expectations, and sanctions;
- Lewis's conventions;
- Young's adaptive play and stochastic stability.

None of it names a particular society, so it belongs in nomos.

## 2. Decision

A module `norms` (`nomos::norms`), in four headers.

- **`record.hpp`.** A record of events: acts done, attempts refused, observations. Each event has an actor, a time, targets and features that may hold several values. A constraint is a situation (a conjunction of literals) and a requirement (a feature's values, or their absence). Two constraints are related by implication. A carrier is a symbolised statement of a constraint in force over a span: a charter's article is one carrier among others.
- **`levels.hpp`.** The profile of a constraint in a record: regular, specific, violable, enforced, pressed, answered, written, invoked, and its course over windows. Each fact has its interval where it is a share. Each window is also read in three registers (ontological, relational, manifest), so that a constraint's course is a word over their subsets. Marks name the combinations the literature names, from the profile's facts alone. Two propositions bound what a record shows: enforcement masks acceptance (P1), and a constraint never broken cannot be told from a preference (P2).
- **`discovery.hpp`.** Constraints found in a record, not declared to it:
  - found on a first part of the record;
  - confirmed on the rest by an intersection–union test of compliance above a level and of lift;
  - adjusted by Holm over every candidate found;
  - a candidate accounted for by a more general one is dropped.
- **`formation.hpp`.** A model of formation in three registers: a ground of games, a relational memory of acts and sanctions, and a manifest register of carriers. Its agents are of heterogeneous kinds: how much they read, their error, their belief in carriers, the worth of compliance to them, their vengefulness. Scribes interpret conduct and propose carriers; proposals are adopted by vote. Enforcement may be switched on and off, and the ground may change. Draws come from keyed calx streams, so a carrier no draw reads changes nothing. With one situation and one kind, the chain on memories is solved exactly, and resistances give stochastic stability.

What the profile marks is a reading of the record under declared thresholds, not a verdict on what agents believe. Where the record cannot show something (no refusals kept, no answers declared), the profile is silent.

## 3. Alternatives Considered

- **Norms as deontic formulas (apodeixis).** These give the logic of what a carrier says, not whether conduct keeps it. Carriers whose terms are open will be read through apodeixis's derivability under interpretation, as a later step.
- **Norms as a module of thesmos.** thesmos holds institutions as data and their fold; a norm read from conduct names no institution. The communities domain composes the two.
- **A single index of how normative a constraint is.** The facts vary apart from one another (a custom is regular and unanswered; a dead letter is written and unfollowed). An index would hide which is which, so the profile keeps them apart, as `welfare` keeps principles apart.
- **Discovery without a holdout.** Searching many candidates finds regularities by chance. The holdout and Holm's adjustment keep the family-wise error at the level. The checks found 6 false confirmations in 200 records at 0.05.

## 4. Consequences

- The communities domain can read a society's record as a nomos record. Its charters become carriers, rules-in-form compared with rules-in-use (the infrastructure's ADR 0210, proposed).
- Checks: `check_nomos_norms` (22) and `check_nomos_norm_formation` (22), listed in the module's README.
- Not built:
  - sanctions by withdrawal;
  - carriers with exceptions and open terms;
  - stochastic stability for mixtures of kinds and with sanctions;
  - several carriers in one situation that disagree.
