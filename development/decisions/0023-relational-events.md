# 0023. Relational Events

- **Status:** Proposed (2026-12-05), awaiting the author's review; nothing in it is committed until the author has read it.
- **Date:** 2026-12-05
- **Decided by:** the infrastructure's linguistics domain ([ADR 0215](https://github.com/huangwanhong-maker/Noetarium-The-Science-and-Humanity-Infrastructure/blob/main/development/decisions/0215-language-in-place-and-relation.md), proposed), at the author's request for a corpus whose relational dynamics are modelled.

## 1. Context

A corpus of language in place and relation holds items that attest relations: "I love this art." attests that its speaker loves a work. The author asked that the relations' dynamics be modelled. The attestations of relations, read in time, are a record of relational events: who is said to stand toward whom or what, and when. The model of such records is Butts's relational event model (2008): the next event's probability depends on the history before it, through statistics such as inertia, reciprocity and popularity.

Nothing in this names language, speakers or works of art. A record of e-mails, of visits to a museum or of votes is read the same way. So it belongs in nomos, beside the conditional logit that fits it.

## 2. Decision

A module `relational` (`nomos::relational`), header `relational/events.hpp`.

- **The record and its risk set.** Events (time, sender, receiver, weight), one mode or two, with each sender's and receiver's times at risk declared; every fault of a record named before anything is fitted.
- **The history's statistics.** Inertia, reciprocity, activity, popularity, recency, transitivity, closure, and declared covariates of the dyad, the sender or the receiver; counts optionally decayed by a half-life and entered as logarithms; each of the history strictly before the event, so that events at one instant share their history.
- **The fit.** The partial likelihood is written as nomos's conditional logit with one situation per event, its alternatives the risk set or a uniform sample of it drawn from a keyed stream.
- **The assessment.** Ranks of held-out events among their whole risk sets against the uniform rate, the mean reciprocal rank and the shares within the first k.
- **Simulation.** Events drawn from declared coefficients with the risk set honoured, keyed by a seed.

## 3. Consequences

- The linguistics domain fits the relations a corpus attests with this module and adds only what names its corpus (the nearness of a speaker's place to a work's as a covariate).
- 46 checks; the module passes alone with nomos's other modules.
- Sociology's `relations` reads ties at one time; this module reads them in time. A network module (`networks`, planned) may later share the history's statistics.
- Not built: endogenous statistics of higher order (triadic closure by type), dyadic events with durations, the actor-oriented decomposition of Stadtfeld and Block (2017), models of event weights, goodness of fit by simulation.
