# relational

Status: **draft** (2026-12-05). Module `nomos::relational` ([decision 0023](../development/decisions/0023-relational-events.md)).

## 1. Concepts

A **relational event** is a sender acting toward a receiver at a time: a person writing to another, a person saying they love a work of art. A record of such events is read as a sequence in which what happens next depends on what happened before. This module holds Butts's relational event model (2008) and nothing that names who the senders and receivers are.

- **The record.** Events $e_k = (t_k, s_k, r_k, w_k)$ ordered by time. In one mode senders and receivers are one set and no one acts toward themselves; in two modes they are two sets. A sender or receiver may be at risk only within declared times (a work put up in a year, a person arriving). Events at one instant share their history: each sees only the events strictly before it.
- **The rate.** Each dyad $(s, r)$ at risk at $t$ has the rate $\lambda(s, r, t) = \exp(\beta \cdot x(s, r, H_t))$, where $x$ are statistics of the history before $t$.
- **The partial likelihood.** Given that an event happens at $t_k$, the probability that it is $(s_k, r_k)$ is $\lambda(s_k, r_k) / \sum_{(s, r) \in R(t_k)} \lambda(s, r)$. The product over events is Cox's partial likelihood (1975) and is a conditional logit with one situation per event and the risk set as its alternatives, which nomos's `econometrics` fits. The rate's level is not identified by the order of events; what is estimated is how the statistics shift it.
- **Sampled risk sets.** Where a risk set is large, each event's alternatives are the event and $m$ dyads drawn uniformly from the rest of it, keyed by a seed; the conditional logit on uniformly sampled alternatives is consistent (McFadden 1978; Vu, Pattison and Robins 2015; Lerner and Lomi 2020).
- **The statistics.** Each is of the history strictly before $t$, a count optionally decayed by a half-life (Brandes, Lerner and Snijders 2009) and entered as $\log(1 + \cdot)$ when asked: inertia (past $s \to r$), reciprocity (past $r \to s$, one mode), activity ($s$'s past events), popularity ($r$'s), recency ($1/k$ when $r$ is the $k$-th most recent receiver of $s$), transitivity (two-paths, one mode), closure (four-cycles in two modes), and declared covariates of the dyad, the sender or the receiver.
- **Assessment.** A model is held to events it was not fitted on: each event's rank among its whole risk set by the fitted rate (ties at the mid-rank) against the uniform rate's expected rank $(|R| + 1)/2$; the mean reciprocal rank and the share of events ranked within the first $k$.
- **Simulation.** Events drawn from the model with declared coefficients, the risk set changing in time honoured, the stream keyed by a seed; a fit to them recovers the coefficients.

## 2. Interface

| Name | What it is |
|---|---|
| `Event`, `Mode`, `RiskSet`, `Covariate`, `Specification` | the record, the senders, receivers and their times at risk, declared covariates, and the statistics asked for (with half-life and logarithms) |
| `problems(events, risk_set, spec)` | every fault of a record named: an event out of order, a sender or receiver not at risk, a self-loop in one mode, a statistic not known or not of the mode |
| `History` | the statistics of a history, kept as events arrive |
| `at_risk(risk_set, t)` | the dyads at risk at an instant |
| `design(events, risk_set, spec, sample, seed)` | the conditional logit's situations: one per event, the risk set or a sample of it |
| `fit(events, risk_set, spec, sample, seed)` | the coefficients with their standard errors, the log-likelihood and that of no statistic |
| `assess(events, risk_set, spec, beta, from)` | ranks of held-out events, the mean reciprocal rank and the shares within the first k |
| `simulate(risk_set, spec, beta, n, seed)` | events drawn from the model |

## 3. Checks

`check_nomos_relational`, 46 checks: the statistics of a history counted by hand in one mode and in two; every fault of a record named; the partial likelihood as the sum, event by event, of each event's share of its risk set's rates; the rates recovered from events simulated with them, on the whole risk set and on sampled ones; decay by a half-life; ranks under the uniform rate equal to their expectation; a risk set changing in time honoured by the design and by simulation; events at one instant sharing their history; designs reproducible from their seed; closure only through a four-cycle; no event after a sender's or receiver's time at risk ends, in 200 seeds; a flat rate's expected reciprocal rank equal to the uniform's under ties.

## 4. Uses

The linguistics domain's `dynamics` fits the relations a corpus's items attest (who is said to love, visit or speak what) with the nearness of subject to object as a covariate (ADR 0215).

## 5. References

Butts (2008), "A relational event framework for social action", *Sociological Methodology* 38, 155–200; Cox (1975), "Partial likelihood", *Biometrika* 62, 269–276; McFadden (1974; 1978); Brandes, Lerner and Snijders (2009), *ASONAM*, 200–205; Vu, Pattison and Robins (2015), *Social Networks* 43, 84–96; Lerner and Lomi (2020), *Network Science* 8, 9–33; Stadtfeld and Block (2017), *Sociological Science* 4, 318–352.
