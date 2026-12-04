# Decision Log

Each record captures one decision that shapes the structure, interfaces or tooling of nomos.

- Records are numbered and never rewritten.
- When a decision changes, a new record supersedes the old one, and the old record's status is updated to point to it.

## 1. Index

| No. | Decision | Status |
|---|---|---|
| [0001](0001-record-architecture-decisions.md) | Record architecture decisions | Accepted |
| [0002](0002-scope-boundaries-and-dependencies.md) | Scope, boundaries and dependencies | Accepted |
| [0003](0003-the-first-modules.md) | The first modules | Accepted, provisionally |
| [0004](0004-agent-based-models.md) | Agent-based models | Accepted, provisionally |
| [0005](0005-kirmans-herding.md) | Kirman's herding | Accepted, provisionally |
| [0006](0006-composite-indicators.md) | Composite indicators | Accepted, provisionally |
| [0007](0007-panels-instruments-and-differences-move.md) | Panels, instruments and differences in differences move to tyche and peira | Accepted, provisionally |
| [0008](0008-accessibility.md) | Accessibility | Accepted, provisionally |
| [0009](0009-choice-among-alternatives.md) | Choice among alternatives: conditional, nested and mixed logit, willingness to pay | Accepted, provisionally |
| [0011](0011-claims-and-the-shapley-value.md) | Claims on a short estate and the Shapley value: priority and its range over orders, random arrival, the proportional rule, equal awards and losses, the Talmud rule, payment by turns | Accepted, provisionally |
| [0012](0012-appraisal-and-agreement.md) | Appraisal, futures and the agreement of coders: MCDA with screening and stability, cost–benefit analysis, Delphi, morphological fields (`appraisal`); Cohen's, Fleiss's κ and Krippendorff's α (`measurement`) | Accepted, provisionally |
| [0013](0013-microsimulation-and-psychometrics.md) | Static microsimulation of taxes and benefits; psychometrics: classical test theory and item response theory by marginal maximum likelihood | Accepted, provisionally |
| [0014](0014-voting-power-bargaining-and-the-nucleolus.md) | Voting power (simple games, Penrose, Banzhaf, Shapley–Shubik and Coleman, weighted games by generating functions, the square-root rule), two-party bargaining (Nash, Kalai–Smorodinsky, egalitarian) with Adjusted Winner, and the core, least core and nucleolus | Accepted, provisionally |
| [0015](0015-allocation-and-welfare-orders.md) | Allocation (rationing rules, formulas of practice, reserve systems, sequences and lotteries, fair division, participatory budgeting) and principles as orders over allocations (dominance, the undominated set, pivots, flips) | Accepted, provisionally |
| [0016](0016-behaviours-of-three-origins.md) | Behaviours of three origins (written rules, learned policies, a model's proposals) behind one interface, kept apart: what each may observe and do declared and enforced, decisions tallied by origin, the run's standing the weakest origin's | Accepted, provisionally |
| [0017](0017-population-games-and-evolutionary-dynamics.md) | Population games and evolutionary dynamics: the revision protocols of Sandholm's Table 13.1 (replicator, best response, logit, BNN, Smith) and their mean dynamics, the Maynard Smith replicator, trajectories, positive correlation and Nash stationarity, the Lyapunov functions of contractive games, the finite population's Markov process | Accepted, provisionally |
| [0018](0018-the-structure-of-regional-economies.md) | The structure of regional economies: shift-share (Dunn; Esteban-Marquillas), related and unrelated variety, relatedness (proximity and density), the complexity indices of regions and activities on tyche's ordering, fitness and complexity | Accepted, provisionally |
| [0019](0019-progress-toward-declared-targets.md) | Progress toward declared targets: the compound rate, the value expected at the target year, the share of the distance covered, classed by declared floors (the United Nations Statistics Division's scheme by default) | Accepted, provisionally |
| [0020](0020-apportionment.md) | Apportionment: whole units divided in proportion with the total kept exactly, by Hamilton's largest remainders and the divisor methods of Jefferson, Webster, Adams, Dean and Hill, on exact rationals, ties named and decided by a declared order | Accepted, provisionally |
| [0021](0021-norms-as-constraints.md) | Norms as constraints read from a record: constraints and carriers (a charter one carrier among others), the profile of a constraint (regular, specific, violable, enforced, answered, written, in time) with its marks, discovery with a holdout, and a model of formation in three registers with its exact chain | Proposed |
| [0022](0022-several-populations.md) | Several populations: a population game on a product of simplices, each population with its own protocol and rate; the regimes a dynamic settles to from declared starts and draws, grouped, each with its share, whether it is Nash and whether it is stable under perturbation | Proposed |
| [0023](0023-relational-events.md) | Relational events: Butts's model as a conditional logit over whole or sampled risk sets, the history's statistics, held-out ranks, simulation (proposed) | 2026-12-05 |
| [0010](0010-spatial-interaction-and-congestion.md) | Spatial interaction and congestion: Wilson's models, Lowry, routing games, Evans's combined equilibrium | Accepted, provisionally |

## 2. Template

```markdown
# NNNN. Title

- **Status:** Proposed | Accepted | Superseded by NNNN
- **Date:** YYYY-MM-DD
- **Decided by:** …

## 1. Context
## 2. Decision
## 3. Alternatives Considered
## 4. Consequences
```
