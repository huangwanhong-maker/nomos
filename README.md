# nomos

*The methods of the social sciences.* The name comes from the Greek *νόμος*, "law, custom", the *-nomy* of economy.

## 1. Purpose

nomos implements the general methods by which the social sciences measure, model and infer: how a distribution is unequal and a total concentrated, how prices are compared across time, how strategic agents reach equilibrium, how two sides of a market are matched, how individual preferences are aggregated into a collective choice, and how the effects of choices and institutions are estimated from observational data. It names no object in nature: a distribution is a list of amounts with weights, a market a list of preferences, a panel a table of units and periods. The domains of The Science Infrastructures (economics first) apply its methods to particular economies, polities and societies.

It stands on the project's other foundations:

- [tyche](https://github.com/huangwanhong-maker/tyche), for probability, estimation, regression and time series;
- [calx](https://github.com/huangwanhong-maker/calx), for numerical linear algebra, optimisation (the simplex method) and random streams;
- [morphe](https://github.com/huangwanhong-maker/morphe), for the exact and combinatorial structures (graphs, orders) the planned modules will need;
- [physis](https://github.com/huangwanhong-maker/physis), through tyche.

nomos is one of the foundation libraries of [The Science Infrastructures](https://github.com/huangwanhong-maker/The-Science-Infrastructures). It stands on its own.

## 2. Modules

| Module | Content | Status |
|---|---|---|
| [`measurement`](measurement/) | Inequality: the Gini coefficient (weighted), the Lorenz curve and its generalisation, the generalised entropy family (Theil's T and L), Atkinson's indices, quantile shares, the Palma ratio, the coefficient of variation. Poverty: the Foster–Greer–Thorbecke family, the Watts index. Concentration: Herfindahl–Hirschman, concentration ratios, the entropy index, Hannah and Kay's numbers equivalents. Specialisation: location quotients (Balassa's index), the index of dissimilarity, the Grubel–Lloyd index and its adjusted aggregate. Decompositions by groups. Accessibility: cumulative opportunities, gravity, the two-step floating catchment, unmet need and the Rural Access Index; the structure of regional economies: shift-share, related and unrelated variety, relatedness, economic complexity, fitness ([decision 0018](development/decisions/0018-the-structure-of-regional-economies.md)) |
| [`indices`](indices/) | Index numbers: Laspeyres, Paasche, Fisher, Törnqvist, Walsh, Marshall–Edgeworth, Lowe and Young; the elementary indices of Jevons, Dutot and Carli, the harmonic and CSWD; quantity indices; direct and chained series | draft |
| [`games`](games/) | Finite games in normal form: payoffs and best responses, pure equilibria (two and n players), iterated elimination of strictly dominated strategies (by pure strategies and by mixtures), all equilibria of nondegenerate bimatrix games by support enumeration, zero-sum games by linear programming. Routing games with congestion: Wardrop's equilibrium and the system optimum by Frank–Wolfe, skims, the price of anarchy. The Shapley value and claims problems. Simple games and a priori voting power (Penrose, Banzhaf, Shapley–Shubik, Coleman; weighted games by generating functions; the square-root rule); two-party bargaining (Nash, Kalai–Smorodinsky, egalitarian) and Adjusted Winner; the core, least core and nucleolus; population games and evolutionary dynamics: revision protocols, mean dynamics, incentive properties, Lyapunov functions, the finite population ([decision 0017](development/decisions/0017-population-games-and-evolutionary-dynamics.md)); several populations and the regimes their dynamics settle to, from declared starts and draws, stability by perturbation ([decision 0022](development/decisions/0022-several-populations.md), proposed) |
| [`matching`](matching/) | Two-sided matching: deferred acceptance, one-to-one and many-to-one with capacities, either side proposing; individual rationality and blocking pairs. Housing markets: top trading cycles | draft |
| [`choice`](choice/) | Social choice: profiles of ranked ballots with weights, the pairwise majority matrix, plurality, Borda, approval, instant runoff; Condorcet winners and losers, Copeland, Schulze, Kemeny–Young | draft |
| [`econometrics`](econometrics/) | Choice among alternatives: the conditional, nested and mixed logit and willingness to pay ([decision 0009](development/decisions/0009-choice-among-alternatives.md)); average marginal effects of logit and probit, the multinomial logit, Poisson pseudo-maximum likelihood with two sets of absorbed fixed effects. Panels moved to tyche, instruments and differences in differences to peira ([decision 0007](development/decisions/0007-panels-instruments-and-differences-move.md)) | draft |
| [`interaction`](interaction/) | Spatial interaction: Wilson's production-, attraction- and doubly constrained models, Furness's balancing, Hyman's calibration (the Poisson maximum likelihood estimate), the logsum accessibility, the common part of commuters; Lowry's metropolis and Garin's closed form; Evans's combined equilibrium of distribution and assignment | draft ([decision 0010](development/decisions/0010-spatial-interaction-and-congestion.md)) |
| [`appraisal`](appraisal/) | Choosing among alternatives: non-compensatory screening, the weighted sum, TOPSIS, the AHP with its consistency, PROMETHEE II, weight stability, SMAA's acceptability; cost–benefit analysis with constant or declining rates, IRR, switching values and distributional weights; Delphi's rounds; morphological fields under cross-consistency | draft ([decision 0012](development/decisions/0012-appraisal-and-agreement.md)) |
| [`psychometrics`](psychometrics/) | Scales and their reliability, and the measurement of traits | draft: Cronbach's α, item analysis, Spearman–Brown, split halves, the standard error of measurement; Rasch's and the two-parameter model by marginal maximum likelihood (Bock and Aitkin's EM), information, EAP scores ([decision 0013](development/decisions/0013-microsimulation-and-psychometrics.md)) |
| [`microsimulation`](microsimulation/) | Static microsimulation of taxes and benefits | draft: declared schedules, contributions, universal amounts and means-tested benefits applied to weighted households; reforms compared in revenue, inequality, poverty, deciles, gainers and losers; marginal effective and participation tax rates ([decision 0013](development/decisions/0013-microsimulation-and-psychometrics.md)) |
| [`allocation`](allocation/) | Who first, what and how much when there is not enough: rationing rules beyond the claims problems (Piniles, adjusted proportional, the TAL family, duality, weighted proportional, priority classes); the formulas of practice with their parts apart (sufficiency first, Porto Alegre's banded points, fiscal equalisation with its envelope); reserve systems with a declared precedence and their three axioms; serial dictatorship, the random serial dictatorship, probabilistic serial, picking sequences and a random assignment as a lottery; tests of fair division (EF, EF1, EFX, PROP, MMS) and procedures with guarantees; participatory budgeting (utilitarian greedy, equal shares, Phragmén) with a check of EJR; apportionment of whole units (Hamilton, Jefferson, Webster, Adams, Dean, Hill) with the total kept exactly ([decision 0020](development/decisions/0020-apportionment.md)) | draft ([decision 0015](development/decisions/0015-allocation-and-welfare-orders.md)) |
| [`welfare`](welfare/) | Principles as orders over allocations (total, prioritarian, leximin, shortfall, opportunity), Lorenz, generalised Lorenz and sequential dominance, and options compared under all principles at once: the undominated set, the pivots, where a parameter flips a comparison, rank acceptabilities only when weights are declared | draft ([decision 0015](development/decisions/0015-allocation-and-welfare-orders.md)) |
| [`norms`](norms/) | Norms as constraints on conduct read from a record of it: constraints and carriers (a charter's article one carrier among others), rules-in-form against rules-in-use; the profile of a constraint (regular, specific, violable, enforced, pressed, answered, written, invoked, its course in time) with the marks the literature names (tacit norm, custom, dead letter, zombie, captured, contested, inside a rule); constraints discovered with a holdout and Holm's adjustment; a model of formation in three registers (adaptive play with heterogeneous kinds, sanctions, scribes and votes, enforcement switched) and its exact chain with stochastic stability | draft ([decision 0021](development/decisions/0021-norms-as-constraints.md), proposed) |
| [`relational`](relational/) | Relational events (decision 0023): who acts toward whom or what, and when, read as a sequence; Butts's model as nomos's conditional logit over risk sets whole or sampled, with inertia, reciprocity, activity, popularity, recency, transitivity, closure and declared covariates, decayed by a half-life; held-out events ranked against the uniform rate; simulation | draft (46 checks) |
| `surveys` | Sampling designs, design weights, calibration and raking, variance estimation (linearisation, replication) | planned |
| `networks` | Social networks on morphe's graphs: centrality, communities, homophily, diffusion | planned |
| `mechanisms` | Mechanism design: auctions, Vickrey–Clarke–Groves, implementation | planned |
| [`agents`](agents/) | Agent-based models: agents, schedules and interactions on calx's random streams | draft: synchronous (on a pool, the same on any number of threads), random sequential and Gillespie's continuous-time schedules, draws keyed by agent and tick, the event log, a rate tree, ensembles; lattices, graphs and the plane; logit choice; Schelling's model; the ODD+D description ([decision 0004](development/decisions/0004-agent-based-models.md)); Kirman's herding, with its exact law ([decision 0005](development/decisions/0005-kirmans-herding.md)) |

## 3. Principles

- **General methods, not particular societies.** nomos knows distributions, preferences, games and panels. It does not know a country, a currency, a census or an election; those are inputs from the domains.
- **Reuse before writing.** What tyche, calx or morphe hold is used, never written again: regressions are tyche's, the simplex method and linear algebra calx's.
- **Cited sources, checked results.** Every implemented formula cites its source; every result that can be checked numerically is checked, against published examples, closed forms, brute force and the axioms the method satisfies.

## 4. Relation to Sibling Libraries

nomos depends on tyche, calx, morphe and physis, the last two through tyche so far.

- **Inside the infrastructure**, it uses the copies already present under `foundations/`.
- **Built on its own**, it would fetch them through the build system (not yet written).

No library of the project depends on the infrastructure's domains or applications.

## 5. Status

**Draft (2026-10-25).** The first six modules are written and checked ([decision 0003](development/decisions/0003-the-first-modules.md)); the rest are planned. Inside The Science Infrastructures, build and check with CMake 3.20 or later (calx, morphe, physis and tyche are taken from the sibling directories):

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

or, from the infrastructure's root, `node development/tools/run-cpp.mjs foundations/nomos foundations/nomos`.

## 6. License

nomos is released under the MIT License. See [`LICENSE`](LICENSE).
