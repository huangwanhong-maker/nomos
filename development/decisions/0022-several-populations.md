# 0022. Several Populations and the Regimes Their Dynamics Settle To

- **Status:** Proposed (2026-12-04), awaiting the author's review.
- **Date:** 2026-12-04
- **Decided by:** the infrastructure's legislation domain ([ADR 0211](https://github.com/huangwanhong-maker/Noetarium-The-Science-and-Humanity-Infrastructure/blob/main/development/decisions/0211-scrutiny-of-laws.md), proposed). Its author asked for an evaluator of laws "and semantics emergent strategies", whose results may lie in any algebraic space, as the ground of an evolutionary legislation.

## 1. Context

A law governs several kinds of actor at once: workers, firms and an authority, or drivers and the police. Each kind chooses among its own actions, and each kind's payoffs depend on what the others do. Decision 0017 holds one population: one simplex, one revision protocol, one mean dynamic. It cannot represent a law's subjects. What is needed is general, not legal:

- **Several populations.** A population game on a product of simplices (Sandholm 2010, ch. 2–5), each population with its own revision protocol and its own rate.
- **The regimes a dynamic settles to.** What a law's subjects do in the long run depends on where they start (David 1985; Arthur 1989). So the regimes are found from declared starts as well as from draws, and each is reported with the starts that reach it.
- **Stability by perturbation.** A rest point that a small push leaves is not a regime anyone would observe. A saddle on a separatrix is reached exactly from the separatrix, and from nowhere else.

Nothing in this names a law or a society, so it belongs in nomos beside decision 0017.

## 2. Decision

A header `games/populations.hpp` (`nomos::games::populations`), on decision 0017's protocols.

- **Games and profiles.** A profile is one state per population, each a point of its simplex. A game maps a profile to each population's payoffs. `bimatrix(A, B)` is the two-population game of a bimatrix.
- **The mean dynamic.** `Revision{protocols, rates, eta}` gives each population its protocol (decision 0017's six), its rate λ_p and the logit's noise η. Its field is ẋ^p = λ_p V_p(F^p(x), x^p). `step` is classical Runge–Kutta of order four with each state projected back onto its simplex. `trajectory` records a path.
- **Settling.** `settle(r, F, x0, options)` follows a path until its speed falls below a tolerance (a rest point) or the horizon ends. In the second case it reports the time average and the spread of the last part of the path (a recurrent regime).
- **Regimes.** `regimes(r, F, starts, options)` settles every start and groups the ends that lie within a declared distance (L∞). Each regime records:
  - its kind (rest point or recurrent), its state and its spread;
  - the starts that reach it and their share;
  - whether it is a Nash equilibrium;
  - whether it is stable: every one of a declared number of perturbations of a declared size returns to it.
- **Starts.** Starts are declared, or taken from `simplex_grid`, `product_grid` or `uniform_profiles` (uniform on each simplex, from calx's keyed stream).
- **Determinism.** Every draw comes from a stream keyed by its seed, so a call gives the same regimes on every machine.

## 3. Consequences

- **What the checks hold.** `check_nomos_populations` holds 13:
  - with one population the field is decision 0017's, exactly;
  - in symmetric coordination the two basins split 171 starts of a grid as the separatrix does, the 19 starts on it reaching the saddle;
  - rates leave rest points where they are and move the basins;
  - asymmetric coordination under best response agrees with the closed form of its basins in 1,404 of 1,404 starts;
  - the prisoner's dilemma has one regime;
  - matching pennies keeps its constant of motion under the replicator, and its regime is recurrent;
  - under logit revision, settling reaches the centre;
  - logit rest points are quantal response equilibria (McKelvey and Palfrey 1995);
  - with three populations, 352 complementary pairs of starts out of 704 reach mirrored regimes;
  - declared starts are kept with their regimes;
  - refusals: a profile off its simplex, a protocol missing.
- **What it does not hold.** Recurrent regimes are reported as such. Nothing proves that every attractor was found, since regimes are found from starts and not enumerated. Stochastic stability for several populations (Young 1993), the exact chain of a finite population on a product, and extensive forms are not written.
- **Who uses it.** The legislation domain's `scrutiny` uses it to find what a law's subjects do under each reading of the law (ADR 0211). Any domain whose objects are several interacting kinds of actor may use it: markets, allocation, the communities domain.

## 4. References

- Arthur, W. B. (1989). Competing technologies, increasing returns, and lock-in by historical events. *Economic Journal* 99(394), 116–131.
- David, P. A. (1985). Clio and the economics of QWERTY. *American Economic Review* 75(2), 332–337.
- Hofbauer, J. and Sigmund, K. (1998). *Evolutionary Games and Population Dynamics*. Cambridge University Press.
- McKelvey, R. D. and Palfrey, T. R. (1995). Quantal response equilibria for normal form games. *Games and Economic Behavior* 10(1), 6–38.
- Sandholm, W. H. (2010). *Population Games and Evolutionary Dynamics*. MIT Press.
- Young, H. P. (1993). The evolution of conventions. *Econometrica* 61(1), 57–84.
