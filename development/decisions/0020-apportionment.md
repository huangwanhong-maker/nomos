# 0020. Apportionment

- **Status:** Accepted, provisionally (2026-12-03).
- **Date:** 2026-12-03
- **Decided by:** the infrastructure's communities domain. Its ventures (the infrastructure's ADR 0209) pay a value made together as acts, in whole units of a group's fund. A division in rationals must then be carried into whole units without losing or inventing one.

## 1. Context

A division in exact shares, such as a Shapley value or a charter's shares, is rational. A payment is not: it is made in whole units of what a group holds. Carrying the shares into whole units with the total kept exactly is the problem of apportionment. It is the problem of seats in a house divided among states or parties, and it has a settled theory. Methods are known by the properties they keep and lose:

- quota;
- house monotonicity;
- population monotonicity;
- bias between large and small claimants.

Balinski and Young proved that no method keeps quota and is population monotone at once. nomos had rationing rules for divisible sums (`allocation`'s `rationing.hpp`) and none for indivisible units.

## 2. Decision

`allocation/include/nomos/allocation/apportionment.hpp` holds the following:

- **`apportion(weights, house, method, order)`.** The weights are morphe's exact rationals, so every comparison that decides a unit is exact. It returns `Apportionment{parts, quota, tied, refused}`.
- **The methods:**
  - **Hamilton** (largest remainders, the default of the domain that asked);
  - **the five traditional divisor methods:** Jefferson (D'Hondt, d(a) = a + 1), Webster (Sainte-Laguë, a + ½), Adams (a), Dean (the harmonic mean of a and a + 1) and Hill (the geometric mean, compared exactly through squares).
- **How a divisor method is computed:** from the floors of the quotas, adding or removing units to reach the house, then moving units while the max–min inequality fails (Balinski and Young 1982; Pukelsheim 2017).
- **Ties.** A tie at the margin is decided by a declared order of the claimants and named in `tied`, never silently.
- **Refusals,** each with its reason:
  - a negative house or weight;
  - a positive house over weights that are all zero;
  - Adams, Dean or Hill with fewer units than claimants of positive weight.
- **`within_quota`:** whether every part lies between the floor and the ceiling of its quota.
- **`apportioner_named`:** a method found by any of its usual names.

## 3. Alternatives Considered

- **Floating-point quotas.** A difference in the last bit would decide a unit. Exact rationals cost little at these sizes.
- **Hamilton alone.** It keeps quota and suffers the Alabama paradox. A charter that pays repeatedly as its fund grows may prefer a house-monotone divisor method, so all six are offered and a caller declares one.
- **Ties broken by a draw.** A draw belongs to the caller, from a committed seed if wanted. A caller can pass an order made from a draw; the module names the tie either way.
- **Stationary divisor methods with a parameter, and biproportional apportionment.** Not yet needed; they are a later extension of the same priority.

## 4. Consequences

- The communities domain's recorded ventures apportion each hop of a division in whole units by the charter's method. The total is conserved by construction.
- Checks: `check_nomos_apportionment` (20).
  - **A worked example:** four claimants of 100,000, 80,000, 30,000 and 20,000 votes and 8 seats. Jefferson gives 4, 3, 1, 0; the others give 3, 3, 1, 1.
  - **Every method gives the house exactly,** on 400 random instances, and gives integer quotas exactly.
  - **Quota:** Hamilton within quota, Jefferson within lower quota and Adams within upper quota.
  - **Leaving quota:** one claimant of 700 among ten of 30 takes all ten seats under Jefferson and Webster, and only 10 of 20 under Adams.
  - **Ties:** Hamilton's tie among the ten, decided by the declared order and named, and reversed with it.
  - **Monotonicity:** the Alabama paradox on weights 6, 6 and 2; house and population monotonicity of the five divisor methods on random instances.
  - **Order:** without a tie, the order of the claimants changes nothing.
  - **The refusals.**
- `budgeting.hpp` now includes `<cstdint>`. GCC 14 does not provide `std::uint32_t` through the other headers, and the module did not compile there.
