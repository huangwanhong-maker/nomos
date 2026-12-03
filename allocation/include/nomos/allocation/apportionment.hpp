// Apportionment: a whole number of indivisible units (seats, payments in a smallest coin, places) divided among claimants in
// proportion to their weights, the total kept exactly.
//
// Claimant i has a weight w_i ≥ 0; the house h is a whole number. Its exact share, the quota, is q_i = h w_i / W with W = Σ w_j; an
// apportionment gives whole numbers a_i ≥ 0 with Σ a_i = h. Quotas are exact rationals (morphe), so every comparison below is exact
// and no rounding of floating point decides a unit.
//
//   hamilton   largest remainders: each claimant ⌊q_i⌋, and the units left one each to the largest remainders q_i − ⌊q_i⌋
//              (Hamilton 1792; Vinton; Hare–Niemeyer). It satisfies quota, ⌊q_i⌋ ≤ a_i ≤ ⌈q_i⌉, and is not house monotone: a
//              claimant may lose a unit when the house grows (the Alabama paradox of the census of 1880).
//   jefferson  the divisor method with d(a) = a + 1 (D'Hondt): rounding down. Satisfies lower quota; favours large claimants.
//   webster    d(a) = a + ½ (Sainte-Laguë): rounding to the nearest. Unbiased between large and small claimants.
//   adams      d(a) = a: rounding up. Satisfies upper quota; favours small claimants; every claimant of positive weight gets a unit.
//   dean       d(a) = a(a + 1)/(a + ½), the harmonic mean of a and a + 1.
//   hill       d(a) = √(a(a + 1)), the geometric mean (Huntington–Hill, the method of the House of Representatives since 1941);
//              compared exactly through w² / (a(a + 1)).
//
// A divisor method gives a claimant holding a units the priority w / d(a) for its next unit. An apportionment a is one of the method's
// exactly when the max–min inequality holds: max_i w_i / d(a_i) ≤ min_{j: a_j ≥ 1} w_j / d(a_j − 1) (Balinski and Young, Fair
// Representation, 1982; Pukelsheim, Proportional Representation, 2nd ed. 2017, the chapter on divisor methods). It is computed by
// starting from ⌊q_i⌋ (at least one unit for a positive weight under adams, dean and hill), adding units of highest priority or taking
// those of lowest until Σ a_i = h, then moving one unit at a time from the claimant of lowest last priority to the claimant of highest
// next priority while the inequality fails; each move raises the least last priority or lowers the greatest next priority, so the
// moves end. Divisor methods are house monotone and population monotone, and may violate quota; no method satisfies quota and is
// population monotone at once (Balinski and Young's impossibility theorem).
//
// Conventions. A claimant of weight 0 receives nothing. Where the method's inequality holds with equality at the margin, several
// apportionments are the method's; the claimants contending for the last units are decided by a declared order (earlier first; by
// default their index) and named in `tied`, so that a tie is never decided silently. Under adams, dean and hill a house smaller than
// the number of claimants of positive weight cannot be apportioned, and is refused with its reason; so is a positive house over
// weights that are all zero.

#pragma once

#include <morphe/arithmetic/rational.hpp>

#include <algorithm>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

namespace nomos::allocation {

enum class Apportioner { hamilton, jefferson, webster, adams, dean, hill };

inline std::string_view word(Apportioner m) {
  switch (m) {
    case Apportioner::hamilton: return "hamilton";
    case Apportioner::jefferson: return "jefferson";
    case Apportioner::webster: return "webster";
    case Apportioner::adams: return "adams";
    case Apportioner::dean: return "dean";
    case Apportioner::hill: return "hill";
  }
  return "?";
}

// A method by any of its usual names: "hamilton" or "largest remainder"; "jefferson" or "d'hondt"; "webster" or "sainte-lague";
// "adams"; "dean"; "hill" or "huntington-hill".
inline std::optional<Apportioner> apportioner_named(std::string_view w) {
  if (w == "hamilton" || w == "largest remainder" || w == "largest remainders") return Apportioner::hamilton;
  if (w == "jefferson" || w == "d'hondt" || w == "dhondt") return Apportioner::jefferson;
  if (w == "webster" || w == "sainte-lague" || w == "sainte-laguë") return Apportioner::webster;
  if (w == "adams") return Apportioner::adams;
  if (w == "dean") return Apportioner::dean;
  if (w == "hill" || w == "huntington-hill") return Apportioner::hill;
  return std::nullopt;
}

struct Apportionment {
  std::vector<long long> parts;                // a_i, the whole units of each claimant
  std::vector<morphe::arithmetic::Rational> quota;  // q_i = h w_i / W
  std::vector<std::size_t> tied;               // the claimants among whom the last units were decided by the declared order
  std::string refused;                         // why no apportionment was made; empty when one was
  bool ok() const { return refused.empty(); }
};

namespace apportion_detail {
using morphe::arithmetic::Integer;
using morphe::arithmetic::Rational;

inline Integer floor_of(const Rational& q) { return morphe::arithmetic::floor_div(q.numerator(), q.denominator()); }
inline long long whole(const Integer& z) { return z.to_int64(); }

// A priority: +∞ (a claimant of positive weight holding no unit under adams, dean or hill), −∞ (weight 0, which never takes a unit),
// or a finite value. Under hill the finite value is the square of the priority, compared only with other squares.
struct Priority {
  int infinite = 0;  // +1, −1 or 0
  Rational value{0};
  friend bool operator<(const Priority& x, const Priority& y) {
    if (x.infinite != y.infinite) return x.infinite < y.infinite;
    return x.infinite == 0 && x.value < y.value;
  }
  friend bool operator==(const Priority& x, const Priority& y) { return x.infinite == y.infinite && (x.infinite != 0 || x.value == y.value); }
};

// w / d(a) for the divisor method m, a ≥ 0.
inline Priority priority(Apportioner m, const Rational& w, long long a) {
  if (w.is_zero()) return {-1, Rational(0)};
  const Rational A(a);
  switch (m) {
    case Apportioner::jefferson: return {0, w / (A + Rational(1))};
    case Apportioner::webster: return {0, w / (A + Rational(1, 2))};
    case Apportioner::adams: return a == 0 ? Priority{1, Rational(0)} : Priority{0, w / A};
    case Apportioner::dean: return a == 0 ? Priority{1, Rational(0)} : Priority{0, w * (A + Rational(1, 2)) / (A * (A + Rational(1)))};
    case Apportioner::hill: return a == 0 ? Priority{1, Rational(0)} : Priority{0, w * w / (A * (A + Rational(1)))};
    case Apportioner::hamilton: break;
  }
  return {0, Rational(0)};
}
}  // namespace apportion_detail

// Apportion `house` units among claimants of the given weights by the method m. `order` lists the claimants from the first to be
// favoured in a tie to the last; omitted, claimant 0 is favoured first.
inline Apportionment apportion(const std::vector<morphe::arithmetic::Rational>& weights, long long house, Apportioner m, std::vector<std::size_t> order = {}) {
  using namespace apportion_detail;
  const std::size_t n = weights.size();
  Apportionment out;
  out.parts.assign(n, 0);
  out.quota.assign(n, Rational(0));
  if (house < 0) return out.refused = "the house is negative", out;
  Rational W(0);
  std::size_t positive = 0;
  for (const Rational& w : weights) {
    if (w < Rational(0)) return out.refused = "a weight is negative", out;
    W = W + w;
    positive += !w.is_zero();
  }
  if (house == 0) return out;
  if (W.is_zero()) return out.refused = "every weight is zero: there is nothing to apportion by", out;
  if ((m == Apportioner::adams || m == Apportioner::dean || m == Apportioner::hill) && house < static_cast<long long>(positive))
    return out.refused = std::string(word(m)) + " gives every claimant of positive weight a unit, and " + std::to_string(house) + " units are fewer than the " +
                         std::to_string(positive) + " claimants",
           out;
  if (order.empty())
    for (std::size_t i = 0; i < n; i++) order.push_back(i);
  std::vector<std::size_t> rank(n, n);
  for (std::size_t k = 0; k < order.size(); k++)
    if (order[k] < n && rank[order[k]] == n) rank[order[k]] = k;
  for (std::size_t i = 0, next = order.size(); i < n; i++)
    if (rank[i] == n) rank[i] = next++;
  for (std::size_t i = 0; i < n; i++) out.quota[i] = Rational(house) * weights[i] / W;
  std::vector<long long>& a = out.parts;
  long long sum = 0;
  for (std::size_t i = 0; i < n; i++) sum += a[i] = whole(floor_of(out.quota[i]));

  if (m == Apportioner::hamilton) {
    std::vector<std::size_t> by(n);
    for (std::size_t i = 0; i < n; i++) by[i] = i;
    auto rem = [&](std::size_t i) { return out.quota[i] - Rational(a[i]); };
    std::stable_sort(by.begin(), by.end(), [&](std::size_t x, std::size_t y) {
      const Rational rx = rem(x), ry = rem(y);
      return rx != ry ? rx > ry : rank[x] < rank[y];
    });
    const long long left = house - sum;
    if (left > 0) {
      const Rational margin = rem(by[static_cast<std::size_t>(left - 1)]);
      std::vector<std::size_t> at;
      for (std::size_t i = 0; i < n; i++)
        if (rem(i) == margin && !weights[i].is_zero()) at.push_back(i);
      std::size_t given = 0;
      for (long long k = 0; k < left; k++) given += rem(by[static_cast<std::size_t>(k)]) == margin;
      if (at.size() > given) out.tied = at;
      for (long long k = 0; k < left; k++) a[by[static_cast<std::size_t>(k)]]++;
    }
    return out;
  }

  // Divisor methods.
  for (std::size_t i = 0; i < n; i++)
    if (!weights[i].is_zero() && a[i] == 0 && (m == Apportioner::adams || m == Apportioner::dean || m == Apportioner::hill)) a[i] = 1, sum++;
  auto next = [&](std::size_t i) { return priority(m, weights[i], a[i]); };
  auto last = [&](std::size_t i) { return a[i] >= 1 ? priority(m, weights[i], a[i] - 1) : Priority{1, Rational(0)}; };
  auto best_next = [&]() {
    std::size_t b = n;
    for (std::size_t i = 0; i < n; i++)
      if (!weights[i].is_zero() && (b == n || next(b) < next(i) || (next(i) == next(b) && rank[i] < rank[b]))) b = i;
    return b;
  };
  auto worst_last = [&]() {
    std::size_t b = n;
    for (std::size_t i = 0; i < n; i++)
      if (a[i] >= 1 && (b == n || last(i) < last(b) || (last(i) == last(b) && rank[i] > rank[b]))) b = i;
    return b;
  };
  while (sum < house) a[best_next()]++, sum++;
  while (sum > house) a[worst_last()]--, sum--;
  for (long long guard = 0;; guard++) {
    const std::size_t i = best_next(), j = worst_last();
    if (i == n || j == n || !(last(j) < next(i)) || guard > house * static_cast<long long>(n) + 1) break;
    a[i]++, a[j]--;
  }
  // A tie at the margin: the greatest next priority equal to the least last priority, finite.
  const std::size_t i = best_next(), j = worst_last();
  if (i != n && j != n && next(i) == last(j) && next(i).infinite == 0) {
    const Priority margin = next(i);
    for (std::size_t k = 0; k < n; k++)
      if (!weights[k].is_zero() && (next(k) == margin || (a[k] >= 1 && last(k) == margin))) out.tied.push_back(k);
  }
  return out;
}

// Whether every claimant's part lies between the floor and the ceiling of its quota.
inline bool within_quota(const Apportionment& x) {
  for (std::size_t i = 0; i < x.parts.size(); i++) {
    const morphe::arithmetic::Rational p(x.parts[i]), q = x.quota[i];
    if (q - p >= morphe::arithmetic::Rational(1) || p - q >= morphe::arithmetic::Rational(1)) return false;
  }
  return true;
}

}  // namespace nomos::allocation
