// Checks of nomos/allocation/apportionment.hpp: whole units divided in proportion, the total kept exactly.
//
// - Four claimants of 100,000, 80,000, 30,000 and 20,000 votes and 8 seats: Jefferson (D'Hondt) gives 4, 3, 1, 0; Webster
//   (Sainte-Laguë), Hamilton, Adams, Dean and Hill give 3, 3, 1, 1, each worked by hand from the methods' priorities.
// - Every method gives exactly the house, on random instances; integer quotas are given exactly by every method.
// - Quota: Hamilton always within it; Jefferson within lower quota and Adams within upper quota, on random instances; one claimant
//   of 700 among ten of 30 and a house of 10 taking all ten seats under Jefferson and Webster (quota 7), and under Adams with a house of
//   20 only ten (quota 14).
// - House monotonicity: the five divisor methods never take a seat from a claimant when the house grows, on random instances; Hamilton
//   does on weights 6, 6 and 2, the third claimant falling from 2 seats at a house of 10 to 1 at 11 (the Alabama paradox).
// - Population monotonicity of the divisor methods: a claimant whose weight alone rises loses no seat, on random instances.
// - The order of the claimants changes nothing but a tie, and a tie is named: the ten claimants of 30 tie for Hamilton's last three
//   seats, the first three in the declared order taking them; reversed, the last three.
// - Refusals: Adams with fewer seats than claimants; a positive house over weights that are all zero; a negative weight.

#include <nomos/allocation/apportionment.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <string>
#include <vector>

using namespace nomos::allocation;
using morphe::arithmetic::Rational;

static std::vector<Rational> ws(std::initializer_list<long long> v) {
  std::vector<Rational> out;
  for (long long x : v) out.emplace_back(x);
  return out;
}

// A whole number drawn uniformly from lo to hi inclusive.
static long long between(calx::random::Stream& r, long long lo, long long hi) { return lo + static_cast<long long>(r.below(static_cast<std::uint64_t>(hi - lo + 1))); }

static std::vector<Rational> random_weights(calx::random::Stream& r, std::size_t n) {
  std::vector<Rational> out;
  for (std::size_t i = 0; i < n; i++) out.emplace_back(static_cast<long long>(1 + between(r, 0, 9999)), static_cast<long long>(1 + between(r, 0, 96)));
  return out;
}

static long long total(const Apportionment& a) {
  long long s = 0;
  for (long long x : a.parts) s += x;
  return s;
}

int main() {
  calx::verification::Suite s;
  const std::vector<Apportioner> all = {Apportioner::hamilton, Apportioner::jefferson, Apportioner::webster, Apportioner::adams, Apportioner::dean, Apportioner::hill};
  const std::vector<Apportioner> divisors = {Apportioner::jefferson, Apportioner::webster, Apportioner::adams, Apportioner::dean, Apportioner::hill};

  // ---- a worked example ----
  {
    const auto v = ws({100000, 80000, 30000, 20000});
    s.require("Jefferson (D'Hondt) gives 100,000, 80,000, 30,000 and 20,000 votes 4, 3, 1 and 0 of 8 seats", apportion(v, 8, Apportioner::jefferson).parts == std::vector<long long>{4, 3, 1, 0});
    bool rest = true;
    for (Apportioner m : {Apportioner::webster, Apportioner::hamilton, Apportioner::adams, Apportioner::dean, Apportioner::hill})
      rest = rest && apportion(v, 8, m).parts == std::vector<long long>{3, 3, 1, 1} && apportion(v, 8, m).tied.empty();
    s.require("Webster (Sainte-Laguë), Hamilton, Adams, Dean and Hill give them 3, 3, 1 and 1, with no tie", rest);
    s.require("the methods are found by their usual names", apportioner_named("d'hondt") == Apportioner::jefferson && apportioner_named("sainte-lague") == Apportioner::webster &&
                                                              apportioner_named("largest remainder") == Apportioner::hamilton && apportioner_named("huntington-hill") == Apportioner::hill &&
                                                              !apportioner_named("borda"));
  }

  calx::random::Stream r(20261203, 136, 20, 0);
  // ---- exactness, quota, integer quotas ----
  {
    bool exact = true, hamilton_quota = true, lower = true, upper = true, integral = true;
    for (int t = 0; t < 400; t++) {
      const std::size_t n = 1 + between(r, 0, 7);
      const auto w = random_weights(r, n);
      const long long h = between(r, static_cast<long long>(n), 60);
      for (Apportioner m : all) {
        const auto a = apportion(w, h, m);
        exact = exact && a.ok() && total(a) == h;
        for (std::size_t i = 0; i < n; i++) {
          const Rational p(a.parts[i]);
          if (m == Apportioner::jefferson && Rational(a.quota[i]) - p >= Rational(1)) lower = false;
          if (m == Apportioner::adams && p - a.quota[i] >= Rational(1)) upper = false;
        }
        if (m == Apportioner::hamilton) hamilton_quota = hamilton_quota && within_quota(a);
      }
      // weights proportional to whole parts summing to the house: every method gives those parts
      std::vector<long long> parts(n);
      long long h2 = 0;
      for (auto& p : parts) h2 += p = 1 + between(r, 0, 9);
      std::vector<Rational> w2;
      for (long long p : parts) w2.emplace_back(p * 7);
      for (Apportioner m : all) integral = integral && apportion(w2, h2, m).parts == parts;
    }
    s.require("every method gives exactly the house, on 400 random instances", exact);
    s.require("Hamilton keeps every claimant within its quota", hamilton_quota);
    s.require("Jefferson keeps every claimant at or above the floor of its quota", lower);
    s.require("Adams keeps every claimant at or below the ceiling of its quota", upper);
    s.require("where the quotas are whole numbers every method gives them", integral);
  }
  {
    std::vector<Rational> w = ws({700});
    for (int k = 0; k < 10; k++) w.emplace_back(30);
    const auto j = apportion(w, 10, Apportioner::jefferson), b = apportion(w, 10, Apportioner::webster), a = apportion(w, 20, Apportioner::adams);
    s.require("one claimant of 700 among ten of 30 takes all ten seats under Jefferson and under Webster, its quota 7", j.parts[0] == 10 && b.parts[0] == 10 && !within_quota(j) && !within_quota(b));
    s.require("and only 10 of 20 under Adams, its quota 14: divisor methods may leave quota", a.parts[0] == 10 && a.quota[0] == Rational(14) && !within_quota(a));
    const auto h = apportion(w, 10, Apportioner::hamilton);
    bool first_three = h.parts[0] == 7 && h.parts[1] == 1 && h.parts[2] == 1 && h.parts[3] == 1 && h.parts[4] == 0 && h.tied.size() == 10;
    std::vector<std::size_t> reversed;
    for (std::size_t i = w.size(); i-- > 0;) reversed.push_back(i);
    const auto hr = apportion(w, 10, Apportioner::hamilton, reversed);
    s.require("under Hamilton the ten claimants of 30 tie for the last three seats, the first three in the declared order taking them, and the tie is named", first_three);
    s.require("reversed, the last three take them", hr.parts[0] == 7 && hr.parts[10] == 1 && hr.parts[9] == 1 && hr.parts[8] == 1 && hr.parts[1] == 0 && hr.tied.size() == 10);
  }

  // ---- monotonicity ----
  {
    const auto w = ws({6, 6, 2});
    const auto a10 = apportion(w, 10, Apportioner::hamilton), a11 = apportion(w, 11, Apportioner::hamilton);
    s.require("Hamilton gives weights 6, 6 and 2 seats 4, 4, 2 at a house of 10 and 5, 5, 1 at 11: the Alabama paradox",
              a10.parts == std::vector<long long>{4, 4, 2} && a11.parts == std::vector<long long>{5, 5, 1});
    bool house = true, population = true;
    for (int t = 0; t < 200; t++) {
      const std::size_t n = 2 + between(r, 0, 6);
      const auto v = random_weights(r, n);
      const long long h = between(r, static_cast<long long>(n), 40);
      for (Apportioner m : divisors) {
        const auto x = apportion(v, h, m), y = apportion(v, h + 1, m);
        for (std::size_t i = 0; i < n; i++) house = house && y.parts[i] >= x.parts[i];
        auto u = v;
        const std::size_t i = static_cast<std::size_t>(between(r, 0, static_cast<long long>(n) - 1));
        u[i] = u[i] * Rational(static_cast<long long>(101 + between(r, 0, 99)), 100);
        const auto z = apportion(u, h, m);
        if (x.tied.empty() && z.tied.empty()) population = population && z.parts[i] >= x.parts[i];
      }
    }
    s.require("the five divisor methods never take a seat from a claimant when the house grows, on 200 random instances", house);
    s.require("nor from a claimant whose weight alone rises", population);
  }

  // ---- the order of claimants ----
  {
    bool invariant = true;
    for (int t = 0; t < 200; t++) {
      const std::size_t n = 2 + between(r, 0, 6);
      const auto w = random_weights(r, n);
      const long long h = between(r, static_cast<long long>(n), 40);
      std::vector<std::size_t> perm(n);
      for (std::size_t i = 0; i < n; i++) perm[i] = n - 1 - i;
      std::vector<Rational> pw(n);
      for (std::size_t i = 0; i < n; i++) pw[i] = w[perm[i]];
      for (Apportioner m : all) {
        const auto a = apportion(w, h, m), b = apportion(pw, h, m);
        if (!a.tied.empty()) continue;
        for (std::size_t i = 0; i < n; i++) invariant = invariant && b.parts[i] == a.parts[perm[i]];
      }
    }
    s.require("without a tie, the order in which claimants are listed changes nothing", invariant);
  }

  // ---- refusals and edges ----
  {
    s.require("Adams cannot give four claimants a seat each from three, and says so", !apportion(ws({5, 4, 3, 2}), 3, Apportioner::adams).ok() && apportion(ws({5, 4, 3, 2}), 3, Apportioner::jefferson).ok());
    s.require("a positive house over weights that are all zero is refused; a house of nought gives nothing", !apportion(ws({0, 0}), 5, Apportioner::webster).ok() && apportion(ws({0, 0}), 0, Apportioner::webster).ok());
    s.require("a negative weight is refused", !apportion({Rational(3), Rational(-1)}, 4, Apportioner::hamilton).ok());
    bool zero = true;
    for (Apportioner m : all) zero = zero && apportion(ws({5, 0, 3}), 7, m).parts[1] == 0;
    s.require("a claimant of weight nought receives nothing under every method", zero);
  }

  return s.done();
}
