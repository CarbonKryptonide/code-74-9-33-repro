// Exhaustive congruence search for the Gate 1 lift model.
#include <array>
#include <bit>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int N = 256;
using Array = std::array<int, N>;
using Bits = std::bitset<N>;

struct Domains {
    Array low{}, high{};  // Admissible values form an arithmetic progression.
};

struct System {
    std::array<Bits, N> pivot{};
    std::array<bool, N> rhs{};

    bool insert(Bits row, bool value) {
        // The low pivot is used so assignments can be recovered high to low.
        for (unsigned i = row._Find_first(); i < N; i = row._Find_first()) {
            if (pivot[i].none()) {
                pivot[i] = row;
                rhs[i] = value;
                return true;
            }
            row ^= pivot[i];
            value ^= rhs[i];
        }
        return !value;
    }
};

// Intersect each domain with the two possible residues for its next bit.
// For degree constraints, the candidate a = base + increment * bits satisfies
// the necessary Möbius congruences iff bits is a polynomial of bounded degree.
struct Split {
    Domains d[2];
    System system;
    bool consistent = true;
};

struct Evaluation {
    std::vector<int> monomials;
    std::array<Bits, N> rows{}, columns{};

    explicit Evaluation(int degree) {
        for (unsigned m = 1; m < N; ++m)
            if (std::popcount(m) <= degree) monomials.push_back(m);
        for (unsigned i = 0; i < monomials.size(); ++i) {
            for (int y = 1; y < N; ++y) {
                if ((y & monomials[i]) != monomials[i]) continue;
                rows[y].set(i);
                columns[i].set(y);
            }
        }
    }
};

Array mobius(Array a) {
    for (int step = 1; step < N; step *= 2)
        for (int y = 0; y < N; ++y)
            if (y & step) a[y] -= a[y ^ step];
    return a;
}

Array canonical_base(const Domains& d, int increment) {
    Array base = mobius(d.low);
    for (int& c : base) c &= increment - 1;
    for (int step = 1; step < N; step *= 2)
        for (int y = 0; y < N; ++y)
            if (y & step) base[y] += base[y ^ step];
    return base;
}

Split split(const Domains& d, const Evaluation& e, int increment) {
    const Array base = canonical_base(d, increment);
    Split result;
    for (int y = 0; y < N; ++y) {
        assert((d.low[y] - base[y]) % increment == 0);
        const int first = ((d.low[y] - base[y]) / increment) & 1;
        auto& same = result.d[first];
        auto& other = result.d[1 ^ first];
        same.low[y] = d.low[y];
        same.high[y] = d.high[y] - (((d.high[y] - d.low[y]) / increment) & 1) * increment;
        other.low[y] = d.low[y] + increment;
        other.high[y] = same.high[y] + (same.high[y] < d.high[y] ? increment : -increment);
        if (other.low[y] > other.high[y]) {
            if (!result.system.insert(e.rows[y], first)) {
                result.consistent = false;
                return result;
            }
            // An impossible bit is already excluded by the system.
            other.low[y] = same.low[y];
            other.high[y] = same.high[y];
        }
    }
    return result;
}

std::pair<Bits, std::vector<Bits>> affine_space(const System& s, const Evaluation& e) {
    std::vector<Bits> generators;
    Bits constant;
    Array free{};
    unsigned count = e.monomials.size();
    for (unsigned i = 0; i < count; ++i) {
        if (s.pivot[i].none()) {
            free[generators.size()] = i;
            generators.emplace_back();
        }
    }
    for (int k = -1; k < static_cast<int>(generators.size()); ++k) {
        Bits coeffs, values;
        if (k >= 0) coeffs.set(free[k]);
        for (int i = count - 1; i >= 0; --i) {
            if (s.pivot[i].any())
                coeffs[i] = ((s.pivot[i] & coeffs).count() & 1) ^ (k == -1 && s.rhs[i]);
            if (coeffs[i]) values ^= e.columns[i];
        }
        if (k == -1) constant = values;
        else generators[k] = values;
    }
    return {constant, generators};
}

Domains select(const Split& s, const Bits& mask) {
    Domains d;
    for (int y = 0; y < N; ++y) {
        d.low[y] = s.d[mask[y]].low[y];
        d.high[y] = s.d[mask[y]].high[y];
    }
    return d;
}

// Each inversion bound is a linear function of the next-bit evaluation mask.
struct Bound {
    int base = 0;
    std::vector<std::pair<int, Bits>> terms;

    void add(int y, int a, int b) {
        base += a;
        int change = b - a;
        if (change == 0) return;
        for (auto& [delta, mask] : terms)
            if (delta == change) {
                mask.set(y);
                return;
            }
        terms.push_back({change, Bits{}.set(y)});
    }

    int operator()(const Bits& mask) const {
        int value = base;
        for (const auto& [delta, domain] : terms)
            value += delta * static_cast<int>((mask & domain).count());
        return value;
    }
};

struct InverseBounds {
    Bound low, high;

    InverseBounds(const Split& s, unsigned deleted, int parity) {
        for (unsigned y = 0; y < N; ++y) {
            if ((std::popcount(y & deleted) & 1) != parity) continue;
            int w_low[2], w_high[2];
            for (int i = 0; i < 2; ++i) {
                w_low[i] = 34 - 2 * s.d[i].high[y];
                w_high[i] = 34 - 2 * s.d[i].low[y];
            }
            low.add(y, w_low[0], w_low[1]);
            high.add(y, w_high[0], w_high[1]);
        }
    }

};

// At modulus 16 the only remaining freedom is a change of 16 at
// individual weights. Use the 37 high-degree Möbius checks directly on
// those changes, keeping only spectra satisfying all checks mod 32.
struct LastDigit {
    struct Check {
        Bits support, positive, negative;
        int constant;
    };
    Bits unknown, toggle;
    std::vector<Check> checks;

    explicit LastDigit(const Split& s) {
        for (int y = 1; y < N; ++y) {
            const bool left = s.d[0].high[y] != s.d[0].low[y];
            const bool right = s.d[1].high[y] != s.d[1].low[y];
            unknown[y] = left;
            toggle[y] = left != right;
        }
        for (unsigned y = 1; y < N; ++y) {
            if (std::popcount(y) < 6) continue;
            Check check{};
            for (unsigned sub = y;; sub = (sub - 1) & y) {
                const int sign = std::popcount(y ^ sub) & 1 ? -1 : 1;
                check.constant += sign * s.d[0].low[sub];
                check.support[sub] = (unknown | toggle)[sub];
                const int change = sign * (s.d[1].low[sub] - s.d[0].low[sub]);
                assert(change == -8 || change == 0 || change == 8);
                if (change == 8) check.positive.set(sub);
                if (change == -8) check.negative.set(sub);
                if (sub == 0) break;
            }
            checks.push_back(check);
        }
    }

    uint64_t emit(const Split& s, const Bits& choices) const {
        const Bits free_points = unknown ^ (toggle & choices);
        System system;
        for (const auto& row : checks) {
            const int c = row.constant + 8 * (static_cast<int>((row.positive & choices).count())
                                             - static_cast<int>((row.negative & choices).count()));
            assert(c % 16 == 0);
            if (!system.insert(row.support & free_points, (c / 16) & 1)) return 0;
        }
        std::vector<int> free;
        for (unsigned y = free_points._Find_first(); y < N; y = free_points._Find_next(y))
            if (system.pivot[y].none()) free.push_back(y);
        assert(free.size() < 63);
        for (uint64_t i = 0; i < (uint64_t{1} << free.size()); ++i) {
            Bits mask;
            for (unsigned j = 0; j < free.size(); ++j) mask[free[j]] = (i >> j) & 1;
            for (int y = N - 1; y >= 1; --y)
                if (system.pivot[y].any())
                    mask[y] = ((mask & system.pivot[y]).count() & 1) ^ system.rhs[y];
            std::cout << "S";
            for (int y = 0; y < N; ++y)
                std::cout << ' ' << s.d[choices[y]].low[y] + 16 * mask[y];
            std::cout << '\n';
        }
        return uint64_t{1} << free.size();
    }
};

int main() {
    int deleted, case_count;
    if (!(std::cin >> deleted >> case_count)) return 1;
    Evaluation degree3(3), degree4(4);
    for (int q = 0; q < case_count; ++q) {
        Domains d;
        for (int& value : d.low) std::cin >> value;
        for (int& value : d.high) std::cin >> value;
        uint64_t mod8 = 0, mod16 = 0, inverse = 0, spectra = 0;
        const Split s8 = split(d, degree3, 4);
        if (s8.consistent) {
            auto [bits8, free8] = affine_space(s8.system, degree3);
            assert(free8.size() < 63);
            for (uint64_t i = 0; i < (uint64_t{1} << free8.size()); ++i) {
                if (i) bits8 ^= free8[std::countr_zero(i)];
                ++mod8;
                const Split s16 = split(select(s8, bits8), degree4, 8);
                if (!s16.consistent) continue;
                auto [bits16, free16] = affine_space(s16.system, degree4);
                assert(free16.size() < 63);
                const InverseBounds even(s16, deleted, 0), odd(s16, deleted, 1);
                const LastDigit last(s16);
                for (uint64_t k = 0; k < (uint64_t{1} << free16.size()); ++k) {
                    if (k) bits16 ^= free16[std::countr_zero(k)];
                    ++mod16;
                    const int low = even.low(bits16), high = even.high(bits16);
                    if (low > 256 || high < 0) continue;
                    const int odd_low = odd.low(bits16), odd_high = odd.high(bits16);
                    const auto contains = [](int a, int b, int v) {
                        return a <= v && v <= b && (v - a) % 32 == 0;
                    };
                    if (!((contains(low, high, 0) || contains(low, high, 256))
                          && contains(odd_low, odd_high, 0))
                        && !(contains(low, high, 128) &&
                             (contains(odd_low, odd_high, 128) ||
                              contains(odd_low, odd_high, -128)))) continue;
                    ++inverse;
                    spectra += last.emit(s16, bits16);
                }
            }
        }
        std::cout << q << ' ' << mod8 << ' ' << mod16 << ' ' << inverse << ' ' << spectra;
        std::cout << std::endl;
    }
    std::cout << "ENUMERATED" << std::endl;
}
