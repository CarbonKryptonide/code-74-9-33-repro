// Exact Walsh/Mobius search for length-75 binary lifts with a weight-34 word.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

constexpr int N = 256;
constexpr int mass = 34;
using Array = std::array<int, N>;
using Bits = std::bitset<N>;

struct Domains {
    Array low{}, high{};  // Admissible values form an arithmetic progression.
};

// Gray order on each chunk, with recursive splitting for arbitrary dimensions.
template<class Visit>
bool enumerate(Bits mask, const std::vector<Bits>& generators, size_t length,
               const Visit& visit) {
    if (length >= 64)
        return enumerate(mask, generators, length - 1, visit)
            || enumerate(mask ^ generators[length - 1], generators, length - 1, visit);
    for (uint64_t i = 0; i < (uint64_t{1} << length); ++i) {
        if (i) mask ^= generators[std::countr_zero(i)];
        if (visit(mask)) return true;
    }
    return false;
}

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

    InverseBounds(const Split& s, unsigned parity_mask, int parity) {
        for (unsigned y = 0; y < N; ++y) {
            if ((std::popcount(y & parity_mask) & 1) != parity) continue;
            int w_low[2], w_high[2];
            for (int i = 0; i < 2; ++i) {
                w_low[i] = mass - 2 * s.d[i].high[y];
                w_high[i] = mass - 2 * s.d[i].low[y];
            }
            low.add(y, w_low[0], w_low[1]);
            high.add(y, w_high[0], w_high[1]);
        }
    }

};

bool contains(int low, int high, int value) {
    return low <= value && value <= high && (value - low) % 32 == 0;
}

int floor_div128(int n) {
    return n >= 0 ? n / 128 : -((-n + 127) / 128);
}

bool joint_bound(int low, int high, int odd_low, int odd_high, bool projective,
                 bool coincident) {
    if (coincident) {
        // c = 0 makes the even projection equal to 256*x_0, with no odd part.
        const int x0 = (std::max(0, low) + 255) / 256;
        return x0 <= (projective ? 1 : mass) && contains(low, high, 256 * x0);
    }
    if (projective)
        return ((contains(low, high, 0) || contains(low, high, 256))
                && contains(odd_low, odd_high, 0))
            || (contains(low, high, 128) && (contains(odd_low, odd_high, 128)
                                           || contains(odd_low, odd_high, -128)));
    if (low % 32 || odd_low % 32) return false;
    const int min_sum = std::max(0, -floor_div128(-low));
    const int max_sum = std::min(mass, floor_div128(high));
    const int min_diff = -floor_div128(-odd_low);
    const int max_diff = floor_div128(odd_high);
    // For each parity, the largest proposed x_0+x_c gives the widest
    // interval for x_0-x_c. The two sums must have the same parity.
    for (int sum = max_sum; sum >= min_sum && sum >= max_sum - 1; --sum) {
        int diff = std::max(-sum, min_diff);
        if ((sum - diff) % 2 != 0) ++diff;
        if (diff <= std::min(sum, max_diff)) return true;
    }
    return false;
}

struct Stats {
    uint64_t mod8 = 0, mod16 = 0, mod32_checks = 0, spectra = 0, third_value_spectra = 0;
    std::map<int, uint64_t> histogram;
    uint64_t energy_nodes = 0, energy_pruned = 0, energy_internal_pruned = 0;
    Array witness{};
    bool projective;
    bool timed_out = false;
    std::chrono::steady_clock::time_point deadline;

    Stats(bool binary, double limit): projective(binary),
        deadline(std::chrono::steady_clock::now()
                 + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                     std::chrono::duration<double>(limit))) {}

    bool expired() {
        timed_out = std::chrono::steady_clock::now() >= deadline;
        return timed_out;
    }

    bool record(const Array& a, bool third_value) {
        if ((spectra & 4095) == 0 && expired()) return true;
        ++spectra;
        third_value_spectra += third_value;
        Array w{};
        int energy = 0;
        for (int y = 0; y < N; ++y) {
            w[y] = mass - 2 * a[y];
            energy += w[y] * w[y];
        }
        ++histogram[energy];
        if (projective && energy != N * mass) return false;
        for (int step = 1; step < N; step *= 2)
            for (int y = 0; y < N; ++y)
                if (!(y & step)) {
                    const int plus = w[y] + w[y | step];
                    w[y | step] = w[y] - w[y | step];
                    w[y] = plus;
                }
        int size = 0;
        for (int value : w) {
            if (value < 0 || value % N || (projective && value > N)) return false;
            size += value / N;
        }
        assert(size == mass);
        for (int y = 0; y < N; ++y) witness[y] = w[y] / N;
        return true;
    }
};

// At an assigned prefix, every y whose remaining generator coefficients
// vanish has picked its mod-16 residue. Charge its cheapest admissible
// energy, retaining all a = low + 16*k through high (including k=2).
// The other y initially pay the smaller of the two residue costs.
int least_energy(const Domains& d, int y) {
    int best = mass * mass;
    for (int a = d.low[y]; a <= d.high[y]; a += 16) {
        const int w = mass - 2 * a;
        best = std::min(best, w * w);
    }
    return best;
}

struct EnergySearch {
    std::vector<Bits> generators;
    std::vector<Bound> charges;
    int minimum = 0;

    EnergySearch(const Split& s, std::vector<Bits> basis)
        : generators(std::move(basis)), charges(generators.size() + 1) {
        Array first{}, second{}, order{};
        for (int y = 0; y < N; ++y) {
            first[y] = least_energy(s.d[0], y);
            second[y] = least_energy(s.d[1], y);
            order[y] = y;
        }
        // Pick independent high-cost evaluations as early branching variables.
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            return std::abs(first[a] - second[a]) > std::abs(first[b] - second[b]);
        });
        unsigned pivot = 0;
        for (int y : order) {
            unsigned k = pivot;
            while (k < generators.size() && !generators[k][y]) ++k;
            if (k == generators.size()) continue;
            std::swap(generators[k], generators[pivot]);
            for (k = pivot + 1; k < generators.size(); ++k)
                if (generators[k][y]) generators[k] ^= generators[pivot];
            ++pivot;
        }
        assert(pivot == generators.size());
        for (int y = 0; y < N; ++y) {
            int free_until = generators.size();
            while (free_until && !generators[free_until - 1][y]) --free_until;
            // The residue at y becomes fixed precisely at this depth.
            const int cheapest = std::min(first[y], second[y]);
            minimum += cheapest;
            charges[free_until].add(y, first[y] - cheapest, second[y] - cheapest);
        }
    }

    template<class Visit>
    bool search(size_t depth, const Bits& mask, int lower, Stats& stats, const Visit& visit) {
        if ((stats.energy_nodes++ & 65535) == 0 && stats.expired()) return true;
        lower += charges[depth](mask);
        // This includes w_0^2. Binary multiplicities require energy 256*34.
        if (lower > N * mass) {
            ++stats.energy_pruned;
            stats.energy_internal_pruned += depth < generators.size();
            return false;
        }
        if (depth == generators.size()) return visit(mask);
        return search(depth + 1, mask, lower, stats, visit)
            || search(depth + 1, mask ^ generators[depth], lower, stats, visit);
    }
};

// The mod-32 congruences constrain the parity of the a_y increments of 16.
// When a mod-16 domain is low, low+16, low+32, a zero bit leaves both
// low and low+32. Enumerate that last binary choice separately.
struct LastDigit {
    struct Check {
        Bits support, positive, negative;
        int constant;
    };
    Bits unknown, toggle, wide[2];
    std::vector<Check> checks;

    explicit LastDigit(const Split& s) {
        for (int y = 1; y < N; ++y) {
            const int span_left = s.d[0].high[y] - s.d[0].low[y];
            const int span_right = s.d[1].high[y] - s.d[1].low[y];
            assert(span_left == 0 || span_left == 16 || span_left == 32);
            assert(span_right == 0 || span_right == 16 || span_right == 32);
            wide[0][y] = span_left == 32;
            wide[1][y] = span_right == 32;
            const bool left = span_left != 0;
            const bool right = span_right != 0;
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

    bool visit(const Split& s, const Bits& choices, Stats& stats) const {
        const Bits free_points = unknown ^ (toggle & choices);
        System system;
        for (const auto& row : checks) {
            const int c = row.constant + 8 * (static_cast<int>((row.positive & choices).count())
                                             - static_cast<int>((row.negative & choices).count()));
            assert(c % 16 == 0);
            if (!system.insert(row.support & free_points, (c / 16) & 1)) return false;
        }
        std::vector<Bits> free;
        for (unsigned y = free_points._Find_first(); y < N; y = free_points._Find_next(y))
            if (system.pivot[y].none()) free.push_back(Bits{}.set(y));
        const Bits wide_points = (~choices & wide[0]) | (choices & wide[1]);
        return enumerate({}, free, free.size(), [&](Bits mask) {
            for (int y = N - 1; y >= 1; --y)
                if (system.pivot[y].any())
                    mask[y] = ((mask & system.pivot[y]).count() & 1) ^ system.rhs[y];
            Array domain_base{};
            for (int y = 0; y < N; ++y)
                domain_base[y] = s.d[choices[y]].low[y] + 16 * mask[y];
            const Bits third = wide_points & ~mask;
            if (third.none()) return stats.record(domain_base, false);
            std::vector<Bits> high;
            for (unsigned y = third._Find_first(); y < N; y = third._Find_next(y))
                high.push_back(Bits{}.set(y));
            return enumerate({}, high, high.size(), [&](const Bits& mask32) {
                Array a = domain_base;
                for (unsigned y = mask32._Find_first(); y < N; y = mask32._Find_next(y))
                    a[y] += 32;
                return stats.record(a, mask32.any());
            });
        });
    }
};

int main(int argc, char** argv) {
    const bool full = argc == 2 && std::string(argv[1]) == "--full";
    if (argc != 1 && !full) return 1;
    int parity_mask, projective;
    double limit;
    if (!(std::cin >> parity_mask >> projective >> limit) || parity_mask < 0 || parity_mask >= N
            || (projective != 0 && projective != 1) || !(limit > 0)) return 1;
    Domains d2;
    for (int& value : d2.low) std::cin >> value;
    for (int& value : d2.high) std::cin >> value;
    if (!std::cin || d2.low[0] != 0 || d2.high[0] != 0) return 1;
    for (int y = 0; y < N; ++y) {
        if (d2.low[y] < 0 || d2.high[y] > mass || d2.high[y] < d2.low[y]
            || (d2.high[y] - d2.low[y]) % 2
            || d2.low[y] % 2 != (std::popcount(static_cast<unsigned>(y & parity_mask)) % 2))
            return 1;
    }
    Array fixed_mod4{};
    for (int& fixed : fixed_mod4) std::cin >> fixed;
    if (!std::cin) return 1;
    const auto cpu_start = std::clock();
    Stats stats(projective, limit);
    Evaluation degree2(2), degree3(3), degree4(4);
    const Array base2 = canonical_base(d2, 2);
    Split s4 = split(d2, degree2, 2);
    // The even-subcode basis gets explicit a_y == b_y (mod 4) constraints.
    for (int y = 1; y < N; ++y) {
        const int value = fixed_mod4[y];
        if (value == -1) continue;
        if (value < 0 || value >= 4 || (value - base2[y]) % 2 != 0) return 1;
        const int bit = ((value - base2[y]) / 2) & 1;
        if (!s4.system.insert(degree2.rows[y], bit)) s4.consistent = false;
    }
    uint64_t quadratic_cases = 0;
    bool found = false;
    if (s4.consistent) {
      auto [bits4, free4] = affine_space(s4.system, degree2);
      found = enumerate(bits4, free4, free4.size(), [&](const Bits& mask4) {
        ++quadratic_cases;
        if (stats.expired()) return true;
        const Domains d = select(s4, mask4);
        const Split s8 = split(d, degree3, 4);
        if (!s8.consistent) return false;
        auto [bits8, free8] = affine_space(s8.system, degree3);
        return enumerate(bits8, free8, free8.size(), [&](const Bits& mask8) {
            ++stats.mod8;
            if ((stats.mod8 & 63) == 0 && stats.expired()) return true;
            const Split s16 = split(select(s8, mask8), degree4, 8);
            if (!s16.consistent) return false;
            auto [bits16, free16] = affine_space(s16.system, degree4);
            const InverseBounds even(s16, parity_mask, 0), odd(s16, parity_mask, 1);
            const LastDigit last(s16);
            const auto visit = [&](const Bits& mask16) {
                ++stats.mod16;
                if ((stats.mod16 & 4095) == 0 && stats.expired()) return true;
                const int low = even.low(mask16), high = even.high(mask16);
                const int max_projection = projective ? 256 : 128 * mass * (parity_mask ? 1 : 2);
                if (low > max_projection || high < 0) return false;
                if (!joint_bound(low, high, odd.low(mask16), odd.high(mask16), projective,
                                 parity_mask == 0))
                    return false;
                ++stats.mod32_checks;
                return last.visit(s16, mask16, stats);
            };
            if (projective && !full) {
                EnergySearch search(s16, std::move(free16));
                return search.search(0, bits16, search.minimum, stats, visit);
            }
            return enumerate(bits16, free16, free16.size(), visit);
        });
      });
    }
    const double cpu_seconds = static_cast<double>(std::clock() - cpu_start) / CLOCKS_PER_SEC;
    std::cout << "CPU " << std::setprecision(10) << cpu_seconds << '\n'
              << "COUNTS " << quadratic_cases << ' ' << stats.mod8 << ' ' << stats.mod16
              << ' ' << stats.mod32_checks << ' ' << stats.spectra << ' '
              << stats.third_value_spectra << '\n';
    if (!full) std::cout << "PRUNE energy_nodes=" << stats.energy_nodes
                         << " energy_pruned=" << stats.energy_pruned
                         << " energy_internal_pruned=" << stats.energy_internal_pruned << '\n';
    for (const auto& [energy, count] : stats.histogram)
        std::cout << "ENERGY " << energy << ' ' << count << '\n';
    if (found && !stats.timed_out) {
        std::cout << "WITNESS";
        for (int value : stats.witness) std::cout << ' ' << value;
        std::cout << '\n';
    }
    std::cout << (stats.timed_out ? "TIMEOUT" : found ? "SAT" : "UNSAT") << '\n';
}
