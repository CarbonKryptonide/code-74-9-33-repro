// Bounded, exact enumeration of normalized odd rows extending a fixed D_7.
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <vector>

using Word = std::uint64_t;

int main() {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    int left_bits, right_bits, parity, output_limit;
    double time_limit;
    if (!(std::cin >> left_bits >> right_bits >> parity >> output_limit >> time_limit) ||
        left_bits < 0 || left_bits > 22 || right_bits < 1 || right_bits > 16 ||
        (parity != 0 && parity != 1)) {
        return 1;
    }
    const unsigned left_count = 1U << left_bits;
    const unsigned right_count = 1U << right_bits;
    const unsigned blocks = (right_count + 63) / 64;
    const unsigned levels = right_bits + 2;
    struct Constraint {
        unsigned left, right;
        int parity_bit, threshold;
    };
    std::vector<Constraint> constraints(128);
    std::vector<Word> allowed(constraints.size() * 2 * levels * blocks);
    for (unsigned y = 0; y < constraints.size(); ++y) {
        auto& c = constraints[y];
        if (!(std::cin >> c.left >> c.right >> c.parity_bit >> c.threshold)) return 1;
        for (unsigned lp = 0; lp < 2; ++lp) {
            Word* base = allowed.data() + (2 * y + lp) * levels * blocks;
            for (unsigned r = 0; r < right_count; ++r) {
                const unsigned p = (std::popcount(r) + lp + parity + c.parity_bit) & 1;
                const unsigned distance = std::popcount(c.right ^ r) + p;
                base[distance * blocks + r / 64] |= Word{1} << (r % 64);
            }
            for (int i = right_bits; i >= 0; --i) {
                for (unsigned block = 0; block < blocks; ++block) {
                    base[i * blocks + block] |= base[(i + 1) * blocks + block];
                }
            }
        }
    }

    struct Active {
        int threshold;
        const Word* words;
    };
    std::vector<Active> active;
    active.reserve(constraints.size());
    unsigned left_examined = 0;
    int emitted = 0;
    bool capped = false;
    for (; left_examined < left_count; ++left_examined) {
        if (std::chrono::duration<double>(Clock::now() - start).count() >= time_limit) break;
        // Traverse the full left domain in a deterministic permuted order.
        const unsigned l = (left_examined * 2654435761U + 0x1A11U) & (left_count - 1);
        const unsigned lp = std::popcount(l) & 1;
        active.clear();
        bool possible = true;
        for (unsigned y = 0; y < constraints.size(); ++y) {
            const auto& c = constraints[y];
            const int t = c.threshold - std::popcount(l ^ c.left);
            if (t <= 0) continue;
            if (t >= static_cast<int>(levels)) {
                possible = false;
                break;
            }
            active.push_back({t, allowed.data() + ((2 * y + lp) * levels + t) * blocks});
        }
        if (!possible) continue;
        std::stable_sort(active.begin(), active.end(), [](auto a, auto b) {
            return a.threshold > b.threshold;
        });
        for (unsigned block = 0; block < blocks; ++block) {
            Word matches = ~Word{0};
            for (const auto& c : active) {
                matches &= c.words[block];
                if (!matches) break;
            }
            while (matches) {
                const unsigned r = 64 * block + std::countr_zero(matches);
                matches &= matches - 1;
                if (r >= right_count) continue;
                const unsigned p = (std::popcount(r) + lp + parity) & 1;
                std::cout << "S " << l << ' ' << r << ' ' << p << '\n';
                if (++emitted == output_limit) {
                    capped = true;
                    break;
                }
            }
            if (capped) break;
        }
        if (capped) break;
    }
    std::cout << "COUNT " << emitted << ' ' << left_examined << ' ' << left_count << ' '
              << (left_examined == left_count ? "complete" : capped ? "output_cap" : "time_cap")
              << '\n';
}
