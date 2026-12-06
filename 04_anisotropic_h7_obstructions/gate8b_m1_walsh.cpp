// Gate 8B Stage A: Exact 4x16 V2_perp-coset Walsh-slack 1-row solver for Kurz M1.
// Proves exact 1-row UNSAT (or outputs all exact 1-row extensions) for any
// projective doubly-even [75,7,36]_2 code with w_max = 60 whose 4 missing AG(6,2)
// points form an affine 2-flat Q = q0 + V2 (total Parseval g^2-slack = 16).
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>

using namespace std;

struct Sol16 {
    int slack;
    array<int8_t, 16> S; // S_c(a) in {-4,-2,0,2,4}, S[0]==0
};

static inline int popcnt(int x) { return __builtin_popcount(x); }

static void solve_coset(const array<int, 16>& ells, const array<int, 16>& u_reps,
                        const array<int, 16>& M, vector<Sol16>& out) {
    int8_t sig[16][16];
    for (int i = 0; i < 16; ++i)
        for (int a = 0; a < 16; ++a)
            sig[i][a] = (popcnt(ells[i] & u_reps[a]) & 1) ? -1 : 1;

    array<int, 16> ord;
    iota(ord.begin(), ord.end(), 0);
    sort(ord.begin(), ord.end(), [&](int x, int y) {
        if (M[x] == 0 && M[y] != 0) return true;
        if (M[y] == 0 && M[x] != 0) return false;
        return M[x] > M[y];
    });
    int suf_max[17];
    suf_max[16] = 0;
    for (int k = 15; k >= 0; --k) suf_max[k] = suf_max[k + 1] + M[ord[k]];

    array<int, 16> cur_sum{};
    auto dfs = [&](auto& self, int k, int slack) -> void {
        if (abs(cur_sum[0]) > suf_max[k]) return;
        if (k == 16) {
            if (cur_sum[0] != 0) return;
            Sol16 sol;
            sol.slack = slack;
            sol.S[0] = 0;
            for (int a = 1; a < 16; ++a) {
                int v = cur_sum[a];
                if (v != 0 && v != 8 && v != -8 && v != 16 && v != -16) return;
                sol.S[a] = static_cast<int8_t>(v / 4);
            }
            out.push_back(sol);
            return;
        }
        int i = ord[k];
        int m = M[i];
        int rem = 16 - slack;
        for (int val = -m; val <= m; val += 2) {
            int ds = m * m - val * val;
            if (ds > rem) continue;
            if (abs(cur_sum[0] + sig[i][0] * val) > suf_max[k + 1]) continue;
            bool ok = true;
            int lim = 16 + suf_max[k + 1];
            for (int a = 1; a < 16; ++a) {
                int nv = cur_sum[a] + sig[i][a] * val;
                if (nv > lim || nv < -lim) {
                    ok = false;
                    break;
                }
            }
            if (!ok) continue;
            for (int a = 0; a < 16; ++a) cur_sum[a] += sig[i][a] * val;
            self(self, k + 1, slack + ds);
            for (int a = 0; a < 16; ++a) cur_sum[a] -= sig[i][a] * val;
        }
    };
    dfs(dfs, 0, 0);
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    array<int, 4> V2, creps;
    array<int, 16> V2p, ureps;
    for (int i = 0; i < 4; ++i) cin >> V2[i];
    for (int i = 0; i < 16; ++i) cin >> V2p[i];
    for (int i = 0; i < 4; ++i) cin >> creps[i];
    for (int i = 0; i < 16; ++i) cin >> ureps[i];

    set<array<int8_t, 4>> valid4;
    for (int mask = 0; mask < 16; ++mask) {
        array<int8_t, 4> s{};
        for (int c = 0; c < 4; ++c) {
            int acc = 0;
            for (int vi = 0; vi < 4; ++vi) {
                int fv = ((mask >> vi) & 1) ? 1 : -1;
                int sgn = (popcnt(creps[c] & V2[vi]) & 1) ? -1 : 1;
                acc += sgn * fv;
            }
            s[c] = static_cast<int8_t>(acc);
        }
        valid4.insert(s);
    }

    int ncases;
    if (!(cin >> ncases)) return 1;
    auto t_start = chrono::steady_clock::now();
    for (int t = 0; t < ncases; ++t) {
        int cid;
        cin >> cid;
        array<int, 64> Mb;
        for (int i = 0; i < 64; ++i) cin >> Mb[i];
        auto t0 = chrono::steady_clock::now();
        vector<Sol16> sols[4];
        for (int c = 0; c < 4; ++c) {
            array<int, 16> ells, mc;
            for (int i = 0; i < 16; ++i) {
                ells[i] = creps[c] ^ V2p[i];
                mc[i] = Mb[ells[i]];
            }
            solve_coset(ells, ureps, mc, sols[c]);
        }
        auto two_mask = [](const Sol16& s) -> uint32_t {
            uint32_t m = 0;
            for (int a = 1; a < 16; ++a)
                if (abs(s.S[a]) == 2) m |= (1u << a);
            return m;
        };
        auto four_mask = [](const Sol16& s) -> uint32_t {
            uint32_t m = 0;
            for (int a = 1; a < 16; ++a)
                if (abs(s.S[a]) == 4) m |= (1u << a);
            return m;
        };
        unordered_map<uint32_t, vector<int>> by_m[4];
        for (int c = 0; c < 4; ++c)
            for (int i = 0; i < static_cast<int>(sols[c].size()); ++i)
                by_m[c][two_mask(sols[c][i])].push_back(i);

        long long hits = 0;
        for (auto& [m2, v0] : by_m[0]) {
            if (!by_m[1].count(m2) || !by_m[2].count(m2) || !by_m[3].count(m2)) continue;
            auto& v1 = by_m[1][m2];
            auto& v2 = by_m[2][m2];
            auto& v3 = by_m[3][m2];
            uint32_t all15 = ((1u << 16) - 2) ^ m2;
            unordered_map<uint32_t, vector<int>> f2_map, f3_map;
            for (int i : v2) f2_map[four_mask(sols[2][i])].push_back(i);
            for (int i : v3) f3_map[four_mask(sols[3][i])].push_back(i);
            for (int i0 : v0) {
                uint32_t f0 = four_mask(sols[0][i0]);
                int sl0 = sols[0][i0].slack;
                for (int i1 : v1) {
                    int sl01 = sl0 + sols[1][i1].slack;
                    if (sl01 > 16) continue;
                    uint32_t f1 = four_mask(sols[1][i1]);
                    if (f0 & f1) continue;
                    uint32_t rem_f = all15 ^ f0 ^ f1;
                    for (auto& [f2, idx2s] : f2_map) {
                        if (f2 & ~rem_f) continue;
                        uint32_t f3 = rem_f ^ f2;
                        auto it3 = f3_map.find(f3);
                        if (it3 == f3_map.end()) continue;
                        for (int i2 : idx2s) {
                            int need3 = 16 - sl01 - sols[2][i2].slack;
                            if (need3 < 0) continue;
                            for (int i3 : it3->second) {
                                if (sols[3][i3].slack != need3) continue;
                                bool ok = true;
                                for (int a = 1; a < 16; ++a) {
                                    array<int8_t, 4> tup = {
                                        sols[0][i0].S[a], sols[1][i1].S[a],
                                        sols[2][i2].S[a], sols[3][i3].S[a]};
                                    if (!valid4.count(tup)) {
                                        ok = false;
                                        break;
                                    }
                                }
                                if (ok) ++hits;
                            }
                        }
                    }
                }
            }
        }
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        cout << "CASE " << cid << " COSET_SOLS "
             << sols[0].size() << " " << sols[1].size() << " "
             << sols[2].size() << " " << sols[3].size()
             << " HITS " << hits << " SEC " << dt << "\n";
    }
    double tot = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
    cout << "TOTAL_SEC " << tot << "\n";
    return 0;
}
