// Gate 8B Constructive Lottery: 28-core OpenMP C++ Simulated Annealing
// over all surviving real doubly-even [75,7,36]_2 seeds (max_mult <= 2).
// Searches for 1-row extensions r in H^perp with w(r+H) >= 34 and w(r) == 2 (mod 4),
// and whenever >= 2 distinct cosets are found for a seed H, checks ALL pairs (r1, r2)
// for a valid projective [75,9,34]_2 (equivalently [74,9,33]_2 / [78,9,36]_2) code!
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static inline int popcnt(uint64_t a, uint64_t b) {
    return __builtin_popcountll(a) + __builtin_popcountll(b);
}

struct Seed {
    int id;
    int max_mult;
    int w_max;
    array<int, 75> cols; // each col in 1..127
};

struct Result {
    int id;
    int max_mult;
    int w_max;
    int best_min_wt;
    int best_pen;
    int unique_1row;
    bool found_2row;
    array<uint64_t, 2> r1{}, r2{};
};

static Result scan_seed(const Seed& sd, int restarts, int steps) {
    // Build 7x75 generator rows from cols[0..74]
    array<uint64_t, 7> lo{}, hi{};
    int G[7][75];
    for (int i = 0; i < 7; ++i) {
        uint64_t a = 0, b = 0;
        for (int j = 0; j < 75; ++j) {
            int bit = (sd.cols[j] >> i) & 1;
            G[i][j] = bit;
            if (bit) {
                if (j < 64) a |= (1ULL << j);
                else b |= (1ULL << (j - 64));
            }
        }
        lo[i] = a; hi[i] = b;
    }
    array<pair<uint64_t, uint64_t>, 128> cws;
    for (int mask = 0; mask < 128; ++mask) {
        uint64_t a = 0, b = 0;
        for (int i = 0; i < 7; ++i)
            if ((mask >> i) & 1) { a ^= lo[i]; b ^= hi[i]; }
        cws[mask] = {a, b};
    }
    // Track repeated column pairs (mult == 2) for projectivity check
    vector<pair<int, int>> dup_pairs;
    for (int j = 0; j < 75; ++j)
        for (int k = j + 1; k < 75; ++k)
            if (sd.cols[j] == sd.cols[k]) dup_pairs.push_back({j, k});

    // RREF for dual basis H^perp (dim 68)
    vector<int> pivs;
    int rr = 0;
    for (int c = 0; c < 75 && rr < 7; ++c) {
        int f = -1;
        for (int i = rr; i < 7; ++i) if (G[i][c]) { f = i; break; }
        if (f == -1) continue;
        for (int j = 0; j < 75; ++j) swap(G[rr][j], G[f][j]);
        for (int i = 0; i < 7; ++i)
            if (i != rr && G[i][c])
                for (int j = 0; j < 75; ++j) G[i][j] ^= G[rr][j];
        pivs.push_back(c);
        ++rr;
    }
    vector<bool> is_piv(75, false);
    for (int p : pivs) is_piv[p] = true;
    vector<pair<uint64_t, uint64_t>> dual_basis;
    for (int fc = 0; fc < 75; ++fc) if (!is_piv[fc]) {
        uint64_t a = 0, b = 0;
        auto setbit = [&](int j) { if (j < 64) a |= (1ULL << j); else b |= (1ULL << (j - 64)); };
        setbit(fc);
        for (int i = 0; i < 7; ++i) if (G[i][fc]) setbit(pivs[i]);
        dual_basis.push_back({a, b});
    }
    // Even-weight dual basis (dim 67)
    vector<pair<uint64_t, uint64_t>> even_basis;
    pair<uint64_t, uint64_t> odd_piv = {0, 0};
    bool has_odd = false;
    for (auto v : dual_basis) {
        if (popcnt(v.first, v.second) % 2 == 0) even_basis.push_back(v);
        else if (!has_odd) { odd_piv = v; has_odd = true; }
        else even_basis.push_back({v.first ^ odd_piv.first, v.second ^ odd_piv.second});
    }

    auto eval_vec = [&](uint64_t a, uint64_t b) -> pair<int, int> {
        int pen = 0, mn = 75;
        for (int i = 0; i < 128; ++i) {
            int w = popcnt(a ^ cws[i].first, b ^ cws[i].second);
            if (w < mn) mn = w;
            if (w < 34) pen += (34 - w) * (34 - w);
        }
        return {pen, mn};
    };

    mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (uint64_t)(sd.id + 1) * 1000003ULL);
    int best_min = 0, best_pen = 1e9;
    set<pair<uint64_t, uint64_t>> uniq_cosets;
    vector<pair<uint64_t, uint64_t>> coset_list;

    int nb = (int)even_basis.size();
    for (int r = 0; r < restarts; ++r) {
        uint64_t xa = 0, xb = 0;
        for (int i = 0; i < nb; ++i)
            if (rng() & 1) { xa ^= even_basis[i].first; xb ^= even_basis[i].second; }
        if (popcnt(xa, xb) % 4 != 2) {
            for (int i = 0; i < nb; ++i) {
                if (popcnt(xa ^ even_basis[i].first, xb ^ even_basis[i].second) % 4 == 2) {
                    xa ^= even_basis[i].first; xb ^= even_basis[i].second;
                    break;
                }
            }
        }
        auto [pen, mn] = eval_vec(xa, xb);
        for (int s = 0; s < steps && pen > 0; ++s) {
            int i1 = (int)(rng() % nb);
            uint64_t na = xa ^ even_basis[i1].first, nb2 = xb ^ even_basis[i1].second;
            if (popcnt(na, nb2) % 4 != 2) {
                int i2 = (int)(rng() % nb);
                na ^= even_basis[i2].first; nb2 ^= even_basis[i2].second;
                if (popcnt(na, nb2) % 4 != 2) continue;
            }
            auto [npen, nmn] = eval_vec(na, nb2);
            double temp = 10.0 * (1.0 - (double)s / steps) + 0.25;
            if (npen <= pen || exp((pen - npen) / temp) > (double)(rng() % 1000000) / 1000000.0) {
                xa = na; xb = nb2; pen = npen; mn = nmn;
            }
        }
        if (mn > best_min) best_min = mn;
        if (pen < best_pen) best_pen = pen;
        if (pen == 0) {
            pair<uint64_t, uint64_t> bestc = {xa, xb};
            for (int i = 0; i < 128; ++i) {
                pair<uint64_t, uint64_t> z = {xa ^ cws[i].first, xb ^ cws[i].second};
                if (z < bestc) bestc = z;
            }
            if (uniq_cosets.insert(bestc).second) {
                coset_list.push_back(bestc);
            }
        }
    }

    Result res{};
    res.id = sd.id;
    res.max_mult = sd.max_mult;
    res.w_max = sd.w_max;
    res.best_min_wt = best_min;
    res.best_pen = best_pen;
    res.unique_1row = (int)coset_list.size();
    res.found_2row = false;

    // If >= 2 distinct 1-row cosets found, test ALL pairs for a real [75,9,34]_2!
    auto getbit = [](uint64_t a, uint64_t b, int j) -> int {
        return j < 64 ? (int)((a >> j) & 1) : (int)((b >> (j - 64)) & 1);
    };
    for (size_t i = 0; i < coset_list.size() && !res.found_2row; ++i) {
        for (size_t k = i + 1; k < coset_list.size() && !res.found_2row; ++k) {
            uint64_t sa = coset_list[i].first ^ coset_list[k].first;
            uint64_t sb = coset_list[i].second ^ coset_list[k].second;
            if (popcnt(sa, sb) % 4 != 2) continue;
            // Check projectivity on all mult-2 column pairs!
            bool proj_ok = true;
            for (auto [j1, j2] : dup_pairs) {
                int b1a = getbit(coset_list[i].first, coset_list[i].second, j1);
                int b2a = getbit(coset_list[i].first, coset_list[i].second, j2);
                int b1b = getbit(coset_list[k].first, coset_list[k].second, j1);
                int b2b = getbit(coset_list[k].first, coset_list[k].second, j2);
                if (b1a == b2a && b1b == b2b) { proj_ok = false; break; }
            }
            if (!proj_ok) continue;
            auto [spen, smn] = eval_vec(sa, sb);
            if (spen == 0 && smn >= 34) {
                res.found_2row = true;
                res.r1 = {coset_list[i].first, coset_list[i].second};
                res.r2 = {coset_list[k].first, coset_list[k].second};
            }
        }
    }
    return res;
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int restarts = (argc >= 2) ? atoi(argv[1]) : 400;
    int steps = (argc >= 3) ? atoi(argv[2]) : 8000;
    int nseeds;
    if (!(cin >> nseeds)) return 1;
    vector<Seed> seeds(nseeds);
    for (int i = 0; i < nseeds; ++i) {
        cin >> seeds[i].id >> seeds[i].max_mult >> seeds[i].w_max;
        for (int j = 0; j < 75; ++j) cin >> seeds[i].cols[j];
    }
    vector<Result> results(nseeds);
    auto t0 = chrono::steady_clock::now();
    int threads = omp_get_max_threads();
    cerr << "Running SA lottery on " << nseeds << " seeds with " << threads
         << " threads (" << restarts << " restarts x " << steps << " steps)...\n" << flush;

    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < nseeds; ++i) {
        results[i] = scan_seed(seeds[i], restarts, steps);
    }

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    int total_with_1row = 0, total_1row_cosets = 0, total_2row = 0;
    map<int, int> min_wt_hist;
    for (const auto& r : results) {
        min_wt_hist[r.best_min_wt]++;
        if (r.unique_1row > 0) {
            total_with_1row++;
            total_1row_cosets += r.unique_1row;
        }
        if (r.found_2row) {
            total_2row++;
            cout << "JACKPOT_2ROW id=" << r.id
                 << " r1=" << r.r1[0] << "," << r.r1[1]
                 << " r2=" << r.r2[0] << "," << r.r2[1] << "\n";
        }
    }
    cout << "SUMMARY seeds=" << nseeds << " threads=" << threads
         << " restarts=" << restarts << " steps=" << steps
         << " wall_sec=" << dt
         << " seeds_with_1row=" << total_with_1row
         << " total_unique_1row=" << total_1row_cosets
         << " jackpot_2row=" << total_2row << "\n";
    cout << "HIST_BEST_MIN_WT";
    for (auto [w, cnt] : min_wt_hist) cout << " " << w << ":" << cnt;
    cout << "\n";
    // Print top seeds that hit 1-row extensions (up to 30)
    int printed = 0;
    for (const auto& r : results) {
        if (r.unique_1row > 0 && printed < 30) {
            cout << "HIT_1ROW id=" << r.id << " mm=" << r.max_mult
                 << " wmax=" << r.w_max << " cosets=" << r.unique_1row << "\n";
            ++printed;
        }
    }
    return 0;
}
