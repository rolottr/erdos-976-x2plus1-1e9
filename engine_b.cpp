#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <thread>
#include <vector>
using namespace std;
using u64 = uint64_t;
using u32 = uint32_t;
using u128 = __uint128_t;

// Engine B for Erdos #976 (completely independent implementation from Engine A):
// - Segmented prime sieve up to N (distinct from Engine A's monolithic odd bitset)
// - Descending base search a = p - 2 for sqrt(-1) mod p
// - Distinct segment size SEG = 2^20 (1,048,576), 4 dynamically scheduled quarter-ranges in REVERSE order
// - Explicit 64-bit deterministic Sinclair Miller-Rabin primality verification on sampled & large cofactors!

static inline u64 mulmod64(u64 a, u64 b, u64 m) {
    return (u64)((u128)a * b % m);
}
static inline u64 powmod64(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod64(r, a, m);
        a = mulmod64(a, a, m);
        e >>= 1;
    }
    return r;
}
static inline bool is_prime64(u64 n) {
    if (n < 2) return false;
    static constexpr u32 SP[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u32 p : SP) { if (n == p) return true; if (n % p == 0) return false; }
    u64 d = n - 1;
    int s = __builtin_ctzll(d);
    d >>= s;
    static constexpr u64 BASES[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : BASES) {
        a %= n; if (!a) continue;
        u64 x = powmod64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod64(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

static inline u32 sqrt_neg1_desc(u32 p) {
    u32 q = (p - 1) >> 2;
    for (u32 a = p - 2; a >= 2; --a) {
        u64 r = 1, b = a, e = q;
        while (e) {
            if (e & 1) r = (r * b) % p;
            b = (b * b) % p;
            e >>= 1;
        }
        if ((r * r) % p == p - 1) return (u32)r;
    }
    return 0;
}

static inline u64 mix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct SegSummaryB {
    u32 lo, hi;
    u64 mix_xor = 0, mix_sum = 0;
    vector<pair<u32, u64>> local_recs;
};

int main(int argc, char** argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], nullptr, 10) : 1000000000U;
    auto t0 = chrono::steady_clock::now();

    // 1. Segmented Eratosthenes sieve to collect primes p == 1 (mod 4) up to N
    u32 sq = (u32)sqrt((double)N) + 1;
    vector<uint8_t> sm(sq + 1, 0);
    vector<u32> base_p;
    for (u32 i = 2; i <= sq; ++i) {
        if (!sm[i]) {
            base_p.push_back(i);
            for (u32 j = i * i; j <= sq; j += i) sm[j] = 1;
        }
    }
    vector<u32> p14;
    p14.reserve((size_t)(N / 35.0));
    constexpr u32 PSEG = 1U << 19;
    vector<uint8_t> pbuf(PSEG);
    for (u32 lo = 2; lo <= N; lo += PSEG) {
        u32 hi = min(N, lo + PSEG - 1);
        u32 len = hi - lo + 1;
        fill(pbuf.begin(), pbuf.begin() + len, 0);
        for (u32 p : base_p) {
            if ((u64)p * p > hi) break;
            u32 start = max(p * p, ((lo + p - 1) / p) * p);
            for (u32 j = start - lo; j < len; j += p) pbuf[j] = 1;
        }
        for (u32 j = 0; j < len; ++j) {
            u32 v = lo + j;
            if (!pbuf[j] && (v & 3U) == 1U) p14.push_back(v);
        }
    }

    vector<u32> root1(p14.size());
    {
        size_t M = p14.size(), mid = M / 2;
        auto rw = [&](size_t a, size_t b) { for (size_t i = a; i < b; ++i) root1[i] = sqrt_neg1_desc(p14[i]); };
        thread t1(rw, 0, mid), t2(rw, mid, M);
        t1.join(); t2.join();
    }

    // 2. Distinct segment size SEG = 2^20 (1,048,576), 4 quarter-ranges scheduled dynamically in REVERSE order
    constexpr u32 SEG = 1U << 20;
    size_t split_idx = 0;
    while (split_idx < p14.size() && p14[split_idx] <= SEG) ++split_idx;

    u32 n_segs_tot = (N + SEG - 1) / SEG;
    vector<SegSummaryB> summaries(n_segs_tot);
    constexpr int NQ = 4;
    atomic<int> next_q{0};
    atomic<u64> mr_spot{0};
    atomic<bool> bad_cof{false};

    auto worker = [&]() {
        vector<u64> rem(SEG);
        vector<u32> lp(SEG);
        u64 lmr = 0;
        while (true) {
            int rq = next_q.fetch_add(1);
            if (rq >= NQ) break;
            int q = NQ - 1 - rq; // Reverse quarter order!
            u32 s_begin = (u32)((u64)q * n_segs_tot / NQ);
            u32 s_end   = (u32)((u64)(q + 1) * n_segs_tot / NQ);
            if (s_begin >= s_end) continue;
            u32 range_lo = s_begin * SEG + 1;
            u32 range_hi = min(N, s_end * SEG);
            u32 local_nsegs = s_end - s_begin;

            struct BEntry { u32 p; u32 off; };
            vector<vector<BEntry>> buckets(local_nsegs);
            for (size_t i = split_idx; i < p14.size(); ++i) {
                u32 p = p14[i];
                u32 r1 = root1[i], r2 = p - r1;
                u32 rem_lo = range_lo % p;
                u32 d1 = (r1 >= rem_lo) ? (r1 - rem_lo) : (r1 + p - rem_lo);
                if ((u64)range_lo + d1 <= range_hi) buckets[d1 / SEG].push_back({p, d1 % SEG});
                u32 d2 = (r2 >= rem_lo) ? (r2 - rem_lo) : (r2 + p - rem_lo);
                if ((u64)range_lo + d2 <= range_hi) buckets[d2 / SEG].push_back({p, d2 % SEG});
            }

            for (u32 ls = 0; ls < local_nsegs; ++ls) {
                u32 s = s_begin + ls;
                u32 lo = s * SEG + 1;
                u32 hi = min(N, lo + SEG - 1);
                u32 len = hi - lo + 1;
                for (u32 j = 0; j < len; ++j) {
                    u64 m = (u64)lo + j;
                    u64 v = m * m + 1ULL;
                    if ((v & 1ULL) == 0) { v >>= 1; lp[j] = 2; }
                    else { lp[j] = 1; }
                    rem[j] = v;
                }
                for (size_t i = 0; i < split_idx; ++i) {
                    u32 p = p14[i];
                    u32 r1 = root1[i], r2 = p - r1;
                    u32 rem_lo = lo % p;
                    u32 d1 = (r1 >= rem_lo) ? (r1 - rem_lo) : (r1 + p - rem_lo);
                    for (u32 j = d1; j < len; j += p) {
                        u64 v = rem[j]; while (v % p == 0) v /= p; rem[j] = v; lp[j] = p;
                    }
                    u32 d2 = (r2 >= rem_lo) ? (r2 - rem_lo) : (r2 + p - rem_lo);
                    for (u32 j = d2; j < len; j += p) {
                        u64 v = rem[j]; while (v % p == 0) v /= p; rem[j] = v; lp[j] = p;
                    }
                }
                auto& bk = buckets[ls];
                for (const auto& e : bk) {
                    u32 p = e.p, j = e.off;
                    u64 v = rem[j]; while (v % p == 0) v /= p; rem[j] = v;
                    if (p > lp[j]) lp[j] = p;
                    u64 next_rel = (u64)ls * SEG + j + p;
                    if (next_rel <= (u64)(range_hi - range_lo)) {
                        buckets[(u32)(next_rel / SEG)].push_back({p, (u32)(next_rel % SEG)});
                    }
                }
                bk.clear(); bk.shrink_to_fit();

                SegSummaryB& S = summaries[s];
                S.lo = lo; S.hi = hi;
                u64 mx = 0, mxor = 0, msum = 0;
                for (u32 j = 0; j < len; ++j) {
                    u32 m = lo + j;
                    u64 pf;
                    if (rem[j] > 1ULL) {
                        if ((j & 4095U) == 0) {
                            ++lmr;
                            if (!is_prime64(rem[j])) bad_cof.store(true);
                        }
                        pf = rem[j];
                    } else {
                        pf = (u64)lp[j];
                    }
                    u64 h = mix64(((u64)m * 0x9e3779b97f4a7c15ULL) ^ pf);
                    mxor ^= h;
                    msum += h;
                    if (pf > mx) {
                        mx = pf;
                        S.local_recs.push_back({m, pf});
                    }
                }
                S.mix_xor = mxor;
                S.mix_sum = msum;
            }
        }
        mr_spot += lmr;
    };

    thread tA(worker), tB(worker);
    tA.join(); tB.join();
    if (bad_cof.load()) { cerr << "FATAL: composite cofactor!\n"; return 2; }

    u64 tot_xor = 0, tot_sum = 0, cur_F = 0, rec_cnt = 0;
    u32 cur_wit = 0, plat_lo = 1, best_pl_len = 0, best_pl_lo = 0, best_pl_hi = 0;
    for (u32 s = 0; s < n_segs_tot; ++s) {
        tot_xor ^= summaries[s].mix_xor;
        tot_sum += summaries[s].mix_sum;
        for (const auto& [m, pf] : summaries[s].local_recs) {
            if (pf > cur_F) {
                if (cur_F > 0) {
                    u32 plen = m - plat_lo;
                    if (plen > best_pl_len) { best_pl_len = plen; best_pl_lo = plat_lo; best_pl_hi = m - 1; }
                }
                cur_F = pf; cur_wit = m; ++rec_cnt; plat_lo = m;
            }
        }
    }
    if (N - plat_lo + 1 > best_pl_len) { best_pl_len = N - plat_lo + 1; best_pl_lo = plat_lo; best_pl_hi = N; }

    auto t1 = chrono::steady_clock::now();
    cout << "ENGINE=B N=" << N << " p14_cnt=" << p14.size()
         << " F=" << cur_F << " wit=" << cur_wit
         << " rec_N=" << rec_cnt << " plat_N=[" << best_pl_lo << "," << best_pl_hi << "]:" << best_pl_len
         << " mr_spot=" << mr_spot.load()
         << " XOR=" << hex << setw(16) << setfill('0') << tot_xor
         << " SUM=" << setw(16) << setfill('0') << tot_sum << dec
         << " total_s=" << fixed << setprecision(3)
         << chrono::duration<double>(t1 - t0).count() << "\n";
    return 0;
}
