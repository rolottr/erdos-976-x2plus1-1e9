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

// Engine A for Erdos #976:
// Streaming exact segmented prime-root factorization of m^2 + 1 for ALL 1 <= m <= N (up to N = 10^9).
// Uses odd-only prime sieve, ascending Tonelli-Shanks root finder for x^2 == -1 (mod p),
// SEG = 2^19 (524,288), 2 contiguous range halves with rolling large-prime buckets (<1.2 GB RAM at N=10^9!),
// exact 128-bit cross-multiplication for sharp decade minima min F(n)/n^2 (ZERO floating point!).
// Exactness: for m <= N <= 10^9, m^2+1 <= 10^18+1 < 2^64. After dividing out 2 and all primes p <= N
// with p == 1 (mod 4), any residual r > 1 cannot have a prime factor <= N; if composite, r >= (N+1)^2 > N^2+1,
// impossible! Hence r > 1 is strictly prime and > N >= all divided primes.

static inline u64 powmod32(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = (r * a) % m;
        a = (a * a) % m;
        e >>= 1;
    }
    return r;
}

static inline u32 sqrt_neg1_mod_p(u32 p) {
    u32 q = (p - 1) >> 2;
    for (u32 a = 2; ; ++a) {
        u64 r = powmod32(a, q, p);
        if ((r * r) % p == p - 1) return (u32)r;
    }
}

struct SegSummary {
    u32 lo, hi;
    u64 seg_hash; // order-independent XOR mix? No, we stream segments sequentially OR store per-segment ordered FNV + running-max records!
    // Even cleaner: store ONLY strict local-max candidates + segment-wise FNV!
    // Wait: FNV is sequential, so store per-segment (m_first_rec, ...) OR compute per-segment FNV64 and fold in order!
    // Folding per-segment FNV64 hashes in order is 100% deterministic and identical iff we fix segment boundaries,
    // OR even better: compute exact XOR-sum of splitmix64(m, P^+(m^2+1)) (order-independent across ANY segment size!!),
    // PLUS exact strict global-record list (only ~35M records? No, at 10^9 ~25M records, 200 MB -> even simpler:
    // keep per-segment local prefix-max pairs: ONLY ~50-200 local maxes per 512K segment -> < 500 KB TOTAL!!)!
    u64 mix_xor = 0;
    u64 mix_sum = 0;
    vector<pair<u32, u64>> local_recs; // (m, P^+(m^2+1)) that strictly beat all earlier m in THIS segment!
    // Checkpoints inside this segment (10^k)
    vector<pair<u32, u64>> cp_max; // (cp_n, max P^+ in [lo..cp_n])
};

static inline u64 mix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

int main(int argc, char** argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], nullptr, 10) : 1000000000U;
    auto t0 = chrono::steady_clock::now();

    // 1. Odd-only sieve up to N (62.5 MB for N=10^9!)
    u32 n_odd = (N + 1) / 2;
    vector<uint8_t> comp((n_odd + 7) / 8, 0);
    auto set_c = [&](u32 i) { comp[i >> 3] |= (uint8_t)(1U << (i & 7)); };
    auto is_c  = [&](u32 i) { return (comp[i >> 3] >> (i & 7)) & 1U; };
    u32 sq = (u32)sqrt((double)N) + 1;
    for (u32 p = 3; p <= sq; p += 2) {
        if (!is_c(p >> 1)) {
            for (u64 j = (u64)p * p; j <= N; j += 2ULL * p) set_c((u32)(j >> 1));
        }
    }

    vector<u32> p14;
    p14.reserve((size_t)(N / 35.0));
    for (u32 p = 5; p <= N; p += 4) if (!is_c(p >> 1)) p14.push_back(p);
    comp.clear(); comp.shrink_to_fit();

    vector<u32> root1(p14.size());
    {
        size_t M = p14.size(), mid = M / 2;
        auto rw = [&](size_t a, size_t b) { for (size_t i = a; i < b; ++i) root1[i] = sqrt_neg1_mod_p(p14[i]); };
        thread t1(rw, 0, mid), t2(rw, mid, M);
        t1.join(); t2.join();
    }
    auto t1 = chrono::steady_clock::now();

    // 2. Partition [1, N] into 2 contiguous halves; each thread uses SEG = 2^19 (524,288)
    constexpr u32 SEG = 1U << 19;
    size_t split_idx = 0;
    while (split_idx < p14.size() && p14[split_idx] <= SEG) ++split_idx;

    u32 n_segs_tot = (N + SEG - 1) / SEG;
    u32 half_segs = n_segs_tot / 2;
    if (half_segs == 0) half_segs = 1;
    vector<SegSummary> summaries(n_segs_tot);

    auto run_half = [&](u32 s_begin, u32 s_end) {
        if (s_begin >= s_end) return;
        u32 range_lo = s_begin * SEG + 1;
        u32 range_hi = min(N, s_end * SEG);
        u32 local_nsegs = s_end - s_begin;

        struct BEntry { u32 p; u32 off; };
        vector<vector<BEntry>> buckets(local_nsegs);
        for (size_t i = split_idx; i < p14.size(); ++i) {
            u32 p = p14[i];
            u32 r1 = root1[i];
            u32 r2 = p - r1;
            u32 rem_lo = range_lo % p;
            u32 d1 = (r1 >= rem_lo) ? (r1 - rem_lo) : (r1 + p - rem_lo);
            if ((u64)range_lo + d1 <= range_hi) {
                buckets[d1 / SEG].push_back({p, d1 % SEG});
            }
            u32 d2 = (r2 >= rem_lo) ? (r2 - rem_lo) : (r2 + p - rem_lo);
            if ((u64)range_lo + d2 <= range_hi) {
                buckets[d2 / SEG].push_back({p, d2 % SEG});
            }
        }

        vector<u64> rem(SEG);
        vector<u32> lp(SEG);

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
                u32 r1 = root1[i];
                u32 r2 = p - r1;
                u32 rem_lo = lo % p;
                u32 d1 = (r1 >= rem_lo) ? (r1 - rem_lo) : (r1 + p - rem_lo);
                for (u32 j = d1; j < len; j += p) {
                    u64 v = rem[j];
                    while (v % p == 0) v /= p;
                    rem[j] = v;
                    lp[j] = p;
                }
                u32 d2 = (r2 >= rem_lo) ? (r2 - rem_lo) : (r2 + p - rem_lo);
                for (u32 j = d2; j < len; j += p) {
                    u64 v = rem[j];
                    while (v % p == 0) v /= p;
                    rem[j] = v;
                    lp[j] = p;
                }
            }
            auto& bk = buckets[ls];
            for (const auto& e : bk) {
                u32 p = e.p, j = e.off;
                u64 v = rem[j];
                while (v % p == 0) v /= p;
                rem[j] = v;
                if (p > lp[j]) lp[j] = p;
                u64 next_rel = (u64)ls * SEG + j + p;
                if (next_rel <= (u64)(range_hi - range_lo)) {
                    buckets[(u32)(next_rel / SEG)].push_back({p, (u32)(next_rel % SEG)});
                }
            }
            bk.clear(); bk.shrink_to_fit();

            // Summarize this segment: mix_xor, mix_sum, and local strict prefix-max records!
            // Note: ANY global strict record MUST be a local strict prefix-max of its segment!
            // Proof: if P^+(m^2+1) > max_{1<=k<m} P^+(k^2+1), then a fortiori it > max_{lo<=k<m} P^+(k^2+1)!
            SegSummary& S = summaries[s];
            S.lo = lo; S.hi = hi;
            u64 mx = 0, mxor = 0, msum = 0;
            for (u32 j = 0; j < len; ++j) {
                u32 m = lo + j;
                u64 pf = (rem[j] > 1ULL) ? rem[j] : (u64)lp[j];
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
    };

    thread tA(run_half, 0U, half_segs);
    thread tB(run_half, half_segs, n_segs_tot);
    tA.join(); tB.join();
    auto t2 = chrono::steady_clock::now();

    // 3. Exact global merge from segment summaries!
    // Notice: F(n) is piecewise constant between global strict records!
    // On any constant plateau [r_i, r_{i+1} - 1], F(n) / n^2 is strictly DECREASING in n,
    // so its minimum on [lo, hi] intersected with [r_i, r_{i+1}-1] is ALWAYS attained at the RIGHT endpoint min(hi, r_{i+1}-1)!
    struct Intv {
        u32 lo, hi;
        u64 best_F = 0; u32 best_n = 0, best_wit = 0;
        void update(u32 n, u64 Fv, u32 wit) {
            if (n < lo || n > hi) return;
            if (best_n == 0 || (u128)Fv * best_n * best_n < (u128)best_F * n * n) {
                best_F = Fv; best_n = n; best_wit = wit;
            }
        }
    };
    vector<Intv> intvs = {
        {2, 9}, {10, 100}, {100, 1000}, {1000, 10000},
        {10000, 100000}, {100000, 1000000}, {1000000, 10000000},
        {10000000, 100000000}, {100000000, 1000000000}
    };
    vector<u32> cps = {10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000, 1000000000};
    size_t cp_i = 0;

    u64 tot_xor = 0, tot_sum = 0;
    u64 cur_F = 0; u32 cur_wit = 0; u64 rec_cnt = 0;
    u32 plat_lo = 1, best_pl_len = 0, best_pl_lo = 0, best_pl_hi = 0;
    u64 rec_1e6 = 0, rec_1e8 = 0;
    u32 pl6_len = 0, pl6_lo = 0, pl6_hi = 0;
    u32 pl8_len = 0, pl8_lo = 0, pl8_hi = 0;

    auto close_plateau = [&](u32 end_n) {
        if (cur_F == 0) return;
        // Flush checkpoints in [plat_lo, end_n]
        while (cp_i < cps.size() && cps[cp_i] <= end_n) {
            u32 cn = cps[cp_i++];
            if (cn <= N) {
                cout << "END n=" << cn << " F=" << cur_F << " wit=" << cur_wit << " recs=" << rec_cnt << "\n";
                if (cn == 1000000) {
                    rec_1e6 = rec_cnt;
                    pl6_len = best_pl_len; pl6_lo = best_pl_lo; pl6_hi = best_pl_hi;
                    u32 cur_len = cn - plat_lo + 1;
                    if (cur_len > pl6_len) { pl6_len = cur_len; pl6_lo = plat_lo; pl6_hi = cn; }
                }
                if (cn == 100000000) {
                    rec_1e8 = rec_cnt;
                    pl8_len = best_pl_len; pl8_lo = best_pl_lo; pl8_hi = best_pl_hi;
                    u32 cur_len = cn - plat_lo + 1;
                    if (cur_len > pl8_len) { pl8_len = cur_len; pl8_lo = plat_lo; pl8_hi = cn; }
                }
            }
        }
        // Check interval right endpoints for min F(n)/n^2 on [plat_lo, end_n]
        for (auto& iv : intvs) {
            u32 r = min(iv.hi, end_n);
            if (r >= max(iv.lo, plat_lo)) iv.update(r, cur_F, cur_wit);
        }
        u32 plen = end_n - plat_lo + 1;
        if (plen > best_pl_len) { best_pl_len = plen; best_pl_lo = plat_lo; best_pl_hi = end_n; }
    };

    for (u32 s = 0; s < n_segs_tot; ++s) {
        tot_xor ^= summaries[s].mix_xor;
        tot_sum += summaries[s].mix_sum;
        for (const auto& [m, pf] : summaries[s].local_recs) {
            if (pf > cur_F) {
                if (cur_F > 0) close_plateau(m - 1);
                cur_F = pf;
                cur_wit = m;
                ++rec_cnt;
                plat_lo = m;
            }
        }
    }
    close_plateau(N);

    auto t3 = chrono::steady_clock::now();
    cout << "ENGINE=A N=" << N << " p14_cnt=" << p14.size()
         << " rec_1e6=" << rec_1e6 << " plat_1e6=[" << pl6_lo << "," << pl6_hi << "]:" << pl6_len
         << " rec_1e8=" << rec_1e8 << " plat_1e8=[" << pl8_lo << "," << pl8_hi << "]:" << pl8_len
         << " rec_N=" << rec_cnt << " plat_N=[" << best_pl_lo << "," << best_pl_hi << "]:" << best_pl_len
         << " XOR=" << hex << setw(16) << setfill('0') << tot_xor
         << " SUM=" << setw(16) << setfill('0') << tot_sum << dec
         << " prep_s=" << fixed << setprecision(3) << chrono::duration<double>(t1 - t0).count()
         << " sieve_s=" << chrono::duration<double>(t2 - t1).count()
         << " total_s=" << chrono::duration<double>(t3 - t0).count() << "\n";
    for (const auto& iv : intvs) {
        if (iv.best_n) {
            double dec_v = (double)iv.best_F / ((double)iv.best_n * (double)iv.best_n);
            cout << "SHARP [" << iv.lo << "," << iv.hi << "] "
                 << iv.best_F << "/" << ((u64)iv.best_n * iv.best_n)
                 << " n=" << iv.best_n << " wit=" << iv.best_wit
                 << " dec=" << fixed << setprecision(15) << dec_v << "\n";
        }
    }
    return 0;
}
