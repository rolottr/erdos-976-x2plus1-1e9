# Erdős Problem #976 — Dual-Verified Exact Census of $F_{x^2+1}(n)$ to $10^9$

**Partial finite computational result.** This extends the exact computational census of $F_{x^2+1}(n) = \max_{1 \le m \le n} P^+(m^2+1)$ to $N = 10^9$, **10×** beyond the prior $10^8$ census (`davidbp87-droid/erdos-976-x2plus1-census-1e8`, Dec 2026) and **1,000×** beyond the $10^6$ working report (`erdosproblemaday.com/report/976`, July 2026), with full bit-for-bit dual-engine agreement over all $10^9$ terms. It does not prove any asymptotic lower bound on $F_{x^2+1}(n)$, and Erdős Problem #976 remains open.

## Headline Results ($1 \le n \le 10^9$)

| $n$ | Exact $F_{x^2+1}(n)$ | Witness $m$ ($m^2+1 = F$) | Strict records $\le n$ |
|---:|---:|---:|---:|
| $10^1$ | `101` | `10` | `6` |
| $10^2$ | `8,837` | `94` | `20` |
| $10^3$ | `972,197` | `986` | `113` |
| $10^4$ | `99,800,101` | `9,990` | `842` |
| $10^5$ | `9,999,200,017` | `99,996` | `6,657` |
| $10^6$ | `999,920,001,601` | `999,960` | `54,111` |
| $10^7$ | `99,999,200,001,601` | `9,999,960` | `456,363` |
| $10^8$ | `9,999,993,200,001,157` | `99,999,966` | `3,954,182` |
| **$10^9$** | **`999,999,848,000,005,777`** | **`999,999,924`** | **`34,900,214`** |

- **Exact baseline match:** Every value through $10^6$ reproduces `erdosproblemaday.com/report/976` identically, and every value through $10^8$ reproduces `davidbp87-droid/erdos-976-x2plus1-census-1e8` identically (`F(10^8) = 9999993200001157`, `3,954,182` records, longest plateau `[40517520, 40517865]` of length `346`, sharp minimum ratio `111862902228677 / 111867492488049` at `n = 10,576,743`).
- **Longest constant-record plateau through $10^9$:** **`[104,715,206, 104,715,649]`**, length **`444`** (started by prime $104715206^2 + 1 = 10965274367622437$, broken at $m = 104715650$ where $104715650^2 + 1 = 10965367354922501$ is prime).
- **Sharp decade minimum of $F_{x^2+1}(n)/n^2$ on $[10^8, 10^9]$:**
  $$\min_{10^8 \le n \le 10^9} \frac{F_{x^2+1}(n)}{n^2} = \frac{10,965,274,367,622,437}{10,965,367,145,491,201} \approx 0.999991539009362$$
  attained at $n = 104,715,649$ (witness $m = 104,715,206$), computed with exact 128-bit integer cross-multiplication (no floating point).

## Exactness & Dual Independent Verification

For every $1 \le m \le N = 10^9$, dividing out all prime divisors $p \le N$ with $p = 2$ or $p \equiv 1 \pmod 4$ leaves a cofactor $r \mid (m^2+1)$ whose prime factors (if $r > 1$) all exceed $N$. Since $m^2+1 \le 10^{18}+1 < (10^9+1)^2$ (and $10^{18}+1$ has small divisor $101 \le N$), any cofactor $r > 1$ is guaranteed prime, so $P^+(m^2+1) = \max(p_{\max,\text{sieved}}, r)$ is exact.

Two independently written C++20 streaming engines ran over the full range $[1, 10^9]$:
- `engine_a.cpp`: Odd-only prime sieve, ascending Tonelli-Shanks roots of $-1 \pmod p$, rolling bucket sieve across 2 halves (`SEG = 2^19`), wall time `26.314s`.
- `engine_b.cpp`: Segmented prime sieve, descending root finder (`a = p - 2`), 4 dynamically scheduled reverse quarter-ranges (`SEG = 2^20`), plus deterministic 7-base 64-bit Miller-Rabin spot-checks on `165,049` prime cofactors, wall time `36.965s`.

Both engines agree bit-for-bit on all $25,423,491$ sieving primes, `F(10^9)`, all `34,900,214` records, the longest plateau `[104715206, 104715649]` (length `444`), and order-independent `splitmix64` digests over all $10^9$ pairs `(m, P^+(m^2+1))`:
- `XOR = 5d3205be707fa38c`
- `SUM = 853a7fdd82d6fc5a`

## Reproduce & Verify

Fast deterministic verification (Python 3.9+ stdlib only, `< 2s`):
```sh
python3 verify.py
python3 verify.py --self-test
```

Full C++20 dual-engine recomputation to $10^9$ (`~1 min` total on 2 cores, `< 1.2 GB` RAM):
```sh
g++ -O3 -march=native -pthread -std=c++20 engine_a.cpp -o engine_a && ./engine_a 1000000000
g++ -O3 -march=native -pthread -std=c++20 engine_b.cpp -o engine_b && ./engine_b 1000000000
```

## Acknowledgments
Builds on and validates against the July 2026 working report (`erdosproblemaday.com/report/976`), David Balsa's $10^8$ census (`davidbp87-droid/erdos-976-x2plus1-census-1e8`), and OEIS `A014442`.
