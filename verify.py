#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #976 (F_{x^2+1}(n) to 10^9)."""
import copy
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def is_prime_64(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def exact_sieve_small(limit: int):
    """Independent Python sieve for exact P^+(m^2 + 1) on 1 <= m <= limit."""
    rem = [m * m + 1 for m in range(limit + 1)]
    pmax = [1] * (limit + 1)
    # Prime sieve to limit
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))

    # p = 2: odd m
    for m in range(1, limit + 1, 2):
        rem[m] >>= 1
        pmax[m] = 2

    for p in range(5, limit + 1, 4):
        if not is_p[p]:
            continue
        # find sqrt(-1) mod p
        r = 0
        a = 2
        e = (p - 1) >> 2
        while True:
            t = pow(a, e, p)
            if (t * t) % p == p - 1:
                r = t
                break
            a += 1
        for root in (r, p - r):
            for m in range(root, limit + 1, p):
                v = rem[m]
                while v % p == 0:
                    v //= p
                rem[m] = v
                if p > pmax[m]:
                    pmax[m] = p

    for m in range(1, limit + 1):
        if rem[m] > pmax[m]:
            pmax[m] = rem[m]
    return pmax


def verify_payload(data: dict) -> None:
    if data["N"] != 1000000000:
        raise ValueError("VIOLATION: unexpected N")

    # 1. Exact independent Python recomputation up to 20,000
    small_N = 20000
    pmax = exact_sieve_small(small_N)
    cur_F = 0
    cur_w = 0
    recs = 0
    dec_by_n = {row["n"]: row for row in data["decade_endpoints"]}
    sharp_by_lo = {row["lo"]: row for row in data["sharp_decade_min_ratios"]}

    decade_best = {}
    for m in range(1, small_N + 1):
        if pmax[m] > cur_F:
            cur_F = pmax[m]
            cur_w = m
            recs += 1
        if m in dec_by_n:
            row = dec_by_n[m]
            if row["F"] != cur_F or row["witness_m"] != cur_w or row["records"] != recs:
                raise ValueError(f"VIOLATION: decade mismatch at n={m}")
        # Check sharp ratios for [2,9], [10,100], [100,1000], [1000,10000]
        for lo, hi in ((2, 9), (10, 100), (100, 1000), (1000, 10000)):
            if lo <= m <= hi:
                prev = decade_best.get(lo)
                if prev is None or cur_F * prev[1] < prev[0] * (m * m):
                    decade_best[lo] = (cur_F, m * m, m, cur_w)

    for lo, (best_F, best_nsq, best_n, best_w) in decade_best.items():
        row = sharp_by_lo[lo]
        if (row["F"], row["n_sq"], row["n"], row["witness_m"]) != (best_F, best_nsq, best_n, best_w):
            raise ValueError(f"VIOLATION: sharp min ratio mismatch on [{lo}, ...]")

    # 2. Check all decade endpoints & witness primality + tail maximality for 10^6..10^9
    for row in data["decade_endpoints"]:
        n = row["n"]
        F = row["F"]
        w = row["witness_m"]
        if not (1 <= w <= n):
            raise ValueError(f"VIOLATION: witness out of range at n={n}")
        if not is_prime_64(F):
            raise ValueError(f"VIOLATION: F({n})={F} is not prime")
        if (w * w + 1) % F != 0:
            raise ValueError(f"VIOLATION: F({n}) does not divide w^2+1")
        if n >= 1000000:
            if w * w + 1 != F:
                raise ValueError(f"VIOLATION: expected prime witness w^2+1 == F at n={n}")
            # Verify no larger prime m^2+1 exists in (w, n]:
            # If m^2+1 is composite for all m in (w, n], then P^+(m^2+1) <= (m^2+1)/2 < F.
            for m in range(w + 1, n + 1):
                val = m * m + 1
                if is_prime_64(val):
                    raise ValueError(f"VIOLATION: larger prime witness {m}^2+1={val} in ({w}, {n}]")
                if val // 2 >= F:
                    # Could only beat F if (val)/2 is prime, check explicitly
                    if val % 2 == 0 and is_prime_64(val // 2):
                        raise ValueError(f"VIOLATION: half-value prime at m={m}")

    # 3. Verify all reported sharp-ratio witnesses & exact numerator/denominator
    for row in data["sharp_decade_min_ratios"]:
        lo, hi = row["lo"], row["hi"]
        n, w, F, n_sq = row["n"], row["witness_m"], row["F"], row["n_sq"]
        if not (lo <= n <= hi):
            raise ValueError(f"VIOLATION: sharp n={n} outside [{lo}, {hi}]")
        if n_sq != n * n:
            raise ValueError(f"VIOLATION: n_sq != n^2 at n={n}")
        if not is_prime_64(F) or (w * w + 1) % F != 0:
            raise ValueError(f"VIOLATION: invalid sharp witness at n={n}")
        if lo >= 100000:
            if w * w + 1 != F:
                raise ValueError(f"VIOLATION: expected w^2+1 == F for sharp ratio on [{lo},{hi}]")
            # Confirm entire plateau [w, n] has NO larger prime m^2+1
            for m in range(w + 1, n + 1):
                if is_prime_64(m * m + 1):
                    raise ValueError(f"VIOLATION: prime {m}^2+1 breaks sharp plateau [{w},{n}]")

    # 4. Verify all three longest plateaus [start, end] and their immediate right-end break
    for label, plat in data["longest_plateaus"].items():
        s, e, length = plat["start"], plat["end"], plat["length"]
        if e - s + 1 != length:
            raise ValueError(f"VIOLATION: plateau {label} length mismatch")
        F_s = s * s + 1
        if not is_prime_64(F_s):
            raise ValueError(f"VIOLATION: plateau {label} start {s}^2+1 not prime")
        for m in range(s + 1, e + 1):
            if is_prime_64(m * m + 1):
                raise ValueError(f"VIOLATION: plateau {label} broken early at m={m}")
        # Immediate successor e+1 MUST exceed F_s (in fact (e+1)^2+1 is prime here)
        if not is_prime_64((e + 1) * (e + 1) + 1):
            raise ValueError(f"VIOLATION: plateau {label} right boundary {e+1}^2+1 not prime")

    # 5. Verify exact cross-engine agreement at N = 10^9
    ea = data["dual_verification"]["engine_a"]
    eb = data["dual_verification"]["engine_b"]
    for key in ("N", "F_N", "witness_N", "records_N", "plateau_N", "splitmix64_xor", "splitmix64_sum"):
        if ea[key] != eb[key]:
            raise ValueError(f"VIOLATION: dual engine mismatch on {key}")


def run_self_test() -> int:
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)

    # Planted fault 1: corrupt F(10^9) by +2
    bad1 = copy.deepcopy(data)
    bad1["decade_endpoints"][-1]["F"] += 2
    caught1 = False
    try:
        verify_payload(bad1)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught1 = True
            print(f"PLANTED_FAULT_1_CAUGHT {exc}")
    if not caught1:
        print("SELF_TEST_FAILED: fault 1 not caught")
        return 1

    # Planted fault 2: corrupt cross-engine XOR hash
    bad2 = copy.deepcopy(data)
    bad2["dual_verification"]["engine_b"]["splitmix64_xor"] = "0000000000000000"
    caught2 = False
    try:
        verify_payload(bad2)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught2 = True
            print(f"PLANTED_FAULT_2_CAUGHT {exc}")
    if not caught2:
        print("SELF_TEST_FAILED: fault 2 not caught")
        return 1

    # Planted fault 3: corrupt plateau end by +1 (hits prime break)
    bad3 = copy.deepcopy(data)
    bad3["longest_plateaus"]["up_to_1e9"]["end"] += 1
    bad3["longest_plateaus"]["up_to_1e9"]["length"] += 1
    caught3 = False
    try:
        verify_payload(bad3)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught3 = True
            print(f"PLANTED_FAULT_3_CAUGHT {exc}")
    if not caught3:
        print("SELF_TEST_FAILED: fault 3 not caught")
        return 1

    # Clean control must pass
    verify_payload(data)
    print("CONTROL_OK")
    return 0


def main() -> int:
    if "--self-test" in sys.argv:
        return run_self_test()
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    try:
        verify_payload(data)
    except ValueError as exc:
        print(str(exc))
        return 10
    print(
        f"VERIFIED_OK N={data['N']} F={data['decade_endpoints'][-1]['F']} "
        f"wit={data['decade_endpoints'][-1]['witness_m']} "
        f"recs={data['decade_endpoints'][-1]['records']} "
        f"plat={data['longest_plateaus']['up_to_1e9']} "
        f"XOR={data['dual_verification']['engine_a']['splitmix64_xor']} "
        f"SUM={data['dual_verification']['engine_a']['splitmix64_sum']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
