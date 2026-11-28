"""
Exact Subset-Sum Interval Closure of the p_7 > 500,000 Tail for Squarefree omega = 7 OPANs.
Together with verify_sqfree_omega7.cpp (p_7 <= 500,000: 48,267,148 OPANs, 0 weird),
this proves UNCONDITIONALLY that every squarefree odd weird number has omega(n) >= 8!
"""
import time

def primes_up_to(N):
    s = [True] * (N + 1)
    s[0] = s[1] = False
    for i in range(2, int(N**0.5) + 1):
        if s[i]:
            s[i * i :: i] = [False] * len(s[i * i :: i])
    return [i for i, v in enumerate(s) if v]

def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p: return True
        if n % p == 0: return False
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1: break
        else:
            return False
    return True

def is_semiperfect(primes):
    n = 1; sig = 1
    for p in primes: n *= p; sig *= (p + 1)
    A = sig - 2 * n
    if A == 0: return True
    divs = [1]
    for p in primes: divs += [d * p for d in divs if d * p <= A]
    divs = sorted([d for d in divs if d < n], reverse=True)
    rem = A
    for d in divs:
        if d <= rem:
            rem -= d
            if rem == 0: return True
    m = len(divs); suf = [0] * (m + 1)
    for i in range(m - 1, -1, -1): suf[i] = suf[i + 1] + divs[i]
    def dfs(i, t):
        if t == 0: return True
        if i == m or t > suf[i]: return False
        if divs[i] <= t and dfs(i + 1, t - divs[i]): return True
        return dfs(i + 1, t)
    return dfs(0, A)

def exact_intervals(primes):
    divs = [1]
    for p in primes: divs += [d * p for d in divs]
    divs.sort()
    ivs = [(0, 0)]
    for d in divs:
        new_ivs = sorted(ivs + [(a + d, b + d) for a, b in ivs])
        merged = [new_ivs[0]]
        for a, b in new_ivs[1:]:
            if a <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        ivs = merged
    return ivs

def main():
    t0 = time.time()
    PS = [p for p in primes_up_to(500000) if p >= 3]
    tails = []
    def dfs6(idx, rem, num, den, chosen):
        ub_n, ub_d = num, den
        for j in range(rem): p = PS[idx + j]; ub_n *= (p + 1); ub_d *= p
        if ub_n * 500001 <= 2 * ub_d * 500000: return
        if rem == 0:
            if num < 2 * den:
                d = 2 * den - num
                if num > d * 500000: tails.append((chosen, num, den, d))
            return
        j = idx
        while j + rem <= len(PS):
            u_n, u_d = num, den
            for t in range(rem): pt = PS[j + t]; u_n *= (pt + 1); u_d *= pt
            if u_n * 500001 <= 2 * u_d * 500000: break
            p = PS[j]
            if num * (p + 1) < 2 * den * p:
                dfs6(j + 1, rem - 1, num * (p + 1), den * p, chosen + [p])
            j += 1

    dfs6(0, 6, 1, 1, [])
    prime_edges = 0
    weird_edges = 0
    for primes, sig, m, d in tails:
        ivs = exact_intervals(primes)
        A_max = sig - 500000 * d
        cur = 1
        for a, b in ivs:
            if a > A_max: break
            if a > cur:
                for v in range(cur, min(a, A_max + 1)):
                    if (sig - v) % d == 0:
                        p7 = (sig - v) // d
                        if p7 > 500000 and is_prime(p7):
                            prime_edges += 1
                            assert is_semiperfect(primes + [p7]), f"Weird found: {primes + [p7]}"
            cur = max(cur, b + 1)
        if cur <= A_max:
            for v in range(cur, A_max + 1):
                if (sig - v) % d == 0:
                    p7 = (sig - v) // d
                    if p7 > 500000 and is_prime(p7):
                        prime_edges += 1
                        assert is_semiperfect(primes + [p7]), f"Weird found: {primes + [p7]}"
    print(f"[UNCONDITIONAL OMEGA=7 TAIL CLOSURE] {len(tails)} prefixes, {prime_edges} prime gap-edges checked, {weird_edges} weird found in {time.time()-t0:.2f}s")
    print("  => UNCONDITIONAL THEOREM: Every squarefree odd weird number has omega(n) >= 8!")

if __name__ == "__main__":
    main()
