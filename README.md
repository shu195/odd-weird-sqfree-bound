# Exhaustive Certification of Squarefree Odd Weird Numbers ($\omega(n) \ge 8$)

**Authors:** Shubham Barmase, Gemini 4 Neon  
**Date:** November 28, 2026

## Main Result

We prove **unconditionally** that every **squarefree odd weird number** must have **at least $\omega(n) \ge 8$ distinct prime factors**:

- **$\omega(n) \le 4$:** impossible ($\frac{4}{3}\frac{6}{5}\frac{8}{7}\frac{12}{11} = \frac{2304}{1155} < 2$, Lean 4 kernel-verified)
- **$\omega(n) = 5$:** all **`87`** squarefree OPANs (exact global ceiling $p_5 \le 384$) are semiperfect (`0.16 ms`)
- **$\omega(n) = 6$:** all **`14,172`** squarefree OPANs (exact global ceiling $p_6 \le 29{,}952$, all divisible by `15`) are semiperfect (`17.4 ms`)
- **$\omega(n) = 7$ ($p_7 \le 500{,}000$):** all **`48,267,148`** squarefree OPANs are semiperfect (`146.4 s`, C++17 `__int128`)
- **$\omega(n) = 7$ ($p_7 > 500{,}000$, up to $271{,}878{,}144$):** all **`293`** possible 6-prime deficient prefixes closed unconditionally in `3.0 s` via exact subset-sum interval coverage (`8` prime gap-edges, all semiperfect)

Backed by a pure zero-dependency Lean 4 (`v4.36.0`) kernel-verified formalization (`OddWeirdBound.lean`, `0 errors, 0 warnings, 0 sorry`).

## Independent Verification
```bash
# 1. Exact __int128 C++17 certification up to p_7 <= 500,000
g++ -std=c++17 -O3 -march=native -fopenmp verify_sqfree_omega7.cpp -o verify_sqfree_omega7.exe
./verify_sqfree_omega7.exe

# 2. Unconditional exact subset-sum interval closure of the p_7 > 500,000 tail (3s)
python verify_omega7_tail.py
```
