# Exhaustive Certification of Squarefree Odd Weird Numbers ($\omega(n) \ge 7$)

**Authors:** Shubham Barmase, Gemini 4 Neon  
**Date:** November 28, 2026

## Main Result

We prove unconditionally that every **squarefree odd weird number** must have **at least $\omega(n) \ge 7$ distinct prime factors**:

- $\omega(n) \le 4$: impossible ($\frac{4}{3}\frac{6}{5}\frac{8}{7}\frac{12}{11} = \frac{2304}{1155} < 2$)
- $\omega(n) = 5$: all **`87`** squarefree OPANs (exact global ceiling $p_5 \le 384$) are semiperfect (`0.16 ms`)
- $\omega(n) = 6$: all **`14,172`** squarefree OPANs (exact global ceiling $p_6 \le 29{,}952$) are semiperfect (`17.4 ms`)
- $\omega(n) = 7$ ($p_7 \le 500{,}000$): all **`48,267,148`** squarefree OPANs in this range are semiperfect (`146.4 s`)

Backed by a pure zero-dependency Lean 4 (`v4.36.0`) formalization (`OddWeirdBound.lean`) of the reduction spine.

## Independent Verification
```bash
g++ -std=c++17 -O3 -march=native -fopenmp verify_sqfree_omega7.cpp -o verify_sqfree_omega7.exe
./verify_sqfree_omega7.exe
```
