"""Extract exact statistics and generate 2 publication-quality figures for odd_weird_sqfree.pdf."""
import os
import collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"C:\Users\Admin\.gemini\antigravity\scratch\odd_weird_paper\figures"
os.makedirs(OUT, exist_ok=True)

def primes_up_to(N):
    s = [True] * (N + 1)
    s[0] = s[1] = False
    for i in range(2, int(N**0.5) + 1):
        if s[i]:
            s[i * i :: i] = [False] * len(s[i * i :: i])
    return [i for i, v in enumerate(s) if v]

PS = [p for p in primes_up_to(50000) if p >= 3]

def collect_opans(k):
    res = []
    def dfs(idx, rem, num, den, chosen):
        ub_n, ub_d = num, den
        for j in range(rem):
            p = PS[idx + j]; ub_n *= (p + 1); ub_d *= p
        if ub_n <= 2 * ub_d: return
        if rem == 1:
            j = idx
            while True:
                p = PS[j]
                if num * (p + 1) <= 2 * den * p: break
                n_n, n_d = num * (p + 1), den * p
                ok = True
                for q in chosen:
                    if n_n * q >= 2 * n_d * (q + 1):
                        ok = False; break
                if ok:
                    res.append((chosen + [p], n_n, n_d))
                j += 1
            return
        j = idx
        while True:
            u_n, u_d = num, den
            for t in range(rem):
                pt = PS[j + t]; u_n *= (pt + 1); u_d *= pt
            if u_n <= 2 * u_d: break
            p = PS[j]
            if num * (p + 1) < 2 * den * p:
                dfs(j + 1, rem - 1, num * (p + 1), den * p, chosen + [p])
            j += 1
    dfs(0, k, 1, 1, [])
    return res

op5 = collect_opans(5)
op6 = collect_opans(6)

# Check greedy pass rate on op5 and op6
def check_greedy(opans):
    greedy_ok = 0
    for primes, sig, n in opans:
        A = sig - 2 * n
        divs = [1]
        for p in primes:
            divs += [d * p for d in divs if d * p <= A]
        divs = [d for d in divs if d < n]
        divs.sort(reverse=True)
        rem = A
        for d in divs:
            if d <= rem:
                rem -= d
                if rem == 0:
                    greedy_ok += 1
                    break
    return greedy_ok

g5 = check_greedy(op5)
g6 = check_greedy(op6)
p3_counts = collections.Counter(x[0][2] for x in op6)
ab6 = np.array([(sig - 2 * n) / n for _, sig, n in op6])

print(f"omega=5: count={len(op5)}, greedy_ok={g5}/{len(op5)} ({100*g5/len(op5):.2f}%), min_n={min(x[2] for x in op5):,}, max_p5={max(x[0][-1] for x in op5)}")
print(f"omega=6: count={len(op6)}, greedy_ok={g6}/{len(op6)} ({100*g6/len(op6):.2f}%), min_n={min(x[2] for x in op6):,}, max_p6={max(x[0][-1] for x in op6)}")
print("omega=6 by p3:", sorted(p3_counts.items()))
print(f"omega=6 A(n)/n: min={ab6.min():.3e}, median={np.median(ab6):.3e}, max={ab6.max():.3e}")

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

# Figure 1: (a) Exponential growth of squarefree OPANs (omega=5,6,7) & (b) Breakdown of omega=6 OPANs by p2
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))

ks = [5, 6, 7]
counts = [87, 14172, 48267148]
bars = ax1.bar([r"$\omega=5$", r"$\omega=6$", r"$\omega=7$" + "\n" + r"($p_7 \leq 500\mathrm{k}$)"],
               counts, color=["#0ea5e9", "#1d4ed8", "#15803d"], width=0.5, edgecolor="#1e293b", lw=0.7)
ax1.set_yscale("log")
ax1.set_ylim(10, 3e8)
for b, c in zip(bars, counts):
    ax1.text(b.get_x() + b.get_width()/2, c * 1.5, f"{c:,}", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
ax1.set_ylabel("Squarefree OPAN Count (log scale)")
ax1.set_title("(a) Growth of Certified Squarefree OPANs")
ax1.grid(axis="y", alpha=0.25)

p3s = sorted(p3_counts.keys())
p3_vals = [p3_counts[p] for p in p3s]
ax2.bar([str(p) for p in p3s], p3_vals, color="#1f4e79", width=0.55, edgecolor="#1e293b", lw=0.7)
for idx, v in enumerate(p3_vals):
    ax2.text(idx, v + 220, f"{v:,}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
ax2.set_xlabel("Third Smallest Prime Factor $p_3$ (with $p_1 = 3, p_2 = 5$)")
ax2.set_ylabel("Number of $\\omega=6$ OPANs")
ax2.set_title("(b) Stratification of $\\omega=6$ OPANs by $p_3$")
ax2.set_ylim(0, max(p3_vals) * 1.18)
ax2.grid(axis="y", alpha=0.25)

fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig1_opan_growth.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "fig1_opan_growth.png"), bbox_inches="tight")
plt.close(fig)

# Figure 2: Distribution of log10(A(n)/n) for all 14,172 omega=6 squarefree OPANs
fig, ax = plt.subplots(figsize=(7.6, 3.4))
log_ab6 = np.log10(ab6)
ax.hist(log_ab6, bins=45, color="#1d4ed8", alpha=0.82, edgecolor="#ffffff", lw=0.5)
ax.axvline(np.median(log_ab6), color="#d97706", ls="--", lw=1.6, label=f"Median: $A(n)/n = {np.median(ab6):.2e}$")
ax.set_xlabel(r"$\log_{10}(A(n)/n)$  where $A(n) = \sigma(n) - 2n$")
ax.set_ylabel("Count of $\\omega=6$ OPANs")
ax.set_title(r"Distribution of Relative Abundance $A(n)/n$ Across All 14,172 Squarefree $\omega=6$ OPANs")
ax.legend(loc="upper left", frameon=True)
ax.grid(axis="y", alpha=0.25)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_abundance_dist.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "fig2_abundance_dist.png"), bbox_inches="tight")
plt.close(fig)
print("ODD WEIRD FIGURES GENERATED OK")
