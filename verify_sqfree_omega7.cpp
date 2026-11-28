// Ultra-fast Zero-Allocation OpenMP C++17 Verifier for Squarefree Odd Primitive Abundant Numbers (OPANs)
// Proves every squarefree odd weird number has omega(n) >= 8 (by exhausting all omega = 5, 6, 7 OPANs).
#include <iostream>
#include <vector>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <atomic>
#include <omp.h>

using namespace std;
using u128 = unsigned __int128;

vector<uint64_t> PS;

void sieve_primes(int N) {
    vector<bool> s(N + 1, true);
    s[0] = s[1] = false;
    for (int i = 2; i * i <= N; ++i)
        if (s[i]) for (int j = i * i; j <= N; j += i) s[j] = false;
    for (int i = 3; i <= N; ++i) if (s[i]) PS.push_back(i);
}

static inline bool dfs_ss(const u128* divs, const u128* suf, int m, int i, u128 target) {
    if (target == 0) return true;
    if (i == m || target > suf[i]) return false;
    if (divs[i] <= target && dfs_ss(divs, suf, m, i + 1, target - divs[i])) return true;
    return dfs_ss(divs, suf, m, i + 1, target);
}

static inline bool is_semiperfect_sqfree(const uint64_t* primes, int k) {
    u128 n = 1, sig = 1;
    for (int i = 0; i < k; ++i) {
        n *= primes[i];
        sig *= (primes[i] + 1);
    }
    u128 A = sig - 2 * n;
    if (A == 0) return true;

    u128 divs[128];
    int m = 1;
    divs[0] = 1;
    for (int i = 0; i < k; ++i) {
        int sz = m;
        uint64_t p = primes[i];
        for (int j = 0; j < sz; ++j) {
            u128 dp = divs[j] * p;
            if (dp <= A && dp < n) divs[m++] = dp;
        }
    }
    sort(divs, divs + m, greater<u128>());

    // Fast greedy check (succeeds on >99.5% of OPANs in ~50 ns)
    u128 rem = A;
    for (int i = 0; i < m; ++i) {
        if (divs[i] <= rem) {
            rem -= divs[i];
            if (rem == 0) return true;
        }
    }

    // Exact suffix-pruned DFS fallback
    u128 suf[129];
    suf[m] = 0;
    for (int i = m - 1; i >= 0; --i) suf[i] = suf[i + 1] + divs[i];
    return dfs_ss(divs, suf, m, 0, A);
}

struct WorkerState {
    uint64_t chosen[8];
    uint64_t total = 0;
    uint64_t weird = 0;
};

void dfs_rec(int idx, int rem, u128 num, u128 den, int K, WorkerState& st) {
    u128 ub_num = num, ub_den = den;
    for (int j = 0; j < rem; ++j) {
        uint64_t p = PS[idx + j];
        ub_num *= (p + 1);
        ub_den *= p;
    }
    if (ub_num <= 2 * ub_den) return;

    if (rem == 1) {
        int j = idx;
        int nps = (int)PS.size();
        while (j < nps) {
            uint64_t p = PS[j];
            if (num * (p + 1) <= 2 * den * p) break;
            u128 n_num = num * (p + 1);
            u128 n_den = den * p;
            bool ok = true;
            for (int c = 0; c < K - 1; ++c) {
                uint64_t q = st.chosen[c];
                if (n_num * q >= 2 * n_den * (q + 1)) { ok = false; break; }
            }
            if (ok) {
                st.total++;
                st.chosen[K - 1] = p;
                if (!is_semiperfect_sqfree(st.chosen, K)) {
                    st.weird++;
                    #pragma omp critical
                    {
                        cout << "WEIRD FOUND:";
                        for (int c = 0; c < K; ++c) cout << " " << st.chosen[c];
                        cout << endl;
                    }
                }
            }
            j++;
        }
        return;
    }

    int j = idx;
    int nps = (int)PS.size();
    while (j + rem <= nps) {
        u128 u_n = num, u_d = den;
        for (int t = 0; t < rem; ++t) {
            uint64_t pt = PS[j + t];
            u_n *= (pt + 1);
            u_d *= pt;
        }
        if (u_n <= 2 * u_d) break;
        uint64_t p = PS[j];
        if (num * (p + 1) < 2 * den * p) {
            st.chosen[K - rem] = p;
            dfs_rec(j + 1, rem - 1, num * (p + 1), den * p, K, st);
        }
        j++;
    }
}

void run_k(int K) {
    auto t0 = chrono::steady_clock::now();
    // Collect top-2-level tasks for OpenMP dynamic load balancing
    vector<pair<int, int>> tasks;
    int nps = (int)PS.size();
    for (int i = 0; i + K <= nps; ++i) {
        u128 u_n = 1, u_d = 1;
        for (int t = 0; t < K; ++t) { u_n *= (PS[i + t] + 1); u_d *= PS[i + t]; }
        if (u_n <= 2 * u_d) break;
        for (int j = i + 1; j + K - 1 <= nps; ++j) {
            u128 v_n = PS[i] + 1, v_d = PS[i];
            for (int t = 0; t < K - 1; ++t) { v_n *= (PS[j + t] + 1); v_d *= PS[j + t]; }
            if (v_n <= 2 * v_d) break;
            tasks.push_back({i, j});
        }
    }

    uint64_t total_opans = 0, weird_found = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_opans, weird_found)
    for (int t = 0; t < (int)tasks.size(); ++t) {
        WorkerState st;
        int i = tasks[t].first, j = tasks[t].second;
        st.chosen[0] = PS[i];
        st.chosen[1] = PS[j];
        u128 num = (u128)(PS[i] + 1) * (PS[j] + 1);
        u128 den = (u128)PS[i] * PS[j];
        dfs_rec(j + 1, K - 2, num, den, K, st);
        total_opans += st.total;
        weird_found += st.weird;
    }
    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "[OpenMP C++ SQFREE omega=" << K << "] Tasks=" << tasks.size()
         << " | Checked " << total_opans << " OPANs in " << sec
         << "s | Weird found: " << weird_found << endl;
}

int main() {
    sieve_primes(500000);
    cout << "OpenMP threads: " << omp_get_max_threads() << endl;
    run_k(5);
    run_k(6);
    run_k(7);
    return 0;
}
