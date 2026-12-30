#pragma once
// Núcleos do benchmark v12, com limite de comprimento e validação de cortes de fechamento.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

constexpr int MAX_N = 12000;
constexpr int MAX_R = MAX_N + 5;
constexpr int MAX_V = 2 * MAX_R;

struct Move {
    int type; // 0 = reversal [i..j] inclusive (0-based), 1 = transposition [i..j) <-> [j..k)
    int i, j, k;
};

inline int ext_val(const vector<int>& a, int idx) {
    int n = (int)a.size();
    if (idx == 0) return 0;
    if (idx == n + 1) return n + 1;
    return a[idx - 1];
}

inline int rev_bp_gain(const vector<int>& a, int p, int q) {
    int ep = ext_val(a, p), ep1 = ext_val(a, p + 1);
    int eq = ext_val(a, q), eq1 = ext_val(a, q + 1);
    int before = ((ep1 - ep != 1) ? 1 : 0) + ((eq1 - eq != 1) ? 1 : 0);
    int after = ((-eq - ep != 1) ? 1 : 0) + ((eq1 - (-ep1) != 1) ? 1 : 0);
    return before - after;
}

inline void apply_move(vector<int>& a, const Move& m) {
    if (m.type == 0) {
        int l = m.i, r = m.j;
        while (l < r) {
            int t = -a[l];
            a[l] = -a[r];
            a[r] = t;
            ++l; --r;
        }
        if (l == r) a[l] = -a[l];
    } else {
        rotate(a.begin() + m.i, a.begin() + m.j, a.begin() + m.k);
    }
}

inline void undo_move(vector<int>& a, const Move& m) {
    if (m.type == 0) {
        apply_move(a, m);
    } else {
        int len2 = m.k - m.j;
        rotate(a.begin() + m.i, a.begin() + m.i + len2, a.begin() + m.k);
    }
}

int fast_codd_only(const vector<int>& a) {
    int n = (int)a.size();
    int r = n + 1;
    int L[MAX_R], R[MAX_R], pos_v[MAX_V];
    L[0] = 0;
    for (int i = 0; i < n; ++i) {
        int val = a[i];
        int x = (val > 0) ? val : -val;
        if (val > 0) { R[i] = 2 * x - 1; L[i + 1] = 2 * x; }
        else { R[i] = 2 * x; L[i + 1] = 2 * x - 1; }
    }
    R[n] = 2 * n + 1;
    for (int e = 0; e < r; ++e) { pos_v[L[e]] = e; pos_v[R[e]] = e; }
    array<uint8_t, MAX_R> vis{};
    int codd = 0;
    for (int e = 0; e < r; ++e) {
        if (vis[static_cast<size_t>(e)]) continue;
        int ce = e, cv = R[e], len = 0;
        while (true) {
            vis[static_cast<size_t>(ce)] = 1;
            len++;
            int gv = cv ^ 1;
            int ne = pos_v[gv];
            if (ne == e) break;
            cv = (L[ne] == gv) ? R[ne] : L[ne];
            ce = ne;
        }
        if (len & 1) codd++;
    }
    return codd;
}

int fast_count_ori_gray(const vector<int>& a) {
    int n = (int)a.size();
    uint8_t is_left[MAX_V];
    is_left[0] = 1;
    for (int i = 0; i < n; ++i) {
        int val = a[i];
        int x = (val > 0) ? val : -val;
        if (val > 0) { is_left[2 * x - 1] = 0; is_left[2 * x] = 1; }
        else { is_left[2 * x] = 0; is_left[2 * x - 1] = 1; }
    }
    is_left[2 * n + 1] = 0;
    int cnt = 0;
    for (int g = 0; g <= n; ++g) if (is_left[2 * g] == is_left[2 * g + 1]) cnt++;
    return cnt;
}

// =========================================================================
// Flat BGWorkspace (Zero per-cycle heap allocations; thread-local stack obj)
// =========================================================================
struct BGWorkspace {
    int n = 0, r = 0;
    int codd = 0, ceven = 0, total_cycles = 0;
    int nc = 0;
    Move first_ori_rev{-1, 0, 0, 0};
    Move fast_plus2_rev{-1, 0, 0, 0};

    int L[MAX_R], R[MAX_R], pos_v[MAX_V];
    uint8_t vis[MAX_R];
    int edge_cyc[MAX_R];
    int edge_pos[MAX_R];
    int8_t edge_dir[MAX_R];

    int cyc_off[MAX_R];
    int cyc_len[MAX_R];
    int flat_order[MAX_R];
    int8_t flat_dir[MAX_R];
    int flat_sorted[MAX_R];

    Move plus2_revs[MAX_R];
    int n_plus2_revs = 0;
    pair<int, int> ori_odd_revs[MAX_R];
    int n_ori_odd_revs = 0;
    pair<int, int> tmp_ori[MAX_R];

    void analyze(const vector<int>& a) {
        n = (int)a.size();
        r = n + 1;
        L[0] = 0;
        for (int i = 0; i < n; ++i) {
            int val = a[i];
            int x = (val > 0) ? val : -val;
            if (val > 0) { R[i] = 2 * x - 1; L[i + 1] = 2 * x; }
            else { R[i] = 2 * x; L[i + 1] = 2 * x - 1; }
        }
        R[n] = 2 * n + 1;
        for (int e = 0; e < r; ++e) {
            pos_v[L[e]] = e;
            pos_v[R[e]] = e;
            vis[e] = 0;
            edge_cyc[e] = -1;
        }

        codd = 0; ceven = 0; total_cycles = 0; nc = 0;
        first_ori_rev = {-1, 0, 0, 0};
        fast_plus2_rev = {-1, 0, 0, 0};
        n_plus2_revs = 0;
        n_ori_odd_revs = 0;
        int flat_ptr = 0;

        for (int e = 0; e < r; ++e) {
            if (vis[e]) continue;
            total_cycles++;
            int ce = e, cv = R[e];
            int8_t dir = 1;
            int start_ptr = flat_ptr;
            int n_tmp_ori = 0;

            while (true) {
                vis[ce] = 1;
                flat_order[flat_ptr] = ce;
                flat_dir[flat_ptr] = dir;
                flat_ptr++;
                int gv = cv ^ 1;
                int ne = pos_v[gv];

                bool exit_is_left = (dir == -1);
                bool enter_is_left = (gv == L[ne]);
                if (exit_is_left == enter_is_left) {
                    int e1 = (ce < ne) ? ce : ne;
                    int e2 = (ce < ne) ? ne : ce;
                    if (e1 < e2) {
                        tmp_ori[n_tmp_ori++] = {e1, e2};
                        if (first_ori_rev.type == -1) {
                            first_ori_rev = {0, e1, e2 - 1, 0};
                        }
                    }
                }

                if (ne == e) break;
                if (enter_is_left) { dir = 1; cv = R[ne]; }
                else { dir = -1; cv = L[ne]; }
                ce = ne;
            }

            int len = flat_ptr - start_ptr;
            if (len & 1) {
                codd++;
                if (len >= 3) {
                    for (int k = 0; k < n_tmp_ori; ++k) ori_odd_revs[n_ori_odd_revs++] = tmp_ori[k];
                }
            } else {
                ceven++;
                if (n_tmp_ori > 0) {
                    if (fast_plus2_rev.type == -1) {
                        fast_plus2_rev = {0, tmp_ori[0].first, tmp_ori[0].second - 1, 0};
                    }
                    for (int k = 0; k < n_tmp_ori; ++k) {
                        plus2_revs[n_plus2_revs++] = {0, tmp_ori[k].first, tmp_ori[k].second - 1, 0};
                    }
                }
            }

            if (len >= 2) {
                int cid = nc++;
                cyc_off[cid] = start_ptr;
                cyc_len[cid] = len;
                for (int k = 0; k < len; ++k) {
                    int ed = flat_order[start_ptr + k];
                    edge_cyc[ed] = cid;
                    edge_pos[ed] = k;
                    edge_dir[ed] = flat_dir[start_ptr + k];
                    flat_sorted[start_ptr + k] = ed;
                }
                sort(flat_sorted + start_ptr, flat_sorted + start_ptr + len);
            } else {
                flat_ptr = start_ptr;
            }
        }
    }

    inline int check_tr_plus2_o1(int p, int q, int r_idx) const {
        int cp = edge_cyc[p], cq = edge_cyc[q], cr = edge_cyc[r_idx];
        if (cp == -1 || cq == -1 || cr == -1) return 0;
        if (cp == cq && cq == cr) {
            int8_t dp = edge_dir[p];
            if (edge_dir[q] != dp || edge_dir[r_idx] != dp) return 0;
            int L_cyc = cyc_len[cp];
            int pos0 = edge_pos[p], e0 = p;
            int pos1 = edge_pos[q], e1 = q;
            int pos2 = edge_pos[r_idx], e2 = r_idx;
            if (pos0 > pos1) { swap(pos0, pos1); swap(e0, e1); }
            if (pos1 > pos2) { swap(pos1, pos2); swap(e1, e2); }
            if (pos0 > pos1) { swap(pos0, pos1); swap(e0, e1); }
            int inc = (e0 < e1) + (e1 < e2) + (e2 < e0);
            if (!((dp == 1 && inc == 1) || (dp == -1 && inc == 2))) return 0;
            int d1 = pos1 - pos0;
            int d2 = pos2 - pos1;
            int d3 = L_cyc - (pos2 - pos0);
            int delta = ((d1 & 1) + (d2 & 1) + (d3 & 1)) - (L_cyc & 1);
            return (delta >= 2) ? 1 : 0;
        }
        if (cp == cq && !(cyc_len[cp] & 1) && !(cyc_len[cr] & 1)) return -1;
        if (cp == cr && !(cyc_len[cp] & 1) && !(cyc_len[cq] & 1)) return -1;
        if (cq == cr && !(cyc_len[cq] & 1) && !(cyc_len[cp] & 1)) return -1;
        return 0;
    }
};

// =========================================================================
// Exact WDM98 (Walter, Dias & Meidanis 1998 — operates purely on c(pi))
// =========================================================================
bool find_bp_plus2_dc_ws(const BGWorkspace& ws, Move& out_mv) {
    for (int cid = 0; cid < ws.nc; ++cid) {
        int L = ws.cyc_len[cid];
        if (L < 3) continue;
        const int* O = ws.flat_order + ws.cyc_off[cid];
        int min_idx = 0;
        for (int t = 1; t < L; ++t) if (O[t] < O[min_idx]) min_idx = t;
        int e0 = O[min_idx];
        for (int t = 1; t + 1 < L; ++t) {
            int ec = O[(min_idx + t) % L];
            int eb = O[(min_idx + t + 1) % L];
            if (ec > eb) { out_mv = {1, e0, eb, ec}; return true; }
        }
    }
    return false;
}

Move find_bp_zero_for_plus2_ws(const BGWorkspace& ws) {
    int best_cid = 0, best_span = ws.r + 5;
    for (int cid = 0; cid < ws.nc; ++cid) {
        int off = ws.cyc_off[cid], L = ws.cyc_len[cid];
        int span = ws.flat_sorted[off + L - 1] - ws.flat_sorted[off];
        if (span < best_span) { best_span = span; best_cid = cid; }
    }
    const int* O = ws.flat_order + ws.cyc_off[best_cid];
    int L = ws.cyc_len[best_cid];
    int min_idx = 0;
    for (int t = 1; t < L; ++t) if (O[t] < O[min_idx]) min_idx = t;
    for (int t = 0; t + 1 < L; ++t) {
        int ea = O[(min_idx + t) % L];
        int ec = O[(min_idx + t + 1) % L];
        for (int b = ea + 1; b < ec; ++b) {
            if (ws.edge_cyc[b] != -1 && ws.edge_cyc[b] != best_cid) return {1, ea, b, ec};
        }
    }
    int off0 = ws.cyc_off[0];
    return {1, ws.flat_sorted[off0], ws.flat_sorted[off0] + 1, ws.flat_sorted[off0 + 1]};
}

vector<Move> solve_WDM(vector<int> a) {
    int n = (int)a.size();
    vector<Move> seq; seq.reserve(2 * n);
    BGWorkspace ws, nxt;
    while (true) {
        ws.analyze(a);
        if (ws.nc == 0) break;
        if (seq.size()>=static_cast<size_t>(n))
            throw std::runtime_error("WDM failed to progress within its operation bound");
        if (ws.first_ori_rev.type != -1) {
            apply_move(a, ws.first_ori_rev); seq.push_back(ws.first_ori_rev); continue;
        }
        Move m2;
        if (find_bp_plus2_dc_ws(ws, m2)) {
            apply_move(a, m2); seq.push_back(m2); continue;
        }
        Move m1 = find_bp_zero_for_plus2_ws(ws);
        apply_move(a, m1); seq.push_back(m1);
        nxt.analyze(a);
        if (find_bp_plus2_dc_ws(nxt, m2)) { apply_move(a, m2); seq.push_back(m2); }
    }
    return seq;
}

// =========================================================================
// Algorithm A+ (Core v2: Quality 1-3 + Speed 1-3)
// =========================================================================
bool find_plus2_codd_tr_ws(vector<int>& a, const BGWorkspace& ws, Move& out_mv) {
    for (int cid = 0; cid < ws.nc; ++cid) {
        int L = ws.cyc_len[cid];
        if (L < 3) continue;
        const int* O = ws.flat_order + ws.cyc_off[cid];
        const int8_t* D = ws.flat_dir + ws.cyc_off[cid];
        for (int i = 0; i < L; ++i) {
            int j = (i + 1) % L;
            if (D[i] != D[j]) continue;
            int8_t di = D[i];
            int ei = O[i], ej = O[j];
            for (int step = 2; step < L; ++step) {
                int k = (i + step) % L;
                if (D[k] != di) continue;
                int d2 = step - 1, d3 = L - step;
                if ((d2 & 1) == 0 && (d3 & 1) == 0) continue;
                int ek = O[k];
                int inc = (ei < ej) + (ej < ek) + (ek < ei);
                if ((di == 1 && inc == 1) || (di == -1 && inc == 2)) {
                    int e[3] = {ei, ej, ek};
                    sort(e, e + 3);
                    out_mv = {1, e[0], e[1], e[2]};
                    return true;
                }
            }
        }
        int cap = min(L, 28);
        for (int i = 0; i < cap; ++i) {
            int8_t di = D[i];
            int ei = O[i];
            for (int j = i + 2; j < cap; ++j) {
                if (D[j] != di) continue;
                int ej = O[j], d1 = j - i;
                for (int k = j + 1; k < cap; ++k) {
                    if (D[k] != di) continue;
                    int d2 = k - j, d3 = L - (k - i);
                    if (((d1 & 1) + (d2 & 1) + (d3 & 1)) < 2) continue;
                    int ek = O[k];
                    int inc = (ei < ej) + (ej < ek) + (ek < ei);
                    if ((di == 1 && inc == 1) || (di == -1 && inc == 2)) {
                        int e[3] = {ei, ej, ek};
                        sort(e, e + 3);
                        out_mv = {1, e[0], e[1], e[2]};
                        return true;
                    }
                }
            }
        }
    }
    int c0 = ws.codd;
    int evens[16], nev = 0;
    for (int cid = 0; cid < ws.nc && nev < 16; ++cid)
        if ((ws.cyc_len[cid] & 1) == 0) evens[nev++] = cid;
    for (int i1 = 0; i1 < nev; ++i1) {
        int off1 = ws.cyc_off[evens[i1]], L1 = min(ws.cyc_len[evens[i1]], 6);
        const int* E1 = ws.flat_sorted + off1;
        for (int i2 = 0; i2 < nev; ++i2) {
            if (i1 == i2) continue;
            int off2 = ws.cyc_off[evens[i2]], L2 = min(ws.cyc_len[evens[i2]], 6);
            const int* E2 = ws.flat_sorted + off2;
            for (int u = 0; u < L1; ++u)
                for (int v = u + 1; v < L1; ++v)
                    for (int w = 0; w < L2; ++w) {
                        int e[3] = {E1[u], E1[v], E2[w]};
                        sort(e, e + 3);
                        Move m{1, e[0], e[1], e[2]};
                        apply_move(a, m);
                        int nc_odd = fast_codd_only(a);
                        undo_move(a, m);
                        if (nc_odd - c0 >= 2) { out_mv = m; return true; }
                    }
        }
    }
    return false;
}

inline bool find_guided_plus2_fast_ws(vector<int>& a, const BGWorkspace& ws, Move& out_mv) {
    if (ws.fast_plus2_rev.type != -1) { out_mv = ws.fast_plus2_rev; return true; }
    return find_plus2_codd_tr_ws(a, ws, out_mv);
}

bool find_guided_plus2_plus_ws(vector<int>& a, const BGWorkspace& ws, Move& out_mv) {
    int best_rev_g = -1;
    Move best_rev{-1, 0, 0, 0};
    for (int idx = 0; idx < ws.n_plus2_revs; ++idx) {
        const Move& m = ws.plus2_revs[idx];
        int g = rev_bp_gain(a, m.i, m.j + 1);
        if (g > best_rev_g) {
            best_rev_g = g;
            best_rev = m;
            if (best_rev_g == 2) break;
        }
    }

    int n = ws.n;
    int c0 = ws.codd;
    int e[MAX_R + 2];
    int pos_exact[2 * MAX_R + 5];
    uint8_t is_bp[MAX_R + 2];
    const int OFFSET = n + 2;

    e[0] = 0;
    for (int i = 0; i < n; ++i) e[i + 1] = a[i];
    e[n + 1] = n + 1;
    for (int p = 0; p <= n; ++p) is_bp[p] = (e[p + 1] - e[p] != 1) ? 1 : 0;
    for (int v = -n - 1; v <= n + 1; ++v) pos_exact[v + OFFSET] = -1;
    for (int i = 0; i <= n + 1; ++i) pos_exact[e[i] + OFFSET] = i;

    auto get_pos = [&](int val) -> int {
        if (val < -n - 1 || val > n + 1) return -1;
        return pos_exact[val + OFFSET];
    };
    auto tr_gain = [&](int p, int q, int r_idx) -> int {
        int before = (int)is_bp[p] + (int)is_bp[q] + (int)is_bp[r_idx];
        int after = ((e[q + 1] - e[p] != 1) ? 1 : 0)
                  + ((e[p + 1] - e[r_idx] != 1) ? 1 : 0)
                  + ((e[r_idx + 1] - e[q] != 1) ? 1 : 0);
        return before - after;
    };

    int best_tr_g = -1;
    Move best_tr{-1, 0, 0, 0};
    int min_needed = (best_rev_g == -1) ? 1 : max(2, best_rev_g + 1);

    auto test_tr = [&](int p, int q, int r_idx) {
        if (p < 0 || p >= q || q >= r_idx || r_idx > n) return;
        int g = tr_gain(p, q, r_idx);
        if (g < min_needed || g <= best_tr_g) return;
        int chk = ws.check_tr_plus2_o1(p, q, r_idx);
        if (chk == 0) return;
        Move m{1, p, q, r_idx};
        if (chk == 1) { best_tr_g = g; best_tr = m; return; }
        apply_move(a, m);
        int nc_odd = fast_codd_only(a);
        undo_move(a, m);
        if (nc_odd - c0 >= 2) { best_tr_g = g; best_tr = m; }
    };

    for (int p = 0; p <= n && best_tr_g < 3; ++p) {
        if (!is_bp[p]) continue;
        int idx_q1 = get_pos(e[p] + 1);
        int q1 = (idx_q1 >= 1) ? (idx_q1 - 1) : -1;
        int r2 = get_pos(e[p + 1] - 1);
        if (q1 > p && r2 > q1 && r2 <= n) test_tr(p, q1, r2);
        if (min_needed <= 2 && best_tr_g < 3) {
            if (q1 > p && q1 < n) {
                int idx_r3 = get_pos(e[q1] + 1);
                if (idx_r3 >= 1) test_tr(p, q1, idx_r3 - 1);
            }
            if (r2 > p && r2 <= n) {
                int q3 = get_pos(e[r2 + 1] - 1);
                if (q3 > p && q3 < r2) test_tr(p, q3, r2);
            }
        }
    }

    if (best_tr_g > best_rev_g) { out_mv = best_tr; return true; }
    if (best_rev_g >= 0) { out_mv = best_rev; return true; }
    if (best_tr_g == 1) { out_mv = best_tr; return true; }

    Move fallback{-1, 0, 0, 0};
    int fallback_g = -1;
    for (int cid = 0; cid < ws.nc; ++cid) {
        int L = ws.cyc_len[cid];
        if (L < 3) continue;
        const int* O = ws.flat_order + ws.cyc_off[cid];
        const int8_t* D = ws.flat_dir + ws.cyc_off[cid];
        for (int i = 0; i < L; ++i) {
            int j = (i + 1) % L;
            if (D[i] != D[j]) continue;
            int8_t di = D[i];
            int ei = O[i], ej = O[j];
            for (int step = 2; step < L; ++step) {
                int k = (i + step) % L;
                if (D[k] != di) continue;
                int d2 = step - 1, d3 = L - step;
                if ((d2 & 1) == 0 && (d3 & 1) == 0) continue;
                int ek = O[k];
                int inc = (ei < ej) + (ej < ek) + (ek < ei);
                if ((di == 1 && inc == 1) || (di == -1 && inc == 2)) {
                    int ed[3] = {ei, ej, ek};
                    sort(ed, ed + 3);
                    int g = tr_gain(ed[0], ed[1], ed[2]);
                    if (g > fallback_g) {
                        fallback_g = g;
                        fallback = {1, ed[0], ed[1], ed[2]};
                        if (fallback_g >= 1) { out_mv = fallback; return true; }
                    }
                }
            }
        }
    }
    if (fallback.type != -1) { out_mv = fallback; return true; }
    return find_plus2_codd_tr_ws(a, ws, out_mv);
}

bool find_atomic_34_ws(vector<int>& a, const BGWorkspace& ws0, BGWorkspace& ws1,
                       BGWorkspace& ws2, vector<Move>& out_seq) {
    int c0 = ws0.codd;
    int nc = ws0.nc;
    int lim_c = min(nc, 8);
    Move cands[64];
    int ncand = 0;

    for (int cid = 0; cid < lim_c && ncand < 32; ++cid) {
        int L = ws0.cyc_len[cid];
        if (L < 3) continue;
        const int* E = ws0.flat_sorted + ws0.cyc_off[cid];
        if (L >= 5 && ncand < 32) cands[ncand++] = {1, E[0], E[2], E[4]};
        if (L == 5 && ncand < 32) cands[ncand++] = {1, E[0], E[3], E[4]};
        int cap = min(L, 5);
        for (int u = 0; u < cap && ncand < 32; ++u)
            for (int v = u + 1; v < cap && ncand < 32; ++v)
                cands[ncand++] = {0, E[u], E[v] - 1, 0};
    }

    int three_cids[8], n3 = 0;
    for (int cid = 0; cid < nc && n3 < 8; ++cid)
        if (ws0.cyc_len[cid] == 3) three_cids[n3++] = cid;
    int pairs_added = 0;
    for (int p1 = 0; p1 < n3 && pairs_added < 3 && ncand < 60; ++p1) {
        for (int p2 = p1 + 1; p2 < n3 && pairs_added < 3 && ncand < 60; ++p2) {
            const int* E1 = ws0.flat_sorted + ws0.cyc_off[three_cids[p1]];
            const int* E2 = ws0.flat_sorted + ws0.cyc_off[three_cids[p2]];
            for (int u = 0; u < 3 && ncand < 64; ++u)
                for (int v = u + 1; v < 3 && ncand < 64; ++v)
                    for (int w = 0; w < 3 && ncand < 64; ++w) {
                        int e[3] = {E1[u], E1[v], E2[w]};
                        sort(e, e + 3);
                        cands[ncand++] = {1, e[0], e[1], e[2]};
                    }
            pairs_added++;
        }
    }

    for (int idx = 0; idx < ncand; ++idx) {
        const Move& m1 = cands[idx];
        apply_move(a, m1);
        ws1.analyze(a);
        if (ws1.codd >= c0) {
            Move m2;
            if (find_guided_plus2_fast_ws(a, ws1, m2)) {
                apply_move(a, m2);
                ws2.analyze(a);
                if (ws2.codd - c0 >= 4) {
                    undo_move(a, m2); undo_move(a, m1);
                    out_seq = {m1, m2}; return true;
                }
                Move m3;
                if (find_guided_plus2_fast_ws(a, ws2, m3)) {
                    apply_move(a, m3);
                    int c3 = fast_codd_only(a);
                    undo_move(a, m3);
                    if (c3 - c0 >= 4) {
                        undo_move(a, m2); undo_move(a, m1);
                        out_seq = {m1, m2, m3}; return true;
                    }
                }
                undo_move(a, m2);
            }
        }
        undo_move(a, m1);
    }
    return false;
}

void phase2_closure_ws(vector<int>& a, const BGWorkspace& ws, BGWorkspace& ws_nxt, vector<Move>& seq) {
    if (ws.n_ori_odd_revs > 0) {
        int max_bp = -100;
        for (int idx = 0; idx < ws.n_ori_odd_revs; ++idx) {
            int g = rev_bp_gain(a, ws.ori_odd_revs[idx].first, ws.ori_odd_revs[idx].second);
            if (g > max_bp) max_bp = g;
        }
        int best_sc = -1;
        Move best_mv{0, ws.ori_odd_revs[0].first, ws.ori_odd_revs[0].second - 1, 0};
        int tested = 0;
        for (int idx = 0; idx < ws.n_ori_odd_revs; ++idx) {
            int p = ws.ori_odd_revs[idx].first, q = ws.ori_odd_revs[idx].second;
            if (rev_bp_gain(a, p, q) != max_bp) continue;
            Move cand{0, p, q - 1, 0};
            apply_move(a, cand);
            int sc = fast_count_ori_gray(a);
            undo_move(a, cand);
            if (sc > best_sc) { best_sc = sc; best_mv = cand; }
            if (++tested >= 64) break;
        }
        apply_move(a, best_mv); seq.push_back(best_mv);
        return;
    }
    if (ws.first_ori_rev.type != -1) { apply_move(a, ws.first_ori_rev); seq.push_back(ws.first_ori_rev); return; }
    Move m2;
    if (find_bp_plus2_dc_ws(ws, m2)) { apply_move(a, m2); seq.push_back(m2); return; }
    Move m1 = find_bp_zero_for_plus2_ws(ws);
    if (!(0 <= m1.i && m1.i < m1.j && m1.j < m1.k && m1.k <= ws.n)) return;
    apply_move(a, m1); seq.push_back(m1);
    ws_nxt.analyze(a);
    if (find_bp_plus2_dc_ws(ws_nxt, m2)) { apply_move(a, m2); seq.push_back(m2); }
}

vector<Move> solve_A_plus(vector<int> a) {
    int n = (int)a.size();
    vector<Move> seq; seq.reserve(2 * n);
    BGWorkspace ws0, ws1, ws2;
    vector<Move> seq34;
    while (seq.size() <= 2 * a.size()) {
        ws0.analyze(a);
        if (ws0.nc == 0) return seq;
        Move mv;
        if (find_guided_plus2_plus_ws(a, ws0, mv)) {
            apply_move(a, mv); seq.push_back(mv);
        } else if (find_atomic_34_ws(a, ws0, ws1, ws2, seq34)) {
            for (const auto& m : seq34) { apply_move(a, m); seq.push_back(m); }
        } else {
            const auto before = seq.size();
            phase2_closure_ws(a, ws0, ws1, seq);
            if (seq.size() == before) return {};
        }
    }
    return {};
}

// =========================================================================
// Exact O(n^2) BRPR and BRPT
// =========================================================================
vector<Move> solve_BRP(vector<int> a, bool favor_rev) {
    int n = (int)a.size();
    vector<Move> seq; seq.reserve(2 * n);
    int e[MAX_R + 2], pos_exact[2 * MAX_R + 5], next_bp[MAX_R + 2], prev_bp[MAX_R + 2];
    uint8_t is_bp[MAX_R + 2];
    const int OFFSET = n + 2;

    while (seq.size() <= 2 * a.size()) {
        e[0] = 0;
        for (int i = 0; i < n; ++i) e[i + 1] = a[i];
        e[n + 1] = n + 1;
        int nb = 0;
        for (int p = 0; p <= n; ++p) { is_bp[p] = (e[p + 1] - e[p] != 1) ? 1 : 0; nb += is_bp[p]; }
        if (nb == 0) return seq;

        for (int v = -n - 1; v <= n + 1; ++v) pos_exact[v + OFFSET] = -1;
        for (int i = 0; i <= n + 1; ++i) pos_exact[e[i] + OFFSET] = i;
        auto get_pos = [&](int val) -> int {
            if (val < -n - 1 || val > n + 1) return -1;
            return pos_exact[val + OFFSET];
        };
        int cur = -1;
        for (int p = 0; p <= n; ++p) { prev_bp[p] = cur; if (is_bp[p]) cur = p; }
        cur = -1;
        for (int p = n; p >= 0; --p) { next_bp[p] = cur; if (is_bp[p]) cur = p; }

        auto rg = [&](int p, int q) -> int {
            int before = (int)is_bp[p] + (int)is_bp[q];
            int after = ((-e[q] - e[p] != 1) ? 1 : 0) + ((e[q + 1] - (-e[p + 1]) != 1) ? 1 : 0);
            return before - after;
        };
        auto tg = [&](int p, int q, int r_idx) -> int {
            int before = (int)is_bp[p] + (int)is_bp[q] + (int)is_bp[r_idx];
            int after = ((e[q + 1] - e[p] != 1) ? 1 : 0)
                      + ((e[p + 1] - e[r_idx] != 1) ? 1 : 0)
                      + ((e[r_idx + 1] - e[q] != 1) ? 1 : 0);
            return before - after;
        };

        int best_rev_g = 0; Move best_rev{-1, 0, 0, 0};
        for (int p = 0; p <= n; ++p) {
            if (!is_bp[p]) continue;
            int q1 = get_pos(-(e[p] + 1));
            if (q1 > p && q1 <= n) { int g = rg(p, q1); if (g > best_rev_g) { best_rev_g = g; best_rev = {0, p, q1 - 1, 0}; } }
            int idx2 = get_pos(1 - e[p + 1]);
            if (idx2 > p + 1 && idx2 <= n + 1) { int q2 = idx2 - 1; int g = rg(p, q2); if (g > best_rev_g) { best_rev_g = g; best_rev = {0, p, q2 - 1, 0}; } }
        }

        int best_tr_g = 0; Move best_tr{-1, 0, 0, 0};
        auto consider_tr = [&](int p, int q, int r_idx) {
            if (p >= 0 && p < q && q < r_idx && r_idx <= n) {
                int g = tg(p, q, r_idx);
                if (g > best_tr_g) { best_tr_g = g; best_tr = {1, p, q, r_idx}; }
            }
        };
        for (int p = 0; p <= n; ++p) {
            if (!is_bp[p]) continue;
            int idx_q1 = get_pos(e[p] + 1);
            int q1 = (idx_q1 >= 1) ? (idx_q1 - 1) : -1;
            int r2 = get_pos(e[p + 1] - 1);
            if (q1 > p && r2 > q1 && r2 <= n) consider_tr(p, q1, r2);
            if (q1 > p && q1 < n) {
                int idx_r3 = get_pos(e[q1] + 1);
                if (idx_r3 >= 1) consider_tr(p, q1, idx_r3 - 1);
                if (best_tr_g < 1 && next_bp[q1] != -1) consider_tr(p, q1, next_bp[q1]);
            }
            if (r2 > p && r2 <= n) {
                int q3 = get_pos(e[r2 + 1] - 1);
                if (q3 > p && q3 < r2) consider_tr(p, q3, r2);
                if (best_tr_g < 1 && next_bp[p] != -1 && next_bp[p] < r2) consider_tr(p, next_bp[p], r2);
            }
        }
        if (best_tr_g < 1) {
            for (int q = 1; q < n; ++q) {
                if (!is_bp[q]) continue;
                int idx_r = get_pos(e[q] + 1);
                if (idx_r >= 1) {
                    int r_idx = idx_r - 1;
                    if (r_idx > q && r_idx <= n && prev_bp[q] != -1) {
                        consider_tr(prev_bp[q], q, r_idx);
                        if (best_tr_g >= 1) break;
                    }
                }
            }
        }

        Move chosen{-1, 0, 0, 0};
        if (best_rev_g > 0 || best_tr_g > 0) {
            chosen = favor_rev ? ((best_rev_g >= best_tr_g) ? best_rev : best_tr)
                               : ((best_tr_g >= best_rev_g) ? best_tr : best_rev);
        } else {
            int l = 0; while (l < n && a[l] > 0) ++l;
            if (l == n) return {};
            int r_idx = l; while (r_idx + 1 < n && !is_bp[r_idx + 1]) ++r_idx;
            chosen = {0, l, r_idx, 0};
        }
        apply_move(a, chosen); seq.push_back(chosen);
    }
    return {};
}

bool verify_sorted(vector<int> a, const vector<Move>& seq) {
    for (const auto& m : seq) apply_move(a, m);
    for (int i = 0; i < (int)a.size(); ++i) if (a[i] != i + 1) return false;
    return true;
}

// =========================================================================
// Instance Generators
// =========================================================================
vector<int> make_structured_instance(int n, mt19937_64& rng) {
    vector<int> a(n); iota(a.begin(), a.end(), 1);
    int pos = 0;
    while (pos + 2 <= n) {
        int mode = (int)(rng() % 3);
        if (mode == 0) { int x = pos + 1; a[pos] = +(x + 1); a[pos + 1] = -x; pos += 2; }
        else if (mode == 1) { int x = pos + 1; a[pos] = -x; a[pos + 1] = -(x + 1); pos += 2; }
        else if (pos + 4 <= n) { int x = pos + 1; a[pos] = +(x + 3); a[pos + 1] = -(x + 2); a[pos + 2] = +(x + 1); a[pos + 3] = -x; pos += 4; }
        else { int x = pos + 1; a[pos] = +(x + 1); a[pos + 1] = -x; pos += 2; }
    }
    return a;
}

vector<int> make_evolutionary_instance(int n, int n_rev, int n_tr, mt19937_64& rng) {
    vector<int> a(n); iota(a.begin(), a.end(), 1);
    vector<int> ops(n_rev, 0); ops.insert(ops.end(), n_tr, 1);
    shuffle(ops.begin(), ops.end(), rng);
    for (int op : ops) {
        if (op == 0) {
            int i = (int)(rng() % n), j = (int)(rng() % n);
            if (i > j) swap(i, j);
            apply_move(a, {0, i, j, 0});
        } else {
            int x[3];
            do { x[0] = (int)(rng() % (n + 1)); x[1] = (int)(rng() % (n + 1)); x[2] = (int)(rng() % (n + 1)); }
            while (x[0] == x[1] || x[1] == x[2] || x[0] == x[2]);
            sort(x, x + 3);
            apply_move(a, {1, x[0], x[1], x[2]});
        }
    }
    return a;
}

