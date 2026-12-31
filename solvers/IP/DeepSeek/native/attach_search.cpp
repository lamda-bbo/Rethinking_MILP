#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;

struct Instance {
    int n = 0, k = 0, R = 0;
    std::vector<double> target, maxcoef, cap, wd, ws;
    double d(int r, int i) const { return wd[r * n + i]; }
    double s(int r, int b, int i) const { return ws[(r * k + b) * n + i]; }
    double c(int b, int r) const { return cap[b * R + r]; }
};

static bool read_instance(const std::string& path, Instance& in) {
    std::ifstream f(path);
    if (!f) return false;
    f >> in.n >> in.k >> in.R;
    in.target.resize(in.R); in.maxcoef.resize(in.R);
    for (double& v : in.target) f >> v;
    for (double& v : in.maxcoef) f >> v;
    in.cap.resize(in.k * in.R);
    for (double& v : in.cap) f >> v;
    in.wd.resize(in.R * in.n);
    for (double& v : in.wd) f >> v;
    in.ws.resize(in.R * in.k * in.n);
    for (double& v : in.ws) f >> v;
    return static_cast<bool>(f);
}

struct RNG {
    std::mt19937_64 g;
    explicit RNG(uint64_t s) : g(s) {}
    uint64_t u64() { return g(); }
    int integer(int a, int b) { return a + static_cast<int>(g() % (b - a + 1)); }
    double real() { return std::generate_canonical<double, 53>(g); }
};

struct State {
    const Instance& in;
    int H = 0, m = 0;
    std::vector<int> heavy;   // item indices
    std::vector<int> light_items; // slot -> original item index
    std::vector<int> lab;     // light slot -> 0..H-1 heavy bin, H = pool
    std::vector<double> S;    // H*R attached light deficit weights
    std::vector<double> SS;   // H*R attached light supply weights
    std::vector<double> tld, tls; // total light weights / supply weights
    std::vector<double> pool; // R average pool loads
    std::vector<double> pdef; // R pool deficits
    std::vector<double> hdef; // H*R heavy deficits
    std::vector<double> mdef; // R worst deficits
    double total_def = 0.0, m_obj = 0.0, obj = 1e100;
    bool feasible = true;

    State(const Instance& inst, int hcount, const std::vector<int>& hitems, const std::vector<int>& labels)
        : in(inst), H(hcount), heavy(hitems), lab(labels) {
        m = in.n - H;
        for (int i = 0; i < in.n; ++i) {
            if (std::find(heavy.begin(), heavy.end(), i) == heavy.end()) light_items.push_back(i);
        }
        S.assign(H * in.R, 0.0); SS.assign(H * in.R, 0.0);
        tld.assign(in.R, 0.0); tls.assign(in.R, 0.0);
        for (int q = 0; q < m; ++q) {
            int i = light_items[q];
            for (int r = 0; r < in.R; ++r) {
                tld[r] += in.d(r, i);
                tls[r] += in.s(r, H, i);
            }
            int j = lab[q];
            if (j >= 0 && j < H) {
                for (int r = 0; r < in.R; ++r) {
                    S[j * in.R + r] += in.d(r, i);
                    SS[j * in.R + r] += in.s(r, j, i);
                }
            }
        }
        recompute();
    }

    State& operator=(const State& o) {
        if (this != &o) {
            H = o.H; m = o.m; heavy = o.heavy; light_items = o.light_items; lab = o.lab;
            tld = o.tld; tls = o.tls;
            S = o.S; SS = o.SS; pool = o.pool; pdef = o.pdef;
            hdef = o.hdef; mdef = o.mdef; total_def = o.total_def;
            m_obj = o.m_obj; obj = o.obj; feasible = o.feasible;
        }
        return *this;
    }

    void rebuild() {
        const int R = in.R;
        std::fill(S.begin(), S.end(), 0.0);
        std::fill(SS.begin(), SS.end(), 0.0);
        for (int q = 0; q < m; ++q) {
            int i = light_items[q];
            int j = lab[q];
            if (j >= 0 && j < H) {
                for (int r = 0; r < R; ++r) {
                    S[j * R + r] += in.d(r, i);
                    SS[j * R + r] += in.s(r, j, i);
                }
            }
        }
        recompute();
    }

    void recompute() {
        const int R = in.R;
        feasible = true;
        for (int j = 0; j < H; ++j) {
            for (int r = 0; r < R; ++r) {
                if (in.s(r, j, heavy[j]) + SS[j * R + r] > in.c(j, r) + 1e-9) feasible = false;
            }
        }
        const auto& TL = tld;
        const auto& TLS = tls;
        pool.assign(R, 0.0); pdef.assign(R, 0.0); mdef.assign(R, 0.0);
        hdef.assign(H * R, 0.0);
        const double pool_count = static_cast<double>(in.k - H);
        total_def = 0.0; m_obj = 0.0;
        for (int r = 0; r < R; ++r) {
            double sub = 0.0;
            for (int j = 0; j < H; ++j) {
                double lad = in.d(r, heavy[j]) + S[j * R + r];
                double hd = std::max(0.0, in.target[r] - lad);
                hdef[j * R + r] = hd;
                total_def += hd;
                sub += S[j * R + r];
                if (hd > mdef[r]) mdef[r] = hd;
            }
            pool[r] = (TL[r] - sub) / pool_count;
            pdef[r] = std::max(0.0, in.target[r] - pool[r]);
            total_def += pool_count * pdef[r];
            if (pdef[r] > mdef[r]) mdef[r] = pdef[r];
            double remsup = (TLS[r] - ([&]() {
                double z = 0.0; for (int j = 0; j < H; ++j) z += SS[j * R + r]; return z;
            })()) / pool_count;
            double avgcap = 0.0;
            for (int b = H; b < in.k; ++b) avgcap += in.c(b, r);
            avgcap /= pool_count;
            if (remsup > avgcap + 1e-9) feasible = false;
            m_obj += in.maxcoef[r] * mdef[r];
        }
        obj = total_def + m_obj;
        if (!feasible) obj = 1e80;
    }
};

// Fast incremental evaluator for one or two relabelings (a swap when has_j is true).
static double eval_change_fast(const State& st, int i, int ni, int j, int nj, bool has_j, bool& ok) {
    const int H = st.H, R = st.in.R;
    int old_i = st.lab[i];
    double newS[8][8] = {}, newSS[8][8] = {};
    for (int q = 0; q < H; ++q)
        for (int r = 0; r < R; ++r) {
            newS[q][r] = st.S[q * R + r];
            newSS[q][r] = st.SS[q * R + r];
        }
    auto adjust = [&](int slot, int oldl, int newl) {
        int item = st.light_items[slot];
        for (int r = 0; r < R; ++r) {
            if (oldl < H) {
                newS[oldl][r] -= st.in.d(r, item);
                newSS[oldl][r] -= st.in.s(r, oldl, item);
            }
            if (newl < H) {
                newS[newl][r] += st.in.d(r, item);
                newSS[newl][r] += st.in.s(r, newl, item);
            }
        }
    };
    adjust(i, old_i, ni);
    if (has_j) adjust(j, st.lab[j], nj);
    ok = true;
    for (int q = 0; q < H; ++q)
        for (int r = 0; r < R; ++r)
            if (st.in.s(r, q, st.heavy[q]) + newSS[q][r] > st.in.c(q, r) + 1e-9) ok = false;
    double pool_cnt = static_cast<double>(st.in.k - H);
    double total_def = 0.0, mobj = 0.0;
    for (int r = 0; r < R; ++r) {
        double sumS = 0.0, sumSS = 0.0;
        for (int q = 0; q < H; ++q) {
            sumS += newS[q][r];
            sumSS += newSS[q][r];
        }
        double avgcap = 0.0;
        for (int b = H; b < st.in.k; ++b) avgcap += st.in.c(b, r);
        avgcap /= pool_cnt;
        if ((st.tls[r] - sumSS) / pool_cnt > avgcap + 1e-9) ok = false;
        double pool = (st.tld[r] - sumS) / pool_cnt;
        double pd = std::max(0.0, st.in.target[r] - pool);
        double md = pd;
        total_def += pool_cnt * pd;
        for (int q = 0; q < H; ++q) {
            double hd = std::max(0.0, st.in.target[r] - (st.in.d(r, st.heavy[q]) + newS[q][r]));
            total_def += hd;
            if (hd > md) md = hd;
        }
        mobj += st.in.maxcoef[r] * md;
    }
    return ok ? total_def + mobj : 1e80;
}

static bool read_labels(const std::string& path, int m, std::vector<int>& lab) {
    std::ifstream f(path);
    if (!f) return false;
    lab.resize(m);
    for (int i = 0; i < m; ++i) if (!(f >> lab[i])) return false;
    return true;
}

int main(int argc, char** argv) {
    if (argc < 4) return 2;
    Instance in;
    if (!read_instance(argv[1], in)) return 2;
    double seconds = std::stod(argv[2]);
    std::string out_path = argv[3];
    uint64_t seed = argc >= 5 ? std::stoull(argv[4]) : 12345;
    std::vector<int> init_labels;
    if (argc >= 6) read_labels(argv[5], in.n - 5, init_labels);

    // Identify heavy items as the items with largest aggregate deficit weight.
    std::vector<int> ord(in.n);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        double sa = 0, sb = 0;
        for (int r = 0; r < in.R; ++r) { sa += in.d(r, a); sb += in.d(r, b); }
        if (sa != sb) return sa > sb;
        return a < b;
    });
    int H = 5;
    if (H >= in.k) H = in.k - 1;
    std::vector<int> heavy(ord.begin(), ord.begin() + H);
    const int m = in.n - H;
    // Map item index -> light index slot.
    std::vector<int> slot(in.n, -1), item_of_slot;
    for (int i = 0; i < in.n; ++i) {
        bool ish = false;
        for (int x : heavy) if (x == i) ish = true;
        if (!ish) { slot[i] = static_cast<int>(item_of_slot.size()); item_of_slot.push_back(i); }
    }
    auto build_labels = [&](const std::vector<int>& all_labels) {
        std::vector<int> lab(m);
        for (int s = 0; s < m; ++s) lab[s] = all_labels[slot[s]];
        return lab;
    };
    std::vector<int> lab0;
    if (static_cast<int>(init_labels.size()) == m) lab0 = init_labels;
    else lab0.assign(m, H);

    State cur(in, H, heavy, lab0);
    State best = cur;
    RNG rng(seed);
    const auto start = Clock::now();
    const auto deadline = start + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
    std::vector<std::vector<int>> tabu(m, std::vector<int>(H + 1, 0));
    int iter = 0, restarts = 0, since = 0;

    auto greedy = [&](bool randomize) {
        std::vector<int> lab(m, H);
        State s(in, H, heavy, lab);
        // Attach items only when immediately improving; random restarts perturb this.
        std::vector<int> items(m);
        std::iota(items.begin(), items.end(), 0);
        std::sort(items.begin(), items.end(), [&](int a, int b) {
            double sa = 0, sb = 0;
            for (int r = 0; r < in.R; ++r) { sa += in.d(r, item_of_slot[a]); sb += in.d(r, item_of_slot[b]); }
            return sa > sb;
        });
        if (randomize) std::shuffle(items.begin(), items.end(), rng.g);
        for (int idx : items) {
            int bestj = H; double bestv = s.obj;
            for (int j = 0; j < H; ++j) {
                bool ok; double v = eval_change_fast(s, idx, j, -1, -1, false, ok);
                if (ok && v < bestv - 1e-12) { bestv = v; bestj = j; }
            }
            if (bestj != H) {
                s.lab[idx] = bestj;
                State ns(in, H, heavy, s.lab);
                s = ns;
            }
        }
        return s;
    };

    for (int g = 0; g < 12 && Clock::now() < deadline; ++g) {
        State s = greedy(g > 0);
        if (s.obj < best.obj) best = s;
    }
    cur = best;
    if (static_cast<int>(init_labels.size()) == m) {
        // Also compare with the supplied full-solution attachment.
        State s = cur; s.lab = lab0; s.rebuild();
        if (s.obj < best.obj) { best = s; cur = s; }
    }

    while (Clock::now() < deadline) {
        ++iter;
        int best_type = -1, best_i = -1, best_j = -1;
        int best_oi = -1, best_oj = -1, best_ni = -1, best_nj = -1;
        double bestv = 1e100;
        for (int i = 0; i < m; ++i) {
            int old = cur.lab[i];
            for (int nb = 0; nb <= H; ++nb) {
                if (nb == old) continue;
                bool ok; double v = eval_change_fast(cur, i, nb, -1, -1, false, ok);
                if (!ok) continue;
                bool is_tabu = tabu[i][nb] > iter;
                if ((!is_tabu || v < best.obj - 1e-11) && v < bestv) {
                    bestv = v; best_type = 0; best_i = i; best_oi = old; best_ni = nb;
                }
            }
        }
        for (int i = 0; i < m; ++i) {
            int li = cur.lab[i];
            for (int j = i + 1; j < m; ++j) {
                int lj = cur.lab[j];
                if (li == lj) continue;
                bool ok; double v = eval_change_fast(cur, i, lj, j, li, true, ok);
                if (!ok) continue;
                bool is_tabu = tabu[i][lj] > iter || tabu[j][li] > iter;
                if ((!is_tabu || v < best.obj - 1e-11) && v < bestv) {
                    bestv = v; best_type = 1; best_i = i; best_j = j;
                    best_oi = li; best_nj = li;
                }
            }
        }
        if (best_type < 0) break;
        if (best_type == 0) {
            cur.lab[best_i] = best_ni;
            int ten = 7 + static_cast<int>(8 * rng.real());
            tabu[best_i][best_oi] = iter + ten;
        } else {
            int li = cur.lab[best_i], lj = cur.lab[best_j];
            cur.lab[best_i] = lj;
            cur.lab[best_j] = li;
            int ten = 7 + static_cast<int>(8 * rng.real());
            tabu[best_i][li] = iter + ten;
            tabu[best_j][lj] = iter + ten;
        }
        cur.rebuild();
        if (cur.obj < best.obj - 1e-11) {
            best = cur; since = 0;
        } else ++since;
        if (since > 800) {
            ++restarts;
            if (restarts % 3 == 0) {
                std::vector<int> rl(m, H);
                State s(in, H, heavy, rl);
                // Start from an empty pool and attach a random number of feasible items.
                int tries = 20 + rng.integer(0, 40);
                for (int q = 0; q < tries; ++q) {
                    int i = rng.integer(0, m - 1);
                    if (s.lab[i] < H) continue;
                    int j = rng.integer(0, H - 1);
                    s.lab[i] = j;
                    s.rebuild();
                    if (!s.feasible) { s.lab[i] = H; s.rebuild(); }
                }
                cur = s;
            } else if (restarts % 3 == 1) {
                cur = greedy(true);
            } else {
                cur = best;
                int kicks = 5 + rng.integer(0, 20);
                for (int q = 0; q < kicks; ++q) {
                    int i = rng.integer(0, m - 1);
                    cur.lab[i] = rng.integer(0, H);
                }
                cur.rebuild();
                if (!cur.feasible) cur = best;
            }
            std::fill(tabu.begin(), tabu.end(), std::vector<int>(H + 1, 0));
            iter = 0; since = 0;
        }
    }

    std::ofstream out(out_path);
    out << std::setprecision(17) << best.obj << " " << best.total_def << " " << (best.obj - best.total_def) << "\n";
    // Output in full original item order: heavy items get labels 0..H-1, lights get 0..H.
    std::vector<int> outlab(in.n, H);
    for (int j = 0; j < H; ++j) outlab[heavy[j]] = j;
    for (int s = 0; s < m; ++s) outlab[item_of_slot[s]] = best.lab[s];
    for (int i = 0; i < in.n; ++i) out << outlab[i] << " ";
    out << "\n";
    return 0;
}
