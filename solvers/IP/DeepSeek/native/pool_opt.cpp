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

struct State {
    const Instance& in;
    int H, m, pool_bins;
    std::vector<int> x;
    std::vector<double> ld, ls, def, mdef, base_heavy_def;
    double total_def = 0.0, obj = 1e100;

    State(const Instance& inst, int hcount, const std::vector<int>& initial)
        : in(inst), H(hcount), pool_bins(inst.k - hcount), x(initial) {
        ld.assign(in.k * in.R, 0.0); ls.assign(in.k * in.R, 0.0);
        def.assign(in.k * in.R, 0.0); mdef.assign(in.R, 0.0);
        recompute_from_x();
    }

    State& operator=(const State& o) {
        if (this != &o) {
            H = o.H; m = o.m; pool_bins = o.pool_bins; x = o.x;
            ld = o.ld; ls = o.ls; def = o.def; mdef = o.mdef;
            base_heavy_def = o.base_heavy_def; total_def = o.total_def; obj = o.obj;
        }
        return *this;
    }

    void recompute_from_x() {
        const int k = in.k, R = in.R;
        std::fill(ld.begin(), ld.end(), 0.0);
        std::fill(ls.begin(), ls.end(), 0.0);
        for (int i = 0; i < in.n; ++i) {
            int b = x[i];
            for (int r = 0; r < R; ++r) {
                ld[b * R + r] += in.d(r, i);
                ls[b * R + r] += in.s(r, b, i);
            }
        }
        recompute();
    }

    void recompute() {
        const int k = in.k, R = in.R;
        total_def = 0.0;
        std::fill(def.begin(), def.end(), 0.0);
        std::fill(mdef.begin(), mdef.end(), 0.0);
        for (int b = 0; b < k; ++b) {
            for (int r = 0; r < R; ++r) {
                double d = std::max(0.0, in.target[r] - ld[b * R + r]);
                def[b * R + r] = d;
                total_def += d;
                if (d > mdef[r]) mdef[r] = d;
            }
        }
        obj = total_def;
        for (int r = 0; r < R; ++r) obj += in.maxcoef[r] * mdef[r];
    }

    bool feasible() const {
        for (int b = 0; b < in.k; ++b)
            for (int r = 0; r < in.R; ++r)
                if (ls[b * in.R + r] > in.c(b, r) + 1e-8) return false;
        return true;
    }
};

struct RNG {
    std::mt19937_64 g;
    explicit RNG(uint64_t s) : g(s) {}
    int integer(int a, int b) { return a + static_cast<int>(g() % (b - a + 1)); }
    double real() { return std::generate_canonical<double, 53>(g); }
    double gauss() {
        double u1 = std::max(1e-300, real()), u2 = real();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
};

static bool eval_move(const State& st, int i, int a, int b, double& val) {
    const int k = st.in.k, R = st.in.R;
    for (int r = 0; r < R; ++r)
        if (st.ls[b * R + r] + st.in.s(r, b, i) > st.in.c(b, r) + 1e-9) return false;
    double total = st.total_def, mobj = 0.0;
    for (int r = 0; r < R; ++r) {
        double da = st.def[a * R + r], db = st.def[b * R + r];
        double wi = st.in.d(r, i);
        double dan = std::max(0.0, st.in.target[r] - (st.ld[a * R + r] - wi));
        double dbn = std::max(0.0, st.in.target[r] - (st.ld[b * R + r] + wi));
        total += dan + dbn - da - db;
        double md = std::max(dan, dbn);
        for (int q = st.H; q < k; ++q) {
            if (q == a || q == b) continue;
            if (st.def[q * R + r] > md) md = st.def[q * R + r];
        }
        mobj += st.in.maxcoef[r] * md;
    }
    val = total + mobj;
    return true;
}

static bool eval_swap(const State& st, int i, int j, int a, int b, double& val) {
    const int k = st.in.k, R = st.in.R;
    for (int r = 0; r < R; ++r) {
        if (st.ls[a * R + r] - st.in.s(r, a, i) + st.in.s(r, a, j) > st.in.c(a, r) + 1e-9) return false;
        if (st.ls[b * R + r] - st.in.s(r, b, j) + st.in.s(r, b, i) > st.in.c(b, r) + 1e-9) return false;
    }
    double total = st.total_def, mobj = 0.0;
    for (int r = 0; r < R; ++r) {
        double wi = st.in.d(r, i), wj = st.in.d(r, j);
        double dan = std::max(0.0, st.in.target[r] - (st.ld[a * R + r] - wi + wj));
        double dbn = std::max(0.0, st.in.target[r] - (st.ld[b * R + r] - wj + wi));
        double da = st.def[a * R + r], db = st.def[b * R + r];
        total += dan + dbn - da - db;
        double md = std::max(dan, dbn);
        for (int q = st.H; q < k; ++q) {
            if (q == a || q == b) continue;
            if (st.def[q * R + r] > md) md = st.def[q * R + r];
        }
        mobj += st.in.maxcoef[r] * md;
    }
    val = total + mobj;
    return true;
}

static void apply_move(State& st, int i, int a, int b) {
    st.x[i] = b;
    for (int r = 0; r < st.in.R; ++r) {
        st.ld[a * st.in.R + r] -= st.in.d(r, i);
        st.ld[b * st.in.R + r] += st.in.d(r, i);
        st.ls[a * st.in.R + r] -= st.in.s(r, a, i);
        st.ls[b * st.in.R + r] += st.in.s(r, b, i);
    }
    st.recompute();
}

static void apply_swap(State& st, int i, int j, int a, int b) {
    st.x[i] = b; st.x[j] = a;
    for (int r = 0; r < st.in.R; ++r) {
        double wi = st.in.d(r, i), wj = st.in.d(r, j);
        st.ld[a * st.in.R + r] += wj - wi;
        st.ld[b * st.in.R + r] += wi - wj;
        st.ls[a * st.in.R + r] += st.in.s(r, a, j) - st.in.s(r, a, i);
        st.ls[b * st.in.R + r] += st.in.s(r, b, i) - st.in.s(r, b, j);
    }
    st.recompute();
}

int main(int argc, char** argv) {
    if (argc < 4) return 2;
    Instance in;
    if (!read_instance(argv[1], in)) return 2;
    double seconds = std::stod(argv[2]);
    std::string attach_path = argv[3], out_path = argv[4];
    uint64_t seed = argc >= 6 ? std::stoull(argv[5]) : 12345;

    const int H = std::min(5, in.k - 1);
    std::vector<int> ord(in.n);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        double sa = 0, sb = 0;
        for (int r = 0; r < in.R; ++r) { sa += in.d(r, a); sb += in.d(r, b); }
        if (sa != sb) return sa > sb;
        return a < b;
    });
    std::vector<int> heavy(ord.begin(), ord.begin() + H);
    std::vector<int> hpos(in.n, -1);
    for (int j = 0; j < H; ++j) hpos[heavy[j]] = j;

    std::ifstream fa(attach_path);
    double junk1, junk2, junk3;
    fa >> junk1 >> junk2 >> junk3;
    std::vector<int> lab(in.n);
    for (int i = 0; i < in.n; ++i) fa >> lab[i];
    std::vector<int> x(in.n, -1), pool;
    for (int i = 0; i < in.n; ++i) {
        if (hpos[i] >= 0) x[i] = hpos[i];
        else if (lab[i] < H) x[i] = lab[i];
        else pool.push_back(i);
    }
    RNG rng(seed);
    std::vector<double> avg(in.R, 0.0);
    for (int i : pool) for (int r = 0; r < in.R; ++r) avg[r] += in.d(r, i) / static_cast<double>(in.k - H);

    auto build_greedy = [&](int style) {
        std::vector<double> alpha(in.R);
        for (int r = 0; r < in.R; ++r) alpha[r] = (style % 5 == 0) ? 1.0 : rng.real();
        double noise = (style == 0 ? 0.0 : (style % 3 == 0 ? 0.05 : (style % 3 == 1 ? 0.2 : 0.6)));
        std::vector<double> q(in.n, 0.0);
        for (int i : pool) {
            double v = 0.0;
            for (int r = 0; r < in.R; ++r) v += alpha[r] * in.d(r, i);
            q[i] = v * (1.0 + noise * rng.gauss());
        }
        std::vector<int> ordp = pool;
        if (style % 7 == 6) std::shuffle(ordp.begin(), ordp.end(), rng.g);
        else std::sort(ordp.begin(), ordp.end(), [&](int a, int b) { return q[a] > q[b]; });
        std::vector<int> xx = x;
        std::vector<double> ld(in.k * in.R, 0.0), ls(in.k * in.R, 0.0);
        for (int i = 0; i < in.n; ++i) if (xx[i] >= 0)
            for (int r = 0; r < in.R; ++r) {
                ld[xx[i] * in.R + r] += in.d(r, i);
                ls[xx[i] * in.R + r] += in.s(r, xx[i], i);
            }
        for (int i : ordp) {
            int bestb = H; double bv = 1e100;
            for (int b = H; b < in.k; ++b) {
                bool ok = true;
                for (int r = 0; r < in.R; ++r)
                    if (ls[b * in.R + r] + in.s(r, b, i) > in.c(b, r) + 1e-9) ok = false;
                if (!ok) continue;
                double v = 0.0;
                for (int r = 0; r < in.R; ++r) {
                    double oldv = ld[b * in.R + r] - avg[r];
                    double newv = oldv + in.d(r, i);
                    v += newv * newv - oldv * oldv;
                }
                if (v < bv) { bv = v; bestb = b; }
            }
            xx[i] = bestb;
            for (int r = 0; r < in.R; ++r) {
                ld[bestb * in.R + r] += in.d(r, i);
                ls[bestb * in.R + r] += in.s(r, bestb, i);
            }
        }
        return State(in, H, xx);
    };

    auto descent = [&](State& st, int maxsteps) {
        for (int step = 0; step < maxsteps; ++step) {
            int bt = -1, bi = -1, bj = -1;
            double bv = st.obj;
            for (int i : pool) {
                int a = st.x[i];
                for (int b = H; b < in.k; ++b) {
                    if (b == a) continue;
                    double v; if (eval_move(st, i, a, b, v) && v < bv - 1e-12) { bv=v; bt=0; bi=i; bj=b; }
                }
            }
            for (int ii = 0; ii < static_cast<int>(pool.size()); ++ii) {
                int i = pool[ii], a = st.x[i];
                for (int jj = ii + 1; jj < static_cast<int>(pool.size()); ++jj) {
                    int j = pool[jj], b = st.x[j];
                    if (a == b) continue;
                    double v; if (eval_swap(st, i, j, a, b, v) && v < bv - 1e-12) { bv=v; bt=1; bi=i; bj=j; }
                }
            }
            if (bt < 0) break;
            if (bt == 0) apply_move(st, bi, st.x[bi], bj);
            else apply_swap(st, bi, bj, st.x[bi], st.x[bj]);
        }
    };

    State best = build_greedy(0);
    for (int st = 1; st < 16; ++st) {
        State s = build_greedy(st);
        if (!s.feasible()) continue;
        descent(s, 120);
        if (s.obj < best.obj) best = s;
    }
    State cur = best;
    const auto deadline = Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));

    std::vector<std::vector<int>> tabu(in.n, std::vector<int>(in.k, 0));
    int iter = 0, since = 0;
    while (Clock::now() < deadline) {
        ++iter;
        int bt = -1, bi = -1, bj = -1, boi = -1, boj = -1;
        double bv = 1e100;
        for (int i : pool) {
            int a = cur.x[i];
            for (int b = H; b < in.k; ++b) {
                if (b == a) continue;
                double v; if (!eval_move(cur, i, a, b, v)) continue;
                bool tb = tabu[i][b] > iter;
                if ((!tb || v < best.obj - 1e-11) && v < bv) {
                    bv=v; bt=0; bi=i; boi=a; bj=b;
                }
            }
        }
        for (int ii = 0; ii < static_cast<int>(pool.size()); ++ii) {
            int i = pool[ii], a = cur.x[i];
            for (int jj = ii + 1; jj < static_cast<int>(pool.size()); ++jj) {
                int j = pool[jj], b = cur.x[j];
                if (a == b) continue;
                double v; if (!eval_swap(cur, i, j, a, b, v)) continue;
                bool tb = tabu[i][b] > iter || tabu[j][a] > iter;
                if ((!tb || v < best.obj - 1e-11) && v < bv) {
                    bv=v; bt=1; bi=i; bj=j; boi=a; boj=b;
                }
            }
        }
        if (bt < 0) break;
        if (bt == 0) {
            apply_move(cur, bi, boi, bj);
            tabu[bi][boi] = iter + 7 + static_cast<int>(8 * rng.real());
        } else {
            apply_swap(cur, bi, bj, boi, boj);
            int ten = 7 + static_cast<int>(8 * rng.real());
            tabu[bi][boi] = iter + ten; tabu[bj][boj] = iter + ten;
        }
        if (cur.obj < best.obj - 1e-11) { best = cur; since = 0; }
        else ++since;
        if (since > 2500) {
            if (rng.integer(0, 2) == 0) {
                State s = build_greedy(16 + rng.integer(0, 10000));
                if (s.feasible()) { descent(s, 100); cur = s; }
                else cur = best;
            } else {
                cur = best;
                for (int q = 0; q < 4 + rng.integer(0, 12); ++q) {
                    int i = pool[rng.integer(0, pool.size() - 1)];
                    cur.x[i] = H + rng.integer(0, in.k - H - 1);
                }
                cur.recompute_from_x();
                if (!cur.feasible()) cur = best;
            }
            std::fill(tabu.begin(), tabu.end(), std::vector<int>(in.k, 0));
            iter = 0; since = 0;
        }
    }
    std::ofstream out(out_path);
    out << std::setprecision(17) << best.obj << " " << best.total_def << " " << (best.obj - best.total_def) << "\n";
    for (double v : best.mdef) out << v << " ";
    out << "\n";
    for (int b : best.x) out << b << " ";
    out << "\n";
    return 0;
}
