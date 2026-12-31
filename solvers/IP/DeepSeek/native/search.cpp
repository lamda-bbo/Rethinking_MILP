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
#include <utility>
#include <vector>

using Clock = std::chrono::steady_clock;

struct Instance {
    int n = 0, k = 0, R = 0;
    std::vector<double> target;
    std::vector<double> maxcoef;
    std::vector<double> cap;   // k * R
    std::vector<double> wd;    // R * n
    std::vector<double> ws;    // R * k * n

    double dweight(int r, int i) const { return wd[r * n + i]; }
    double sweight(int r, int b, int i) const { return ws[(r * k + b) * n + i]; }
    double capacity(int b, int r) const { return cap[b * R + r]; }
};

static bool read_instance(const std::string& path, Instance& in) {
    std::ifstream f(path);
    if (!f) return false;
    f >> in.n >> in.k >> in.R;
    in.target.resize(in.R);
    in.maxcoef.resize(in.R);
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

struct Result {
    double obj = std::numeric_limits<double>::infinity();
    double total_def = 0.0;
    double sum_max = 0.0;
    std::vector<double> maxdef;
    std::vector<int> x;
};

struct State {
    const Instance& in;
    std::vector<int> x;
    std::vector<double> ld; // k * R
    std::vector<double> ls; // k * R
    std::vector<double> def; // k * R
    std::vector<double> mdef; // R
    double total_def = 0.0;
    double sum_max = 0.0;
    double obj = 0.0;
    double sq = 0.0;

    explicit State(const Instance& inst) : in(inst) {
        x.assign(in.n, 0);
        ld.assign(in.k * in.R, 0.0);
        ls.assign(in.k * in.R, 0.0);
        def.assign(in.k * in.R, 0.0);
        mdef.assign(in.R, 0.0);
    }

    void set_x(const std::vector<int>& nx, bool compute = true) {
        x = nx;
        if (compute) recompute_from_x();
    }

    void recompute_from_x() {
        std::fill(ld.begin(), ld.end(), 0.0);
        std::fill(ls.begin(), ls.end(), 0.0);
        const int k = in.k, R = in.R;
        for (int i = 0; i < in.n; ++i) {
            const int b = x[i];
            for (int r = 0; r < R; ++r) {
                ld[b * R + r] += in.dweight(r, i);
                ls[b * R + r] += in.sweight(r, b, i);
            }
        }
        recompute_metrics();
    }

    void recompute_metrics() {
        const int k = in.k, R = in.R;
        total_def = 0.0;
        sq = 0.0;
        std::fill(mdef.begin(), mdef.end(), 0.0);
        for (int b = 0; b < k; ++b) {
            for (int r = 0; r < R; ++r) {
                double d = std::max(0.0, in.target[r] - ld[b * R + r]);
                def[b * R + r] = d;
                total_def += d;
                sq += d * d;
                if (d > mdef[r]) mdef[r] = d;
            }
        }
        sum_max = 0.0;
        obj = total_def;
        for (int r = 0; r < R; ++r) {
            sum_max += mdef[r];
            obj += in.maxcoef[r] * mdef[r];
        }
    }

    bool feasible() const {
        for (int b = 0; b < in.k; ++b)
            for (int r = 0; r < in.R; ++r)
                if (ls[b * in.R + r] > in.capacity(b, r) + 1e-8) return false;
        return true;
    }

    Result result() const {
        Result res;
        res.obj = obj;
        res.total_def = total_def;
        res.sum_max = sum_max;
        res.maxdef = mdef;
        res.x = x;
        return res;
    }
};

struct RNG {
    std::mt19937_64 gen;
    explicit RNG(uint64_t seed) : gen(seed) {}
    uint64_t u64() { return gen(); }
    int integer(int lo, int hi) { return lo + static_cast<int>(gen() % (hi - lo + 1)); }
    double real() { return std::generate_canonical<double, 53>(gen); }
};

struct ScoreWeights {
    double m_mult = 1.0;    // multiplies maxcoef-weighted worst deficits
    double d_coeff = 1.0;
    double sq_coeff = 0.0;
    double second_coeff = 0.0;
    double third_coeff = 0.0;

    double eval(double total_def, double m_obj, double sq,
                double second_sum = 0.0, double third_sum = 0.0) const {
        return m_mult * m_obj + d_coeff * total_def + sq_coeff * sq
             + second_coeff * second_sum + third_coeff * third_sum;
    }
};

static std::vector<int> greedy_construct(const Instance& in, RNG& rng, int style) {
    const int n = in.n, k = in.k, R = in.R;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::vector<double> norm(n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int r = 0; r < R; ++r) norm[i] += in.dweight(r, i);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (norm[a] != norm[b]) return norm[a] > norm[b];
        return a < b;
    });
    if (style > 0) {
        // Keep the largest items first, shuffle the light tail.
        int cut = 0;
        for (int i = 0; i < n; ++i) {
            if (norm[order[i]] > 0.35 * norm[order[0]]) ++cut;
            else break;
        }
        std::shuffle(order.begin() + cut, order.end(), rng.gen);
    }
    std::vector<int> x(n, -1);
    std::vector<double> ld(k * R, 0.0), ls(k * R, 0.0);
    for (int i : order) {
        struct Choice { int b; double score; };
        std::vector<Choice> choices;
        double best = std::numeric_limits<double>::infinity();
        for (int b = 0; b < k; ++b) {
            bool ok = true;
            for (int r = 0; r < R; ++r) {
                if (ls[b * R + r] + in.sweight(r, b, i) > in.capacity(b, r) + 1e-10) {
                    ok = false;
                    break;
                }
            }
            if (!ok) continue;
            double score = 0.0;
            for (int r = 0; r < R; ++r) {
                double oldv = ld[b * R + r] - in.target[r];
                double newv = oldv + in.dweight(r, i);
                if (style % 3 == 0) {
                    score += newv * newv - oldv * oldv;
                } else if (style % 3 == 1) {
                    double nd = std::max(0.0, -newv), od = std::max(0.0, -oldv);
                    score += nd * nd - od * od + 0.05 * (std::max(0.0, newv) - std::max(0.0, oldv));
                } else {
                    score += std::abs(newv) - std::abs(oldv);
                }
            }
            // Encourage spreading before the late end-game.
            if (style % 3 == 0) score += 1e-7 * (ld[b * R] + norm[i]);
            choices.push_back({b, score});
            if (score < best) best = score;
        }
        if (choices.empty()) return std::vector<int>();
        std::sort(choices.begin(), choices.end(), [](const Choice& a, const Choice& b) {
            return a.score < b.score;
        });
        int pick = 0;
        if (style >= 3 && choices.size() > 1 && rng.real() < 0.25) {
            pick = rng.integer(0, std::min<int>(2, static_cast<int>(choices.size()) - 1));
        }
        int b = choices[pick].b;
        x[i] = b;
        for (int r = 0; r < R; ++r) {
            ld[b * R + r] += in.dweight(r, i);
            ls[b * R + r] += in.sweight(r, b, i);
        }
    }
    return x;
}

struct Move {
    int type = -1; // 0 move, 1 swap
    int i = -1, j = -1;
    int a = -1, b = -1;
    double score = std::numeric_limits<double>::infinity();
    double obj = std::numeric_limits<double>::infinity();
    double sq = std::numeric_limits<double>::infinity();
};

// Evaluate exact objective (and optional extra callback scores) for moving item i from a to b.
static bool eval_move(const State& st, const ScoreWeights& ww, int i, int a, int b,
                      double& score, double& obj, double& sq) {
    const Instance& in = st.in;
    const int k = in.k, R = in.R;
    for (int r = 0; r < R; ++r) {
        if (st.ls[b * R + r] + in.sweight(r, b, i) > in.capacity(b, r) + 1e-9) return false;
    }
    double new_total = st.total_def;
    double new_sq = st.sq;
    double new_m[16];
    double second_sum = 0.0, third_sum = 0.0;
    for (int r = 0; r < R; ++r) {
        double dai = st.def[a * R + r];
        double dbi = st.def[b * R + r];
        double w = in.dweight(r, i);
        double dan = std::max(0.0, in.target[r] - (st.ld[a * R + r] - w));
        double dbn = std::max(0.0, in.target[r] - (st.ld[b * R + r] + w));
        new_total += dan + dbn - dai - dbi;
        new_sq += dan * dan + dbn * dbn - dai * dai - dbi * dbi;
        double t1 = 0.0, t2 = 0.0, t3 = 0.0;
        for (int bb = 0; bb < k; ++bb) {
            double d;
            if (bb == a) d = dan;
            else if (bb == b) d = dbn;
            else d = st.def[bb * R + r];
            if (d >= t1) { t3 = t2; t2 = t1; t1 = d; }
            else if (d >= t2) { t3 = t2; t2 = d; }
            else if (d > t3) t3 = d;
        }
        new_m[r] = t1;
        second_sum += t2;
        third_sum += t3;
    }
    double mobj = 0.0;
    for (int r = 0; r < R; ++r) mobj += in.maxcoef[r] * new_m[r];
    obj = new_total + mobj;
    sq = new_sq;
    score = ww.eval(new_total, mobj, new_sq, second_sum, third_sum);
    return true;
}

static bool eval_swap(const State& st, const ScoreWeights& ww, int i, int j, int a, int b,
                      double& score, double& obj, double& sq) {
    const Instance& in = st.in;
    const int k = in.k, R = in.R;
    for (int r = 0; r < R; ++r) {
        if (st.ls[a * R + r] - in.sweight(r, a, i) + in.sweight(r, a, j) > in.capacity(a, r) + 1e-9)
            return false;
        if (st.ls[b * R + r] - in.sweight(r, b, j) + in.sweight(r, b, i) > in.capacity(b, r) + 1e-9)
            return false;
    }
    double new_total = st.total_def;
    double new_sq = st.sq;
    double new_m[16];
    double second_sum = 0.0, third_sum = 0.0;
    for (int r = 0; r < R; ++r) {
        double dai = st.def[a * R + r];
        double dbi = st.def[b * R + r];
        double wi = in.dweight(r, i), wj = in.dweight(r, j);
        double dan = std::max(0.0, in.target[r] - (st.ld[a * R + r] - wi + wj));
        double dbn = std::max(0.0, in.target[r] - (st.ld[b * R + r] - wj + wi));
        new_total += dan + dbn - dai - dbi;
        new_sq += dan * dan + dbn * dbn - dai * dai - dbi * dbi;
        double t1 = 0.0, t2 = 0.0, t3 = 0.0;
        for (int bb = 0; bb < k; ++bb) {
            double d;
            if (bb == a) d = dan;
            else if (bb == b) d = dbn;
            else d = st.def[bb * R + r];
            if (d >= t1) { t3 = t2; t2 = t1; t1 = d; }
            else if (d >= t2) { t3 = t2; t2 = d; }
            else if (d > t3) t3 = d;
        }
        new_m[r] = t1;
        second_sum += t2;
        third_sum += t3;
    }
    double mobj = 0.0;
    for (int r = 0; r < R; ++r) mobj += in.maxcoef[r] * new_m[r];
    obj = new_total + mobj;
    sq = new_sq;
    score = ww.eval(new_total, mobj, new_sq, second_sum, third_sum);
    return true;
}

static void apply_move(State& st, int i, int a, int b) {
    st.x[i] = b;
    for (int r = 0; r < st.in.R; ++r) {
        st.ld[a * st.in.R + r] -= st.in.dweight(r, i);
        st.ld[b * st.in.R + r] += st.in.dweight(r, i);
        st.ls[a * st.in.R + r] -= st.in.sweight(r, a, i);
        st.ls[b * st.in.R + r] += st.in.sweight(r, b, i);
    }
    st.recompute_metrics();
}

static void apply_swap(State& st, int i, int j, int a, int b) {
    st.x[i] = b;
    st.x[j] = a;
    for (int r = 0; r < st.in.R; ++r) {
        double wi = st.in.dweight(r, i), wj = st.in.dweight(r, j);
        st.ld[a * st.in.R + r] += wj - wi;
        st.ld[b * st.in.R + r] += wi - wj;
        st.ls[a * st.in.R + r] += st.in.sweight(r, a, j) - st.in.sweight(r, a, i);
        st.ls[b * st.in.R + r] += st.in.sweight(r, b, i) - st.in.sweight(r, b, j);
    }
    st.recompute_metrics();
}

static Move best_descent_step(State& st, const ScoreWeights& ww, bool include_swaps) {
    Move best;
    const int n = st.in.n, k = st.in.k;
    for (int i = 0; i < n; ++i) {
        int a = st.x[i];
        for (int b = 0; b < k; ++b) {
            if (b == a) continue;
            Move mv; mv.type = 0; mv.i = i; mv.a = a; mv.b = b;
            if (!eval_move(st, ww, i, a, b, mv.score, mv.obj, mv.sq)) continue;
            if (mv.score < best.score - 1e-13 ||
                (std::abs(mv.score - best.score) <= 1e-13 && mv.obj < best.obj - 1e-13)) {
                best = mv;
            }
        }
    }
    if (include_swaps) {
        for (int i = 0; i < n; ++i) {
            int a = st.x[i];
            for (int j = i + 1; j < n; ++j) {
                int b = st.x[j];
                if (a == b) continue;
                Move mv; mv.type = 1; mv.i = i; mv.j = j; mv.a = a; mv.b = b;
                if (!eval_swap(st, ww, i, j, a, b, mv.score, mv.obj, mv.sq)) continue;
                if (mv.score < best.score - 1e-13 ||
                    (std::abs(mv.score - best.score) <= 1e-13 && mv.obj < best.obj - 1e-13)) {
                    best = mv;
                }
            }
        }
    }
    return best;
}

static void descent(State& st, const ScoreWeights& ww, bool include_swaps, int max_steps,
                    Clock::time_point deadline) {
    double best_score = ww.eval(st.total_def, st.obj - st.total_def, st.sq);
    for (int step = 0; step < max_steps; ++step) {
        if (Clock::now() >= deadline) break;
        Move mv = best_descent_step(st, ww, include_swaps);
        if (mv.type < 0 || mv.score >= best_score - 1e-12) break;
        if (mv.type == 0) apply_move(st, mv.i, mv.a, mv.b);
        else apply_swap(st, mv.i, mv.j, mv.a, mv.b);
        best_score = mv.score;
    }
}

static Result run_search(const Instance& in, double seconds, uint64_t base_seed, int mode, const std::vector<int>& initial) {
    RNG rng(base_seed);
    const auto start = Clock::now();
    const auto deadline = start + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
    State cur(in);
    Result global_best;
    ScoreWeights exact{1.0, 1.0, 0.0};
    ScoreWeights smooth{1.0, 1.0, 20.0};
    ScoreWeights search_w = exact;
    double tenure_base = 7.0, tenure_rand = 8.0;
    int restart_after = 2500;
    if (mode == 1) search_w = ScoreWeights{1.0, 0.0, 0.0};
    else if (mode == 2) search_w = ScoreWeights{1.0, 0.02, 100.0};
    else if (mode == 3) search_w = ScoreWeights{1.0, 0.0, 1000.0};
    else if (mode == 12) search_w = ScoreWeights{1.0, 0.02, 100.0, 30.0, 0.0};
    else if (mode == 13) search_w = ScoreWeights{1.0, 0.02, 100.0, 60.0, 0.0};
    else if (mode == 14) search_w = ScoreWeights{1.0, 0.02, 100.0, 60.0, 20.0};
    else if (mode == 15) search_w = ScoreWeights{1.0, 0.0, 50.0, 120.0, 0.0};
    else if (mode == 16) { search_w = ScoreWeights{1.0, 0.02, 100.0}; tenure_base = 20.0; tenure_rand = 15.0; restart_after = 5000; }
    else if (mode == 17) { search_w = ScoreWeights{1.0, 0.02, 100.0}; tenure_base = 3.0; tenure_rand = 5.0; restart_after = 1000; }

    auto consider = [&](const State& s) {
        if (!s.feasible()) return;
        if (s.obj < global_best.obj - 1e-10) {
            global_best = s.result();
        }
    };

    if (initial.size() == static_cast<size_t>(in.n)) {
        cur.set_x(initial);
        if (!cur.feasible()) cur.set_x(global_best.x);
        else {
            global_best = cur.result();
            descent(cur, search_w, true, 1000, deadline);
            consider(cur);
        }
    }
    // Diverse greedy starts followed by descent.
    for (int s = 0; s < (initial.empty() ? 12 : 2) && Clock::now() < deadline; ++s) {
        auto x = greedy_construct(in, rng, s);
        if (x.empty()) continue;
        cur.set_x(x);
        descent(cur, exact, true, 1000, deadline);
        consider(cur);
        // Polish with a tiny quadratic tie-breaker.
        State tmp = cur;
        descent(tmp, smooth, true, 50, deadline);
        consider(tmp);
    }
    if (global_best.x.empty()) {
        // This should only happen if no greedy assignment was feasible.
        return cur.result();
    }
    cur.set_x(global_best.x);

    std::vector<std::vector<int>> tabu;
    tabu.assign(in.n, std::vector<int>(in.k, 0));
    int iteration = 0;
    int since_improve = 0;
    int restart = 0;


    while (Clock::now() < deadline) {
        if (++iteration % 200 == 0) {
            // Periodically descend from the best hashed state to clean up secondary terms.
            State tmp = cur;
            descent(tmp, exact, true, 80, deadline);
            consider(tmp);
        }
        Move best_non_tabu;
        Move best_any;
        const int n = in.n, k = in.k;
        for (int i = 0; i < n; ++i) {
            int a = cur.x[i];
            for (int b = 0; b < k; ++b) {
                if (b == a) continue;
                Move mv; mv.type = 0; mv.i = i; mv.a = a; mv.b = b;
                if (!eval_move(cur, search_w, i, a, b, mv.score, mv.obj, mv.sq)) continue;
                if (mv.obj < best_any.obj) best_any = mv;
                bool is_tabu = tabu[i][b] > iteration;
                if ((!is_tabu || mv.obj + 1e-10 < global_best.obj) && mv.score < best_non_tabu.score) {
                    best_non_tabu = mv;
                }
            }
        }
        for (int i = 0; i < n; ++i) {
            int a = cur.x[i];
            for (int j = i + 1; j < n; ++j) {
                int b = cur.x[j];
                if (a == b) continue;
                Move mv; mv.type = 1; mv.i = i; mv.j = j; mv.a = a; mv.b = b;
                if (!eval_swap(cur, search_w, i, j, a, b, mv.score, mv.obj, mv.sq)) continue;
                if (mv.obj < best_any.obj) best_any = mv;
                bool is_tabu = (tabu[i][b] > iteration) || (tabu[j][a] > iteration);
                if ((!is_tabu || mv.obj + 1e-10 < global_best.obj) && mv.score < best_non_tabu.score) {
                    best_non_tabu = mv;
                }
            }
        }
        Move chosen = best_non_tabu;
        if (chosen.type < 0) chosen = best_any;
        if (chosen.type < 0) break;
        double old_obj = cur.obj;
        if (chosen.type == 0) {
            apply_move(cur, chosen.i, chosen.a, chosen.b);
            int ten = static_cast<int>(tenure_base + tenure_rand * rng.real());
            tabu[chosen.i][chosen.a] = iteration + ten;
        } else {
            apply_swap(cur, chosen.i, chosen.j, chosen.a, chosen.b);
            int ten = static_cast<int>(tenure_base + tenure_rand * rng.real());
            tabu[chosen.i][chosen.a] = iteration + ten;
            tabu[chosen.j][chosen.b] = iteration + ten;
        }
        if (cur.obj < global_best.obj - 1e-10) {
            global_best = cur.result();
            double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
            std::cerr << std::setprecision(10) << "  improve t=" << elapsed
                      << " obj=" << global_best.obj << " max=" << global_best.sum_max
                      << " iter_seg=" << iteration << "\n";
            since_improve = 0;
        } else {
            ++since_improve;
        }

        if (since_improve > restart_after || (cur.obj > global_best.obj + 2.0 && since_improve > restart_after / 2)) {
            ++restart;
            // Alternate between a fresh greedy restart and a kick from the best solution.
            if (restart % 3 == 0) {
                std::vector<int> x = greedy_construct(in, rng, 3 + restart);
                if (!x.empty()) {
                    cur.set_x(x);
                    descent(cur, exact, true, 400, deadline);
                } else {
                    cur.set_x(global_best.x);
                }
            } else {
                cur.set_x(global_best.x, false);
                int kicks = 3 + rng.integer(0, 7 + std::min(restart, 20));
                for (int q = 0; q < kicks; ++q) {
                    if (rng.real() < 0.35) {
                        int i = rng.integer(0, n - 1);
                        int b = rng.integer(0, k - 1);
                        if (b == cur.x[i]) b = (b + 1) % k;
                        // Apply directly without updating loads for the incomplete kick,
                        // then recompute once after all kicks.
                        cur.x[i] = b;
                    } else {
                        int i = rng.integer(0, n - 1), j = rng.integer(0, n - 1);
                        std::swap(cur.x[i], cur.x[j]);
                    }
                }
                cur.recompute_from_x();
                if (!cur.feasible()) cur.set_x(global_best.x);
                descent(cur, smooth, true, 40, deadline);
                consider(cur);
                descent(cur, exact, true, 200, deadline);
            }
            consider(cur);
            std::fill(tabu.begin(), tabu.end(), std::vector<int>(k, 0));
            iteration = 0;
            since_improve = 0;
        }
    }
    std::cerr << "iterations_last=" << iteration << " restarts=" << restart
              << " obj=" << std::setprecision(12) << global_best.obj << "\n";
    return global_best;
}

struct ScoreSpec {
    double m_mult;
    double d_coeff;
    double sq_coeff;
    double score(double total_def, double m_obj, double sq) const {
        return m_mult * m_obj + d_coeff * total_def + sq_coeff * sq;
    }
};

static Result run_lahc(const Instance& in, double seconds, uint64_t base_seed, int mode) {
    RNG rng(base_seed);
    const auto start = Clock::now();
    const auto deadline = start + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
    const ScoreWeights descent_w{1.0, 0.0, 100.0};
    const ScoreWeights exact_w{1.0, 1.0, 0.0};
    State cur(in);
    Result best;

    auto consider = [&](const State& s) {
        if (!s.feasible()) return;
        if (s.obj < best.obj - 1e-11) best = s.result();
    };

    for (int s = 0; s < 8 && Clock::now() < deadline; ++s) {
        auto x = greedy_construct(in, rng, s);
        if (x.empty()) continue;
        cur.set_x(x);
        descent(cur, descent_w, true, 300, deadline);
        consider(cur);
    }
    if (best.x.empty()) return cur.result();
    cur.set_x(best.x);

    ScoreSpec spec;
    if (mode == 4) spec = ScoreSpec{1.0, 1.0, 0.0};
    else if (mode == 5) spec = ScoreSpec{1.0, 0.02, 50.0};
    else if (mode == 6) spec = ScoreSpec{1.0, 0.02, 300.0};
    else if (mode == 7) spec = ScoreSpec{1.0, 0.0, 20.0};
    else spec = ScoreSpec{1.0, 0.0, 0.0};

    const int n = in.n, k = in.k, R = in.R;
    const int hist_len = 5000;
    std::vector<double> hist(hist_len);
    double cur_score = spec.score(cur.total_def, cur.obj - cur.total_def, cur.sq);
    double hist_margin = 1.0;
    if (mode == 6) hist_margin = 3.0;
    else if (mode == 7) hist_margin = 0.5;
    else if (mode == 8) hist_margin = 2.0;
    std::fill(hist.begin(), hist.end(), cur_score + hist_margin);
    long long iter = 0;
    long long last_improve_iter = 0;
    long long restarts = 0;

    while (Clock::now() < deadline) {
        for (int bulk = 0; bulk < 4096; ++bulk) {
            ++iter;
            int aff[3], na = 0;
            double dld[3][16] = {}, dls[3][16] = {};
            int op = -1, oi = -1, oj = -1, oq = -1, oa = -1, ob = -1, oc = -1;
            auto add_aff = [&](int b) {
                for (int z = 0; z < na; ++z) if (aff[z] == b) return z;
                aff[na] = b;
                return na++;
            };
            int ptype = static_cast<int>(rng.u64() % 100);
            if (ptype < 32) {
                oi = rng.integer(0, n - 1);
                oa = cur.x[oi];
                ob = rng.integer(0, k - 2);
                if (ob >= oa) ++ob;
                op = 0;
                int ia = add_aff(oa), ib = add_aff(ob);
                for (int r = 0; r < R; ++r) {
                    double w = in.dweight(r, oi);
                    dld[ia][r] -= w; dld[ib][r] += w;
                    dls[ia][r] -= in.sweight(r, oa, oi);
                    dls[ib][r] += in.sweight(r, ob, oi);
                }
            } else if (ptype < 82) {
                oi = rng.integer(0, n - 1);
                oj = rng.integer(0, n - 1);
                if (oi == oj || cur.x[oi] == cur.x[oj]) continue;
                oa = cur.x[oi]; ob = cur.x[oj];
                op = 1;
                int ia = add_aff(oa), ib = add_aff(ob);
                for (int r = 0; r < R; ++r) {
                    double wi = in.dweight(r, oi), wj = in.dweight(r, oj);
                    dld[ia][r] += wj - wi; dld[ib][r] += wi - wj;
                    dls[ia][r] += in.sweight(r, oa, oj) - in.sweight(r, oa, oi);
                    dls[ib][r] += in.sweight(r, ob, oi) - in.sweight(r, ob, oj);
                }
            } else {
                oi = rng.integer(0, n - 1);
                oj = rng.integer(0, n - 1);
                oq = rng.integer(0, n - 1);
                oa = cur.x[oi]; ob = cur.x[oj]; oc = cur.x[oq];
                if (oa == ob || oa == oc || ob == oc) continue;
                op = 2;
                int ia = add_aff(oa), ib = add_aff(ob), ic = add_aff(oc);
                for (int r = 0; r < R; ++r) {
                    double wi = in.dweight(r, oi), wj = in.dweight(r, oj), wq = in.dweight(r, oq);
                    // oi: a -> b, oj: b -> c, oq: c -> a
                    dld[ia][r] += wq - wi;
                    dld[ib][r] += wi - wj;
                    dld[ic][r] += wj - wq;
                    dls[ia][r] += in.sweight(r, oa, oq) - in.sweight(r, oa, oi);
                    dls[ib][r] += in.sweight(r, ob, oi) - in.sweight(r, ob, oj);
                    dls[ic][r] += in.sweight(r, oc, oj) - in.sweight(r, oc, oq);
                }
            }
            bool ok = true;
            for (int z = 0; z < na && ok; ++z) {
                int b = aff[z];
                for (int r = 0; r < R; ++r) {
                    if (cur.ls[b * R + r] + dls[z][r] > in.capacity(b, r) + 1e-9) {
                        ok = false;
                        break;
                    }
                }
            }
            if (!ok) continue;

            double total_def = cur.total_def;
            double sq = cur.sq;
            double new_m[16];
            double mobj = 0.0;
            for (int r = 0; r < R; ++r) {
                double old_sum = 0.0, new_sum = 0.0;
                double m = 0.0;
                for (int bb = 0; bb < k; ++bb) {
                    bool affected = false;
                    for (int z = 0; z < na; ++z) if (aff[z] == bb) { affected = true; break; }
                    if (!affected) {
                        double d = cur.def[bb * R + r];
                        if (d > m) m = d;
                    }
                }
                for (int z = 0; z < na; ++z) {
                    int b = aff[z];
                    double od = cur.def[b * R + r];
                    double nl = cur.ld[b * R + r] + dld[z][r];
                    double nd = std::max(0.0, in.target[r] - nl);
                    old_sum += od;
                    new_sum += nd;
                    if (nd > m) m = nd;
                    sq += nd * nd - od * od;
                }
                total_def += new_sum - old_sum;
                new_m[r] = m;
                mobj += in.maxcoef[r] * m;
            }
            double exact_obj_new = total_def + mobj;
            double cand_score = spec.score(total_def, mobj, sq);
            int idx = static_cast<int>(iter % hist_len);
            bool accept = cand_score <= cur_score + 1e-13 || cand_score <= hist[idx] + 1e-13;
            if (accept) {
                for (int z = 0; z < na; ++z) {
                    int b = aff[z];
                    for (int r = 0; r < R; ++r) {
                        cur.ld[b * R + r] += dld[z][r];
                        cur.ls[b * R + r] += dls[z][r];
                    }
                }
                if (op == 0) cur.x[oi] = ob;
                else if (op == 1) { cur.x[oi] = ob; cur.x[oj] = oa; }
                else if (op == 2) { cur.x[oi] = ob; cur.x[oj] = oc; cur.x[oq] = oa; }
                cur.total_def = total_def;
                cur.sq = sq;
                cur.obj = exact_obj_new;
                cur.sum_max = 0.0;
                for (int r = 0; r < R; ++r) {
                    cur.mdef[r] = new_m[r];
                    cur.sum_max += new_m[r];
                }
                for (int z = 0; z < na; ++z) {
                    int b = aff[z];
                    for (int r = 0; r < R; ++r)
                        cur.def[b * R + r] = std::max(0.0, in.target[r] - cur.ld[b * R + r]);
                }
                cur_score = cand_score;
                if (cur.obj < best.obj - 1e-11) {
                    best = cur.result();
                    last_improve_iter = iter;
                }
            }
            hist[idx] = cur_score;
            if (iter - last_improve_iter > 12000000LL) {
                ++restarts;
                if (restarts % 3 == 0) {
                    auto x = greedy_construct(in, rng, 3 + static_cast<int>(restarts));
                    if (!x.empty()) {
                        cur.set_x(x);
                        descent(cur, descent_w, true, 150, deadline);
                        consider(cur);
                    } else {
                        cur.set_x(best.x);
                    }
                } else {
                    cur.set_x(best.x, false);
                    int kicks = 3 + rng.integer(0, 12);
                    for (int z = 0; z < kicks; ++z) {
                        int i = rng.integer(0, n - 1);
                        int b = rng.integer(0, k - 1);
                        if (b == cur.x[i]) b = (b + 1) % k;
                        cur.x[i] = b;
                    }
                    cur.recompute_from_x();
                    if (!cur.feasible()) cur.set_x(best.x);
                    descent(cur, exact_w, true, 150, deadline);
                    consider(cur);
                }
                cur_score = spec.score(cur.total_def, cur.obj - cur.total_def, cur.sq);
                std::fill(hist.begin(), hist.end(), cur_score + hist_margin);
                last_improve_iter = iter;
            }
            if ((iter & 0xFFFFF) == 0) {
                State tmp = cur;
                descent(tmp, exact_w, true, 80, deadline);
                consider(tmp);
            }
        }
    }
    std::cerr << "lahc_iterations=" << iter << " restarts=" << restarts
              << " obj=" << std::setprecision(12) << best.obj << "\n";
    return best;
}


static bool eval_cycle3(const State& st, const ScoreWeights& ww,
                        int i, int j, int q, int a, int b, int c,
                        double& score, double& obj, double& sq) {
    const Instance& in = st.in;
    const int k = in.k, R = in.R;
    for (int r = 0; r < R; ++r) {
        if (st.ls[a * R + r] - in.sweight(r, a, i) + in.sweight(r, a, q) > in.capacity(a, r) + 1e-9) return false;
        if (st.ls[b * R + r] - in.sweight(r, b, j) + in.sweight(r, b, i) > in.capacity(b, r) + 1e-9) return false;
        if (st.ls[c * R + r] - in.sweight(r, c, q) + in.sweight(r, c, j) > in.capacity(c, r) + 1e-9) return false;
    }
    double nt = st.total_def, nsq = st.sq, mobj = 0.0;
    double s2 = 0.0, s3 = 0.0;
    for (int r = 0; r < R; ++r) {
        double da0 = st.def[a * R + r], db0 = st.def[b * R + r], dc0 = st.def[c * R + r];
        double la = st.ld[a * R + r] - in.dweight(r, i) + in.dweight(r, q);
        double lb = st.ld[b * R + r] - in.dweight(r, j) + in.dweight(r, i);
        double lc = st.ld[c * R + r] - in.dweight(r, q) + in.dweight(r, j);
        double da = std::max(0.0, in.target[r] - la);
        double db = std::max(0.0, in.target[r] - lb);
        double dc = std::max(0.0, in.target[r] - lc);
        nt += da + db + dc - da0 - db0 - dc0;
        nsq += da * da + db * db + dc * dc - da0 * da0 - db0 * db0 - dc0 * dc0;
        double t1 = 0.0, t2 = 0.0, t3 = 0.0;
        for (int bb = 0; bb < k; ++bb) {
            double d;
            if (bb == a) d = da;
            else if (bb == b) d = db;
            else if (bb == c) d = dc;
            else d = st.def[bb * R + r];
            if (d >= t1) { t3 = t2; t2 = t1; t1 = d; }
            else if (d >= t2) { t3 = t2; t2 = d; }
            else if (d > t3) t3 = d;
        }
        mobj += in.maxcoef[r] * t1;
        s2 += t2; s3 += t3;
    }
    obj = nt + mobj;
    sq = nsq;
    score = ww.eval(nt, mobj, nsq, s2, s3);
    return true;
}

static void apply_cycle3(State& st, int i, int j, int q, int a, int b, int c) {
    st.x[i] = b; st.x[j] = c; st.x[q] = a;
    for (int r = 0; r < st.in.R; ++r) {
        double wi = st.in.dweight(r, i), wj = st.in.dweight(r, j), wq = st.in.dweight(r, q);
        st.ld[a * st.in.R + r] += wq - wi;
        st.ld[b * st.in.R + r] += wi - wj;
        st.ld[c * st.in.R + r] += wj - wq;
        st.ls[a * st.in.R + r] += st.in.sweight(r, a, q) - st.in.sweight(r, a, i);
        st.ls[b * st.in.R + r] += st.in.sweight(r, b, i) - st.in.sweight(r, b, j);
        st.ls[c * st.in.R + r] += st.in.sweight(r, c, j) - st.in.sweight(r, c, q);
    }
    st.recompute_metrics();
}

static Result run_sa(const Instance& in, double seconds, uint64_t base_seed, int mode,
                     const std::vector<int>& initial) {
    RNG rng(base_seed);
    auto start = Clock::now();
    auto deadline = start + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
    State cur(in), best_st(in);
    Result best;
    auto consider = [&](const State& s) {
        if (!s.feasible()) return;
        if (s.obj < best.obj - 1e-11) best = s.result();
    };

    ScoreWeights sw;
    double temp_hi = 1.0, temp_lo = 0.0002;
    if (mode == 20) { sw = ScoreWeights{1.0, 1.0, 0.0}; temp_hi = 1.0; temp_lo = 0.001; }
    else if (mode == 21) { sw = ScoreWeights{1.0, 0.02, 100.0}; temp_hi = 1.0; temp_lo = 0.001; }
    else if (mode == 22) { sw = ScoreWeights{1.0, 0.0, 0.0}; temp_hi = 0.5; temp_lo = 0.0005; }
    else if (mode == 23) { sw = ScoreWeights{1.0, 0.02, 100.0, 60.0, 20.0}; temp_hi = 1.5; temp_lo = 0.001; }
    else if (mode == 24) { sw = ScoreWeights{1.0, 0.1, 0.0, 30.0, 0.0}; temp_hi = 3.0; temp_lo = 0.002; }
    else if (mode == 25) { sw = ScoreWeights{1.0, 0.0, 100.0, 60.0, 0.0}; temp_hi = 0.5; temp_lo = 0.0002; }

    if (initial.size() == static_cast<size_t>(in.n)) {
        cur.set_x(initial);
        consider(cur);
    } else {
        for (int stype = 0; stype < 8 && Clock::now() < deadline; ++stype) {
            auto x = greedy_construct(in, rng, stype);
            if (x.empty()) continue;
            cur.set_x(x);
            descent(cur, sw, true, 300, deadline);
            consider(cur);
        }
    }
    if (best.x.empty()) return cur.result();
    cur.set_x(best.x);
    double cur_score = sw.eval(cur.total_def, cur.obj - cur.total_def, cur.sq);

    // Fast exponential acceptance table for x=delta/T in [0,20].
    const int ETAB = 8192;
    std::vector<double> etab(ETAB + 1);
    for (int z = 0; z <= ETAB; ++z) etab[z] = std::exp(-20.0 * z / ETAB);
    auto acceptance_prob = [&](double x) {
        if (x <= 0.0) return 1.0;
        if (x >= 20.0) return 0.0;
        double p = x * (ETAB / 20.0);
        int z = static_cast<int>(p);
        double f = p - z;
        return etab[z] * (1.0 - f) + etab[z + 1] * f;
    };

    const int n = in.n, k = in.k;
    const long long cycle_steps = 3000000LL;
    long long total_iter = 0, accepted = 0;
    int cycles = 0;
    while (Clock::now() < deadline) {
        ++cycles;
        // Start each cycle near the best assignment, with reheat decreasing slightly.
        cur.set_x(best.x);
        if (cycles > 1) {
            int kicks = 1 + (cycles % 4);
            for (int z = 0; z < kicks; ++z) {
                int i = rng.integer(0, n - 1), j = rng.integer(0, n - 1);
                std::swap(cur.x[i], cur.x[j]);
            }
            cur.recompute_from_x();
            if (!cur.feasible()) cur.set_x(best.x);
        }
        cur_score = sw.eval(cur.total_def, cur.obj - cur.total_def, cur.sq);
        double tscale = 1.0 + 0.25 * (cycles % 3);
        double thi = temp_hi * tscale;
        double cool = std::pow(temp_lo / thi, 1.0 / static_cast<double>(cycle_steps));
        double temp = thi;
        for (long long step = 0; step < cycle_steps; ++step) {
            if ((step & 0x3FFF) == 0 && Clock::now() >= deadline) break;
            ++total_iter;
            int ptype = static_cast<int>(rng.u64() % 100);
            double cand_score = 0.0, cand_obj = 0.0, cand_sq = 0.0;
            bool ok = false;
            int op = -1, oi = -1, oj = -1, oq = -1, oa = -1, ob = -1, oc = -1;
            if (ptype < 35) {
                oi = rng.integer(0, n - 1);
                oa = cur.x[oi];
                ob = rng.integer(0, k - 2);
                if (ob >= oa) ++ob;
                op = 0;
                ok = eval_move(cur, sw, oi, oa, ob, cand_score, cand_obj, cand_sq);
            } else if (ptype < 85) {
                oi = rng.integer(0, n - 1);
                oj = rng.integer(0, n - 1);
                oa = cur.x[oi]; ob = cur.x[oj];
                if (oa == ob) continue;
                op = 1;
                ok = eval_swap(cur, sw, oi, oj, oa, ob, cand_score, cand_obj, cand_sq);
            } else {
                oi = rng.integer(0, n - 1);
                oj = rng.integer(0, n - 1);
                oq = rng.integer(0, n - 1);
                oa = cur.x[oi]; ob = cur.x[oj]; oc = cur.x[oq];
                if (oa == ob || oa == oc || ob == oc) continue;
                op = 2;
                ok = eval_cycle3(cur, sw, oi, oj, oq, oa, ob, oc, cand_score, cand_obj, cand_sq);
            }
            if (!ok) continue;
            double delta = cand_score - cur_score;
            if (delta <= 1e-13 || rng.real() < acceptance_prob(delta / temp)) {
                if (op == 0) apply_move(cur, oi, oa, ob);
                else if (op == 1) apply_swap(cur, oi, oj, oa, ob);
                else apply_cycle3(cur, oi, oj, oq, oa, ob, oc);
                cur_score = cand_score;
                ++accepted;
                if (cur.obj < best.obj - 1e-11) {
                    best = cur.result();
                    double el = std::chrono::duration<double>(Clock::now() - start).count();
                    std::cerr << std::setprecision(10) << "  sa improve t=" << el
                              << " obj=" << best.obj << " max=" << best.sum_max
                              << " cycle=" << cycles << "\\n";
                }
            }
            temp *= cool;
        }
    }
    std::cerr << "sa_iterations=" << total_iter << " accepted=" << accepted
              << " cycles=" << cycles << " obj=" << std::setprecision(12) << best.obj << "\\n";
    return best;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "usage: search DATA SECONDS OUTPUT\n";
        return 2;
    }
    Instance in;
    if (!read_instance(argv[1], in)) {
        std::cerr << "failed to read instance\n";
        return 2;
    }
    double seconds = std::stod(argv[2]);
    uint64_t seed = 1234567;
    if (argc >= 5) seed = std::stoull(argv[4]);
    int mode = argc >= 6 ? std::stoi(argv[5]) : 0;
    std::vector<int> initial;
    if (argc >= 7) {
        std::ifstream fi(argv[6]);
        if (fi) {
            double a, b, c, v;
            fi >> a >> b >> c;
            for (int r = 0; r < in.R; ++r) { if (!(fi >> v)) break; }
            initial.resize(in.n);
            for (int i = 0; i < in.n; ++i) fi >> initial[i];
            if (!fi) initial.clear();
        }
    }
    Result res;
    if (mode >= 20 && mode <= 29) res = run_sa(in, seconds, seed, mode, initial);
    else if (mode >= 4 && mode <= 9) res = run_lahc(in, seconds, seed, mode);
    else res = run_search(in, seconds, seed, mode, initial);
    std::ofstream out(argv[3]);
    if (!out) return 2;
    out << std::setprecision(17) << res.obj << " " << res.total_def << " " << res.sum_max << "\n";
    for (double v : res.maxdef) out << v << " ";
    out << "\n";
    for (int b : res.x) out << b << " ";
    out << "\n";
    return 0;
}
