#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>
#include <random>
#include <ctime>
#include <cstdint>

using namespace std;

static double seconds() {
    timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9*t.tv_nsec;
}

constexpr int MAXN = 64, MAXM = 1200;
struct Worker {
    int degree, idx;
    int adj[MAXN];
    double cap;
    bool fixed;
    double sum(const double* t) const {
        double s = 0;
        for (int a = 0; a < degree; ++a) s += t[adj[a]];
        return s;
    }
};

// Primal simplex on the dual of the reserve problem. There is one row per
// workload. inv[j] is column j of the inverse basis, and t gives the prices.
struct Basis {
    double inv[MAXN][MAXN];
    double value[MAXN], t[MAXN];
    int base[MAXN];
    void clear(int n, const double* lower, const double* weight) {
        for (int j = 0; j < n; ++j) {
            fill(inv[j], inv[j]+n, 0.);
            inv[j][j] = 1.;
            base[j] = -1-j;
            t[j] = lower[j];
            value[j] = weight[j];
        }
    }
    // The entering column is supplied in basis coordinates.
    bool pivot(int n, double* dir, double cost, int var) {
        int r = -1;
        double theta = 1e100;
        for (int j = 0; j < n; ++j) if (dir[j] > 1e-8 && value[j] < theta*dir[j]) {
            r = j;
            theta = value[j]/dir[j];
        }
        if (r < 0) return false;
        double scale = 1./dir[r];
        value[r] = max(0., theta);
        for (int j = 0; j < n; ++j) if (j != r) value[j] = max(0., value[j]-theta*dir[j]);
        base[r] = var;
        dir[r] -= 1;
        for (int j = 0; j < n; ++j) if (fabs(inv[j][r]) > 1e-12) {
            double a = inv[j][r]*scale;
            t[j] += cost*a;
            auto col = inv[j];
            for (int k = 0; k < n; ++k) col[k] -= a*dir[k];
            col[r] = a;
        }
        return true;
    }
};

// Network for separating cuts on groups of workloads. Edges are stored in
// both directions. After max flow, the reachable side gives the scarce set.
class Flow {
    struct Arc { int to, next; double cap; };
    static constexpr int V = MAXM + MAXN + 2;
    static constexpr double EPS = 1e-10;
    vector<Arc> arcs;
    int head[V], ptr[V], dist[V], queue[V], size;
    bool bfs() {
        fill(dist, dist + size, -1);
        queue[0] = 0;
        dist[0] = 0;
        int end = 1;
        for (int k = 0; k < end; ++k) {
            int u = queue[k];
            if (u == 1) return true;
            for (int e = head[u]; e != -1; e = arcs[e].next) {
                const auto& a = arcs[e];
                if (a.cap > EPS && dist[a.to] == -1) {
                    dist[a.to] = dist[u] + 1;
                    queue[end++] = a.to;
                }
            }
        }
        return false;
    }
    double dfs(int u, double cap) {
        if (u == 1) return cap;
        double sent = 0.;
        for (int& e = ptr[u]; e != -1; e = arcs[e].next) {
            auto& a = arcs[e];
            if (a.cap > EPS && dist[a.to] == dist[u] + 1) {
                double delta = dfs(a.to, min(cap - sent, a.cap));
                a.cap -= delta;
                arcs[e ^ 1].cap += delta;
                sent += delta;
                if (cap - sent <= EPS) break;
            }
        }
        return sent;
    }
public:
    void clear(int nodes) {
        size = nodes;
        arcs.clear();
        fill(head, head + size, -1);
    }
    void add(int u, int v, double cap) {
        int k = (int) arcs.size();
        arcs.push_back({v, head[u], cap});
        arcs.push_back({u, head[v], 0.});
        head[u] = k;
        head[v] = k + 1;
    }
    uint64_t cut(int n) {
        while (bfs()) {
            copy(head, head + size, ptr);
            if (dfs(0, 1e6) <= EPS) break;
        }
        uint64_t s = 0;
        for (int j = 0; j < n; ++j)
            if (dist[2+j] != -1) s |= uint64_t(1) << j;
        return s;
    }
};

// The exchange search keeps the size of the selected worker set fixed.
// A candidate's score estimates total capacity in excess of both demand and
// reserves. The Python driver checks promising sets with a full allocation LP.
struct Search {
    int m = 0, n;
    Worker w[MAXM];
    double d[MAXN], weight[MAXN], lower[MAXN], capSum, dSum;
    int counts[MAXN];
    int active[MAXM], na;
    int gen = 0, iters = 0, spill_iters = 0, failures = 0;
    mt19937 rng;
    double rnd() { return rng() * 0x1p-32; }

    vector<int> list[MAXN], tiny[MAXN];
    Search(int m0, int n0, const int* adj, const double* cap,
           const double* demand, const int* fixed, int seed)
            : n(n0), rng(seed) {
        dSum = 0.;
        for (int j = 0; j < n; ++j) {
            dSum += d[j] = demand[j]; weight[j] = 1.+1e-5*rnd();
        }
        for (int i = 0; i < m0; ++i) if (cap[i] > 1e-9) {
            Worker &u = w[m];
            u.idx = i;
            u.degree = 0;
            u.cap = cap[i];
            u.fixed = fixed[i];
            for (int j = 0; j < n; ++j) if (adj[i*n+j]) {
                u.adj[u.degree++] = j;
                list[j].push_back(m);
                if (u.cap < .25) tiny[j].push_back(m);
            }
            if (u.degree) ++m;
        }
        for (int j = 0; j < n; ++j)
            sort(tiny[j].begin(), tiny[j].end(), [&](int a, int b) {return w[a].cap < w[b].cap; });
    }

    // For each workload, even if it received every adjacent worker's available
    // capacity, its largest share could be no smaller than this.
    bool prepare(const int* y) {
        fill(counts, counts+n, -1);
        na = 0; capSum = 0.;
        for (int i = 0; i < m; ++i) if (y[i]) {
            auto& u = w[i];
            active[na++] = i;
            capSum += u.cap;
            for (int k = 0; k < u.degree; ++k) counts[u.adj[k]]++;
        }
        for (int j = 0; j < n; ++j) {
            int r = counts[j];
            if (r <= 0) return false;
            double demand = d[j];
            for (int i:tiny[j]) if (y[i]) {
                if (w[i].cap*r >= demand) break;
                if (--r <= 0) return false;
                demand -= w[i].cap;
            }
            lower[j] = demand/r;
        }
        return true;
    }

    Flow network;
    // Neighboring worker sets often have the same bottlenecks. Test
    // recently violated workload sets before recomputing a minimum cut.
    static constexpr int HISTORY = 14;
    uint64_t recent[HISTORY] = {};
    int nextCut = 0;

    // For fixed t, workload j requires d[j]+t[j]. It can get at most t[j]
    // from each neighbor. If delivery fails, S is deficient and
    //   sum_{j in S} (d[j]+t[j]) <= sum_i min(c[i], t(N(i) intersect S))
    // is violated. Use its active linear piece as the next simplex column.
    // For large S use the complementary inequality on forced deliveries.
    double separate(const double* t, double slack, double* dir, const Basis& B) {
        for (int k = 1; k <= HISTORY; ++k) {
            uint64_t set = recent[(nextCut+HISTORY-k)%HISTORY];
            if (!set) break;
            double gap = checkCut(set, t, slack, dir, B);
            if (gap > 0.) return gap;
        }
        network.clear(n + na + 2);
        for (int j = 0; j < n; ++j) {
            // With an overall deficit the trivial cut S = all workloads
            // could hide bottlenecks. Normalize the total for separation.
            double load = max(0., d[j] + t[j] + min(slack, 0.) / n);
            network.add(0, 2+j, load);
        }
        for (int a = 0; a < na; ++a) {
            const auto& u = w[active[a]];
            int v = 2+n+a;
            network.add(v, 1, u.cap);
            for (int k = 0; k < u.degree; ++k) {
                int j = u.adj[k];
                network.add(2+j, v, t[j]);
            }
        }
        uint64_t s = network.cut(n);
        if (!s) return 0.;
        recent[nextCut] = s;
        nextCut = (nextCut+1)%HISTORY;
        return checkCut(s, t, slack, dir, B);
    }
    double checkCut(uint64_t s, const double* t, double slack,
                    double* dir, const Basis& B) {
        int coeff[MAXN] = {};
        double gap = 0.;
        int size = 0;
        for (int j = 0; j < n; ++j) if ((s >> j) & 1) {
            gap += d[j]+t[j];
            coeff[j] = -1;
            ++size;
        }
        for (int a = 0; a < na; ++a) {
            const auto& u = w[active[a]];
            double available = 0.;
            for (int k = 0; k < u.degree; ++k) {
                int j = u.adj[k];
                if ((s >> j) & 1) available += t[j];
            }
            gap -= min(available, u.cap);
            if (available < u.cap) {
                for (int k = 0; k < u.degree; ++k) {
                    int j = u.adj[k];
                    if ((s >> j) & 1) ++coeff[j];
                }
            }
        }
        if (gap + min(slack, 0.)*size/n < 1.e-7) return 0.;
        if (size > n/2 && gap+slack > 1e-7) {
            gap += slack;
            for (int j = 0; j < n; ++j) ++coeff[j];
        }
        if (gap < 1e-7) return 0.;
        fill(dir, dir+n, 0.);
        for (int j = 0; j < n; ++j) if (coeff[j]) {
            const double* col = B.inv[j];
            for (int k = 0; k < n; ++k) dir[k] += col[k]*coeff[j];
        }
        return gap;
    }

    // For fixed y, first find minimum sum t satisfying t>=lower
    // and t(N(i))>=cap_i. Dual variables are a fractional packing on workloads.
    double eval(const int* y, Basis& B, int useCuts, const Basis* warm,
                Basis* save, double threshold = -1e7) {
        ++gen;
        if (!prepare(y)) return -1e6;
        if (warm == nullptr) B.clear(n, lower, weight);
        else {
            // Changing the active set changes only costs in the packing
            // dual. The previous basis is feasible with the new costs.
            memcpy(&B, warm, sizeof(Basis));
            double newcost[MAXN];
            for (int j = 0; j < n; ++j) {
                int v = B.base[j];
                newcost[j] = v < 0 ? lower[-v-1] : (y[v] ? w[v].cap : 0.);
            }
            for (int j = 0; j < n; ++j) {
                double s = 0.;
                for (int k = 0; k < n; ++k) s += newcost[k]*B.inv[j][k];
                B.t[j] = s;
            }
        }
        int idx[MAXM], size = 0;
        for (int a = 0; a < na; ++a) {
            int i = active[a];
            if (w[i].sum(lower) < w[i].cap-1e-9) idx[size++] = i;
        }
        auto t = B.t;
        double dir[MAXN];
        bool basicOnly = true;
        for (int iter = 0; iter < 350; ++iter) {
            ++iters;
            double worst = 1e-8;
            int enter = 0;
            for (int j = 0; j < n; ++j) {
                double v = lower[j]-t[j];
                if (v > worst) { worst = v; enter = -1-j; }
            }
            for (int a = 0; a < size; ++a) {
                int i = idx[a];
                double v = w[i].cap-w[i].sum(t);
                if (v > worst) { worst = v; enter = i; }
            }
            if (worst > 1e-8) {
                if (enter < 0) copy(B.inv[-1-enter], B.inv[-1-enter]+n, dir);
                else {
                    auto& u = w[enter];
                    copy(B.inv[u.adj[0]], B.inv[u.adj[0]]+n, dir);
                    for (int a = 1; a < u.degree; ++a) {
                        auto col = B.inv[u.adj[a]];
                        for (int k = 0; k < n; ++k) dir[k] += col[k];
                    }
                }
            } else {
                if (basicOnly) {
                    // Only the original packing columns can be reused.
                    memcpy(save, &B, sizeof(Basis));
                    basicOnly = false;
                }
                // Whenever the other workloads cannot absorb all of some
                // workers' capacities, their remaining shares must fit here.
                if (useCuts) {
                    double forced[MAXN];
                    for (int j = 0; j < n; ++j) forced[j] = -d[j]-t[j];
                    double maxShare = *max_element(t, t+n);
                    for (int a = 0; a < na; ++a) {
                        auto& u = w[active[a]];
                        double extra = u.cap-u.sum(t);
                        if (extra > -maxShare)
                        for (int k = 0; k < u.degree; ++k) {
                            int j = u.adj[k];
                            forced[j] += max(0., extra+t[j]);
                        }
                    }
                    int r = max_element(forced, forced+n)-forced;
                    if (forced[r] > 1e-7) {
                        // Generate the violated complement-of-one cut.
                        worst = forced[r]; enter = MAXM;
                        int count[MAXN] = {}; count[r] = 1;
                        for (int i:list[r]) if (y[i] && w[i].sum(t)-t[r] < w[i].cap-1e-9) {
                            auto& u = w[i];
                            for (int k = 0; k < u.degree; ++k) if (u.adj[k] != r) ++count[u.adj[k]];
                        }
                        fill(dir, dir+n, 0.);
                        for (int j = 0; j < n; ++j) if (count[j]) {
                            auto col = B.inv[j];
                            for (int k = 0; k < n; ++k) dir[k] += col[k]*count[j];
                        }
                        ++spill_iters;
                    }
                }
                if (worst <= 1e-8) {
                    double slack = capSum-dSum;
                    for (int j = 0; j < n; ++j) slack -= t[j];
                    if (useCuts < 2 || slack < threshold) return slack;
                    worst = separate(t, slack, dir, B);
                    if (worst <= 1e-8) return slack;
                    enter = MAXM;
                }
            }
            if (!B.pivot(n, dir, worst, enter)) break;
        }
        ++failures;
        return -1e6;
    }

    double improve(int* values, int steps, double maxtime, double temp1, double temp2,
                   double priced, int useCuts, int mode) {
        int y[MAXM], besty[MAXM];
        vector<int> choices[2];
        double until = seconds()+maxtime;
        for (int i = 0; i < m; ++i) {
            y[i] = values[w[i].idx] || w[i].fixed;
        }
        // Restrict changes to workers near the marginal capacity and
        // workers with few options for splitting their capacity.
        for (int i = 0; i < m; ++i) if (!w[i].fixed && (w[i].cap > priced-.045 || y[i]) &&
                (mode > 1 || w[i].degree <= 5 || w[i].cap < priced+.024 || !y[i])) {
            choices[y[i]].push_back(i);
        }
        copy(y, y+m, besty);
        Basis B{}, oldbasis{}, newbasis{};
        double current = eval(y, B, useCuts, nullptr, &oldbasis);
        double best = current;
        // In the packing dual, the weights on tight workers estimate how
        // much reserve can be freed by taking them out of service.
        double relief[MAXM] = {};
        auto mark = [&]() {
            if (mode <= 1 || current < -1e5) return;
            fill(relief, relief+m, 0.);
            for (int k = 0; k < n; ++k) {
                int i = oldbasis.base[k];
                if (i >= 0)
                    relief[i] = oldbasis.value[k]*max(0., w[i].cap-w[i].sum(lower));
            }
        };
        mark();
        if (steps > 0 && !choices[0].empty() && !choices[1].empty()) {
            double temp = temp1;
            double gamma = pow(temp2/temp1, 1./steps);
            for (int k = 0; k < steps; ++k) {
                if ((useCuts >= 2 || k%64 == 0) && seconds() > until) break;
                temp *= gamma;
                int a = rng()%choices[0].size(), b = rng()%choices[1].size();
                if (mode > 1 && current > -1e5) {
                    // Mix random proposals with tournaments. Favor offers
                    // that fit the current t values and cheap withdrawals.
                    if (rnd() < .76) {
                        double top = -1e6;
                        for (int r = 0; r < 4; ++r) {
                            int ix = rng()%choices[0].size();
                            auto& u = w[choices[0][ix]];
                            double est = min(u.cap, u.sum(oldbasis.t)+.085*rnd());
                            double score = min(est, priced+.024)+.035*rnd();
                            if (score > top) { top = score; a = ix; }
                        }
                    }
                    if (rnd() < .92) {
                        double low = 1e6;
                        for (int r = 0; r < 12; ++r) {
                            int ix = rng()%choices[1].size();
                            int v = choices[1][ix];
                            double est = w[v].cap-relief[v]*(.55+.45*rnd());
                            double score = max(est, priced-.018)+.031*rnd();
                            if (score < low) { low = score; b = ix; }
                        }
                    }
                }
                int i = choices[0][a], j = choices[1][b];
                y[i] = 1; y[j] = 0;
                // For the slower scores, draw the annealing threshold
                // before separation to reject poor moves early.
                double threshold = useCuts >= 2 ? current+temp*log(rnd()+1e-15) : -1e7;
                bool warm = mode && k%64 && current > -1e5;
                double f = eval(y, B, useCuts, warm ? &oldbasis : nullptr, &newbasis, threshold);
                if (f >= current || f >= (useCuts >= 2 ? threshold : current+temp*log(rnd()+1e-15))) {
                    current = f;
                    if (f > best) {
                        best = f;
                        copy(y, y+m, besty);
                    }
                    swap(choices[0][a], choices[1][b]);
                    memcpy(&oldbasis, &newbasis, sizeof(Basis));
                    mark();
                } else {
                    y[i] = 0; y[j] = 1;
                }
            }
        }
        for (int i = 0; i < m; ++i) values[w[i].idx] = besty[i];
        return best;
    }
};

extern "C" double search(int m, int n, int* adj, double* cap, double* demand,
               int* fixed, int* y, int seed, int iters, double maxtime, double t1,
               double t2, double price, int useCuts, int mode, int* stats) {
    if (m > MAXM || n > MAXN) return -1e6;
    auto s = new Search(m, n, adj, cap, demand, fixed, seed);
    double r = s->improve(y, iters, maxtime, t1, t2, price, useCuts, mode);
    stats[0] = s->gen;
    stats[1] = s->iters;
    stats[2] = s->spill_iters;
    stats[3] = s->failures;
    delete s;
    return r;
}
