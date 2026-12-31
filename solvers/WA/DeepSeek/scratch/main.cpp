#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <unistd.h>
#include <utility>
#include <vector>

using namespace std;

struct Model {
    int nI = 0;
    int nW = 0;
    int nE = 0;
    vector<double> demand;
    vector<double> cap;
    vector<double> cost;
    vector<int> eu;
    vector<int> ev;
    vector<double> u;
    vector<int> edgeRVar;
    vector<int> workerYVar;
    vector<vector<int>> incI;
    vector<vector<int>> incW;
    vector<string> varNames;
};

static bool startsWith(const string& s, const string& p) {
    return s.size() >= p.size() && s.compare(0, p.size(), p) == 0;
}

static bool parseNumberAfter(const string& s, size_t& pos, long long& out) {
    if (pos >= s.size() || !isdigit(static_cast<unsigned char>(s[pos]))) return false;
    long long v = 0;
    while (pos < s.size() && isdigit(static_cast<unsigned char>(s[pos]))) {
        v = v * 10 + (s[pos] - '0');
        ++pos;
    }
    out = v;
    return true;
}

static bool parseWorkerName(const string& s, long long& id) {
    const string p = "worker_used_";
    if (!startsWith(s, p)) return false;
    size_t pos = p.size();
    if (!parseNumberAfter(s, pos, id)) return false;
    return pos == s.size();
}

static bool parseTwoIds(const string& s, const string& p, long long& a, long long& b, bool& hasB) {
    if (!startsWith(s, p)) return false;
    size_t pos = p.size();
    if (!parseNumberAfter(s, pos, a)) return false;
    hasB = false;
    if (pos < s.size() && s[pos] == '_') {
        ++pos;
        if (!parseNumberAfter(s, pos, b)) return false;
        hasB = true;
    }
    return pos == s.size();
}

static bool parseWorkloadFailureRow(const string& s, long long& a, long long& b) {
    const string p = "workload_ct_";
    if (!startsWith(s, p)) return false;
    size_t pos = p.size();
    if (!parseNumberAfter(s, pos, a)) return false;
    const string mid = "_failure_";
    if (s.compare(pos, mid.size(), mid) != 0) return false;
    pos += mid.size();
    if (!parseNumberAfter(s, pos, b)) return false;
    return pos == s.size();
}

struct Network {
    struct Edge {
        int to;
        int next;
        double cap;
    };
    int n = 0;
    vector<int> head, level, it, qbuf;
    vector<Edge> edges;

    explicit Network(int n_) : n(n_), head(n_, -1), level(n_), it(n_), qbuf(n_) {
        edges.reserve(20000);
    }

    void addEdge(int u, int v, double c) {
        int id = static_cast<int>(edges.size());
        edges.push_back({v, head[u], c});
        head[u] = id;
        edges.push_back({u, head[v], 0.0});
        head[v] = id + 1;
    }

    bool bfs(int s, int t, double eps) {
        fill(level.begin(), level.end(), -1);
        int qh = 0, qt = 0;
        level[s] = 0;
        qbuf[qt++] = s;
        while (qh < qt) {
            int u = qbuf[qh++];
            for (int ei = head[u]; ei != -1; ei = edges[ei].next) {
                const auto& a = edges[ei];
                if (a.cap > eps && level[a.to] < 0) {
                    level[a.to] = level[u] + 1;
                    qbuf[qt++] = a.to;
                }
            }
        }
        return level[t] >= 0;
    }

    double dfs(int u, int t, double f, double eps) {
        if (u == t) return f;
        for (int& ei = it[u]; ei != -1; ei = edges[ei].next) {
            Edge& a = edges[ei];
            if (a.cap > eps && level[a.to] == level[u] + 1) {
                double got = dfs(a.to, t, min(f, a.cap), eps);
                if (got > eps) {
                    a.cap -= got;
                    edges[ei ^ 1].cap += got;
                    return got;
                }
            }
        }
        return 0.0;
    }

    double maxflow(int s, int t, double eps = 1e-11) {
        double flow = 0.0;
        while (bfs(s, t, eps)) {
            it = head;
            while (true) {
                double got = dfs(s, t, 1e100, eps);
                if (got <= eps) break;
                flow += got;
            }
        }
        return flow;
    }

    vector<char> reachable(int s, double eps = 1e-9) const {
        vector<char> seen(n, 0);
        vector<int> q(n);
        int qh = 0, qt = 0;
        seen[s] = 1;
        q[qt++] = s;
        while (qh < qt) {
            int u = q[qh++];
            for (int ei = head[u]; ei != -1; ei = edges[ei].next) {
                const auto& a = edges[ei];
                if (a.cap > eps && !seen[a.to]) {
                    seen[a.to] = 1;
                    q[qt++] = a.to;
                }
            }
        }
        return seen;
    }
};

struct FeasResult {
    bool feasible = false;
    bool certifiedInfeasible = false;
    double bestViolation = -1e300;
    vector<double> z;
    vector<double> allocation;
};

class Solver {
public:
    Model m;
    vector<vector<int>> workerToWorkloads;
    mutable mt19937_64 rng{0x9e3779b97f4a7c15ULL};
    chrono::steady_clock::time_point startTime;
    double deadlineMono = -1.0;

    int workerNode(int j) const { return 1 + j; }
    int workloadNode(int i) const { return 1 + m.nW + i; }
    int sourceNode() const { return 0; }
    int sinkNode() const { return 1 + m.nW + m.nI; }

    double remainingTime() const {
        double el = chrono::duration<double>(chrono::steady_clock::now() - startTime).count();
        double left = 290.0 - el;
        if (deadlineMono > 0.0) {
            double monoNow = chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();
            left = min(left, deadlineMono - monoNow - 3.0);
        }
        return left;
    }

    bool outOfTime(double reserve = 5.0) const {
        return remainingTime() <= reserve;
    }

    bool computeZBounds(const vector<char>& active, vector<double>& zlo, vector<double>& zhi) const {
        zlo.assign(m.nI, 0.0);
        zhi.assign(m.nI, 0.0);
        for (int i = 0; i < m.nI; ++i) {
            double sumU = 0.0, maxU = 0.0;
            int cnt = 0;
            for (int e : m.incI[i]) {
                if (!active[m.ev[e]]) continue;
                double ue = m.u[e];
                sumU += ue;
                maxU = max(maxU, ue);
                ++cnt;
            }
            if (cnt < 2 || sumU - maxU < m.demand[i] - 2e-9) return false;
            zhi[i] = maxU;
            auto g = [&](double z) {
                double s = 0.0;
                for (int e : m.incI[i]) {
                    if (active[m.ev[e]]) s += min(m.u[e], z);
                }
                return s - m.demand[i] - z;
            };
            if (g(zhi[i]) < -2e-8) return false;
            double lo = 0.0, hi = zhi[i];
            for (int it = 0; it < 80; ++it) {
                double mid = 0.5 * (lo + hi);
                if (g(mid) >= 0.0) hi = mid;
                else lo = mid;
            }
            zlo[i] = min(zhi[i], max(0.0, hi));
        }
        return true;
    }

    struct FlowBuild {
        Network net;
        vector<pair<int, int>> edgeHandle;
        double totalDemand = 0.0;
        explicit FlowBuild(int n) : net(n) {}
    };

    FlowBuild buildFlow(const vector<char>& active, const vector<double>& z, bool keepHandles) const {
        FlowBuild fb(sinkNode() + 1);
        fb.edgeHandle.assign(m.nE, {-1, -1});
        for (int j = 0; j < m.nW; ++j) {
            if (active[j]) fb.net.addEdge(sourceNode(), workerNode(j), m.cap[j]);
        }
        for (int i = 0; i < m.nI; ++i) {
            double di = m.demand[i] + z[i];
            if (di < 0.0) di = 0.0;
            fb.totalDemand += di;
            fb.net.addEdge(workloadNode(i), sinkNode(), di);
        }
        for (int e = 0; e < m.nE; ++e) {
            if (!active[m.ev[e]]) continue;
            double c = min(m.u[e], z[m.eu[e]]);
            if (c <= 1e-15) continue;
            int u = workerNode(m.ev[e]);
            int v = workloadNode(m.eu[e]);
            if (keepHandles) {
                fb.edgeHandle[e] = {u, static_cast<int>(fb.net.edges.size())};
            }
            fb.net.addEdge(u, v, c);
        }
        return fb;
    }

    bool tryFlow(const vector<char>& active, const vector<double>& z, vector<double>* alloc,
                 double* flowOut = nullptr) const {
        FlowBuild fb = buildFlow(active, z, alloc != nullptr);
        double f = fb.net.maxflow(sourceNode(), sinkNode(), 1e-11);
        if (flowOut) *flowOut = f;
        if (f + 2e-8 < fb.totalDemand) return false;
        if (alloc) {
            alloc->assign(m.nE, 0.0);
            for (int e = 0; e < m.nE; ++e) {
                if (fb.edgeHandle[e].first >= 0) {
                    auto [u, idx] = fb.edgeHandle[e];
                    double initial = min(m.u[e], z[m.eu[e]]);
                    double residual = fb.net.edges[idx].cap;
                    (*alloc)[e] = max(0.0, initial - residual);
                }
            }
        }
        return true;
    }

    struct CutInfo {
        double violation = 0.0;
        double flow = 0.0;
        double totalDemand = 0.0;
        vector<char> cutI;
        vector<double> grad;
    };

    CutInfo evaluateCut(const vector<char>& active, const vector<double>& z) const {
        FlowBuild fb = buildFlow(active, z, false);
        double f = fb.net.maxflow(sourceNode(), sinkNode(), 1e-11);
        CutInfo ci;
        ci.flow = f;
        ci.totalDemand = fb.totalDemand;
        ci.violation = f - fb.totalDemand;
        ci.cutI.assign(m.nI, 0);
        ci.grad.assign(m.nI, 0.0);
        if (ci.violation >= -1e-8) return ci;
        auto seen = fb.net.reachable(sourceNode(), 1e-8);
        for (int i = 0; i < m.nI; ++i) {
            if (!seen[workloadNode(i)]) ci.cutI[i] = 1;
        }
        vector<double> workerUsed(m.nW, 0.0);
        for (int e = 0; e < m.nE; ++e) {
            int i = m.eu[e], j = m.ev[e];
            if (!active[j] || !ci.cutI[i]) continue;
            workerUsed[j] += min(m.u[e], z[i]);
        }
        for (int i = 0; i < m.nI; ++i) {
            if (!ci.cutI[i]) continue;
            int cnt = 0;
            for (int e : m.incI[i]) {
                int j = m.ev[e];
                if (!active[j]) continue;
                if (z[i] < m.u[e] - 1e-11 && workerUsed[j] < m.cap[j] - 1e-10) {
                    ++cnt;
                }
            }
            ci.grad[i] = static_cast<double>(cnt - 1);
        }
        return ci;
    }

    FeasResult checkFeasible(const vector<char>& active, const vector<double>* warmZ = nullptr,
                             int iterations = 180) const {
        FeasResult res;
        vector<double> zlo, zhi;
        if (!computeZBounds(active, zlo, zhi)) {
            res.certifiedInfeasible = true;
            return res;
        }

        vector<vector<double>> starts;
        if (warmZ && static_cast<int>(warmZ->size()) == m.nI) {
            vector<double> z = *warmZ;
            for (int i = 0; i < m.nI; ++i) z[i] = min(zhi[i], max(zlo[i], z[i]));
            starts.push_back(move(z));
        } else {
            starts.push_back(zhi);
            vector<double> mid(m.nI);
            for (int i = 0; i < m.nI; ++i) mid[i] = 0.5 * (zlo[i] + zhi[i]);
            starts.push_back(move(mid));
        }

        for (const auto& z : starts) {
            vector<double> alloc;
            if (tryFlow(active, z, &alloc)) {
                res.feasible = true;
                res.bestViolation = 0.0;
                res.z = z;
                res.allocation = move(alloc);
                return res;
            }
        }

        vector<double> bestZ = starts[0];
        double bestViolation = -1e300;
        double certifiedUpper = 1e300;
        for (size_t s = 0; s < starts.size(); ++s) {
            vector<double> z = starts[s];
            double alpha = 1.35;
            for (int it = 0; it < iterations; ++it) {
                if ((it & 31) == 0 && outOfTime(2.0)) break;
                CutInfo ci = evaluateCut(active, z);
                if (ci.violation >= -2e-8) {
                    vector<double> alloc;
                    if (tryFlow(active, z, &alloc)) {
                        res.feasible = true;
                        res.bestViolation = 0.0;
                        res.z = z;
                        res.allocation = move(alloc);
                        return res;
                    }
                }
                if (ci.violation > bestViolation) {
                    bestViolation = ci.violation;
                    bestZ = z;
                }
                // Concavity certificate: F(z') <= violation + g . (z' - z).
                // Maximize this affine upper bound independently over the z box.
                double affineUB = ci.violation;
                for (int i = 0; i < m.nI; ++i) {
                    if (ci.grad[i] > 0.0) affineUB += ci.grad[i] * (zhi[i] - z[i]);
                    else if (ci.grad[i] < 0.0) affineUB += ci.grad[i] * (zlo[i] - z[i]);
                }
                certifiedUpper = min(certifiedUpper, affineUB);
                if (certifiedUpper < -2e-7) {
                    res.certifiedInfeasible = true;
                    res.bestViolation = bestViolation;
                    res.z = bestZ;
                    return res;
                }
                double gg = 0.0;
                for (double g : ci.grad) gg += g * g;
                if (gg < 1e-24) break;
                double step = alpha * (-ci.violation) / gg;
                if (step > 0.25) step = 0.25;
                for (int i = 0; i < m.nI; ++i) {
                    if (ci.grad[i] != 0.0) {
                        double nz = z[i] + step * ci.grad[i];
                        z[i] = min(zhi[i], max(zlo[i], nz));
                    }
                }
                if (it > 60 && it % 40 == 0) alpha *= 0.65;
            }
        }
        res.bestViolation = bestViolation;
        res.z = move(bestZ);
        return res;
    }

    // Construct a feasible allocation with close to minimum total per-edge cap (sum z).
    // Starting from individual lower bounds, each violated max-flow cut is repaired by
    // increasing the z coordinate with the largest marginal gain per unit of demand.
    struct RelaxState {
        vector<double> r, rbar, rprev;
        vector<double> z, zbar, zprev;
        vector<double> y, ybar, yprev;
        vector<double> ye, yw, yi;
        bool valid = false;
    };

    struct RelaxResult {
        double objective = 1e300;
        double dualBound = -1e300;
        double bestViolation = 1e300;
        vector<double> y, z;
    };

    RelaxResult pdhgRelax(int maxIter = 120000, const vector<int>* fixedY = nullptr,
                          const RelaxState* initState = nullptr, RelaxState* outState = nullptr) const {
        RelaxResult res;
        vector<double> zlo(m.nI, 0.0), zhi(m.nI, 0.0);
        for (int i = 0; i < m.nI; ++i) {
            double mx = 0.0;
            for (int e : m.incI[i]) mx = max(mx, m.u[e]);
            zhi[i] = mx;
        }
        vector<double> r, rbar, rprev, z, zbar, zprev, y, ybar, yprev, ye, yw, yi;
        if (initState && initState->valid) {
            r = initState->r; rbar = initState->rbar; rprev = initState->rprev;
            z = initState->z; zbar = initState->zbar; zprev = initState->zprev;
            y = initState->y; ybar = initState->ybar; yprev = initState->yprev;
            ye = initState->ye; yw = initState->yw; yi = initState->yi;
        } else {
            r.assign(m.nE, 0.0); rbar.assign(m.nE, 0.0); rprev.assign(m.nE, 0.0);
            z.assign(m.nI, 0.0); zbar.assign(m.nI, 0.0); zprev.assign(m.nI, 0.0);
            for (int i = 0; i < m.nI; ++i) {
                z[i] = 0.5 * zhi[i];
                zbar[i] = z[i];
            }
            y.assign(m.nW, 0.5); ybar.assign(m.nW, 0.5); yprev.assign(m.nW, 0.5);
            ye.assign(m.nE, 0.0); yw.assign(m.nW, 0.0); yi.assign(m.nI, 0.0);
        }
        if (fixedY) {
            for (int j = 0; j < m.nW; ++j) {
                if ((*fixedY)[j] == 0 || (*fixedY)[j] == 1) {
                    y[j] = ybar[j] = yprev[j] = static_cast<double>((*fixedY)[j]);
                }
            }
        }
        vector<int> degI(m.nI, 0), degW(m.nW, 0);
        for (int e = 0; e < m.nE; ++e) { ++degI[m.eu[e]]; ++degW[m.ev[e]]; }
        const double scale = 1.0;
        double tauR = scale / 3.0;
        double sigmaE = scale * 0.5;
        vector<double> tauZ(m.nI), sigmaI(m.nI), tauY(m.nW), sigmaW(m.nW);
        for (int i = 0; i < m.nI; ++i) {
            tauZ[i] = scale / (degI[i] + 1.0);
            sigmaI[i] = scale / (degI[i] + 1.0);
        }
        for (int j = 0; j < m.nW; ++j) {
            double cj = max(m.cap[j], 1e-6);
            tauY[j] = scale / cj;
            sigmaW[j] = degW[j] > 0 ? scale / (degW[j] + cj) : 0.0;
        }
        double bestViol = 1e300;
        for (int it = 0; it < maxIter; ++it) {
            if ((it & 4095) == 0 && outOfTime(2.0)) break;
            for (int e = 0; e < m.nE; ++e) {
                ye[e] = max(0.0, ye[e] + sigmaE * (rbar[e] - zbar[m.eu[e]]));
            }
            for (int j = 0; j < m.nW; ++j) {
                if (degW[j] == 0) continue;
                double s = 0.0;
                for (int e : m.incW[j]) s += rbar[e];
                yw[j] = max(0.0, yw[j] + sigmaW[j] * (s - m.cap[j] * ybar[j]));
            }
            for (int i = 0; i < m.nI; ++i) {
                double s = 0.0;
                for (int e : m.incI[i]) s += rbar[e];
                yi[i] = max(0.0, yi[i] + sigmaI[i] * (-s + zbar[i] + m.demand[i]));
            }
            for (int e = 0; e < m.nE; ++e) {
                int i = m.eu[e], j = m.ev[e];
                double grad = ye[e] + yw[j] - yi[i];
                double old = r[e];
                double nr = old - tauR * grad;
                if (nr < 0.0) nr = 0.0;
                if (nr > m.u[e]) nr = m.u[e];
                r[e] = nr;
                rprev[e] = old;
            }
            for (int i = 0; i < m.nI; ++i) {
                double grad = yi[i];
                for (int e : m.incI[i]) grad -= ye[e];
                double old = z[i];
                double nz = old - tauZ[i] * grad;
                if (nz < zlo[i]) nz = zlo[i];
                if (nz > zhi[i]) nz = zhi[i];
                z[i] = nz;
                zprev[i] = old;
            }
            for (int j = 0; j < m.nW; ++j) {
                double costj = (m.cost[j] > 0.0 ? m.cost[j] : 1.0);
                double old = y[j];
                double ny = old - tauY[j] * (costj - m.cap[j] * yw[j]);
                double yl = 0.0, yh = 1.0;
                if (fixedY && ((*fixedY)[j] == 0 || (*fixedY)[j] == 1)) {
                    yl = yh = static_cast<double>((*fixedY)[j]);
                }
                if (ny < yl) ny = yl;
                if (ny > yh) ny = yh;
                y[j] = ny;
                yprev[j] = old;
            }
            for (int e = 0; e < m.nE; ++e) rbar[e] = 2.0 * r[e] - rprev[e];
            for (int i = 0; i < m.nI; ++i) zbar[i] = 2.0 * z[i] - zprev[i];
            for (int j = 0; j < m.nW; ++j) ybar[j] = 2.0 * y[j] - yprev[j];

            if ((it & 63) == 63) {
                double viol = 0.0;
                for (int e = 0; e < m.nE; ++e) viol = max(viol, r[e] - z[m.eu[e]]);
                for (int j = 0; j < m.nW; ++j) {
                    double s = 0.0; for (int e : m.incW[j]) s += r[e];
                    viol = max(viol, s - m.cap[j] * y[j]);
                }
                for (int i = 0; i < m.nI; ++i) {
                    double s = 0.0; for (int e : m.incI[i]) s += r[e];
                    viol = max(viol, m.demand[i] + z[i] - s);
                }
                bestViol = min(bestViol, viol);
            }
        }
        res.bestViolation = bestViol;
        double obj = 0.0;
        for (int j = 0; j < m.nW; ++j) obj += (m.cost[j] > 0.0 ? m.cost[j] : 1.0) * y[j];
        res.objective = obj;
        // Dual lower bound for min sum cost_j y_j under the strengthened LP.
        double dual = 0.0;
        for (int i = 0; i < m.nI; ++i) dual += m.demand[i] * yi[i];
        for (int e = 0; e < m.nE; ++e) {
            double dr = ye[e] + yw[m.ev[e]] - yi[m.eu[e]];
            if (dr < 0.0) dual += dr * m.u[e];
        }
        for (int i = 0; i < m.nI; ++i) {
            double dz = yi[i];
            for (int e : m.incI[i]) dz -= ye[e];
            if (dz >= 0.0) dual += dz * zlo[i];
            else dual += dz * zhi[i];
        }
        for (int j = 0; j < m.nW; ++j) {
            double cj = max(m.cap[j], 1e-12);
            double costj = (m.cost[j] > 0.0 ? m.cost[j] : 1.0);
            double dy = costj - cj * yw[j];
            if (fixedY && (*fixedY)[j] == 0) {
                // y fixed to zero contributes nothing.
            } else if (fixedY && (*fixedY)[j] == 1) {
                dual += dy;
            } else {
                if (dy < 0.0) dual += dy;
            }
        }
        res.dualBound = dual;
        if (outState) {
            outState->r = move(r); outState->rbar = move(rbar); outState->rprev = move(rprev);
            outState->z = z; outState->zbar = move(zbar); outState->zprev = move(zprev);
            outState->y = y; outState->ybar = move(ybar); outState->yprev = move(yprev);
            outState->ye = move(ye); outState->yw = move(yw); outState->yi = move(yi);
            outState->valid = true;
        }
        res.y = move(y);
        res.z = move(z);
        return res;
    }

    FeasResult pdhgSolve(const vector<char>& active, int maxIter = 120000, bool minSumZ = true) const {
        FeasResult res;
        vector<double> zlo, zhi;
        if (!computeZBounds(active, zlo, zhi)) {
            res.certifiedInfeasible = true;
            return res;
        }
        vector<int> activeEdges;
        activeEdges.reserve(m.nE);
        vector<int> degI(m.nI, 0), degW(m.nW, 0);
        for (int e = 0; e < m.nE; ++e) {
            if (active[m.ev[e]]) {
                activeEdges.push_back(e);
                ++degI[m.eu[e]];
                ++degW[m.ev[e]];
            }
        }
        vector<double> r(m.nE, 0.0), rbar(m.nE, 0.0), rprev(m.nE, 0.0);
        vector<double> z(m.nI, 0.0), zbar(m.nI, 0.0), zprev(m.nI, 0.0);
        vector<double> ye(m.nE, 0.0), yw(m.nW, 0.0), yi(m.nI, 0.0);
        for (int i = 0; i < m.nI; ++i) {
            z[i] = 0.5 * (zlo[i] + zhi[i]);
            zbar[i] = z[i];
        }
        const double stepScale = 1.0;
        const double tauR = stepScale / 3.0;
        const double sigmaE = stepScale * 0.5;
        vector<double> tauZ(m.nI), sigmaI(m.nI), sigmaW(m.nW);
        for (int i = 0; i < m.nI; ++i) {
            tauZ[i] = stepScale / (degI[i] + 1.0);
            sigmaI[i] = stepScale / (degI[i] + 1.0);
        }
        for (int j = 0; j < m.nW; ++j) sigmaW[j] = degW[j] > 0 ? stepScale / degW[j] : 0.0;

        double bestViol = 1e300;
        for (int it = 0; it < maxIter; ++it) {
            if ((it & 4095) == 0 && outOfTime(2.0)) break;
            // Dual updates use extrapolated primal values.
            for (int e : activeEdges) {
                double v = ye[e] + sigmaE * (rbar[e] - zbar[m.eu[e]]);
                ye[e] = max(0.0, v);
            }
            for (int j = 0; j < m.nW; ++j) {
                if (!active[j] || degW[j] == 0) continue;
                double s = 0.0;
                for (int e : m.incW[j]) s += rbar[e];
                yw[j] = max(0.0, yw[j] + sigmaW[j] * (s - m.cap[j]));
            }
            for (int i = 0; i < m.nI; ++i) {
                double s = 0.0;
                for (int e : m.incI[i]) if (active[m.ev[e]]) s += rbar[e];
                yi[i] = max(0.0, yi[i] + sigmaI[i] * (-s + zbar[i] + m.demand[i]));
            }
            // Primal update.
            double maxPrimalViol = 0.0;
            for (int e : activeEdges) {
                int i = m.eu[e], j = m.ev[e];
                double aty = ye[e] + yw[j] - yi[i];
                double old = r[e];
                double nr = old - tauR * aty;
                if (nr < 0.0) nr = 0.0;
                if (nr > m.u[e]) nr = m.u[e];
                r[e] = nr;
                rprev[e] = old;
            }
            for (int i = 0; i < m.nI; ++i) {
                double aty = yi[i];
                for (int e : m.incI[i]) if (active[m.ev[e]]) aty -= ye[e];
                double old = z[i];
                double nz = old - tauZ[i] * (aty + (minSumZ ? 1.0 : 0.0));
                if (nz < zlo[i]) nz = zlo[i];
                if (nz > zhi[i]) nz = zhi[i];
                z[i] = nz;
                zprev[i] = old;
            }
            // Extrapolate.
            for (int e : activeEdges) rbar[e] = 2.0 * r[e] - rprev[e];
            for (int i = 0; i < m.nI; ++i) zbar[i] = 2.0 * z[i] - zprev[i];

            if ((it < 8 || (it & 63) == 63)) {
                maxPrimalViol = 0.0;
                for (int e : activeEdges) {
                    maxPrimalViol = max(maxPrimalViol, r[e] - z[m.eu[e]]);
                }
                for (int j = 0; j < m.nW; ++j) {
                    if (!active[j]) continue;
                    double s = 0.0; for (int e : m.incW[j]) s += r[e];
                    maxPrimalViol = max(maxPrimalViol, s - m.cap[j]);
                }
                for (int i = 0; i < m.nI; ++i) {
                    double s = 0.0; for (int e : m.incI[i]) if (active[m.ev[e]]) s += r[e];
                    maxPrimalViol = max(maxPrimalViol, m.demand[i] + z[i] - s);
                }
                if (maxPrimalViol < bestViol) bestViol = maxPrimalViol;
                if (maxPrimalViol < 2e-8) {
                    res.feasible = true;
                    res.bestViolation = maxPrimalViol;
                    res.z = z;
                    res.allocation.assign(m.nE, 0.0);
                    for (int e : activeEdges) res.allocation[e] = r[e];
                    return res;
                }
            }
        }
        res.bestViolation = -bestViol;
        res.z = move(z);
        return res;
    }

    FeasResult minZRepair(const vector<char>& active, int maxIter = 1200) const {
        FeasResult res;
        vector<double> zlo, zhi;
        if (!computeZBounds(active, zlo, zhi)) {
            res.certifiedInfeasible = true;
            return res;
        }
        vector<double> z = zlo;
        for (int it = 0; it < maxIter; ++it) {
            if ((it & 15) == 0 && outOfTime(2.0)) break;
            FlowBuild fb = buildFlow(active, z, false);
            double f = fb.net.maxflow(sourceNode(), sinkNode(), 1e-11);
            double viol = f - fb.totalDemand;
            if (viol >= -2e-8) {
                vector<double> alloc;
                if (tryFlow(active, z, &alloc)) {
                    res.feasible = true;
                    res.bestViolation = 0.0;
                    res.z = move(z);
                    res.allocation = move(alloc);
                    return res;
                }
            }
            auto seen = fb.net.reachable(sourceNode(), 1e-8);
            vector<char> inCut(m.nI, 0);
            bool anyCut = false;
            for (int i = 0; i < m.nI; ++i) {
                if (!seen[workloadNode(i)]) {
                    inCut[i] = 1;
                    anyCut = true;
                }
            }
            if (!anyCut) break;
            vector<double> wUsed(m.nW, 0.0);
            for (int e = 0; e < m.nE; ++e) {
                int i = m.eu[e], j = m.ev[e];
                if (active[j] && inCut[i]) wUsed[j] += min(m.u[e], z[i]);
            }
            int bestI = -1;
            int bestM = 0;
            for (int i = 0; i < m.nI; ++i) {
                if (!inCut[i]) continue;
                int marg = 0;
                for (int e : m.incI[i]) {
                    int j = m.ev[e];
                    if (!active[j]) continue;
                    if (z[i] < m.u[e] - 1e-11 && wUsed[j] < m.cap[j] - 1e-10) ++marg;
                }
                if (marg > bestM) {
                    bestM = marg;
                    bestI = i;
                }
            }
            if (bestI < 0 || bestM <= 1) {
                // Try lowering a previously raised coordinate that has become saturated
                // inside this cut, which can reduce demand without lowering cut capacity.
                int decI = -1;
                double maxRoom = 0.0;
                for (int i = 0; i < m.nI; ++i) {
                    if (!inCut[i] || z[i] <= zlo[i] + 1e-10) continue;
                    int marg = 0;
                    for (int e : m.incI[i]) {
                        int j = m.ev[e];
                        if (active[j] && z[i] < m.u[e] - 1e-11 && wUsed[j] < m.cap[j] - 1e-10) ++marg;
                    }
                    if (marg == 0 && z[i] - zlo[i] > maxRoom) {
                        maxRoom = z[i] - zlo[i];
                        decI = i;
                    }
                }
                if (decI < 0) {
                    break;
                }
                double dec = min(0.05, z[decI] - zlo[decI]);
                z[decI] -= dec;
                continue;
            }
            double marginalGain = static_cast<double>(bestM - 1);
            double required = (-viol) / marginalGain;
            double breakpoint = numeric_limits<double>::infinity();
            for (int e : m.incI[bestI]) {
                int j = m.ev[e];
                if (!active[j] || z[bestI] >= m.u[e] - 1e-12) continue;
                breakpoint = min(breakpoint, m.u[e] - z[bestI]);
                if (wUsed[j] < m.cap[j] - 1e-10) {
                    breakpoint = min(breakpoint, m.cap[j] - wUsed[j]);
                }
            }
            double delta = min(required, breakpoint);
            if (!(delta > 1e-12) || !isfinite(delta)) delta = 1e-9;
            z[bestI] = min(zhi[bestI], z[bestI] + delta);
            if (zhi[bestI] - z[bestI] < 1e-9) z[bestI] = zhi[bestI];
        }
        res.bestViolation = -1e300;
        res.z = move(z);
        return res;
    }

    double reduceZ(const vector<char>& active, FeasResult& fr, int sweeps = 3) const {
        if (!fr.feasible || static_cast<int>(fr.z.size()) != m.nI) return 0.0;
        vector<double> zlo, zhi;
        if (!computeZBounds(active, zlo, zhi)) return 0.0;
        vector<double> z = fr.z;
        for (int i = 0; i < m.nI; ++i) z[i] = min(zhi[i], max(zlo[i], z[i]));
        if (!tryFlow(active, z, nullptr)) return 0.0;
        for (int sw = 0; sw < sweeps; ++sw) {
            if (outOfTime(3.0)) break;
            bool changed = false;
            vector<int> ord(m.nI);
            iota(ord.begin(), ord.end(), 0);
            sort(ord.begin(), ord.end(), [&](int a, int b) { return z[a] > z[b]; });
            for (int i : ord) {
                double old = z[i];
                if (old <= zlo[i] + 1e-10) continue;
                vector<double> ztry = z;
                ztry[i] = zlo[i];
                double bestFeas = old;
                if (tryFlow(active, ztry, nullptr)) {
                    bestFeas = zlo[i];
                } else {
                    double lo = zlo[i], hi = old;
                    for (int it = 0; it < 18; ++it) {
                        double mid = 0.5 * (lo + hi);
                        ztry[i] = mid;
                        if (tryFlow(active, ztry, nullptr)) hi = mid;
                        else lo = mid;
                    }
                    bestFeas = hi;
                }
                if (bestFeas < old - 1e-8) {
                    z[i] = bestFeas;
                    changed = true;
                }
            }
            if (!changed) break;
        }
        fr.z = z;
        return accumulate(z.begin(), z.end(), 0.0);
    }

    double flowShortfall(const vector<char>& active, const vector<double>& z) const {
        FlowBuild fb = buildFlow(active, z, false);
        double f = fb.net.maxflow(sourceNode(), sinkNode(), 1e-11);
        double shortfall = fb.totalDemand - f;
        return shortfall > 0.0 ? shortfall : 0.0;
    }

    vector<double> effectiveKey(const vector<double>& z) const {
        vector<double> key(m.nW, 0.0);
        for (int j = 0; j < m.nW; ++j) {
            double avail = 0.0;
            for (int e : m.incW[j]) avail += min(m.u[e], z[m.eu[e]]);
            key[j] = min(m.cap[j], avail);
            if (m.incW[j].empty()) key[j] = -1.0;
        }
        return key;
    }

    vector<char> greedyRemove(vector<char> active, const vector<double>& orderKey,
                              int passes = 1, const FeasResult* initialHint = nullptr,
                              vector<double>* finalZ = nullptr) const {
        vector<double> warmZ;
        if (initialHint && !initialHint->z.empty()) warmZ = initialHint->z;

        for (int pass = 0; pass < passes; ++pass) {
            vector<int> cand;
            for (int j = 0; j < m.nW; ++j) {
                if (active[j]) cand.push_back(j);
            }
            sort(cand.begin(), cand.end(), [&](int a, int b) {
                if (orderKey[a] != orderKey[b]) return orderKey[a] < orderKey[b];
                return a < b;
            });
            if (pass > 0) {
                shuffle(cand.begin(), cand.end(), rng);
                stable_sort(cand.begin(), cand.end(), [&](int a, int b) {
                    return orderKey[a] < orderKey[b];
                });
            }
            bool removedAny = false;
            for (int j : cand) {
                if (outOfTime(8.0)) {
                    if (finalZ && !warmZ.empty()) *finalZ = warmZ;
                    return active;
                }
                if (!active[j]) continue;
                active[j] = 0;
                FeasResult fr = checkFeasible(active, warmZ.empty() ? nullptr : &warmZ, 12);
                if (!fr.feasible && fr.bestViolation > -0.06) {
                    fr = checkFeasible(active, warmZ.empty() ? nullptr : &warmZ, 100);
                }
                if (fr.feasible) {
                    removedAny = true;
                    if (!fr.z.empty()) warmZ = move(fr.z);
                } else {
                    active[j] = 1;
                }
            }
            if (!removedAny) break;
        }
        if (finalZ && !warmZ.empty()) *finalZ = warmZ;
        return active;
    }

    bool beamRefine(const RelaxResult& root, const RelaxState& rootState,
                    vector<char>& best, vector<double>& bestZ, int& bestCount) const {
        if (!rootState.valid || outOfTime(18.0)) return false;
        struct Node { vector<int> fix; RelaxState st; double dual; double obj; };
        vector<int> baseFix(m.nW, -1);
        for (int j = 0; j < m.nW; ++j) {
            if (root.y[j] > 0.995) baseFix[j] = 1;
            else if (root.y[j] < 0.005) baseFix[j] = 0;
        }
        Node rn; rn.fix = baseFix; rn.st = rootState; rn.dual = root.dualBound; rn.obj = root.objective;
        vector<Node> beam;
        beam.push_back(move(rn));
        const int width = 5;
        const int iters = 5000;
        bool improvedAny = false;
        for (int depth = 0; depth < m.nW && !beam.empty() && remainingTime() > 14.0; ++depth) {
            vector<Node> next;
            for (auto& nd : beam) {
                if (remainingTime() <= 14.0) break;
                int branch = -1;
                double bestScore = -1.0;
                for (int j = 0; j < m.nW; ++j) {
                    if (nd.fix[j] != -1) continue;
                    double yv = nd.st.y.empty() ? root.y[j] : nd.st.y[j];
                    if (yv > 0.015 && yv < 0.985) {
                        double sc = (1.0 - fabs(2.0 * yv - 1.0))
                                    * sqrt(static_cast<double>(m.incW[j].size()) + 1.0)
                                    * (0.3 + m.cap[j]);
                        if (sc > bestScore) { bestScore = sc; branch = j; }
                    }
                }
                if (branch < 0) {
                    vector<char> act(m.nW, 0);
                    for (int j = 0; j < m.nW; ++j) {
                        double yv = nd.st.y.empty() ? root.y[j] : nd.st.y[j];
                        if (nd.fix[j] == 1 || (nd.fix[j] == -1 && yv > 0.5)) act[j] = 1;
                    }
                    int cnt = count(act.begin(), act.end(), 1);
                    if (cnt < bestCount) {
                        FeasResult cand;
                        if (!nd.st.z.empty() && tryFlow(act, nd.st.z, &cand.allocation)) {
                            cand.feasible = true;
                            cand.z = nd.st.z;
                        } else {
                            cand = minZRepair(act, 700);
                            if (!cand.feasible) cand = checkFeasible(act, nullptr, 350);
                        }
                        if (cand.feasible) {
                            reduceZ(act, cand, 2);
                            best = act;
                            bestZ = cand.z;
                            bestCount = cnt;
                            improvedAny = true;
                        }
                    }
                    continue;
                }
                for (int val = 0; val <= 1; ++val) {
                    if (remainingTime() <= 14.0) break;
                    Node ch;
                    ch.fix = nd.fix;
                    ch.fix[branch] = val;
                    vector<int> ff = ch.fix;
                    auto res = pdhgRelax(iters, &ff, &nd.st, &ch.st);
                    ch.dual = res.dualBound;
                    ch.obj = res.objective;
                    // Every integer descendant has cost at least ceil(LP dual).
                    if (ch.dual <= static_cast<double>(bestCount - 1) + 1e-3) {
                        next.push_back(move(ch));
                    }
                }
            }
            sort(next.begin(), next.end(), [](const Node& a, const Node& b) {
                if (a.dual != b.dual) return a.dual < b.dual;
                return a.obj < b.obj;
            });
            if (static_cast<int>(next.size()) > width) next.resize(width);
            beam = move(next);
        }
        return improvedAny;
    }

    void solve(int argc, char** argv) {
        if (argc < 3) {
            cerr << "usage: solve INPUT_DIR OUTPUT\n";
            exit(2);
        }
        startTime = chrono::steady_clock::now();
        if (const char* env = getenv("MEB_CASE_DEADLINE")) deadlineMono = atof(env);
        parseMPS(string(argv[1]) + "/model.mps");

        vector<char> allActive(m.nW, 0);
        for (int e = 0; e < m.nE; ++e) allActive[m.ev[e]] = 1;

        int usable = count(allActive.begin(), allActive.end(), 1);
        auto countActive = [&](const vector<char>& a) {
            int c = 0;
            for (char x : a) c += x;
            return c;
        };
        auto sumZ = [&](const vector<double>& z) {
            return accumulate(z.begin(), z.end(), 0.0);
        };
        double totalDemand = accumulate(m.demand.begin(), m.demand.end(), 0.0);
        auto capSum = [&](const vector<char>& a) {
            double s = 0.0;
            for (int j = 0; j < m.nW; ++j) if (a[j]) s += m.cap[j];
            return s;
        };

        FeasResult base = minZRepair(allActive, 1500);
        if (!base.feasible) base = checkFeasible(allActive, nullptr, 1000);
        if (!base.feasible) base = checkFeasible(allActive, nullptr, 5000);
        if (!base.feasible) {
            FeasResult pbase = pdhgSolve(allActive, 120000, true);
            if (pbase.feasible) base = move(pbase);
        }
        if (!base.feasible) {
            unordered_map<int, double> emptyValues;
            atomicWrite(string(argv[2]), emptyValues);
            return;
        }
        reduceZ(allActive, base, 2);

        vector<char> best = allActive;
        vector<double> bestZ = base.z;
        double bestZSum = sumZ(bestZ);
        const bool hasUserSeed = false;

        auto consider = [&](const FeasResult& fr, const vector<char>& act) {
            if (!fr.feasible) return;
            int ca = countActive(act), cb = countActive(best);
            double zs = sumZ(fr.z);
            if (ca < cb || (ca == cb && zs < bestZSum - 1e-7)) {
                best = act;
                bestZ = fr.z;
                bestZSum = zs;
            }
        };

        // Strengthened LP relaxation: lower bound and fractional activation ranking.
        vector<double> lpY(m.nW, 0.0);
        RelaxResult rootRelax;
        RelaxState rootRelaxState;
        if (!outOfTime(20.0)) {
            auto rel = pdhgRelax(60000, nullptr, nullptr, &rootRelaxState);
            rootRelax = rel;
            lpY = rel.y;
        }

        double maxCap = 0.0;
        for (double c : m.cap) maxCap = max(maxCap, c);
        if (maxCap <= 0.0) maxCap = 1.0;
        vector<double> capKey(m.nW), yKey(m.nW), scoreKey(m.nW);
        for (int j = 0; j < m.nW; ++j) {
            double cn = m.cap[j] / maxCap;
            capKey[j] = m.cap[j] + 1e-8 * m.incW[j].size();
            yKey[j] = lpY[j] + 1e-8 * m.cap[j];
            scoreKey[j] = lpY[j] + 0.30 * cn + 1e-8 * m.incW[j].size();
        }

        auto descend = [&](vector<char> seed, vector<double> seedZ,
                           const vector<double>& key, int maxRounds, const char* label) {
            (void)label;
            vector<char> A = move(seed);
            vector<double> hintZ = move(seedZ);
            if (hintZ.empty()) {
                FeasResult hf = checkFeasible(A, nullptr, 350);
                if (!hf.feasible) return;
                hintZ = hf.z;
            }
            for (int rd = 0; rd < maxRounds; ++rd) {
                if (outOfTime(10.0)) break;
                int before = countActive(A);
                double zBefore = sumZ(hintZ);
                FeasResult hint;
                hint.feasible = true;
                hint.z = hintZ;
                vector<double> afterZ;
                vector<char> A2 = greedyRemove(A, key, 1, &hint, &afterZ);
                if (afterZ.empty()) {
                    FeasResult hf = checkFeasible(A2, &hintZ, 200);
                    if (!hf.feasible) break;
                    afterZ = move(hf.z);
                }
                A = move(A2);
                hintZ = move(afterZ);
                FeasResult fr;
                fr.feasible = true;
                fr.z = hintZ;
                reduceZ(A, fr, 2);
                hintZ = fr.z;
                consider(fr, A);
                double zAfter = sumZ(hintZ);
                if (countActive(A) == before && zAfter >= zBefore - 1e-4) break;
            }
        };

        vector<int> byY(m.nW);
        iota(byY.begin(), byY.end(), 0);
        sort(byY.begin(), byY.end(), [&](int a, int b) {
            if (lpY[a] != lpY[b]) return lpY[a] > lpY[b];
            return m.cap[a] > m.cap[b];
        });
        vector<char> positiveY(m.nW, 0);
        for (int j : byY) if (lpY[j] > 1e-4) positiveY[j] = 1;

        // Smallest feasible prefix of the LP ordering.
        int lo = 0, hi = usable;
        vector<char> lpPrefix;
        while (lo < hi && !outOfTime(20.0)) {
            int mid = (lo + hi) / 2;
            vector<char> cand(m.nW, 0);
            int got = 0;
            for (int j : byY) {
                if (got >= mid) break;
                if (m.incW[j].empty()) continue;
                cand[j] = 1;
                ++got;
            }
            FeasResult chk = checkFeasible(cand, nullptr, 140);
            if (chk.feasible) {
                hi = mid;
                lpPrefix = move(cand);
            } else {
                lo = mid + 1;
            }
        }
        if (!lpPrefix.empty()) {
            FeasResult chk = checkFeasible(lpPrefix, nullptr, 250);
            if (chk.feasible) {
                reduceZ(lpPrefix, chk, 2);
                consider(chk, lpPrefix);
            }
        }

        if (!hasUserSeed) {
            // Deterministic LP-guided descents.
            if (countActive(positiveY) == 0) {
                descend(allActive, base.z, capKey, 2, "all-cap");
            } else {
                if (!outOfTime(30.0)) descend(positiveY, {}, yKey, 2, "posY-y");
                if (!lpPrefix.empty() && !outOfTime(30.0)) descend(lpPrefix, {}, capKey, 2, "prefix-cap");
            }

            // Polish the incumbent allocation once before the local phase.
            if (!outOfTime(70.0)) {
                FeasResult pf = pdhgSolve(best, 70000, true);
                vector<double> pz;
                if (!pf.z.empty() && tryFlow(best, pf.z, nullptr)) {
                    pz = pf.z;
                } else if (!pf.z.empty()) {
                    FeasResult pc = checkFeasible(best, &pf.z, 180);
                    if (pc.feasible) pz = pc.z;
                }
                if (!pz.empty() && sumZ(pz) < bestZSum - 1e-5) {
                    FeasResult fr;
                    fr.feasible = true;
                    fr.z = pz;
                    reduceZ(best, fr, 2);
                    bestZ = fr.z;
                    bestZSum = sumZ(bestZ);
                    vector<char> pbest = best;
                    descend(pbest, bestZ, scoreKey, 1, "polish-desc");
                }
            }

            // Short randomized descents from the LP support set.
            int restart = 0;
            double randomDeadline = 115.0;
            while (restart < 2 && !outOfTime(45.0) && chrono::duration<double>(chrono::steady_clock::now()-startTime).count() < randomDeadline) {
                ++restart;
                vector<double> key(m.nW);
                uniform_real_distribution<double> unif(0.0, 1.0);
                bool highNoiseCap = (restart % 2 == 1);
                vector<char> seed;
                if (highNoiseCap) {
                    double noise = 0.09 + 0.03 * min(1.0, restart / 7.0);
                    for (int j = 0; j < m.nW; ++j) key[j] = capKey[j] + noise * unif(rng);
                    seed = allActive;
                } else {
                    double noise = 0.04 + 0.08 * min(1.0, restart / 10.0);
                    for (int j = 0; j < m.nW; ++j) key[j] = lpY[j] + noise * unif(rng) + 0.02 * (m.cap[j] / maxCap);
                    seed = positiveY;
                }
                descend(seed, {}, key, 2, "rnd");
            }

        }

        auto adopt = [&](const vector<char>& cand, FeasResult fr) {
            if (!fr.feasible || countActive(cand) >= countActive(best)) return false;
            reduceZ(cand, fr, 2);
            best = cand;
            bestZ = fr.z;
            bestZSum = sumZ(bestZ);
            descend(best, bestZ, scoreKey, 1, "ls-desc");
            return true;
        };

        const double localReserve = 108.0;
        auto localOut = [&]() { return remainingTime() <= localReserve; };

        // Fast max-flow scan: accept capacity/incidence-improving swaps at fixed z.
        auto pumpCapacity = [&]() -> bool {
            if (localOut()) return false;
            vector<int> alist, ilist;
            for (int j = 0; j < m.nW; ++j) {
                if (m.incW[j].empty()) continue;
                if (best[j]) alist.push_back(j); else ilist.push_back(j);
            }
            if (alist.empty() || ilist.empty()) return false;
            double dmin = *min_element(m.demand.begin(), m.demand.end());
            double dmax = *max_element(m.demand.begin(), m.demand.end());
            double dmid = 0.5 * (dmin + dmax);
            vector<char> hasHigh(m.nW, 0), hasLow(m.nW, 0);
            for (int e = 0; e < m.nE; ++e) {
                if (m.demand[m.eu[e]] > dmid) hasHigh[m.ev[e]] = 1;
                else hasLow[m.ev[e]] = 1;
            }
            vector<double> eff = effectiveKey(bestZ);
            vector<double> val(m.nW, 0.0);
            for (int j = 0; j < m.nW; ++j) {
                val[j] = eff[j] + 0.10 * m.cap[j] + ((hasHigh[j] && hasLow[j]) ? 0.025 : 0.0);
            }
            int na = min<int>(alist.size(), 100), nb = min<int>(ilist.size(), 70);
            struct SwapCand { double gain; int a, b; };
            vector<SwapCand> pairs;
            pairs.reserve(na * nb);
            for (int ia = 0; ia < na; ++ia) {
                int a = alist[ia];
                for (int ib = 0; ib < nb; ++ib) {
                    int b = ilist[ib];
                    double gain = val[b] - val[a];
                    if (gain > 2e-4) pairs.push_back({gain, a, b});
                }
            }
            vector<int> alow = alist, ihigh = ilist;
            sort(alow.begin(), alow.end(), [&](int a, int b) { return m.cap[a] < m.cap[b]; });
            sort(ihigh.begin(), ihigh.end(), [&](int a, int b) { return m.cap[a] > m.cap[b]; });
            for (int ia = 0; ia < min<int>(alow.size(), 60); ++ia) {
                for (int ib = 0; ib < min<int>(ihigh.size(), 40); ++ib) {
                    double gain = m.cap[ihigh[ib]] - m.cap[alow[ia]];
                    if (gain > 1e-5) pairs.push_back({gain * 0.25, alow[ia], ihigh[ib]});
                }
            }
            sort(pairs.begin(), pairs.end(), [](const SwapCand& x, const SwapCand& y) { return x.gain > y.gain; });
            int lim = min<int>(pairs.size(), 700);
            bool swapped = false;
            for (int p = 0; p < lim; ++p) {
                if ((p & 31) == 0 && localOut()) return false;
                vector<char> cand = best;
                cand[pairs[p].a] = 0;
                cand[pairs[p].b] = 1;
                if (flowShortfall(cand, bestZ) <= 1e-8) {
                    best = move(cand);
                    swapped = true;
                    break;
                }
            }
            if (!swapped) return false;
            vector<int> actList;
            for (int j = 0; j < m.nW; ++j) if (best[j]) actList.push_back(j);
            sort(actList.begin(), actList.end(), [&](int a, int b) { return val[a] < val[b]; });
            for (int idx = 0; idx < min<int>(actList.size(), 70); ++idx) {
                vector<char> cand = best;
                cand[actList[idx]] = 0;
                if (flowShortfall(cand, bestZ) <= 1e-8) {
                    best = move(cand);
                    bestZSum = sumZ(bestZ);
                    return true;
                }
            }
            return true;
        };

        // Evaluate a batch of fixed-z survivors with the subgradient feasibility check.
        auto evaluateSurvivors = [&](vector<pair<double, vector<char>>>& survivors, int maxTry = 20) -> bool {
            if (survivors.empty()) return false;
            sort(survivors.begin(), survivors.end(), [](const auto& a, const auto& b) {
                return a.first < b.first;
            });
            vector<int> order1(survivors.size()), order2(survivors.size());
            iota(order1.begin(), order1.end(), 0);
            iota(order2.begin(), order2.end(), 0);
            vector<double> adjScore(survivors.size());
            for (int k = 0; k < static_cast<int>(survivors.size()); ++k) {
                double slack = capSum(survivors[k].second) - totalDemand - bestZSum;
                adjScore[k] = survivors[k].first - 1.15 * slack;
            }
            sort(order2.begin(), order2.end(), [&](int a, int b) {
                if (adjScore[a] != adjScore[b]) return adjScore[a] < adjScore[b];
                return survivors[a].first < survivors[b].first;
            });
            vector<char> used(survivors.size(), 0);
            vector<int> tryOrder;
            for (int k = 0; k < static_cast<int>(survivors.size()) && static_cast<int>(tryOrder.size()) < maxTry; ++k) {
                if (!used[order1[k]]) { used[order1[k]] = 1; tryOrder.push_back(order1[k]); }
                if (static_cast<int>(tryOrder.size()) < maxTry && !used[order2[k]]) {
                    used[order2[k]] = 1;
                    tryOrder.push_back(order2[k]);
                }
            }
            for (int idx : tryOrder) {
                if (localOut()) break;
                const vector<char>& cand = survivors[idx].second;
                FeasResult chk = checkFeasible(cand, &bestZ, 120);
                if (chk.feasible) return adopt(cand, move(chk));
            }
            return false;
        };

        auto targetedPairSearch = [&]() -> bool {
            if (localOut()) return false;
            vector<int> activeAll, inactiveAll;
            vector<double> ek = effectiveKey(bestZ);
            for (int j = 0; j < m.nW; ++j) {
                if (m.incW[j].empty()) continue;
                if (best[j]) activeAll.push_back(j); else inactiveAll.push_back(j);
            }
            vector<char> addA(m.nW, 0), addI(m.nW, 0);

            sort(activeAll.begin(), activeAll.end(), [&](int a, int b) {
                if (lpY[a] != lpY[b]) return lpY[a] < lpY[b];
                return ek[a] < ek[b];
            });
            for (int k = 0; k < min<int>(activeAll.size(), 36); ++k) addA[activeAll[k]] = 1;
            sort(activeAll.begin(), activeAll.end(), [&](int a, int b) {
                if (ek[a] != ek[b]) return ek[a] < ek[b];
                return lpY[a] < lpY[b];
            });
            for (int k = 0; k < min<int>(activeAll.size(), 28); ++k) addA[activeAll[k]] = 1;
            sort(activeAll.begin(), activeAll.end(), [&](int a, int b) { return m.cap[a] < m.cap[b]; });
            for (int k = 0; k < min<int>(activeAll.size(), 12); ++k) addA[activeAll[k]] = 1;
            vector<int> coreActive;
            for (int j = 0; j < m.nW; ++j) if (addA[j]) coreActive.push_back(j);
            sort(coreActive.begin(), coreActive.end(), [&](int a, int b) {
                if (lpY[a] != lpY[b]) return lpY[a] < lpY[b];
                return ek[a] < ek[b];
            });
            coreActive.resize(min<int>(coreActive.size(), 52));

            // Inactive replacements: union of LP support, effective capacity, and
            // degree-weighted capacity so high-degree zero-LP workers are included.
            for (int j : inactiveAll) if (lpY[j] > 0.015) addI[j] = 1;
            sort(inactiveAll.begin(), inactiveAll.end(), [&](int a, int b) {
                if (ek[a] != ek[b]) return ek[a] > ek[b];
                return m.cap[a] > m.cap[b];
            });
            for (int k = 0; k < min<int>(inactiveAll.size(), 32); ++k) addI[inactiveAll[k]] = 1;
            sort(inactiveAll.begin(), inactiveAll.end(), [&](int a, int b) {
                double da = static_cast<double>(m.incW[a].size());
                double db = static_cast<double>(m.incW[b].size());
                return m.cap[a] * da / (da + 1.0) > m.cap[b] * db / (db + 1.0);
            });
            for (int k = 0; k < min<int>(inactiveAll.size(), 20); ++k) addI[inactiveAll[k]] = 1;
            sort(inactiveAll.begin(), inactiveAll.end(), [&](int a, int b) { return m.cap[a] > m.cap[b]; });
            for (int k = 0; k < min<int>(inactiveAll.size(), 14); ++k) addI[inactiveAll[k]] = 1;
            vector<int> coreInactive;
            for (int j = 0; j < m.nW; ++j) if (addI[j]) coreInactive.push_back(j);
            sort(coreInactive.begin(), coreInactive.end(), [&](int a, int b) {
                double va = ek[a] + 0.12 * m.cap[a];
                double vb = ek[b] + 0.12 * m.cap[b];
                if (va != vb) return va > vb;
                return lpY[a] > lpY[b];
            });
            coreInactive.resize(min<int>(coreInactive.size(), 22));
            double dmin = *min_element(m.demand.begin(), m.demand.end());
            double dmax = *max_element(m.demand.begin(), m.demand.end());
            double dmid = 0.5 * (dmin + dmax);
            vector<char> hasHigh(m.nW, 0), hasLow(m.nW, 0);
            for (int e = 0; e < m.nE; ++e) {
                if (m.demand[m.eu[e]] > dmid) hasHigh[m.ev[e]] = 1;
                else hasLow[m.ev[e]] = 1;
            }
            if (coreActive.size() < 2 || coreInactive.empty()) return false;
            struct CandRec { double sf; int a1, a2, b; };
            int totalEvals = 0;
            auto targetT0 = chrono::steady_clock::now();
            for (int b : coreInactive) {
                if (localOut()) break;
                if (chrono::duration<double>(chrono::steady_clock::now() - targetT0).count() > 52.0) break;
                bool bH = hasHigh[b] != 0, bL = hasLow[b] != 0;
                vector<int> compat;
                for (int a : activeAll) {
                    if ((hasHigh[a] != 0) != bH || (hasLow[a] != 0) != bL) continue;
                    compat.push_back(a);
                }
                vector<char> addP(m.nW, 0);
                sort(compat.begin(), compat.end(), [&](int a, int c) {
                    if (lpY[a] != lpY[c]) return lpY[a] < lpY[c];
                    return ek[a] < ek[c];
                });
                for (int k = 0; k < min<int>(compat.size(), 34); ++k) addP[compat[k]] = 1;
                sort(compat.begin(), compat.end(), [&](int a, int c) {
                    if (ek[a] != ek[c]) return ek[a] < ek[c];
                    return m.cap[a] < m.cap[c];
                });
                for (int k = 0; k < min<int>(compat.size(), 24); ++k) addP[compat[k]] = 1;
                sort(compat.begin(), compat.end(), [&](int a, int c) { return m.cap[a] < m.cap[c]; });
                for (int k = 0; k < min<int>(compat.size(), 12); ++k) addP[compat[k]] = 1;
                vector<int> pool;
                for (int a : activeAll) if (addP[a]) pool.push_back(a);
                sort(pool.begin(), pool.end(), [&](int a, int c) {
                    if (lpY[a] != lpY[c]) return lpY[a] < lpY[c];
                    return ek[a] < ek[c];
                });
                pool.resize(min<int>(pool.size(), 52));
                vector<CandRec> recs;
                recs.reserve(pool.size() * pool.size() / 2);
                for (int i1 = 0; i1 < static_cast<int>(pool.size()); ++i1) {
                    int a1 = pool[i1];
                    for (int i2 = i1 + 1; i2 < static_cast<int>(pool.size()); ++i2) {
                        int a2 = pool[i2];
                        double newCap = capSum(best) - m.cap[a1] - m.cap[a2] + m.cap[b];
                        if (newCap < totalDemand + max(0.0, bestZSum - 0.85)) continue;
                        ++totalEvals;
                        vector<char> cand = best;
                        cand[a1] = 0; cand[a2] = 0; cand[b] = 1;
                        double sf = flowShortfall(cand, bestZ);
                        if (sf <= 1e-8) {
                            FeasResult fr;
                            fr.feasible = true;
                            fr.z = bestZ;
                            if (tryFlow(cand, bestZ, &fr.allocation) && adopt(cand, move(fr))) {
                                return true;
                            }
                        } else {
                            recs.push_back({sf, a1, a2, b});
                        }
                    }
                }
                if (recs.empty()) continue;
                sort(recs.begin(), recs.end(), [&](const CandRec& x, const CandRec& y) { return x.sf < y.sf; });
                vector<int> chosen;
                int nTopSf = min<int>(recs.size(), 82);
                for (int k = 0; k < nTopSf; ++k) chosen.push_back(k);
                // Also prioritize candidates with good capacity slack for a low shortfall.
                vector<int> adjOrder(recs.size());
                iota(adjOrder.begin(), adjOrder.end(), 0);
                vector<double> adj(recs.size());
                for (int k = 0; k < static_cast<int>(recs.size()); ++k) {
                    double slack = capSum(best) - m.cap[recs[k].a1] - m.cap[recs[k].a2]
                                   + m.cap[b] - totalDemand - bestZSum;
                    adj[k] = recs[k].sf - 1.1 * slack;
                }
                sort(adjOrder.begin(), adjOrder.end(), [&](int x, int y) { return adj[x] < adj[y]; });
                for (int k = 0; k < min<int>(recs.size(), 18); ++k) chosen.push_back(adjOrder[k]);
                sort(chosen.begin(), chosen.end());
                chosen.erase(unique(chosen.begin(), chosen.end()), chosen.end());
                for (int idx : chosen) {
                    if (localOut()) break;
                    const auto& rec = recs[idx];
                    vector<char> cand = best;
                    cand[rec.a1] = 0; cand[rec.a2] = 0; cand[rec.b] = 1;
                    FeasResult chk = checkFeasible(cand, &bestZ, 30);
                    if (!chk.feasible && chk.bestViolation > -0.08) {
                        chk = checkFeasible(cand, &chk.z, 150);
                    }
                    if (chk.feasible && adopt(cand, move(chk))) {
                        return true;
                    }
                }
            }
            return false;
        };
        int lsIter = 0;
        int lastTargetCount = -1;

        auto generalPairSearch = [&](int mode) -> bool {
            if (localOut()) return false;
            vector<int> al, il;
            for (int j = 0; j < m.nW; ++j) {
                if (m.incW[j].empty()) continue;
                if (best[j]) al.push_back(j); else il.push_back(j);
            }
            if (al.size() < 2 || il.empty()) return false;
            vector<double> ek = effectiveKey(bestZ);
            int modeIdx = mode % 6;
            double dmin = *min_element(m.demand.begin(), m.demand.end());
            double dmax = *max_element(m.demand.begin(), m.demand.end());
            double dmid = 0.5 * (dmin + dmax);
            vector<char> gHigh(m.nW, 0), gLow(m.nW, 0);
            for (int e = 0; e < m.nE; ++e) {
                if (m.demand[m.eu[e]] > dmid) gHigh[m.ev[e]] = 1;
                else gLow[m.ev[e]] = 1;
            }
            auto keyval = [&](int j) {
                double deg = static_cast<double>(m.incW[j].size());
                if (modeIdx == 0) return scoreKey[j];
                if (modeIdx == 1) return m.cap[j] + 1e-6 * ek[j];
                if (modeIdx == 2) return ek[j] + 0.05 * m.cap[j];
                if (modeIdx == 3) return lpY[j] + 0.20 * (m.cap[j] / maxCap);
                if (modeIdx == 4) return m.cap[j] * deg / (deg + 1.0);
                return ek[j] + 0.10 * m.cap[j] * deg / (deg + 1.0);
            };
            sort(al.begin(), al.end(), [&](int a, int b) { return keyval(a) < keyval(b); });
            sort(il.begin(), il.end(), [&](int a, int b) { return keyval(a) > keyval(b); });
            if (modeIdx == 3 || modeIdx == 5) {
                int cutA = min<int>(al.size(), 80);
                int cutI = min<int>(il.size(), 60);
                shuffle(al.begin(), al.begin() + cutA, rng);
                shuffle(il.begin(), il.begin() + cutI, rng);
            }
            int na = min<int>(al.size(), 48);
            int nb = min<int>(il.size(), 42);
            int rotA = (lsIter * 11 + modeIdx * 7) % max(1, na - 2);
            int rotB = (lsIter * 17 + modeIdx * 5) % max(1, nb);
            vector<int> ar, br;
            ar.reserve(na); br.reserve(nb);
            for (int k = 0; k < na; ++k) ar.push_back(al[(k + rotA) % na]);
            for (int k = 0; k < nb; ++k) br.push_back(il[(k + rotB) % nb]);
            vector<pair<double, vector<char>>> survivors;
            int evals = 0;
            bool gotImprovement = false;
            auto evalPair = [&](int a1, int a2, int b) -> bool {
                if ((evals & 63) == 0 && localOut()) return false;
                if (evals >= 3200) return false;
                if (modeIdx < 3) {
                    if ((gHigh[a1] != gHigh[b]) || (gLow[a1] != gLow[b])) return true;
                    if ((gHigh[a2] != gHigh[b]) || (gLow[a2] != gLow[b])) return true;
                }
                double newCap = capSum(best) - m.cap[a1] - m.cap[a2] + m.cap[b];
                if (newCap < totalDemand + max(0.0, bestZSum - 0.85)) return true;
                ++evals;
                vector<char> cand = best;
                cand[a1] = 0; cand[a2] = 0; cand[b] = 1;
                double sf = flowShortfall(cand, bestZ);
                if (sf <= 1e-8) {
                    FeasResult fr;
                    fr.feasible = true;
                    fr.z = bestZ;
                    if (tryFlow(cand, bestZ, &fr.allocation) && adopt(cand, move(fr))) {
                        gotImprovement = true;
                        return false;
                    }
                } else if (sf < 0.60 && survivors.size() < 140) {
                    survivors.push_back({sf, move(cand)});
                }
                return true;
            };
            bool keep = true;
            if ((modeIdx % 2) == 0) {
                for (int ib = 0; ib < nb && keep && !localOut(); ++ib) {
                    int b = br[ib];
                    for (int i1 = 0; i1 < na && keep; ++i1) {
                        int a1 = ar[i1];
                        for (int i2 = i1 + 1; i2 < na; ++i2) {
                            if (!evalPair(a1, ar[i2], b)) { keep = false; break; }
                        }
                    }
                }
            } else {
                for (int i1 = 0; i1 < na && keep && !localOut(); ++i1) {
                    int a1 = ar[i1];
                    for (int i2 = i1 + 1; i2 < na && keep; ++i2) {
                        int a2 = ar[i2];
                        for (int ib = 0; ib < nb; ++ib) {
                            if (!evalPair(a1, a2, br[ib])) { keep = false; break; }
                        }
                    }
                }
            }
            if (gotImprovement) return true;
            if (!survivors.empty() && !localOut()) return evaluateSurvivors(survivors);
            return false;
        };

        // Search directly for a one-smaller set through 2-for-1 and 3-for-2 moves.
        while (!localOut()) {
            if (lastTargetCount != countActive(best)) {
                lastTargetCount = countActive(best);
                if (targetedPairSearch()) {
                    lastTargetCount = -1;
                    continue;
                }
            }
            ++lsIter;
            if ((lsIter % 2) == 1 && generalPairSearch((lsIter / 2) % 6)) {
                lastTargetCount = -1;
                continue;
            }
            if (pumpCapacity()) {
                continue;
            }
            vector<int> activeList, inactiveList;
            for (int j = 0; j < m.nW; ++j) {
                if (m.incW[j].empty()) continue;
                if (best[j]) activeList.push_back(j); else inactiveList.push_back(j);
            }
            sort(activeList.begin(), activeList.end(), [&](int a, int b) {
                return scoreKey[a] < scoreKey[b];
            });
            sort(inactiveList.begin(), inactiveList.end(), [&](int a, int b) {
                return scoreKey[a] > scoreKey[b];
            });
            if (activeList.size() < 3 || inactiveList.empty()) break;

            double currentSlack = capSum(best) - totalDemand - bestZSum;
            vector<pair<double, vector<char>>> survivors;
            uniform_real_distribution<double> unif(0.0, 1.0);

            // Phase 1: random 2-for-1 candidates around the best set, fast at fixed z.
            int evalCount = 0;
            int batch = (lsIter % 3 == 0) ? 1800 : 900;
            for (int t = 0; t < batch && !localOut(); ++t) {
                int mrem = 2 + (lsIter % 3 == 0 ? 0 : (t % 3));
                int madd = mrem - 1;
                int alim = min<int>(activeList.size(), 60 + 20 * mrem);
                int ilim = min<int>(inactiveList.size(), 35 + 12 * madd);
                vector<int> rem, add;
                auto sampleLow = [&](int lim) {
                    int k = static_cast<int>(pow(unif(rng), 2.0) * lim);
                    return min(k, lim - 1);
                };
                auto sampleHigh = [&](int lim) {
                    int k = static_cast<int>(pow(unif(rng), 2.2) * lim);
                    return min(k, lim - 1);
                };
                for (int r = 0; r < mrem; ++r) rem.push_back(activeList[sampleLow(alim)]);
                for (int a = 0; a < madd; ++a) add.push_back(inactiveList[sampleHigh(ilim)]);
                double newCap = capSum(best);
                for (int x : rem) newCap -= m.cap[x];
                for (int x : add) newCap += m.cap[x];
                if (newCap < totalDemand + max(0.0, bestZSum - 0.8)) continue;
                vector<char> cand = best;
                bool valid = true;
                for (int x : rem) {
                    if (!cand[x]) { valid = false; break; }
                    cand[x] = 0;
                }
                for (int x : add) {
                    if (cand[x]) { valid = false; break; }
                    cand[x] = 1;
                }
                if (!valid) continue;
                if (countActive(cand) >= countActive(best)) continue;
                ++evalCount;
                double sf = flowShortfall(cand, bestZ);
                if (sf <= 1e-8) {
                    FeasResult fr;
                    fr.feasible = true;
                    fr.z = bestZ;
                    if (tryFlow(cand, bestZ, &fr.allocation)) {
                        if (adopt(cand, move(fr))) {
                            break;
                        }
                    }
                } else if (sf < 0.60 && survivors.size() < 100) {
                    survivors.push_back({sf, move(cand)});
                }
            }
            if (countActive(best) < countActive(allActive) && survivors.empty() && evalCount == 0) break;
            if (!localOut() && countActive(best) != 0) {
                bool improved = evaluateSurvivors(survivors);
                if (improved) {
                    continue;
                }
            }

            // Phase 2: occasional fixed-size swap + removal probe when capacity is tight.
            if ((lsIter % 4) == 0 && currentSlack < 4.0) {
                vector<int> alow = activeList;
                vector<int> ihigh = inactiveList;
                bool found = false;
                for (int ia = 0; ia < min<int>(alow.size(), 35) && !found; ++ia) {
                    for (int ib = 0; ib < min<int>(ihigh.size(), 35); ++ib) {
                        if (m.cap[ihigh[ib]] <= m.cap[alow[ia]] + 0.02) continue;
                        vector<char> swapped = best;
                        swapped[alow[ia]] = 0;
                        swapped[ihigh[ib]] = 1;
                        if (flowShortfall(swapped, bestZ) <= 1e-8) {
                            // Test every cheap removal from this improved-capacity set.
                            vector<int> as2;
                            for (int j = 0; j < m.nW; ++j) if (swapped[j]) as2.push_back(j);
                            sort(as2.begin(), as2.end(), [&](int a, int b) { return m.cap[a] < m.cap[b]; });
                            for (int k = 0; k < min<int>(as2.size(), 60); ++k) {
                                vector<char> cand = swapped;
                                cand[as2[k]] = 0;
                                if (flowShortfall(cand, bestZ) <= 1e-8) {
                                    FeasResult fr;
                                    fr.feasible = true;
                                    fr.z = bestZ;
                                    if (tryFlow(cand, bestZ, &fr.allocation)) {
                                        if (adopt(cand, move(fr))) found = true;
                                    }
                                    break;
                                }
                            }
                        }
                    }
                }
                (void)found;
            }
        }

        // Supplemental beam search over the LP fractional region.
        if (rootRelaxState.valid && remainingTime() > 16.0) {
            int bc = countActive(best);
            if (beamRefine(rootRelax, rootRelaxState, best, bestZ, bc)) {
                bestZSum = sumZ(bestZ);
            }
        }

        // Final feasible allocation, preferring the optimized low-z vector.
        FeasResult finalRes;
        finalRes.feasible = true;
        finalRes.z = bestZ;
        vector<double> finalAlloc;
        if (!tryFlow(best, bestZ, &finalAlloc)) {
            FeasResult chk = minZRepair(best, 1800);
            if (!chk.feasible) chk = checkFeasible(best, &bestZ, 900);
            if (!chk.feasible) chk = checkFeasible(best, nullptr, 2000);
            if (!chk.feasible) {
                FeasResult pchk = pdhgSolve(best, 120000, true);
                if (pchk.feasible) chk = move(pchk);
            }
            if (!chk.feasible) {
                best = allActive;
                chk = base;
            }
            finalRes = move(chk);
        } else {
            finalRes.allocation = move(finalAlloc);
        }

        unordered_map<int, double> values;
        for (int j = 0; j < m.nW; ++j) {
            if (best[j] && m.workerYVar[j] >= 0) values[m.workerYVar[j]] = 1.0;
        }
        for (int e = 0; e < m.nE; ++e) {
            if (best[m.ev[e]]) {
                double r = (static_cast<int>(finalRes.allocation.size()) > e ? finalRes.allocation[e] : 0.0);
                if (r > 1e-12 && m.edgeRVar[e] >= 0) {
                    r = min(r, min(m.u[e], m.demand[m.eu[e]]));
                    values[m.edgeRVar[e]] = r;
                }
            }
        }
        atomicWrite(string(argv[2]), values);
    }

private:
    void parseMPS(const string& path) {
        ifstream in(path);
        if (!in) throw runtime_error("cannot open " + path);

        enum Section { NONE, ROWS, COLUMNS, RHS, RANGES, BOUNDS, ENDATA } sec = NONE;
        vector<string> rowNames;
        vector<char> rowTypes;
        unordered_map<string, int> rowMap;
        vector<string> varNames;
        unordered_map<string, int> varMap;
        vector<char> isInt;
        vector<double> lb, ub;
        vector<double> rhs;
        vector<double> objCoeff;
        vector<char> rhsSet;
        struct RawEntry { int var; int row; double val; };
        vector<RawEntry> entries;

        string line;
        bool integerMode = false;
        while (getline(in, line)) {
            size_t first = line.find_first_not_of(" \t\r\n");
            if (first == string::npos) continue;
            if (line[first] == '*') continue;
            string trimmed = line.substr(first);
            istringstream iss(trimmed);
            vector<string> tok;
            string t;
            while (iss >> t) tok.push_back(t);
            if (tok.empty()) continue;

            if (tok.size() == 1) {
                const string& kw = tok[0];
                if (kw == "ROWS") { sec = ROWS; continue; }
                if (kw == "COLUMNS") { sec = COLUMNS; continue; }
                if (kw == "RHS") { sec = RHS; continue; }
                if (kw == "RANGES") { sec = RANGES; continue; }
                if (kw == "BOUNDS") { sec = BOUNDS; continue; }
                if (kw == "ENDATA") { sec = ENDATA; break; }
                if (kw == "OBJSENSE" || kw == "OBJNAME") { continue; }
            }
            if (sec == NONE) continue;
            if (sec == ROWS) {
                if (tok.size() < 2) continue;
                int id = static_cast<int>(rowNames.size());
                rowNames.push_back(tok[1]);
                rowTypes.push_back(tok[0][0]);
                rowMap[tok[1]] = id;
                rhs.push_back(0.0);
                rhsSet.push_back(0);
                continue;
            }
            if (sec == COLUMNS) {
                if (tok.size() >= 3 && tok[1] == "'MARKER'") {
                    if (tok[2].find("INTORG") != string::npos) integerMode = true;
                    if (tok[2].find("INTEND") != string::npos) integerMode = false;
                    continue;
                }
                const string& vn = tok[0];
                int v = -1;
                auto itv = varMap.find(vn);
                if (itv == varMap.end()) {
                    v = static_cast<int>(varNames.size());
                    varMap[vn] = v;
                    varNames.push_back(vn);
                    isInt.push_back(integerMode ? 1 : 0);
                    lb.push_back(0.0);
                    ub.push_back(numeric_limits<double>::infinity());
                    objCoeff.push_back(0.0);
                } else {
                    v = itv->second;
                }
                for (size_t k = 1; k + 1 < tok.size(); k += 2) {
                    auto itr = rowMap.find(tok[k]);
                    if (itr == rowMap.end()) throw runtime_error("unknown row in COLUMNS: " + tok[k]);
                    double val = stod(tok[k + 1]);
                    entries.push_back({v, itr->second, val});
                }
                continue;
            }
            if (sec == RHS) {
                for (size_t k = 1; k + 1 < tok.size(); k += 2) {
                    auto itr = rowMap.find(tok[k]);
                    if (itr == rowMap.end()) continue;
                    rhs[itr->second] = stod(tok[k + 1]);
                    rhsSet[itr->second] = 1;
                }
                continue;
            }
            if (sec == RANGES) continue;
            if (sec == BOUNDS) {
                if (tok.size() < 3) continue;
                auto itv = varMap.find(tok[2]);
                if (itv == varMap.end()) continue;
                int v = itv->second;
                const string& bt = tok[0];
                double val = (tok.size() >= 4 ? stod(tok[3]) : 0.0);
                if (bt == "LO") lb[v] = val;
                else if (bt == "UP") ub[v] = val;
                else if (bt == "FX") { lb[v] = ub[v] = val; }
                else if (bt == "FR") { lb[v] = -numeric_limits<double>::infinity(); ub[v] = numeric_limits<double>::infinity(); }
                else if (bt == "MI") lb[v] = -numeric_limits<double>::infinity();
                else if (bt == "PL") ub[v] = numeric_limits<double>::infinity();
                else if (bt == "BV") { lb[v] = 0.0; ub[v] = 1.0; isInt[v] = 1; }
                else if (bt == "LI") { lb[v] = val; isInt[v] = 1; }
                else if (bt == "UI") { ub[v] = val; isInt[v] = 1; }
                continue;
            }
        }

        int objRow = -1;
        for (int r = 0; r < static_cast<int>(rowNames.size()); ++r) {
            if (rowTypes[r] == 'N') { objRow = r; break; }
        }
        if (objRow < 0) throw runtime_error("no objective row");
        for (const auto& e : entries) {
            if (e.row == objRow) objCoeff[e.var] = e.val;
        }

        unordered_map<long long, int> workloadIdMap;
        vector<long long> workloadIds;
        for (int r = 0; r < static_cast<int>(rowNames.size()); ++r) {
            long long a = -1, b = -1;
            if (parseWorkloadFailureRow(rowNames[r], a, b)) {
                if (!workloadIdMap.count(a)) {
                    int id = static_cast<int>(workloadIds.size());
                    workloadIdMap[a] = id;
                    workloadIds.push_back(a);
                }
            }
        }
        sort(workloadIds.begin(), workloadIds.end());
        workloadIdMap.clear();
        for (int i = 0; i < static_cast<int>(workloadIds.size()); ++i) workloadIdMap[workloadIds[i]] = i;
        m.nI = static_cast<int>(workloadIds.size());

        vector<long long> workerIds;
        for (int v = 0; v < static_cast<int>(varNames.size()); ++v) {
            long long a;
            if (parseWorkerName(varNames[v], a)) workerIds.push_back(a);
        }
        sort(workerIds.begin(), workerIds.end());
        workerIds.erase(unique(workerIds.begin(), workerIds.end()), workerIds.end());
        unordered_map<long long, int> workerIdMap;
        for (int j = 0; j < static_cast<int>(workerIds.size()); ++j) workerIdMap[workerIds[j]] = j;
        m.nW = static_cast<int>(workerIds.size());
        m.cap.assign(m.nW, 0.0);
        m.cost.assign(m.nW, 0.0);
        m.workerYVar.assign(m.nW, -1);

        vector<double> demandVals(m.nI, numeric_limits<double>::quiet_NaN());
        vector<vector<pair<long long, double>>> failureRows(m.nI);

        for (int r = 0; r < static_cast<int>(rowNames.size()); ++r) {
            const string& rn = rowNames[r];
            long long a = -1, b = -1;
            bool hasB = false;
            if (parseWorkloadFailureRow(rn, a, b)) {
                int i = workloadIdMap[a];
                double d = rhs[r];
                if (isnan(demandVals[i])) demandVals[i] = d;
                else demandVals[i] = min(demandVals[i], d);
                failureRows[i].push_back({b, d});
            }
            if (parseTwoIds(rn, "worker_capacity_ct_", a, b, hasB) && !hasB) {
                auto it = workerIdMap.find(a);
                if (it != workerIdMap.end()) {
                    m.cap[it->second] = rhs[r];
                }
            }
        }
        m.demand = move(demandVals);
        for (int v = 0; v < static_cast<int>(varNames.size()); ++v) {
            long long wid;
            if (parseWorkerName(varNames[v], wid)) {
                auto it = workerIdMap.find(wid);
                if (it != workerIdMap.end()) {
                    m.workerYVar[it->second] = v;
                    m.cost[it->second] = objCoeff[v];
                }
            }
        }

        struct RowActivity { vector<pair<int, double>> terms; };
        vector<RowActivity> rowActs(rowNames.size());
        for (const auto& e : entries) rowActs[e.row].terms.push_back({e.var, e.val});

        unordered_map<long long, double> linkCoeff;
        for (int r = 0; r < static_cast<int>(rowNames.size()); ++r) {
            long long a = -1, b = -1;
            bool hasB = false;
            if (parseTwoIds(rowNames[r], "worker_used_ct_", a, b, hasB) && hasB) {
                double coeff = 0.0;
                for (auto [v, c] : rowActs[r].terms) {
                    long long wid;
                    if (parseWorkerName(varNames[v], wid)) coeff = c;
                }
                long long key = (a << 32) ^ (b & 0xffffffffLL);
                linkCoeff[key] = coeff;
            }
        }

        for (int v = 0; v < static_cast<int>(varNames.size()); ++v) {
            long long wi = -1, wj = -1;
            bool hasB = false;
            if (!parseTwoIds(varNames[v], "reserved_capacity_", wi, wj, hasB) || !hasB) continue;
            auto iti = workloadIdMap.find(wi);
            auto itj = workerIdMap.find(wj);
            if (iti == workloadIdMap.end() || itj == workerIdMap.end()) continue;
            if (!(ub[v] > 1e-12)) continue;
            long long key = (wi << 32) ^ (wj & 0xffffffffLL);
            double lc = m.demand[iti->second];
            auto itl = linkCoeff.find(key);
            if (itl != linkCoeff.end()) lc = itl->second;
            double ue = min(ub[v], lc);
            if (ue <= 1e-12) continue;
            m.eu.push_back(iti->second);
            m.ev.push_back(itj->second);
            m.u.push_back(ue);
            m.edgeRVar.push_back(v);
        }
        m.nE = static_cast<int>(m.eu.size());
        m.incI.assign(m.nI, {});
        m.incW.assign(m.nW, {});
        for (int e = 0; e < m.nE; ++e) {
            m.incI[m.eu[e]].push_back(e);
            m.incW[m.ev[e]].push_back(e);
        }
        workerToWorkloads.assign(m.nW, {});
        for (int e = 0; e < m.nE; ++e) workerToWorkloads[m.ev[e]].push_back(m.eu[e]);

        m.varNames = move(varNames);
    }

    void atomicWrite(const string& outputPath, const unordered_map<int, double>& values) const {
        filesystem::path outp(outputPath);
        filesystem::path dir = outp.has_parent_path() ? outp.parent_path() : filesystem::path(".");
        string tmp = (dir / (outp.filename().string() + ".tmp." + to_string(getpid()))).string();
        ofstream out(tmp, ios::binary | ios::trunc);
        if (!out) throw runtime_error("cannot open temporary output");
        out << '{';
        bool first = true;
        vector<pair<string, double>> items;
        items.reserve(values.size());
        for (const auto& kv : values) items.push_back({m.varNames[kv.first], kv.second});
        sort(items.begin(), items.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        out << setprecision(12);
        for (const auto& [name, val] : items) {
            if (!first) out << ',';
            first = false;
            out << '"';
            for (char ch : name) {
                if (ch == '"' || ch == '\\') out << '\\';
                out << ch;
            }
            out << "\":" << val;
        }
        out << "}\n";
        out.flush();
        out.close();
        error_code ec;
        filesystem::rename(tmp, outp, ec);
        if (ec) {
            filesystem::remove(outp, ec);
            ec.clear();
            filesystem::rename(tmp, outp, ec);
            if (ec) throw runtime_error("cannot atomically replace output: " + ec.message());
        }
    }
};

int main(int argc, char** argv) {
    try {
        Solver solver;
        solver.solve(argc, argv);
        return 0;
    } catch (const exception& ex) {
        cerr << "error: " << ex.what() << "\n";
        return 1;
    }
}
