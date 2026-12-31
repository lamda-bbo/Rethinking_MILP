#pragma once

#include "fluid.hpp"
#include "optimizer.hpp"

#include <cstdint>

struct SubPt {
    double c[3];
    uint64_t mask;
};

struct KDNode {
    int left = -1, right = -1;
    int begin = 0, end = 0;
    int axis = 0;
    double split = 0.0;
    double lo[3], hi[3];
};

struct KDTree3 {
    vector<SubPt>& p;
    vector<KDNode> nodes;
    int leafSize;

    explicit KDTree3(vector<SubPt>& pts, int leaf = 48)
        : p(pts), leafSize(leaf) {
        nodes.reserve(2 * pts.size() / leafSize + 16);
        build(0, (int)p.size(), 0);
    }

    int build(int l, int r, int depth) {
        int id = (int)nodes.size();
        nodes.emplace_back();
        KDNode nd;
        nd.begin = l; nd.end = r;
        if (r - l <= leafSize) {
            for (int c = 0; c < 3; ++c) { nd.lo[c] = INF; nd.hi[c] = -INF; }
            for (int i = l; i < r; ++i) {
                for (int c = 0; c < 3; ++c) {
                    double v = p[i].c[c];
                    if (v < nd.lo[c]) nd.lo[c] = v;
                    if (v > nd.hi[c]) nd.hi[c] = v;
                }
            }
            nodes[id] = nd;
            return id;
        }
        int axis = depth % 3;
        int mid = (l + r) / 2;
        std::nth_element(p.begin() + l, p.begin() + mid, p.begin() + r,
            [axis](const SubPt& a, const SubPt& b) { return a.c[axis] < b.c[axis]; });
        nd.axis = axis;
        nd.split = p[mid].c[axis];
        int lc = build(l, mid, depth + 1);
        int rc = build(mid, r, depth + 1);
        nd.left = lc; nd.right = rc;
        for (int c = 0; c < 3; ++c) {
            nd.lo[c] = std::min(nodes[lc].lo[c], nodes[rc].lo[c]);
            nd.hi[c] = std::max(nodes[lc].hi[c], nodes[rc].hi[c]);
        }
        nodes[id] = nd;
        return id;
    }

    inline double boxDist(const KDNode& nd, const double t[3], const double w[3]) const {
        double d = 0.0;
        for (int c = 0; c < 3; ++c) {
            double x = 0.0;
            if (t[c] < nd.lo[c]) x = nd.lo[c] - t[c];
            else if (t[c] > nd.hi[c]) x = t[c] - nd.hi[c];
            d += w[c] * x * x;
        }
        return d;
    }

    void queryRec(int id, const double t[3], const double w[3],
                  double& best, uint64_t& bestMask) const {
        const KDNode& nd = nodes[id];
        if (boxDist(nd, t, w) >= best) return;
        if (nd.left < 0) {
            for (int i = nd.begin; i < nd.end; ++i) {
                double dx = t[0] - p[i].c[0];
                double dy = t[1] - p[i].c[1];
                double dz = t[2] - p[i].c[2];
                double d = w[0] * dx * dx + w[1] * dy * dy + w[2] * dz * dz;
                if (d < best) { best = d; bestMask = p[i].mask; }
            }
            return;
        }
        double diff = t[nd.axis] - nd.split;
        int nearChild = diff < 0 ? nd.left : nd.right;
        int farChild = diff < 0 ? nd.right : nd.left;
        queryRec(nearChild, t, w, best, bestMask);
        if (w[nd.axis] * diff * diff < best) queryRec(farChild, t, w, best, bestMask);
    }

    void query(const double t[3], const double w[3],
               double& best, uint64_t& bestMask) const {
        queryRec(0, t, w, best, bestMask);
    }
};

struct PartitionResult {
    vector<int> x;
    double maxDev = INF;
    double actual = INF;
    int passes = 0;
};

struct PartitionOptimizer {
    const Instance& I;
    const StructuredInfo& S;
    Optimizer& opt;
    int R, B, k, nEmpty;
    std::mt19937_64 rng;

    PartitionOptimizer(const Instance& inst, const StructuredInfo& info,
                       Optimizer& optimizer, uint64_t seed)
        : I(inst), S(info), opt(optimizer), rng(seed) {
        R = I.nRes; B = I.nBins; k = S.k; nEmpty = S.nEmpty;
    }

    vector<int> initialSolution(const FluidRecord& rec, int mode) {
        vector<int> x(I.nItems, 0);
        for (int j = 0; j < k; ++j) x[S.large[j]] = j;
        vector<double> Y(R, 0.0);
        vector<int> remaining;
        remaining.reserve(S.small.size());
        for (int si = 0; si < (int)S.small.size(); ++si) {
            int a = rec.assign[si];
            if (a > 0) {
                x[S.small[si]] = a - 1;
                for (int r = 0; r < R; ++r) Y[r] += I.dWeight[I.idx3(S.small[si], 0, r)];
            } else {
                remaining.push_back(S.small[si]);
            }
        }
        std::array<double, MAX_RES> q{};
        for (int r = 0; r < R; ++r) q[r] = (S.sumSmall[r] - Y[r]) / (double)nEmpty;

        if (mode == 0) {
            std::shuffle(remaining.begin(), remaining.end(), rng);
        } else if (mode == 1) {
            std::sort(remaining.begin(), remaining.end(), [&](int a, int b) {
                double sa = 0.0, sb = 0.0;
                for (int r = 0; r < R; ++r) {
                    sa += I.dWeight[I.idx3(a, 0, r)];
                    sb += I.dWeight[I.idx3(b, 0, r)];
                }
                return sa > sb;
            });
        } else {
            std::shuffle(remaining.begin(), remaining.end(), rng);
        }

        vector<double> L(B * R, 0.0);
        std::uniform_real_distribution<double> noiseU(0.0, 1.0);
        for (int i : remaining) {
            double bestScore = INF;
            int bestBin = k;
            for (int b = k; b < B; ++b) {
                double delta = 0.0;
                for (int r = 0; r < R; ++r) {
                    int key = b * R + r;
                    double old = L[key] - q[r];
                    double nw = old + I.dWeight[I.idx3(i, b, r)];
                    delta += nw * nw - old * old;
                }
                if (mode == 2) {
                    delta += 1e-5 * noiseU(rng);
                }
                if (delta < bestScore) { bestScore = delta; bestBin = b; }
            }
            x[i] = bestBin;
            for (int r = 0; r < R; ++r) L[bestBin * R + r] += I.dWeight[I.idx3(i, bestBin, r)];
        }
        return x;
    }

    bool improvePair(vector<int>& x, int a, int b,
                     const std::array<double, MAX_RES>& commonTarget,
                     std::chrono::steady_clock::time_point deadline,
                     int sampleDen = 1,
                     const double* metricWeights = nullptr,
                     Optimizer* actualCheck = nullptr) {
        vector<int> items;
        items.reserve(I.nItems);
        for (int i = 0; i < I.nItems; ++i) {
            if (x[i] == a || x[i] == b) items.push_back(i);
        }
        int n = (int)items.size();
        if (n <= 1) return false;
        if (std::chrono::steady_clock::now() >= deadline) return false;

        std::array<double, MAX_RES> lockedA{}, lockedB{};
        if (n > 42) {
            std::shuffle(items.begin(), items.end(), rng);
            int lockedCount = n - 40;
            for (int z = 0; z < lockedCount; ++z) {
                int ii = items[z];
                if (x[ii] == a) {
                    for (int r = 0; r < R; ++r) lockedA[r] += I.dWeight[I.idx3(ii, 0, r)];
                } else {
                    for (int r = 0; r < R; ++r) lockedB[r] += I.dWeight[I.idx3(ii, 0, r)];
                }
            }
            items.erase(items.begin(), items.begin() + lockedCount);
            n = (int)items.size();
        }

        (void)commonTarget;
        double tar[3] = {0.0, 0.0, 0.0};
        for (int i : items) {
            for (int r = 0; r < R; ++r) tar[r] += 0.5 * I.dWeight[I.idx3(i, 0, r)];
        }
        for (int r = 0; r < R; ++r) tar[r] += 0.5 * (lockedB[r] - lockedA[r]);
        double wmetric[3] = {1.0, 1.0, 1.0};
        if (metricWeights) {
            for (int r = 0; r < R; ++r) wmetric[r] = std::max(0.0, metricWeights[r]);
        }

        int k1 = n / 2;
        int k2 = n - k1;
        size_t n1 = (size_t)1 << k1;
        size_t n2 = (size_t)1 << k2;
        vector<SubPt> A(n1), C(n2);
        A[0] = SubPt{{0.0, 0.0, 0.0}, 0};
        for (int z = 0; z < k1; ++z) {
            size_t sz = (size_t)1 << z;
            int ii = items[z];
            for (size_t j = 0; j < sz; ++j) {
                A[sz + j] = A[j];
                for (int r = 0; r < R; ++r) A[sz + j].c[r] += I.dWeight[I.idx3(ii, 0, r)];
                A[sz + j].mask = A[j].mask | ((uint64_t)1 << z);
            }
        }
        C[0] = SubPt{{0.0, 0.0, 0.0}, 0};
        for (int z = 0; z < k2; ++z) {
            size_t sz = (size_t)1 << z;
            int ii = items[k1 + z];
            for (size_t j = 0; j < sz; ++j) {
                C[sz + j] = C[j];
                for (int r = 0; r < R; ++r) C[sz + j].c[r] += I.dWeight[I.idx3(ii, 0, r)];
                C[sz + j].mask = C[j].mask | ((uint64_t)1 << (k1 + z));
            }
            if ((z & 1) == 1 && std::chrono::steady_clock::now() >= deadline) return false;
        }

        uint64_t currentMask = 0;
        for (int z = 0; z < n; ++z) if (x[items[z]] == a) currentMask |= ((uint64_t)1 << z);
        double best = INF;
        {
            double sc[3] = {0.0, 0.0, 0.0};
            for (int z = 0; z < n; ++z) {
                if (currentMask & ((uint64_t)1 << z)) {
                    for (int r = 0; r < R; ++r) sc[r] += I.dWeight[I.idx3(items[z], 0, r)];
                }
            }
            double d = 0.0;
            for (int r = 0; r < R; ++r) {
                double v = sc[r] - tar[r];
                d += wmetric[r] * v * v;
            }
            best = d;
        }
        uint64_t bestMask = currentMask;
        KDTree3 tree(C);

        bool sampled = (sampleDen > 1);
        uint64_t seen = 0;
        for (size_t i = 0; i < A.size(); ++i) {
            if ((++seen & 65535) == 0 && std::chrono::steady_clock::now() >= deadline) break;
            if (sampled) {
                uint64_t h = (uint64_t)i + 0x9e3779b97f4a7c15ULL;
                h = (h ^ (h >> 30)) * 0xbf58476d1ce4e5b9ULL;
                h = (h ^ (h >> 27)) * 0x94d049bb133111ebULL;
                h ^= h >> 31;
                if (h % (uint64_t)sampleDen != 0) continue;
            }
            double t[3] = {tar[0] - A[i].c[0], tar[1] - A[i].c[1], tar[2] - A[i].c[2]};
            double bd = best;
            uint64_t bm = 0;
            tree.query(t, wmetric, bd, bm);
            if (bd < best - 1e-18) {
                best = bd;
                bestMask = A[i].mask | bm;
            }
        }
        if (bestMask == currentMask) return false;
        if (actualCheck) {
            Solution cur;
            cur.x = x;
            actualCheck->setState(cur);
            vector<int> candX = x;
            for (int z = 0; z < n; ++z) {
                candX[items[z]] = (bestMask & ((uint64_t)1 << z)) ? a : b;
            }
            Solution nxt;
            nxt.x = std::move(candX);
            actualCheck->setState(nxt);
            if (nxt.objective >= cur.objective - 1e-12) return false;
        }
        for (int z = 0; z < n; ++z) x[items[z]] = (bestMask & ((uint64_t)1 << z)) ? a : b;
        return true;
    }

    // Re-optimize pairs with lower weight on resources where another bin currently
    // dominates the maximum deficit.  Every accepted move is checked against the exact
    // global objective, so this can only improve the returned solution.
    bool weightedPolish(vector<int>& x,
                        std::chrono::steady_clock::time_point deadline,
                        int maxPasses = 4) {
        if (R != 3) return false;
        vector<std::pair<int, int>> pairs;
        for (int a = k; a < B; ++a) for (int b = a + 1; b < B; ++b) pairs.emplace_back(a, b);
        if (pairs.empty()) return false;

        bool improvedAny = false;
        std::array<double, MAX_RES> dummyTarget{};
        for (int pass = 0; pass < maxPasses; ++pass) {
            if (std::chrono::steady_clock::now() >= deadline) break;
            bool any = false;
            std::shuffle(pairs.begin(), pairs.end(), rng);
            for (auto [a, b] : pairs) {
                if (std::chrono::steady_clock::now() >= deadline) break;
                vector<double> L(B * R, 0.0);
                double W[3] = {0.0, 0.0, 0.0};
                for (int i = 0; i < I.nItems; ++i) {
                    for (int r = 0; r < R; ++r) L[x[i] * R + r] += I.dWeight[I.idx3(i, x[i], r)];
                    if (x[i] == a || x[i] == b) {
                        for (int r = 0; r < R; ++r) W[r] += I.dWeight[I.idx3(i, x[i], r)];
                    }
                }
                double weights[3] = {1.0, 1.0, 1.0};
                double wmax = 0.0, wmin = INF;
                for (int r = 0; r < R; ++r) {
                    double target = I.target[I.idx2(0, r)];
                    double pairBase = std::max(0.0, target - 0.5 * W[r]);
                    double mother = 0.0;
                    for (int c = 0; c < B; ++c) {
                        if (c == a || c == b) continue;
                        mother = std::max(mother, std::max(0.0, target - L[c * R + r]));
                    }
                    double slack = std::max(0.0, mother - pairBase);
                    double eps = 1e-5 * std::max(1.0, std::abs(target));
                    weights[r] = 1.0 / ((slack + eps) * (slack + eps));
                    wmax = std::max(wmax, weights[r]);
                    wmin = std::min(wmin, weights[r]);
                }
                if (wmax > 0.0) {
                    for (int r = 0; r < R; ++r) weights[r] /= wmax;
                }
                // If all resources have effectively equal slack this is the already-applied
                // standard Euclidean pair optimization.
                if (wmin > 0.97 * wmax) continue;
                if (improvePair(x, a, b, dummyTarget, deadline, 1, weights, &opt)) {
                    any = true;
                    improvedAny = true;
                }
            }
            if (!any) break;
        }
        return improvedAny;
    }

    double maxDeviation(const vector<int>& x, const std::array<double, MAX_RES>& q) const {
        vector<double> L(nEmpty * R, 0.0);
        for (int i = 0; i < I.nItems; ++i) {
            int b = x[i];
            if (b < k) continue;
            int z = b - k;
            for (int r = 0; r < R; ++r) L[z * R + r] += I.dWeight[I.idx3(i, b, r)];
        }
        double md = 0.0;
        for (int z = 0; z < nEmpty; ++z) for (int r = 0; r < R; ++r) {
            md = std::max(md, std::fabs(L[z * R + r] - q[r]));
        }
        return md;
    }

    PartitionResult build(const FluidRecord& rec,
                          std::chrono::steady_clock::time_point deadline,
                          int mode = 0, int maxPasses = 12) {
        vector<int> x = initialSolution(rec, mode);
        vector<double> Y(R, 0.0);
        for (int si = 0; si < (int)S.small.size(); ++si) {
            if (rec.assign[si] > 0) {
                for (int r = 0; r < R; ++r) Y[r] += I.dWeight[I.idx3(S.small[si], 0, r)];
            }
        }
        std::array<double, MAX_RES> q{};
        for (int r = 0; r < R; ++r) q[r] = (S.sumSmall[r] - Y[r]) / (double)nEmpty;

        double prevDev = maxDeviation(x, q);
        int stalls = 0;
        int passes = 0;
        vector<std::pair<int, int>> pairs;
        for (int a = k; a < B; ++a) for (int b = a + 1; b < B; ++b) pairs.emplace_back(a, b);
        while (passes < maxPasses && std::chrono::steady_clock::now() < deadline) {
            std::shuffle(pairs.begin(), pairs.end(), rng);
            bool any = false;
            for (auto [a, b] : pairs) {
                if (std::chrono::steady_clock::now() >= deadline) break;
                int den = 1;
                // Preserve exact quality for the common ~38-40 item pairs.
                if (improvePair(x, a, b, q, deadline, den)) any = true;
            }
            ++passes;
            double dev = maxDeviation(x, q);
            if (dev < 1.5e-5) break;
            if (prevDev - dev < 2e-7) ++stalls; else stalls = 0;
            prevDev = dev;
            if (!any || stalls >= 2) break;
        }
        PartitionResult res;
        res.x = std::move(x);
        res.maxDev = maxDeviation(res.x, q);
        res.passes = passes;
        Solution sol;
        sol.x = res.x;
        opt.setState(sol);
        res.actual = sol.objective;
        return res;
    }
};

