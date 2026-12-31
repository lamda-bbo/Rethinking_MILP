#pragma once

#include "model.hpp"

#include <chrono>
#include <numeric>
#include <random>
#include <unordered_set>

struct StructuredInfo {
    bool ok = false;
    int k = 0;
    int nEmpty = 0;
    vector<int> large;
    vector<int> small;
    vector<double> wbig;       // (large-bin, resource)
    vector<double> sumSmall;   // resource
    vector<double> targetLarge; // (large-bin, resource)
    vector<double> targetEmpty; // resource
    vector<double> defLarge;   // (large-bin, resource)
    vector<double> defEmpty;   // resource
    vector<double> maxWeight;  // resource
};

static StructuredInfo build_structured_info(const Instance& I) {
    StructuredInfo S;
    if (I.nRes < 1 || I.nRes > MAX_RES || !I.standardAux || !I.binIndependent) return S;
    if (I.nBins < 4 || I.nItems < I.nBins) return S;

    for (int b = 0; b < I.nBins; ++b) {
        for (int r = 0; r < I.nRes; ++r) {
            int k = I.idx2(b, r);
            if (I.target[k] <= 1e-9 || I.defVar[k] < 0 || I.maxVar[r] < 0) return S;
            if (I.defObj[k] < -1e-12 || I.maxObj[r] < -1e-12) return S;
        }
    }
    // Bin-independent targets and objective weights are required by the decomposition.
    for (int r = 0; r < I.nRes; ++r) {
        double t0 = I.target[I.idx2(0, r)];
        double d0 = I.defObj[I.idx2(0, r)];
        for (int b = 1; b < I.nBins; ++b) {
            if (std::abs(I.target[I.idx2(b, r)] - t0) > 1e-9 * (1.0 + std::abs(t0))) return S;
            if (std::abs(I.defObj[I.idx2(b, r)] - d0) > 1e-9 * (1.0 + std::abs(d0))) return S;
        }
    }

    vector<int> large;
    vector<int> small;
    double maxSmallNorm = 0.0;
    double minLargeNorm = INF;
    for (int i = 0; i < I.nItems; ++i) {
        double mx = 0.0;
        for (int r = 0; r < I.nRes; ++r) {
            double t = std::max(1e-9, std::abs(I.target[I.idx2(0, r)]));
            mx = std::max(mx, std::abs(I.dWeight[I.idx3(i, 0, r)]) / t);
        }
        if (mx > 0.35) {
            large.push_back(i);
            minLargeNorm = std::min(minLargeNorm, mx);
        } else {
            small.push_back(i);
            maxSmallNorm = std::max(maxSmallNorm, mx);
        }
    }
    if (large.empty() || large.size() >= (size_t)I.nBins) return S;
    if (maxSmallNorm > 0.30 || minLargeNorm < 0.50) return S;
    // Sort large items for deterministic placement.
    auto itemSum = [&](int i) {
        double z = 0.0;
        for (int r = 0; r < I.nRes; ++r) z += I.dWeight[I.idx3(i, 0, r)];
        return z;
    };
    std::sort(large.begin(), large.end(), [&](int a, int b) { return itemSum(a) > itemSum(b); });

    S.k = (int)large.size();
    S.nEmpty = I.nBins - S.k;
    S.large = large;
    S.small = small;
    S.wbig.assign(S.k * I.nRes, 0.0);
    S.targetLarge.assign(S.k * I.nRes, 0.0);
    S.defLarge.assign(S.k * I.nRes, 0.0);
    S.sumSmall.assign(I.nRes, 0.0);
    S.targetEmpty.assign(I.nRes, 0.0);
    S.defEmpty.assign(I.nRes, 0.0);
    S.maxWeight.assign(I.nRes, 0.0);

    for (int r = 0; r < I.nRes; ++r) {
        S.targetEmpty[r] = I.target[I.idx2(S.k, r)];
        S.defEmpty[r] = I.defObj[I.idx2(S.k, r)];
        S.maxWeight[r] = I.maxObj[r];
        for (int j = 0; j < S.k; ++j) {
            int i = S.large[j];
            S.wbig[j * I.nRes + r] = I.dWeight[I.idx3(i, j, r)];
            S.targetLarge[j * I.nRes + r] = I.target[I.idx2(j, r)];
            S.defLarge[j * I.nRes + r] = I.defObj[I.idx2(j, r)];
        }
        for (int i : S.small) S.sumSmall[r] += I.dWeight[I.idx3(i, 0, r)];
    }

    // The fluid/MITM decomposition deliberately ignores supply rows.  Accept it only
    // when the supply rows are a uniformly scaled, comfortably loose copy of the load rows.
    for (int b = 0; b < I.nBins; ++b) {
        for (int r = 0; r < I.nRes; ++r) {
            int k = I.idx2(b, r);
            if (!I.hasSupply[k]) continue;
            double ratioSum = 0.0;
            int ratioCnt = 0;
            double rmin = INF, rmax = -INF;
            for (int i = 0; i < I.nItems; ++i) {
                double dw = I.dWeight[I.idx3(i, b, r)];
                if (std::abs(dw) < 1e-9) continue;
                double ratio = I.sWeight[I.idx3(i, b, r)] / dw;
                ratioSum += ratio;
                ++ratioCnt;
                rmin = std::min(rmin, ratio);
                rmax = std::max(rmax, ratio);
            }
            if (ratioCnt == 0 || rmax - rmin > 1e-4 * (1.0 + std::abs(rmax))) return S;
            double avgRatio = ratioSum / ratioCnt;
            if (std::abs(avgRatio) < 1e-12) return S;
            double normalizedCap = I.supplyCap[k] / avgRatio;
            double target = std::max(1e-9, std::abs(I.target[k]));
            if (normalizedCap < 1.5 * target) return S;
        }
    }
    S.ok = true;
    return S;
}

struct FluidRecord {
    vector<int> assign; // per small item: 0 = empty-bin pool, 1..k = large bin
    double obj = INF;
    double D = INF;
    double M = INF;
};

struct FluidOptimizer {
    const Instance& I;
    StructuredInfo S;
    int R, k, nEmpty, ns;
    vector<int> assign;
    vector<double> y, Y;
    std::mt19937_64 rng;

    struct Cand {
        int a = -1, b = -1, c = -1;
        std::array<double, MAX_RES> y{};
    };
    vector<vector<Cand>> baseCands;

    FluidOptimizer(const Instance& inst, const StructuredInfo& info, uint64_t seed)
        : I(inst), S(info), rng(seed) {
        R = I.nRes;
        k = S.k;
        nEmpty = S.nEmpty;
        ns = (int)S.small.size();
        assign.assign(ns, 0);
        y.assign(k * R, 0.0);
        Y.assign(R, 0.0);
    }

    inline double iw(int si, int r) const {
        return I.dWeight[I.idx3(S.small[si], 0, r)];
    }

    void rebuild() {
        std::fill(y.begin(), y.end(), 0.0);
        std::fill(Y.begin(), Y.end(), 0.0);
        for (int si = 0; si < ns; ++si) {
            int a = assign[si];
            if (a <= 0) continue;
            int j = a - 1;
            for (int r = 0; r < R; ++r) {
                double w = iw(si, r);
                y[j * R + r] += w;
                Y[r] += w;
            }
        }
    }

    void applyItem(int si, int na) {
        int oa = assign[si];
        if (oa == na) return;
        for (int r = 0; r < R; ++r) {
            double w = iw(si, r);
            if (oa > 0) { y[(oa - 1) * R + r] -= w; Y[r] -= w; }
            if (na > 0) { y[(na - 1) * R + r] += w; Y[r] += w; }
        }
        assign[si] = na;
    }

    FluidRecord evaluateCurrent() const {
        double D = 0.0, Msum = 0.0;
        double obj = 0.0;
        for (int r = 0; r < R; ++r) {
            double q = (S.sumSmall[r] - Y[r]) / (double)nEmpty;
            double ed = std::max(0.0, S.targetEmpty[r] - q);
            double md = ed;
            D += nEmpty * S.defEmpty[r] * ed;
            for (int j = 0; j < k; ++j) {
                double ld = std::max(0.0, S.targetLarge[j * R + r] - S.wbig[j * R + r] - y[j * R + r]);
                D += S.defLarge[j * R + r] * ld;
                if (ld > md) md = ld;
            }
            Msum += md;
            obj += S.maxWeight[r] * md;
        }
        obj += D;
        return FluidRecord{assign, obj, D, Msum};
    }

    double evalPairCandidate(int a, int b, const Cand& A, const Cand& B,
                             const vector<double>& Yother,
                             const std::array<double, MAX_RES>& otherMax,
                             const std::array<double, MAX_RES>& otherD) const {
        double D = 0.0, weightedMax = 0.0;
        for (int r = 0; r < R; ++r) {
            double q = (S.sumSmall[r] - (Yother[r] + A.y[r] + B.y[r])) / (double)nEmpty;
            double ed = std::max(0.0, S.targetEmpty[r] - q);
            double da = std::max(0.0, S.targetLarge[a * R + r] - S.wbig[a * R + r] - A.y[r]);
            double db = std::max(0.0, S.targetLarge[b * R + r] - S.wbig[b * R + r] - B.y[r]);
            double md = std::max(ed, std::max(otherMax[r], std::max(da, db)));
            double sd = otherD[r] + S.defLarge[a * R + r] * da +
                        S.defLarge[b * R + r] * db + nEmpty * S.defEmpty[r] * ed;
            D += sd;
            weightedMax += S.maxWeight[r] * md;
        }
        return D + weightedMax;
    }

    // Generate a compact, diverse candidate pool for one large bin.
    vector<Cand> genCandidates(int j, int K, int maxSize) const {
        struct Rec { Cand c; std::array<double, 6> sc{}; };
        vector<Rec> recs;
        if (maxSize >= 3) recs.reserve((size_t)ns * ns * ns / 6 + (size_t)ns * ns + ns + 8);
        else recs.reserve((size_t)ns * ns + ns + 8);

        double maxW = 0.0;
        for (int r = 0; r < R; ++r) maxW = std::max(maxW, S.maxWeight[r]);
        double overWs[6] = {
            std::max(1.0, 0.03 * maxW),
            std::max(2.0, 0.08 * maxW),
            std::max(5.0, 0.20 * maxW),
            std::max(10.0, 0.50 * maxW),
            std::max(1.0, 0.06 * maxW),
            1e-5
        };

        auto add = [&](const Cand& c) {
            double rem[MAX_RES] = {}, ov[MAX_RES] = {};
            double sumR = 0.0, sumO = 0.0, maxR = 0.0, sq = 0.0;
            for (int r = 0; r < R; ++r) {
                double d = std::max(0.0, S.targetLarge[j * R + r] - S.wbig[j * R + r]);
                rem[r] = std::max(0.0, d - c.y[r]);
                ov[r] = std::max(0.0, c.y[r] - d);
                sumR += rem[r]; sumO += ov[r];
                maxR = std::max(maxR, rem[r]);
                sq += rem[r] * rem[r] + ov[r] * ov[r];
            }
            Rec rec; rec.c = c;
            for (int q = 0; q < 5; ++q) rec.sc[q] = sumR + maxW * maxR + overWs[q] * sumO;
            rec.sc[4] = sumR + maxW * maxR + overWs[4] * sumO + 5000.0 * sq;
            rec.sc[5] = sumR + maxW * maxR + overWs[5] * sumO;
            recs.push_back(rec);
        };

        add(Cand{});
        for (int a = 0; a < ns; ++a) {
            Cand c; c.a = a;
            for (int r = 0; r < R; ++r) c.y[r] = iw(a, r);
            add(c);
        }
        if (maxSize >= 2) {
            for (int a = 0; a < ns; ++a) for (int b = a + 1; b < ns; ++b) {
                Cand c; c.a = a; c.b = b;
                for (int r = 0; r < R; ++r) c.y[r] = iw(a, r) + iw(b, r);
                add(c);
            }
        }
        if (maxSize >= 3) {
            for (int a = 0; a < ns; ++a) for (int b = a + 1; b < ns; ++b) {
                for (int c = b + 1; c < ns; ++c) {
                    Cand z; z.a = a; z.b = b; z.c = c;
                    for (int r = 0; r < R; ++r) z.y[r] = iw(a, r) + iw(b, r) + iw(c, r);
                    add(z);
                }
            }
        }

        vector<Cand> out;
        out.reserve(6 * K);
        std::unordered_set<uint64_t> seen;
        auto key = [&](const Cand& c) -> uint64_t {
            return (uint64_t)(c.a + 1) | ((uint64_t)(c.b + 1) << 16) | ((uint64_t)(c.c + 1) << 32);
        };
        for (int q = 0; q < 6; ++q) {
            int take = std::min(K, (int)recs.size());
            if (take <= 0) continue;
            if (take < (int)recs.size()) {
                std::nth_element(recs.begin(), recs.begin() + take, recs.end(),
                    [&](const Rec& x, const Rec& z) { return x.sc[q] < z.sc[q]; });
            }
            for (int i = 0; i < take; ++i) {
                uint64_t ky = key(recs[i].c);
                if (seen.insert(ky).second) out.push_back(recs[i].c);
            }
        }
        return out;
    }

    void buildCandidatePools() {
        int maxSize = (ns <= 150) ? 3 : 2;
        baseCands.clear(); baseCands.resize(k);
        for (int j = 0; j < k; ++j) baseCands[j] = genCandidates(j, 180, maxSize);
    }

    // Exact best subset of up to three currently available items for one large bin.
    bool optimizeBin(int j, int maxSize, std::chrono::steady_clock::time_point deadline) {
        vector<int> avail;
        avail.reserve(ns);
        for (int si = 0; si < ns; ++si) {
            if (assign[si] == 0 || assign[si] == j + 1) avail.push_back(si);
        }
        int na = (int)avail.size();
        double cur = evaluateCurrent().obj;
        double best = cur;
        vector<int> bestItems;

        vector<double> Yother(R, 0.0);
        std::array<double, MAX_RES> otherMax{}, otherD{};
        for (int r = 0; r < R; ++r) {
            Yother[r] = Y[r] - y[j * R + r];
            otherMax[r] = 0.0;
            otherD[r] = 0.0;
            for (int q = 0; q < k; ++q) {
                if (q == j) continue;
                double d = std::max(0.0, S.targetLarge[q * R + r] - S.wbig[q * R + r] - y[q * R + r]);
                otherMax[r] = std::max(otherMax[r], d);
            }
        }

        std::array<double, MAX_RES> yy{};
        auto test = [&](int i1, int i2, int i3, int i4) {
            for (int r = 0; r < R; ++r) yy[r] = 0.0;
            if (i1 >= 0) for (int r = 0; r < R; ++r) yy[r] += iw(avail[i1], r);
            if (i2 >= 0) for (int r = 0; r < R; ++r) yy[r] += iw(avail[i2], r);
            if (i3 >= 0) for (int r = 0; r < R; ++r) yy[r] += iw(avail[i3], r);
            if (i4 >= 0) for (int r = 0; r < R; ++r) yy[r] += iw(avail[i4], r);
            double D = 0.0, obj = 0.0;
            for (int r = 0; r < R; ++r) {
                double qval = (S.sumSmall[r] - (Yother[r] + yy[r])) / (double)nEmpty;
                double ed = std::max(0.0, S.targetEmpty[r] - qval);
                double dj = std::max(0.0, S.targetLarge[j * R + r] - S.wbig[j * R + r] - yy[r]);
                double md = std::max(ed, std::max(dj, otherMax[r]));
                D += otherD[r] + S.defLarge[j * R + r] * dj + nEmpty * S.defEmpty[r] * ed;
                obj += S.maxWeight[r] * md;
            }
            obj += D;
            if (obj < best - 1e-12) {
                best = obj;
                bestItems.clear();
                if (i1 >= 0) bestItems.push_back(avail[i1]);
                if (i2 >= 0) bestItems.push_back(avail[i2]);
                if (i3 >= 0) bestItems.push_back(avail[i3]);
                if (i4 >= 0) bestItems.push_back(avail[i4]);
            }
        };

        test(-1, -1, -1, -1);
        long long checks = 0;
        for (int a = 0; a < na; ++a) test(a, -1, -1, -1);
        if (maxSize >= 2) {
            for (int a = 0; a < na; ++a) {
                if ((++checks & 63) == 0 && std::chrono::steady_clock::now() >= deadline) return false;
                for (int b = a + 1; b < na; ++b) test(a, b, -1, -1);
            }
        }
        if (maxSize >= 3) {
            for (int a = 0; a < na; ++a) {
                if (std::chrono::steady_clock::now() >= deadline) return false;
                for (int b = a + 1; b < na; ++b) {
                    if ((++checks & 63) == 0 && std::chrono::steady_clock::now() >= deadline) return false;
                    for (int c = b + 1; c < na; ++c) test(a, b, c, -1);
                }
            }
        }
        if (maxSize >= 4) {
            for (int a = 0; a < na; ++a) {
                if (std::chrono::steady_clock::now() >= deadline) return false;
                for (int b = a + 1; b < na; ++b) {
                    if (std::chrono::steady_clock::now() >= deadline) return false;
                    for (int c = b + 1; c < na; ++c) {
                        if ((++checks & 31) == 0 && std::chrono::steady_clock::now() >= deadline) return false;
                        for (int d = c + 1; d < na; ++d) test(a, b, c, d);
                    }
                }
            }
        }
        if (best < cur - 1e-12) {
            for (int si = 0; si < ns; ++si) if (assign[si] == j + 1) assign[si] = 0;
            for (int si : bestItems) assign[si] = j + 1;
            rebuild();
            return true;
        }
        return false;
    }

    static bool disjoint(const Cand& A, const Cand& B) {
        if (A.a >= 0 && (A.a == B.a || A.a == B.b || A.a == B.c)) return false;
        if (A.b >= 0 && (A.b == B.a || A.b == B.b || A.b == B.c)) return false;
        if (A.c >= 0 && (A.c == B.a || A.c == B.b || A.c == B.c)) return false;
        return true;
    }

    static void fillCandY(const Instance& I, const StructuredInfo& S, const vector<int>& assign,
                          int binIndex, const Cand& base, Cand& out) {
        (void)assign;
        out = base;
        int ids[3] = {out.a, out.b, out.c};
        out.y.fill(0.0);
        for (int z = 0; z < 3; ++z) {
            int id = ids[z];
            if (id < 0) continue;
            for (int r = 0; r < I.nRes; ++r) {
                out.y[r] += I.dWeight[I.idx3(S.small[id], binIndex, r)];
            }
        }
    }

    bool optimizePair(int a, int b, int K, std::chrono::steady_clock::time_point deadline) {
        (void)K;
        vector<Cand> A, B;
        auto collect = [&](int j, vector<Cand>& out) {
            for (const Cand& c0 : baseCands[j]) {
                int ids[3] = {c0.a, c0.b, c0.c};
                bool ok = true;
                for (int z = 0; z < 3; ++z) {
                    int id = ids[z];
                    if (id < 0) continue;
                    int asgn = assign[id];
                    if (asgn != 0 && asgn != a + 1 && asgn != b + 1) { ok = false; break; }
                }
                if (!ok) continue;
                Cand c; fillCandY(I, S, assign, j, c0, c);
                out.push_back(c);
            }
            // Ensure the current assignment is always represented.
            Cand cur; int cnt = 0;
            for (int si = 0; si < ns; ++si) {
                if (assign[si] == j + 1) {
                    if (cnt == 0) cur.a = si;
                    else if (cnt == 1) cur.b = si;
                    else if (cnt == 2) cur.c = si;
                    ++cnt;
                }
            }
            if (cnt <= 3) {
                cur.y.fill(0.0);
                for (int r = 0; r < R; ++r) {
                    for (int si = 0; si < ns; ++si) if (assign[si] == j + 1) cur.y[r] += iw(si, r);
                }
                out.push_back(cur);
            }
        };
        collect(a, A);
        collect(b, B);

        vector<double> Yother(R, 0.0);
        std::array<double, MAX_RES> otherMax{}, otherD{};
        for (int r = 0; r < R; ++r) {
            Yother[r] = Y[r] - y[a * R + r] - y[b * R + r];
            otherMax[r] = 0.0;
            otherD[r] = 0.0;
            for (int q = 0; q < k; ++q) {
                if (q == a || q == b) continue;
                double d = std::max(0.0, S.targetLarge[q * R + r] - S.wbig[q * R + r] - y[q * R + r]);
                otherD[r] += S.defLarge[q * R + r] * d;
                otherMax[r] = std::max(otherMax[r], d);
            }
        }

        double cur = evaluateCurrent().obj;
        double best = cur;
        const Cand* bestA = nullptr;
        const Cand* bestB = nullptr;
        long long checks = 0;
        for (const auto& xa : A) {
            if ((++checks & 31) == 0 && std::chrono::steady_clock::now() >= deadline) return false;
            for (const auto& xb : B) {
                if (!disjoint(xa, xb)) continue;
                double v = evalPairCandidate(a, b, xa, xb, Yother, otherMax, otherD);
                if (v < best - 1e-12) {
                    best = v; bestA = &xa; bestB = &xb;
                }
            }
        }
        if (bestA && best < cur - 1e-12) {
            for (int si = 0; si < ns; ++si) {
                if (assign[si] == a + 1 || assign[si] == b + 1) assign[si] = 0;
            }
            int idsA[3] = {bestA->a, bestA->b, bestA->c};
            int idsB[3] = {bestB->a, bestB->b, bestB->c};
            for (int z = 0; z < 3; ++z) {
                if (idsA[z] >= 0) assign[idsA[z]] = a + 1;
                if (idsB[z] >= 0) assign[idsB[z]] = b + 1;
            }
            rebuild();
            return true;
        }
        return false;
    }

    void sweepBins(std::chrono::steady_clock::time_point deadline, int maxRounds, int maxSize) {
        vector<int> ord(k);
        std::iota(ord.begin(), ord.end(), 0);
        for (int round = 0; round < maxRounds; ++round) {
            bool any = false;
            std::shuffle(ord.begin(), ord.end(), rng);
            for (int j : ord) {
                if (std::chrono::steady_clock::now() >= deadline) return;
                if (optimizeBin(j, maxSize, deadline)) any = true;
            }
            if (!any) break;
        }
    }

    void sweepPairs(std::chrono::steady_clock::time_point deadline, int maxRounds) {
        vector<std::pair<int, int>> pairs;
        for (int a = 0; a < k; ++a) for (int b = a + 1; b < k; ++b) pairs.emplace_back(a, b);
        for (int round = 0; round < maxRounds; ++round) {
            bool any = false;
            std::shuffle(pairs.begin(), pairs.end(), rng);
            for (auto [a, b] : pairs) {
                if (std::chrono::steady_clock::now() >= deadline) return;
                if (optimizePair(a, b, 0, deadline)) any = true;
            }
            if (!any) break;
        }
    }

    vector<FluidRecord> run(std::chrono::steady_clock::time_point deadline) {
        buildCandidatePools();
        int maxSize = (ns <= 150) ? 3 : 2;
        vector<FluidRecord> found;
        vector<int> globalAss;
        double globalBest = INF;
        long long cycles = 0;

        while (std::chrono::steady_clock::now() < deadline) {
            std::fill(assign.begin(), assign.end(), 0);
            if (!globalAss.empty() && cycles % 4 != 0) {
                assign = globalAss;
                int perturbations = 1 + (int)(rng() % 5);
                for (int z = 0; z < perturbations; ++z) {
                    int si = (int)(rng() % ns);
                    int na = (int)(rng() % (k + 1));
                    assign[si] = na;
                }
                rebuild();
            } else if (cycles % 4 == 1) {
                for (int z = 0; z < 2 + (int)(rng() % 5); ++z) {
                    int si = (int)(rng() % ns);
                    if (assign[si] == 0) assign[si] = 1 + (int)(rng() % k);
                }
                rebuild();
            }

            sweepBins(deadline, 6, maxSize);
            sweepPairs(deadline, 3);
            sweepBins(deadline, 3, maxSize);
            if (std::chrono::steady_clock::now() >= deadline) break;

            FluidRecord rec = evaluateCurrent();
            if (rec.obj < globalBest) {
                globalBest = rec.obj;
                globalAss = assign;
            }
            if (rec.obj <= globalBest + 0.60) {
                bool duplicate = false;
                for (const auto& fr : found) {
                    if (fr.assign == assign) { duplicate = true; break; }
                }
                if (!duplicate) found.push_back(rec);
                if (found.size() > 160) {
                    std::sort(found.begin(), found.end(),
                              [](const FluidRecord& x, const FluidRecord& y) { return x.obj < y.obj; });
                    found.resize(80);
                }
            }
            ++cycles;
        }

        if (found.empty() && !globalAss.empty()) {
            assign = globalAss; rebuild(); found.push_back(evaluateCurrent());
        }
        std::sort(found.begin(), found.end(),
                  [](const FluidRecord& x, const FluidRecord& y) { return x.obj < y.obj; });
        vector<FluidRecord> out;
        double best = found.empty() ? INF : found.front().obj;
        for (const auto& r : found) {
            if ((int)out.size() >= 12) break;
            if (r.obj > best + 0.40 && !out.empty()) break;
            out.push_back(r);
        }
        return out;
    }
};

