#pragma once

#include "model.hpp"

#include <chrono>
#include <numeric>
#include <random>

struct Solution {
    vector<int> x;
    vector<double> load;
    vector<double> sload;
    double score = INF;
    double objective = INF;
    double violation = 0.0;
    double maxDefSum = 0.0;
    double sumDef = 0.0;
};

struct Optimizer {
    const Instance& I;
    int nItems, nBins, nRes, nBR;
    double penalty = 1e5;
    std::mt19937_64 rng;
    vector<double> maxDef;

    Optimizer(const Instance& inst, uint64_t seed)
        : I(inst), rng(seed) {
        nItems = I.nItems;
        nBins = I.nBins;
        nRes = I.nRes;
        nBR = I.nBR;
        maxDef.assign(nRes, 0.0);
    }

    double evaluate(const vector<int>& x, vector<double>* loadsOut = nullptr,
                    vector<double>* sloadsOut = nullptr, double* objOut = nullptr,
                    double* violOut = nullptr, double* maxSumOut = nullptr,
                    double* sumDefOut = nullptr) {
        vector<double> L(nBR, 0.0), S(nBR, 0.0);
        for (int i = 0; i < nItems; ++i) {
            int b = x[i];
            if (b < 0 || b >= nBins) continue;
            const double* dw = &I.dWeight[(size_t)i * nBR + b * nRes];
            const double* sw = &I.sWeight[(size_t)i * nBR + b * nRes];
            for (int r = 0; r < nRes; ++r) {
                L[b * nRes + r] += dw[r];
                S[b * nRes + r] += sw[r];
            }
        }
        double obj = 0.0, sumDef = 0.0;
        for (int r = 0; r < nRes; ++r) maxDef[r] = I.maxLb[r];
        for (int b = 0; b < nBins; ++b) {
            for (int r = 0; r < nRes; ++r) {
                int k = b * nRes + r;
                double v = deficit_value(I, b, r, L[k]);
                obj += I.defObj[k] * v;
                sumDef += v;
                if (v > maxDef[r]) maxDef[r] = v;
            }
        }
        double maxSum = 0.0;
        for (int r = 0; r < nRes; ++r) {
            double v = std::min(I.maxUb[r], std::max(I.maxLb[r], maxDef[r]));
            maxDef[r] = v;
            maxSum += v;
            obj += I.maxObj[r] * v;
        }
        double viol = 0.0;
        for (int k = 0; k < nBR; ++k) {
            if (I.hasSupply[k]) {
                double ex = S[k] - I.supplyCap[k];
                if (ex > 0.0) viol += ex;
            }
        }
        if (loadsOut) *loadsOut = std::move(L);
        if (sloadsOut) *sloadsOut = std::move(S);
        if (objOut) *objOut = obj;
        if (violOut) *violOut = viol;
        if (maxSumOut) *maxSumOut = maxSum;
        if (sumDefOut) *sumDefOut = sumDef;
        return obj + penalty * viol;
    }

    double setState(Solution& s) {
        s.score = evaluate(s.x, &s.load, &s.sload, &s.objective, &s.violation,
                           &s.maxDefSum, &s.sumDef);
        return s.score;
    }

    double scoreFromLoads(const vector<double>& L, const vector<double>& S) {
        double obj = 0.0;
        for (int r = 0; r < nRes; ++r) maxDef[r] = I.maxLb[r];
        for (int b = 0; b < nBins; ++b) {
            for (int r = 0; r < nRes; ++r) {
                int k = b * nRes + r;
                double v = deficit_value(I, b, r, L[k]);
                obj += I.defObj[k] * v;
                if (v > maxDef[r]) maxDef[r] = v;
            }
        }
        for (int r = 0; r < nRes; ++r) {
            double v = std::min(I.maxUb[r], std::max(I.maxLb[r], maxDef[r]));
            obj += I.maxObj[r] * v;
        }
        double viol = 0.0;
        for (int k = 0; k < nBR; ++k) {
            if (I.hasSupply[k]) {
                double ex = S[k] - I.supplyCap[k];
                if (ex > 0.0) viol += ex;
            }
        }
        return obj + penalty * viol;
    }

    void applyMoveLoads(Solution& s, int i, int newBin) {
        int old = s.x[i];
        if (old == newBin) return;
        const double* dwOld = &I.dWeight[(size_t)i * nBR + old * nRes];
        const double* dwNew = &I.dWeight[(size_t)i * nBR + newBin * nRes];
        const double* swOld = &I.sWeight[(size_t)i * nBR + old * nRes];
        const double* swNew = &I.sWeight[(size_t)i * nBR + newBin * nRes];
        for (int r = 0; r < nRes; ++r) {
            s.load[old * nRes + r] -= dwOld[r];
            s.load[newBin * nRes + r] += dwNew[r];
            s.sload[old * nRes + r] -= swOld[r];
            s.sload[newBin * nRes + r] += swNew[r];
        }
        s.x[i] = newBin;
    }

    void applySwapLoads(Solution& s, int i, int j) {
        int a = s.x[i], b = s.x[j];
        if (a == b) return;
        const double* diA = &I.dWeight[(size_t)i * nBR + a * nRes];
        const double* diB = &I.dWeight[(size_t)i * nBR + b * nRes];
        const double* djB = &I.dWeight[(size_t)j * nBR + b * nRes];
        const double* djA = &I.dWeight[(size_t)j * nBR + a * nRes];
        const double* siA = &I.sWeight[(size_t)i * nBR + a * nRes];
        const double* siB = &I.sWeight[(size_t)i * nBR + b * nRes];
        const double* sjB = &I.sWeight[(size_t)j * nBR + b * nRes];
        const double* sjA = &I.sWeight[(size_t)j * nBR + a * nRes];
        for (int r = 0; r < nRes; ++r) {
            s.load[a * nRes + r] += djA[r] - diA[r];
            s.load[b * nRes + r] += diB[r] - djB[r];
            s.sload[a * nRes + r] += sjA[r] - siA[r];
            s.sload[b * nRes + r] += siB[r] - sjB[r];
        }
        std::swap(s.x[i], s.x[j]);
    }

    static bool deadline_passed(std::chrono::steady_clock::time_point deadline) {
        return std::chrono::steady_clock::now() >= deadline;
    }

    bool localDescent(Solution& s, int maxRounds = 200,
                      std::chrono::steady_clock::time_point deadline =
                          std::chrono::steady_clock::time_point::max()) {
        bool any = false;
        for (int round = 0; round < maxRounds; ++round) {
            if (deadline_passed(deadline)) break;
            double bestDelta = -1e-13;
            int bestType = -1, bi = -1, bj = -1, bb = -1;
            for (int i = 0; i < nItems; ++i) {
                int a = s.x[i];
                for (int b = 0; b < nBins; ++b) {
                    if (b == a || I.placeVar[i][b] < 0) continue;
                    double old = s.score;
                    applyMoveLoads(s, i, b);
                    double ns = scoreFromLoads(s.load, s.sload);
                    applyMoveLoads(s, i, a);
                    double delta = ns - old;
                    if (delta < bestDelta) {
                        bestDelta = delta; bestType = 0; bi = i; bb = b;
                    }
                }
            }
            for (int i = 0; i < nItems; ++i) {
                int a = s.x[i];
                for (int j = i + 1; j < nItems; ++j) {
                    int b = s.x[j];
                    if (a == b) continue;
                    double old = s.score;
                    applySwapLoads(s, i, j);
                    double ns = scoreFromLoads(s.load, s.sload);
                    applySwapLoads(s, i, j);
                    double delta = ns - old;
                    if (delta < bestDelta) {
                        bestDelta = delta; bestType = 1; bi = i; bj = j;
                    }
                }
            }
            if (bestType < 0) break;
            if (bestType == 0) applyMoveLoads(s, bi, bb);
            else applySwapLoads(s, bi, bj);
            setState(s);
            any = true;
        }
        return any;
    }

    struct SubMove {
        int i1 = -1, i2 = -1, cnt = 0;
        std::array<double, MAX_RES> dLa{}, dLb{}, dSa{}, dSb{};
    };

    bool pairMoveDescent(Solution& s, int maxRounds = 50,
                         std::chrono::steady_clock::time_point deadline =
                             std::chrono::steady_clock::time_point::max()) {
        bool any = false;
        for (int round = 0; round < maxRounds; ++round) {
            if (deadline_passed(deadline)) break;
            double curScore = s.score;
            double bestDelta = -1e-12;
            int ba = -1, bb = -1, bia1 = -1, bia2 = -1, bib1 = -1, bib2 = -1;

            vector<vector<int>> members(nBins);
            for (int i = 0; i < nItems; ++i) members[s.x[i]].push_back(i);

            for (int a = 0; a < nBins; ++a) {
                if (deadline_passed(deadline)) break;
                for (int b = a + 1; b < nBins; ++b) {
                    const auto& A = members[a];
                    const auto& B = members[b];
                    if (A.empty() && B.empty()) continue;

                    vector<SubMove> sa(1), sb(1);
                    auto addSide = [&](const vector<int>& src, int from, int to,
                                       vector<SubMove>& out) {
                        for (int x = 0; x < (int)src.size(); ++x) {
                            int i = src[x];
                            SubMove m1;
                            m1.i1 = i; m1.cnt = 1;
                            for (int r = 0; r < nRes; ++r) {
                                m1.dLa[r] = -I.dWeight[I.idx3(i, from, r)];
                                m1.dLb[r] =  I.dWeight[I.idx3(i, to, r)];
                                m1.dSa[r] = -I.sWeight[I.idx3(i, from, r)];
                                m1.dSb[r] =  I.sWeight[I.idx3(i, to, r)];
                            }
                            out.push_back(m1);
                            for (int y = x + 1; y < (int)src.size(); ++y) {
                                int j = src[y];
                                SubMove m2;
                                m2.i1 = i; m2.i2 = j; m2.cnt = 2;
                                for (int r = 0; r < nRes; ++r) {
                                    m2.dLa[r] = m1.dLa[r] - I.dWeight[I.idx3(j, from, r)];
                                    m2.dLb[r] = m1.dLb[r] + I.dWeight[I.idx3(j, to, r)];
                                    m2.dSa[r] = m1.dSa[r] - I.sWeight[I.idx3(j, from, r)];
                                    m2.dSb[r] = m1.dSb[r] + I.sWeight[I.idx3(j, to, r)];
                                }
                                out.push_back(m2);
                            }
                        }
                    };
                    addSide(A, a, b, sa);
                    // Direct construction for B avoids reordering dLa/dLb.
                    sb.clear(); sb.emplace_back();
                    for (int x = 0; x < (int)B.size(); ++x) {
                        int i = B[x];
                        SubMove m1;
                        m1.i1 = i; m1.cnt = 1;
                        for (int r = 0; r < nRes; ++r) {
                            m1.dLa[r] =  I.dWeight[I.idx3(i, a, r)];
                            m1.dLb[r] = -I.dWeight[I.idx3(i, b, r)];
                            m1.dSa[r] =  I.sWeight[I.idx3(i, a, r)];
                            m1.dSb[r] = -I.sWeight[I.idx3(i, b, r)];
                        }
                        sb.push_back(m1);
                        for (int y = x + 1; y < (int)B.size(); ++y) {
                            int j = B[y];
                            SubMove m2;
                            m2.i1 = i; m2.i2 = j; m2.cnt = 2;
                            for (int r = 0; r < nRes; ++r) {
                                m2.dLa[r] = m1.dLa[r] + I.dWeight[I.idx3(j, a, r)];
                                m2.dLb[r] = m1.dLb[r] - I.dWeight[I.idx3(j, b, r)];
                                m2.dSa[r] = m1.dSa[r] + I.sWeight[I.idx3(j, a, r)];
                                m2.dSb[r] = m1.dSb[r] - I.sWeight[I.idx3(j, b, r)];
                            }
                            sb.push_back(m2);
                        }
                    }
                    double otherObj = 0.0, otherViol = 0.0;
                    std::array<double, MAX_RES> otherMax{};
                    for (int r = 0; r < nRes; ++r) otherMax[r] = I.maxLb[r];
                    for (int c = 0; c < nBins; ++c) {
                        if (c == a || c == b) continue;
                        for (int r = 0; r < nRes; ++r) {
                            int k = c * nRes + r;
                            double v = deficit_value(I, c, r, s.load[k]);
                            otherObj += I.defObj[k] * v;
                            if (v > otherMax[r]) otherMax[r] = v;
                            if (I.hasSupply[k]) {
                                double ex = s.sload[k] - I.supplyCap[k];
                                if (ex > 0.0) otherViol += ex;
                            }
                        }
                    }

                    for (const auto& xsa : sa) {
                        for (const auto& xsb : sb) {
                            if (xsa.cnt == 0 && xsb.cnt == 0) continue;
                            if ((int)A.size() <= 2 && (int)B.size() <= 2 &&
                                xsa.cnt == (int)A.size() && xsb.cnt == (int)B.size()) continue;
                            std::array<double, MAX_RES> la{}, lb{}, sla{}, slb{}, mx{};
                            for (int r = 0; r < nRes; ++r) {
                                la[r] = s.load[a * nRes + r] + xsa.dLa[r] + xsb.dLa[r];
                                lb[r] = s.load[b * nRes + r] + xsa.dLb[r] + xsb.dLb[r];
                                sla[r] = s.sload[a * nRes + r] + xsa.dSa[r] + xsb.dSa[r];
                                slb[r] = s.sload[b * nRes + r] + xsa.dSb[r] + xsb.dSb[r];
                                mx[r] = otherMax[r];
                            }
                            double obj = otherObj, viol = otherViol;
                            for (int r = 0; r < nRes; ++r) {
                                int ka = a * nRes + r, kb = b * nRes + r;
                                double da = deficit_value(I, a, r, la[r]);
                                double db = deficit_value(I, b, r, lb[r]);
                                obj += I.defObj[ka] * da + I.defObj[kb] * db;
                                if (da > mx[r]) mx[r] = da;
                                if (db > mx[r]) mx[r] = db;
                                if (I.hasSupply[ka]) {
                                    double ex = sla[r] - I.supplyCap[ka];
                                    if (ex > 0.0) viol += ex;
                                }
                                if (I.hasSupply[kb]) {
                                    double ex = slb[r] - I.supplyCap[kb];
                                    if (ex > 0.0) viol += ex;
                                }
                            }
                            for (int r = 0; r < nRes; ++r) {
                                double mv = std::min(I.maxUb[r], std::max(I.maxLb[r], mx[r]));
                                obj += I.maxObj[r] * mv;
                            }
                            double sc = obj + penalty * viol;
                            if (sc - curScore < bestDelta) {
                                bestDelta = sc - curScore;
                                ba = a; bb = b;
                                bia1 = xsa.i1; bia2 = xsa.i2;
                                bib1 = xsb.i1; bib2 = xsb.i2;
                            }
                        }
                    }
                }
            }
            if (ba < 0) break;
            if (bia1 >= 0) s.x[bia1] = bb;
            if (bia2 >= 0) s.x[bia2] = bb;
            if (bib1 >= 0) s.x[bib1] = ba;
            if (bib2 >= 0) s.x[bib2] = ba;
            setState(s);
            any = true;
        }
        return any;
    }

    Solution constructGreedy(int mode, double noise = 0.0) {
        Solution s;
        s.x.assign(nItems, 0);
        vector<double> L(nBR, 0.0), S(nBR, 0.0);
        vector<int> order(nItems);
        std::iota(order.begin(), order.end(), 0);
        auto sumW = [&](int i) {
            double z = 0.0;
            for (int r = 0; r < nRes; ++r) z += std::abs(I.dWeight[I.idx3(i, 0, r)]);
            return z;
        };
        auto maxW = [&](int i) {
            double z = 0.0;
            for (int r = 0; r < nRes; ++r) z = std::max(z, std::abs(I.dWeight[I.idx3(i, 0, r)]));
            return z;
        };
        if (mode == 0) {
            std::sort(order.begin(), order.end(), [&](int a, int b) { return sumW(a) > sumW(b); });
        } else if (mode == 1) {
            std::sort(order.begin(), order.end(), [&](int a, int b) { return maxW(a) > maxW(b); });
        } else {
            std::shuffle(order.begin(), order.end(), rng);
        }
        std::uniform_real_distribution<double> U(0.0, 1.0);
        for (int i : order) {
            double bestSc = INF;
            int bestB = 0;
            for (int b = 0; b < nBins; ++b) {
                if (I.placeVar[i][b] < 0) continue;
                for (int r = 0; r < nRes; ++r) {
                    L[b * nRes + r] += I.dWeight[I.idx3(i, b, r)];
                    S[b * nRes + r] += I.sWeight[I.idx3(i, b, r)];
                }
                double sc = scoreFromLoads(L, S) + noise * U(rng);
                for (int r = 0; r < nRes; ++r) {
                    L[b * nRes + r] -= I.dWeight[I.idx3(i, b, r)];
                    S[b * nRes + r] -= I.sWeight[I.idx3(i, b, r)];
                }
                if (sc < bestSc) { bestSc = sc; bestB = b; }
            }
            s.x[i] = bestB;
            for (int r = 0; r < nRes; ++r) {
                L[bestB * nRes + r] += I.dWeight[I.idx3(i, bestB, r)];
                S[bestB * nRes + r] += I.sWeight[I.idx3(i, bestB, r)];
            }
        }
        setState(s);
        return s;
    }

    // A compact fallback simulated-annealing search over the exact objective.
    Solution runGeneral(std::chrono::steady_clock::time_point deadline) {
        Solution best;
        best.score = INF;
        auto start = std::chrono::steady_clock::now();
        double total = std::chrono::duration<double>(deadline - start).count();
        int initialStarts = (total > 20.0) ? 12 : 4;
        for (int t = 0; t < initialStarts; ++t) {
            if (deadline_passed(deadline)) break;
            Solution s = constructGreedy(t % 3, t < 4 ? 0.0 : 0.01);
            localDescent(s, 80, deadline);
            if (s.score < best.score) best = s;
        }
        if (best.x.empty()) {
            best = constructGreedy(0, 0.0);
            localDescent(best, 200, deadline);
        }
        int cycles = 0;
        while (!deadline_passed(deadline)) {
            Solution cur = best;
            double t0 = 0.15 / (1.0 + 0.5 * (cycles % 5));
            double t1 = 1e-8;
            long long steps = 200000;
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::uniform_int_distribution<int> UI(0, nItems - 1);
            for (long long step = 0; step < steps; ++step) {
                if ((step & 4095) == 0 && deadline_passed(deadline)) break;
                double T = t0 * std::pow(t1 / t0, (double)step / (double)steps);
                int i = UI(rng);
                if (U(rng) < 0.55) {
                    int j = UI(rng);
                    if (i == j || cur.x[i] == cur.x[j]) continue;
                    double old = cur.score;
                    applySwapLoads(cur, i, j);
                    double ns = scoreFromLoads(cur.load, cur.sload);
                    cur.score = ns;
                    if (ns <= old || U(rng) < std::exp(-(ns - old) / T)) {
                        if (ns < best.score - 1e-13) {
                            best = cur;
                            setState(best);
                        }
                    } else {
                        applySwapLoads(cur, i, j);
                        cur.score = old;
                    }
                } else {
                    int a = cur.x[i];
                    int b = (a + 1 + (int)(rng() % std::max(1, nBins - 1))) % nBins;
                    if (b == a || I.placeVar[i][b] < 0) continue;
                    double old = cur.score;
                    applyMoveLoads(cur, i, b);
                    double ns = scoreFromLoads(cur.load, cur.sload);
                    cur.score = ns;
                    if (ns <= old || U(rng) < std::exp(-(ns - old) / T)) {
                        if (ns < best.score - 1e-13) {
                            best = cur;
                            setState(best);
                        }
                    } else {
                        applyMoveLoads(cur, i, a);
                        cur.score = old;
                    }
                }
            }
            localDescent(best, 30, deadline);
            ++cycles;
        }
        return best;
    }
};

