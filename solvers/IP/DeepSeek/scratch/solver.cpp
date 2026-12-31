#include "model.hpp"
#include "optimizer.hpp"
#include "fluid.hpp"
#include "partition.hpp"

#include <chrono>
#include <ctime>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <unistd.h>

static double monotonic_now() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static string json_escape(const string& s) {
    string out;
    out.reserve(s.size() + 4);
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", (unsigned)c);
                    out += buf;
                } else {
                    out.push_back((char)c);
                }
        }
    }
    return out;
}

static bool validate_assignment(const Instance& I, const vector<int>& x, double tol = 1e-7) {
    if ((int)x.size() != I.nItems) return false;
    vector<double> L(I.nBR, 0.0), SL(I.nBR, 0.0);
    for (int i = 0; i < I.nItems; ++i) {
        int b = x[i];
        if (b < 0 || b >= I.nBins || I.placeVar[i][b] < 0) return false;
        for (int r = 0; r < I.nRes; ++r) {
            L[I.idx2(b, r)] += I.dWeight[I.idx3(i, b, r)];
            SL[I.idx2(b, r)] += I.sWeight[I.idx3(i, b, r)];
        }
    }
    for (int b = 0; b < I.nBins; ++b) {
        for (int r = 0; r < I.nRes; ++r) {
            if (I.hasSupply[I.idx2(b, r)] && SL[I.idx2(b, r)] > I.supplyCap[I.idx2(b, r)] + tol) {
                return false;
            }
        }
    }
    return true;
}

static void write_solution_atomic(const Instance& I, const vector<int>& x,
                                  const string& outPath) {
    vector<double> L(I.nBR, 0.0);
    for (int i = 0; i < I.nItems; ++i) {
        int b = x[i];
        for (int r = 0; r < I.nRes; ++r) L[I.idx2(b, r)] += I.dWeight[I.idx3(i, b, r)];
    }
    vector<double> dv(I.nBR, 0.0), mv(I.nRes, 0.0);
    for (int b = 0; b < I.nBins; ++b) {
        for (int r = 0; r < I.nRes; ++r) {
            int k = I.idx2(b, r);
            double v = deficit_value(I, b, r, L[k]);
            // Repair any last-bit roundoff in the inequality direction.
            double rowS = L[k] + I.defCoeff[k] * v;
            if (rowS < I.target[k] - 1e-12) {
                double a = I.defCoeff[k];
                if (std::abs(a) > 1e-15) v = std::min(I.defUb[k], v + (I.target[k] - rowS) / a + 1e-12);
            }
            dv[k] = v;
            mv[r] = std::max(mv[r], v);
        }
    }
    for (int r = 0; r < I.nRes; ++r) {
        mv[r] = std::max(I.maxLb[r], std::min(I.maxUb[r], mv[r]));
    }

    static int serial = 0;
    string tmp = outPath + ".tmp." + std::to_string((long long)::getpid()) + "." +
                 std::to_string(++serial);
    {
        std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
        if (!out) {
            std::cerr << "Cannot write temporary output\n";
            std::exit(4);
        }
        out << std::setprecision(17);
        out << "{";
        bool first = true;
        auto put = [&](const string& name, double value) {
            if (!std::isfinite(value)) return;
            if (!first) out << ",";
            first = false;
            out << "\"" << json_escape(name) << "\":" << value;
        };
        for (int i = 0; i < I.nItems; ++i) {
            int vid = I.placeVar[i][x[i]];
            if (vid >= 0) put(I.M.vars[vid].name, 1.0);
        }
        for (int b = 0; b < I.nBins; ++b) {
            for (int r = 0; r < I.nRes; ++r) {
                int k = I.idx2(b, r);
                int vid = I.defVar[k];
                if (vid >= 0 && dv[k] > 0.0) put(I.M.vars[vid].name, dv[k]);
            }
        }
        for (int r = 0; r < I.nRes; ++r) {
            int vid = I.maxVar[r];
            if (vid >= 0 && mv[r] > 0.0) put(I.M.vars[vid].name, mv[r]);
        }
        out << "}\n";
        out.flush();
        if (!out) {
            std::cerr << "Failed writing temporary output\n";
            std::exit(4);
        }
    }
    std::error_code ec;
    std::filesystem::rename(tmp, outPath, ec);
    if (ec) {
        std::remove(outPath.c_str());
        if (std::rename(tmp.c_str(), outPath.c_str()) != 0) {
            std::cerr << "Failed to replace output atomically\n";
            std::exit(4);
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: solver INPUT_DIR OUTPUT_JSON [TOOL]\n";
        return 2;
    }
    auto programStart = std::chrono::steady_clock::now();
    string inputDir = argv[1];
    string outPath = argv[2];
    string mpsPath = inputDir;
    if (!mpsPath.empty() && mpsPath.back() != '/') mpsPath.push_back('/');
    mpsPath += "model.mps";

    double now = monotonic_now();
    double budget = 294.0;
    const char* envDeadline = std::getenv("MEB_CASE_DEADLINE");
    const char* envTime = std::getenv("MEB_SOLVER_SECONDS");
    if (envTime) {
        budget = std::strtod(envTime, nullptr);
    } else if (envDeadline) {
        double deadline = std::strtod(envDeadline, nullptr);
        budget = deadline - now - 3.0;
    }
    if (!(budget > 0.5)) budget = 0.5;
    auto overallDeadline = programStart +
        std::chrono::duration_cast<std::chrono::steady_clock::duration>(
            std::chrono::duration<double>(budget));

    Instance I = extract_instance(parse_mps(mpsPath));
    Optimizer opt(I, 0x6a09e667f3bcc909ULL);
    StructuredInfo SI = build_structured_info(I);
    vector<int> bestX;
    Solution bestSol;
    bestSol.score = INF;
    bool haveBest = false;
    int bestRecordIdx = 0;

    auto consider = [&](vector<int> x, bool polish) -> bool {
        if (!validate_assignment(I, x)) return false;
        vector<int> prePolishX = x;
        Solution s;
        s.x = std::move(x);
        opt.setState(s);
        if (!haveBest || s.score < bestSol.score - 1e-12) {
            if (polish) {
                auto localEnd = std::min(overallDeadline,
                    std::chrono::steady_clock::now() + std::chrono::seconds(2));
                opt.localDescent(s, 12, localEnd);
                auto pairEnd = std::min(overallDeadline,
                    std::chrono::steady_clock::now() + std::chrono::seconds(3));
                opt.pairMoveDescent(s, 4, pairEnd);
                if (!validate_assignment(I, s.x)) {
                    s = Solution{};
                    s.x = std::move(prePolishX);
                    opt.setState(s);
                }
            }
            bestSol = std::move(s);
            bestX = bestSol.x;
            haveBest = true;
            write_solution_atomic(I, bestX, outPath);
            return true;
        }
        return false;
    };

    // Write an immediately feasible checkpoint so a valid answer always exists.
    {
        Solution early = opt.constructGreedy(0, 0.0);
        consider(std::move(early.x), false);
    }

    if (SI.ok) {
        double remaining = std::chrono::duration<double>(overallDeadline - std::chrono::steady_clock::now()).count();
        double fluidSeconds = std::min(40.0, std::max(4.0, remaining * 0.18));
        auto fluidDeadline = std::min(overallDeadline,
            std::chrono::steady_clock::now() +
                std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                    std::chrono::duration<double>(fluidSeconds)));
        FluidOptimizer fluid(I, SI, 0xbb67ae8584caa73bULL);
        vector<FluidRecord> records = fluid.run(fluidDeadline);
        const bool debug = std::getenv("SOLVER_DEBUG") != nullptr;
        if (debug && !records.empty()) {
            std::cerr << "fluid_records=" << records.size() << " best=" << std::setprecision(12)
                      << records.front().obj
                      << " elapsed=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - programStart).count()
                      << "\n";
        }

        PartitionOptimizer part(I, SI, opt, 0x3c6ef372fe94f82bULL);
        auto runWeightedPolish = [&](vector<int>& vx, int passes, double capSeconds) {
            if (I.nRes != 3) return;
            double rem = std::chrono::duration<double>(
                overallDeadline - std::chrono::steady_clock::now()).count();
            if (rem < 4.0) return;
            double use = std::min(capSeconds, rem - 2.0);
            auto wdl = std::min(overallDeadline,
                std::chrono::steady_clock::now() +
                    std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                        std::chrono::duration<double>(std::max(1.0, use))));
            part.weightedPolish(vx, wdl, passes);
        };
        if (!records.empty()) {
            // A fast, always-feasible checkpoint before the more expensive partitioning phase.
            vector<int> initial = part.initialSolution(records.front(), 0);
            bool initialFeasible = validate_assignment(I, initial);
            consider(std::move(initial), false);

            if (!initialFeasible) {
                // The structured checkpoint violated a supply constraint; leave the
                // remaining budget for the general feasible optimizer.
            } else if (I.nRes != 3) {
                // The fluid decomposition is dimension-independent.  Without the
                // 3-D MITM partitioner, use randomized target-greedy partitions and
                // the generic local optimizer for the remaining time.
                int iteration = 0;
                while (std::chrono::steady_clock::now() < overallDeadline) {
                    const FluidRecord& rec = records[(iteration / 3) % records.size()];
                    vector<int> gx = part.initialSolution(rec, iteration % 3);
                    consider(std::move(gx), true);
                    ++iteration;
                }
            } else {
            double firstSlice = std::min(75.0,
                std::max(8.0, std::chrono::duration<double>(overallDeadline - std::chrono::steady_clock::now()).count() * 0.45));
            auto d1 = std::min(overallDeadline,
                std::chrono::steady_clock::now() +
                    std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                        std::chrono::duration<double>(firstSlice)));
            PartitionResult pr = part.build(records.front(), d1, 0, 12);
            runWeightedPolish(pr.x, 3, 18.0);
            {
                Solution polished;
                polished.x = pr.x;
                opt.setState(polished);
                pr.actual = polished.objective;
            }
            if (debug) {
                std::cerr << "cand0 fluid=" << records.front().obj << " actual=" << pr.actual
                          << " dev=" << pr.maxDev << " passes=" << pr.passes
                          << " elapsed=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - programStart).count()
                          << "\n";
            }
            double beforePr = haveBest ? bestSol.objective : INF;
            consider(std::move(pr.x), true);
            if (haveBest && bestSol.objective < beforePr - 1e-12) bestRecordIdx = 0;

            // Evaluate other near-optimal fluid allocations whose lower bound is still promising.
            for (size_t ri = 1; ri < records.size(); ++ri) {
                if (records[ri].obj >= bestSol.objective - 1e-9) break;
                double rem = std::chrono::duration<double>(overallDeadline - std::chrono::steady_clock::now()).count();
                if (rem < 9.0) break;
                int left = (int)std::min<size_t>(records.size() - ri, 6);
                double slice = std::min(28.0, std::max(6.0, (rem - 12.0) / (double)left));
                auto dr = std::min(overallDeadline,
                    std::chrono::steady_clock::now() +
                        std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                            std::chrono::duration<double>(slice)));
                PartitionResult other = part.build(records[ri], dr, (int)(ri % 3), 10);
                runWeightedPolish(other.x, 2, 8.0);
                {
                    Solution polished;
                    polished.x = other.x;
                    opt.setState(polished);
                    other.actual = polished.objective;
                }
                if (debug) {
                    std::cerr << "cand" << ri << " fluid=" << records[ri].obj << " actual=" << other.actual
                              << " dev=" << other.maxDev << " passes=" << other.passes
                              << " elapsed=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - programStart).count()
                              << "\n";
                }
                double beforeOther = haveBest ? bestSol.objective : INF;
                consider(std::move(other.x), true);
                if (haveBest && bestSol.objective < beforeOther - 1e-12) bestRecordIdx = (int)ri;
            }

            // Spend the remaining time on additional random initial partitions of the best
            // fluid allocation (and occasionally another record that can still beat the incumbent).
            int restart = 0;
            while (std::chrono::steady_clock::now() < overallDeadline) {
                double rem = std::chrono::duration<double>(overallDeadline - std::chrono::steady_clock::now()).count();
                if (rem < 3.0) break;
                vector<int> eligible;
                for (int ri = 0; ri < (int)records.size(); ++ri) {
                    if (records[ri].obj < bestSol.objective - 1e-9) eligible.push_back(ri);
                }
                if (eligible.empty()) eligible.push_back(bestRecordIdx);
                int chosen = eligible.front();
                if (eligible.size() > 1 && (restart % 3) == 2) {
                    chosen = eligible[(restart / 3) % eligible.size()];
                }
                const FluidRecord* rec = &records[chosen];
                double slice = std::min(34.0, std::max(4.0, rem - 5.0));
                auto dr = std::min(overallDeadline,
                    std::chrono::steady_clock::now() +
                        std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                            std::chrono::duration<double>(slice)));
                PartitionResult again = part.build(*rec, dr, restart % 3, 12);
                runWeightedPolish(again.x, 2, 8.0);
                {
                    Solution polished;
                    polished.x = again.x;
                    opt.setState(polished);
                    again.actual = polished.objective;
                }
                if (debug) {
                    std::cerr << "restart" << restart << " actual=" << again.actual
                              << " dev=" << again.maxDev << " passes=" << again.passes
                              << " elapsed=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - programStart).count()
                              << "\n";
                }
                double beforeAgain = haveBest ? bestSol.objective : INF;
                consider(std::move(again.x), true);
                if (haveBest && bestSol.objective < beforeAgain - 1e-12) bestRecordIdx = chosen;
                ++restart;
            }
            }
        } else {
            Solution init = opt.constructGreedy(0, 0.0);
            consider(std::move(init.x), false);
        }
    }

    if ((!SI.ok || !haveBest) &&
        overallDeadline > std::chrono::steady_clock::now() + std::chrono::seconds(1)) {
        Solution gen = opt.runGeneral(overallDeadline);
        if (validate_assignment(I, gen.x)) consider(std::move(gen.x), false);
    }

    if (!haveBest) {
        Solution gen = opt.constructGreedy(0, 0.0);
        opt.localDescent(gen, 100);
        bestX = gen.x;
        write_solution_atomic(I, bestX, outPath);
    }

    const char* dbg = std::getenv("SOLVER_DEBUG");
    if (dbg) {
        Solution finalSol;
        finalSol.x = bestX;
        opt.setState(finalSol);
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - programStart).count();
        std::cerr << std::setprecision(12) << "obj=" << finalSol.objective
                  << " D=" << finalSol.sumDef << " M=" << finalSol.maxDefSum
                  << " viol=" << finalSol.violation << " time=" << elapsed << "\n";
    }
    return 0;
}

