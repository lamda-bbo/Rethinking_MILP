#pragma once

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using std::string;
using std::vector;

static constexpr double INF = 1e100;
static constexpr int MAX_RES = 8;

struct MpsRow {
    string name;
    char type = 'L';
    double rhs = 0.0;
    vector<std::pair<int, double>> cols;
};

struct MpsVar {
    string name;
    double lb = 0.0;
    double ub = INF;
    double obj = 0.0;
    bool integer = false;
    vector<std::pair<int, double>> rows;
};

struct MpsModel {
    string name;
    vector<MpsRow> rows;
    vector<MpsVar> vars;
    std::unordered_map<string, int> row_id;
    std::unordered_map<string, int> var_id;

    int getVar(const string& s) {
        auto it = var_id.find(s);
        if (it != var_id.end()) return it->second;
        int id = (int)vars.size();
        var_id.emplace(s, id);
        vars.push_back(MpsVar{});
        vars.back().name = s;
        return id;
    }
};

static inline vector<string> split_ws(const string& line) {
    vector<string> out;
    size_t p = 0;
    const size_t n = line.size();
    while (p < n) {
        while (p < n && std::isspace((unsigned char)line[p])) ++p;
        if (p >= n) break;
        size_t q = p;
        while (q < n && !std::isspace((unsigned char)line[q])) ++q;
        out.emplace_back(line.substr(p, q - p));
        p = q;
    }
    return out;
}

static inline double parse_num(const string& s) {
    return std::strtod(s.c_str(), nullptr);
}

static MpsModel parse_mps(const string& path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Cannot open MPS file: " << path << "\n";
        std::exit(2);
    }
    MpsModel M;
    string line, section, rhsName, boundsName;
    bool inInteger = false;
    bool gotRhs = false, gotBounds = false;
    int objectiveRow = -1;

    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '*') continue;
        if (!std::isspace((unsigned char)line[0])) {
            auto t = split_ws(line);
            if (t.empty()) continue;
            section = t[0];
            if (section == "NAME" && t.size() >= 2) M.name = t[1];
            if (section == "ENDATA") break;
            continue;
        }
        auto t = split_ws(line);
        if (t.empty()) continue;

        if (section == "ROWS") {
            if (t.size() >= 2) {
                int id = (int)M.rows.size();
                M.row_id[t[1]] = id;
                M.rows.push_back(MpsRow{t[1], t[0][0], 0.0, {}});
                if (t[0][0] == 'N' && objectiveRow < 0) objectiveRow = id;
            }
        } else if (section == "COLUMNS") {
            if (t.size() >= 2 &&
                (t[0].find("MARKER") != string::npos || t[1].find("MARKER") != string::npos)) {
                for (const auto& s : t) {
                    if (s.find("INTORG") != string::npos) inInteger = true;
                    if (s.find("INTEND") != string::npos) inInteger = false;
                }
                continue;
            }
            if (t.size() < 3) continue;
            int vid = M.getVar(t[0]);
            if (inInteger) M.vars[vid].integer = true;
            for (size_t k = 1; k + 1 < t.size(); k += 2) {
                auto rit = M.row_id.find(t[k]);
                if (rit == M.row_id.end()) continue;
                int rid = rit->second;
                double v = parse_num(t[k + 1]);
                if (rid == objectiveRow) {
                    M.vars[vid].obj += v;
                } else {
                    M.rows[rid].cols.emplace_back(vid, v);
                    M.vars[vid].rows.emplace_back(rid, v);
                }
            }
        } else if (section == "RHS") {
            if (t.size() < 3) continue;
            if (!gotRhs) { rhsName = t[0]; gotRhs = true; }
            if (t[0] != rhsName) continue;
            for (size_t k = 1; k + 1 < t.size(); k += 2) {
                auto rit = M.row_id.find(t[k]);
                if (rit != M.row_id.end()) M.rows[rit->second].rhs = parse_num(t[k + 1]);
            }
        } else if (section == "RANGES") {
            // The benchmark family has no ranged rows.  Keep parsing intact if present.
            continue;
        } else if (section == "BOUNDS") {
            if (t.size() < 3) continue;
            if (!gotBounds) { boundsName = t[1]; gotBounds = true; }
            if (t[1] != boundsName) continue;
            int vid = M.getVar(t[2]);
            double val = (t.size() >= 4) ? parse_num(t[3]) : 0.0;
            const string& ty = t[0];
            if (ty == "BV") {
                M.vars[vid].lb = 0.0; M.vars[vid].ub = 1.0; M.vars[vid].integer = true;
            } else if (ty == "LO") {
                M.vars[vid].lb = val;
            } else if (ty == "UP") {
                M.vars[vid].ub = val;
            } else if (ty == "FX") {
                M.vars[vid].lb = val; M.vars[vid].ub = val;
            } else if (ty == "FR") {
                M.vars[vid].lb = -INF; M.vars[vid].ub = INF;
            } else if (ty == "LI") {
                M.vars[vid].lb = val; M.vars[vid].integer = true;
            } else if (ty == "UI") {
                M.vars[vid].ub = val; M.vars[vid].integer = true;
            } else if (ty == "MI") {
                M.vars[vid].lb = -INF;
            } else if (ty == "PL") {
                M.vars[vid].ub = INF;
            }
        }
    }
    return M;
}

static bool parse_prefix_ints(const string& s, const string& prefix, vector<int>& vals) {
    if (s.size() <= prefix.size() || s.compare(0, prefix.size(), prefix) != 0) return false;
    size_t p = prefix.size();
    vals.clear();
    while (p < s.size()) {
        if (!std::isdigit((unsigned char)s[p])) return false;
        int v = 0;
        while (p < s.size() && std::isdigit((unsigned char)s[p])) {
            v = v * 10 + (s[p] - '0');
            ++p;
        }
        vals.push_back(v);
        if (p == s.size()) break;
        if (s[p] != '_') return false;
        ++p;
        if (p == s.size()) return false;
    }
    return !vals.empty();
}

struct Instance {
    MpsModel M;
    int nItems = 0;
    int nBins = 0;
    int nRes = 0;

    vector<vector<int>> placeVar;
    vector<double> dWeight;   // (item, bin, resource)
    vector<double> sWeight;   // (item, bin, resource)
    vector<char> hasSupply;   // (bin, resource)
    vector<double> target;    // (bin, resource)
    vector<double> supplyCap; // (bin, resource)
    vector<double> defCoeff;  // coefficient of deficit variable in its row
    vector<int> defVar;       // (bin, resource)
    vector<int> maxVar;       // resource
    vector<double> defObj;    // (bin, resource)
    vector<double> maxObj;    // resource
    vector<double> defLb, defUb, maxLb, maxUb;
    vector<int> copiesRow;

    int nBR = 0;
    bool binIndependent = true;
    bool standardAux = true;

    inline int idx3(int i, int b, int r) const { return (i * nBins + b) * nRes + r; }
    inline int idx2(int b, int r) const { return b * nRes + r; }
};

static Instance extract_instance(MpsModel&& M) {
    Instance I;
    I.M = std::move(M);

    int maxI = -1, maxB = -1, maxR = -1;
    vector<int> q;
    for (int vid = 0; vid < (int)I.M.vars.size(); ++vid) {
        if (parse_prefix_ints(I.M.vars[vid].name, "place_", q) && q.size() == 2) {
            maxI = std::max(maxI, q[0]);
            maxB = std::max(maxB, q[1]);
        }
    }
    for (const auto& row : I.M.rows) {
        if (parse_prefix_ints(row.name, "deficit_ct_", q) && q.size() == 2) {
            maxB = std::max(maxB, q[0]); maxR = std::max(maxR, q[1]);
        } else if (parse_prefix_ints(row.name, "supply_ct_", q) && q.size() == 2) {
            maxB = std::max(maxB, q[0]); maxR = std::max(maxR, q[1]);
        } else if (parse_prefix_ints(row.name, "max_deficit_ct_", q) && q.size() == 2) {
            maxB = std::max(maxB, q[0]); maxR = std::max(maxR, q[1]);
        } else if (parse_prefix_ints(row.name, "copies_ct_", q) && q.size() == 1) {
            maxI = std::max(maxI, q[0]);
        }
    }
    if (maxI < 0 || maxB < 0 || maxR < 0) {
        std::cerr << "Unsupported MPS structure\n";
        std::exit(3);
    }
    I.nItems = maxI + 1;
    I.nBins = maxB + 1;
    I.nRes = maxR + 1;
    I.nBR = I.nBins * I.nRes;

    I.placeVar.assign(I.nItems, vector<int>(I.nBins, -1));
    auto decodePlace = [&](int vid, int& ii, int& bb) -> bool {
        vector<int> z;
        if (!parse_prefix_ints(I.M.vars[vid].name, "place_", z) || z.size() != 2) return false;
        ii = z[0]; bb = z[1];
        return ii >= 0 && ii < I.nItems && bb >= 0 && bb < I.nBins;
    };
    for (int vid = 0; vid < (int)I.M.vars.size(); ++vid) {
        int i, b;
        if (decodePlace(vid, i, b)) I.placeVar[i][b] = vid;
    }

    I.dWeight.assign((size_t)I.nItems * I.nBR, 0.0);
    I.sWeight.assign((size_t)I.nItems * I.nBR, 0.0);
    I.hasSupply.assign(I.nBR, 0);
    I.target.assign(I.nBR, 0.0);
    I.supplyCap.assign(I.nBR, 0.0);
    I.defCoeff.assign(I.nBR, 1.0);
    I.defVar.assign(I.nBR, -1);
    I.maxVar.assign(I.nRes, -1);
    I.defObj.assign(I.nBR, 0.0);
    I.maxObj.assign(I.nRes, 0.0);
    I.defLb.assign(I.nBR, 0.0);
    I.defUb.assign(I.nBR, INF);
    I.maxLb.assign(I.nRes, 0.0);
    I.maxUb.assign(I.nRes, INF);
    I.copiesRow.assign(I.nItems, -1);

    for (int rid = 0; rid < (int)I.M.rows.size(); ++rid) {
        const auto& row = I.M.rows[rid];
        vector<int> z;
        if (parse_prefix_ints(row.name, "copies_ct_", z) && z.size() == 1 && z[0] < I.nItems) {
            I.copiesRow[z[0]] = rid;
        } else if (parse_prefix_ints(row.name, "supply_ct_", z) && z.size() == 2 &&
                   z[0] < I.nBins && z[1] < I.nRes) {
            int k = I.idx2(z[0], z[1]);
            I.hasSupply[k] = 1;
            I.supplyCap[k] = row.rhs;
            for (auto [vid, val] : row.cols) {
                int i, b;
                if (decodePlace(vid, i, b)) I.sWeight[I.idx3(i, b, z[1])] += val;
            }
        } else if (parse_prefix_ints(row.name, "deficit_ct_", z) && z.size() == 2 &&
                   z[0] < I.nBins && z[1] < I.nRes) {
            int b = z[0], r = z[1], k = I.idx2(b, r);
            I.target[k] = row.rhs;
            for (auto [vid, val] : row.cols) {
                int i, bb;
                if (decodePlace(vid, i, bb)) {
                    if (bb == b) I.dWeight[I.idx3(i, b, r)] += val;
                } else {
                    I.defCoeff[k] = val;
                    I.defVar[k] = vid;
                }
            }
        } else if (parse_prefix_ints(row.name, "max_deficit_ct_", z) && z.size() == 2 &&
                   z[0] < I.nBins && z[1] < I.nRes) {
            int r = z[1];
            for (auto [vid, val] : row.cols) {
                vector<int> w;
                if (parse_prefix_ints(I.M.vars[vid].name, "max_deficit_", w) && w.size() == 1) {
                    I.maxVar[r] = vid;
                    if (std::abs(val - 1.0) > 1e-9) I.standardAux = false;
                } else {
                    if (std::abs(val + 1.0) > 1e-9) I.standardAux = false;
                }
            }
        }
    }

    for (int b = 0; b < I.nBins; ++b) {
        for (int r = 0; r < I.nRes; ++r) {
            int k = I.idx2(b, r);
            int dv = I.defVar[k];
            if (dv < 0) {
                I.standardAux = false;
            } else {
                I.defObj[k] = I.M.vars[dv].obj;
                I.defLb[k] = I.M.vars[dv].lb;
                I.defUb[k] = I.M.vars[dv].ub;
                if (std::abs(I.defCoeff[k] - 1.0) > 1e-9 || std::abs(I.defLb[k]) > 1e-9) {
                    I.standardAux = false;
                }
            }
        }
    }
    for (int r = 0; r < I.nRes; ++r) {
        int mv = I.maxVar[r];
        if (mv < 0) {
            I.standardAux = false;
        } else {
            I.maxObj[r] = I.M.vars[mv].obj;
            I.maxLb[r] = I.M.vars[mv].lb;
            I.maxUb[r] = I.M.vars[mv].ub;
            if (std::abs(I.maxLb[r]) > 1e-9) I.standardAux = false;
        }
    }

    for (int i = 0; i < I.nItems; ++i) {
        for (int r = 0; r < I.nRes; ++r) {
            double ref = I.dWeight[I.idx3(i, 0, r)];
            for (int b = 1; b < I.nBins; ++b) {
                double v = I.dWeight[I.idx3(i, b, r)];
                if (std::abs(v - ref) > 1e-9 * (1.0 + std::abs(ref))) I.binIndependent = false;
            }
        }
    }
    return I;
}

static inline double deficit_value(const Instance& I, int b, int r, double load) {
    int k = I.idx2(b, r);
    double a = I.defCoeff[k];
    double v;
    if (std::abs(a) > 1e-15) v = (I.target[k] - load) / a;
    else v = (I.target[k] > load) ? 1e6 : 0.0;
    return std::min(I.defUb[k], std::max(I.defLb[k], v));
}

