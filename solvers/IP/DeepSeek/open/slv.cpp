#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include <unistd.h>
#include <time.h>

using namespace std;
using i64 = long long;

static constexpr i64 SCALE = 1000000000LL;
static constexpr double INF_D = 1e100;

static double mono_now() {
    timespec ts{};
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static string trim_str(const string &s) {
    size_t a = 0, b = s.size();
    while (a < b && isspace((unsigned char)s[a])) ++a;
    while (b > a && isspace((unsigned char)s[b - 1])) --b;
    return s.substr(a, b - a);
}

static vector<string> split_ws(const string &s) {
    vector<string> out;
    string cur;
    for (char c : s) {
        if (isspace((unsigned char)c)) {
            if (!cur.empty()) { out.push_back(cur); cur.clear(); }
        } else cur.push_back(c);
    }
    if (!cur.empty()) out.push_back(cur);
    return out;
}

static double parse_double(string s) {
    for (char &c : s) if (c == 'D' || c == 'd') c = 'E';
    return stod(s);
}

struct MPSModel {
    string name;
    bool maximize = false;
    int obj_row = -1;
    vector<string> row_names;
    vector<char> row_type;
    vector<double> rhs;
    vector<string> col_names;
    unordered_map<string, int> row_id, col_id;
    vector<double> obj, lb, ub;
    vector<char> integral;
    vector<vector<pair<int, double>>> col_entries;
    vector<vector<pair<int, double>>> row_entries;
    bool has_ranges = false;

    int getRow(const string &s) const {
        auto it = row_id.find(s);
        return it == row_id.end() ? -1 : it->second;
    }
    int getCol(const string &s) const {
        auto it = col_id.find(s);
        return it == col_id.end() ? -1 : it->second;
    }
    double coeff(int c, int r) const {
        double v = 0.0;
        for (auto &e : col_entries[c]) if (e.first == r) v += e.second;
        return v;
    }
};

static MPSModel parse_mps(const string &path) {
    ifstream in(path);
    if (!in) throw runtime_error("cannot open MPS file");
    MPSModel m;
    string line, section;
    string rhs_name;
    bool in_int = false;
    vector<double> col_lb, col_ub;
    vector<char> col_int;
    unordered_map<string, bool> seen_ub;
    vector<tuple<int, int, double>> entries;

    auto ensure_col = [&](const string &name) -> int {
        auto it = m.col_id.find(name);
        if (it != m.col_id.end()) return it->second;
        int id = (int)m.col_names.size();
        m.col_id[name] = id;
        m.col_names.push_back(name);
        m.obj.push_back(0.0);
        col_lb.push_back(0.0);
        col_ub.push_back(INF_D);
        col_int.push_back(in_int ? 1 : 0);
        m.col_entries.emplace_back();
        return id;
    };
    auto ensure_row = [&](const string &name, char type) -> int {
        auto it = m.row_id.find(name);
        if (it != m.row_id.end()) return it->second;
        int id = (int)m.row_names.size();
        m.row_id[name] = id;
        m.row_names.push_back(name);
        m.row_type.push_back(type);
        m.rhs.push_back(0.0);
        return id;
    };

    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        string tr = trim_str(line);
        if (tr.empty() || tr[0] == '*') continue;
        if (!line.empty() && !isspace((unsigned char)line[0])) {
            auto p = split_ws(line);
            if (p.empty()) continue;
            string key = p[0];
            if (key == "ENDATA") break;
            section = key;
            if (key == "NAME") {
                if (p.size() >= 2) m.name = p[1];
            } else if (key == "RHS") {
                if (p.size() >= 2) rhs_name = p[1];
            } else if (key == "OBJSENSE") {
                if (p.size() >= 2) {
                    string v = p[1];
                    if (v == "MAX" || v == "MAXIMIZE") m.maximize = true;
                }
            }
            continue;
        }
        auto p = split_ws(line);
        if (p.empty()) continue;
        if (section == "OBJSENSE") {
            string v = p[0];
            if (v == "MAX" || v == "MAXIMIZE") m.maximize = true;
            else if (v == "MIN" || v == "MINIMIZE") m.maximize = false;
        } else if (section == "ROWS") {
            if (p.size() < 2) continue;
            char t = p[0][0];
            int r = ensure_row(p[1], t);
            m.row_type[r] = t;
            if (t == 'N' && m.obj_row < 0) m.obj_row = r;
        } else if (section == "COLUMNS") {
            bool marker = false;
            bool intorg = false, intend = false;
            for (auto &tok : p) {
                if (tok.find("MARKER") != string::npos) marker = true;
                if (tok.find("INTORG") != string::npos) intorg = true;
                if (tok.find("INTEND") != string::npos) intend = true;
            }
            if (marker) {
                if (intorg) in_int = true;
                if (intend) in_int = false;
                continue;
            }
            if (p.size() < 3) continue;
            int c = ensure_col(p[0]);
            for (size_t j = 1; j + 1 < p.size(); j += 2) {
                int r = m.getRow(p[j]);
                if (r < 0) continue;
                double v = parse_double(p[j + 1]);
                if (r == m.obj_row) m.obj[c] += v;
                else if (m.row_type[r] != 'N') entries.emplace_back(c, r, v);
            }
        } else if (section == "RHS") {
            if (p.size() < 3) continue;
            size_t start = 0;
            if ((p.size() & 1U) != 0) {
                if (rhs_name.empty()) rhs_name = p[0];
                if (p[0] != rhs_name) continue;
                start = 1;
            }
            for (size_t j = start; j + 1 < p.size(); j += 2) {
                int r = m.getRow(p[j]);
                if (r >= 0) m.rhs[r] = parse_double(p[j + 1]);
            }
        } else if (section == "RANGES") {
            m.has_ranges = true;
        } else if (section == "BOUNDS") {
            if (p.size() < 3) continue;
            string typ = p[0];
            const string &cname = p[2];
            int c = ensure_col(cname);
            double val = (p.size() >= 4) ? parse_double(p[3]) : 0.0;
            if (typ == "BV") { col_lb[c] = 0.0; col_ub[c] = 1.0; col_int[c] = 1; seen_ub[cname] = true; }
            else if (typ == "LO") { col_lb[c] = val; }
            else if (typ == "UP") { col_ub[c] = val; seen_ub[cname] = true; }
            else if (typ == "FX") { col_lb[c] = val; col_ub[c] = val; seen_ub[cname] = true; }
            else if (typ == "FR") { col_lb[c] = -INF_D; col_ub[c] = INF_D; }
            else if (typ == "MI") { col_lb[c] = -INF_D; }
            else if (typ == "PL") { col_ub[c] = INF_D; }
            else if (typ == "LI") { col_lb[c] = val; col_int[c] = 1; }
            else if (typ == "UI") { col_ub[c] = val; col_int[c] = 1; seen_ub[cname] = true; }
            else if (typ == "SI") { col_int[c] = 1; }
        }
    }
    m.lb = col_lb;
    m.ub = col_ub;
    m.integral = col_int;
    for (int c = 0; c < (int)m.col_names.size(); ++c) {
        if (m.integral[c] && !seen_ub.count(m.col_names[c])) m.ub[c] = min(m.ub[c], 1.0);
    }
    m.row_entries.assign(m.row_names.size(), {});
    for (auto &[c, r, v] : entries) {
        m.col_entries[c].push_back({r, v});
        m.row_entries[r].push_back({c, v});
    }
    return m;
}

struct SolData {
    int n = 0, B = 0, R = 3;
    vector<array<i64, 3>> q, a;
    array<i64, 3> cap{}, target{};
    array<double, 3> wd{}, wm{};
    vector<vector<string>> place_names;
    vector<vector<string>> deficit_name;
    vector<string> max_names;
    vector<vector<int>> place_col;
    vector<vector<int>> deficit_col;
    vector<int> max_col;
    vector<array<double, 3>> qd, ad;
    array<double, 3> capd{}, targetd{};
    MPSModel *mps = nullptr;
};

static bool detect_structure(MPSModel &m, SolData &sd, string &err) {
    sd.mps = &m;
    if (m.has_ranges) { err = "RANGES not supported"; return false; }
    regex rp("^place_([0-9]+)_([0-9]+)$");
    regex rd("^deficit_([0-9]+)_([0-9]+)$");
    regex rm("^max_deficit_([0-9]+)$");
    regex rcopy("^copies_ct_([0-9]+)$");
    regex rsup("^supply_ct_([0-9]+)_([0-9]+)$");
    regex rdef("^deficit_ct_([0-9]+)_([0-9]+)$");
    regex rmax("^max_deficit_ct_([0-9]+)_([0-9]+)$");
    smatch sm;
    vector<array<int, 2>> pvars, dvars;
    vector<int> mvars;
    unordered_map<long long, int> pcols;
    set<int> item_ids, bin_ids, res_ids;
    int max_i = -1, max_b = -1, max_r = -1;
    for (int c = 0; c < (int)m.col_names.size(); ++c) {
        const string &nm = m.col_names[c];
        if (regex_match(nm, sm, rp)) {
            int i = stoi(sm[1]), b = stoi(sm[2]);
            pcols[((long long)i << 32) ^ (unsigned int)b] = c;
            pvars.push_back({i, b});
            item_ids.insert(i); bin_ids.insert(b);
            max_i = max(max_i, i); max_b = max(max_b, b);
        } else if (regex_match(nm, sm, rd)) {
            int b = stoi(sm[1]), r = stoi(sm[2]);
            dvars.push_back({b, r}); bin_ids.insert(b); res_ids.insert(r); max_r = max(max_r, r);
        } else if (regex_match(nm, sm, rm)) {
            int r = stoi(sm[1]); mvars.push_back(c); res_ids.insert(r); max_r = max(max_r, r);
        }
    }
    if (pvars.empty() || dvars.empty()) { err = "names not matched"; return false; }
    int I = max_i + 1, B = max_b + 1, R = max_r + 1;
    if (R != 3) { err = "specialized solver requires 3 resources"; return false; }
    if ((int)item_ids.size() != I || (int)bin_ids.size() != B || (int)res_ids.size() != R) { err = "noncontiguous ids"; return false; }
    if ((int)pvars.size() != I * B || (int)dvars.size() != B * R || (int)mvars.size() != R) { err = "unexpected variable counts"; return false; }
    if ((int)m.col_names.size() != I * B + B * R + R) { err = "extra variables"; return false; }
    if (m.maximize) { err = "maximize model"; return false; }
    if (m.obj_row < 0) { err = "no objective"; return false; }

    vector<int> copy_row(I, -1), max_col(R, -1);
    vector<vector<int>> sup_row(B, vector<int>(R, -1)), def_row(B, vector<int>(R, -1)), mx_row(B, vector<int>(R, -1));
    vector<vector<int>> def_col(B, vector<int>(R, -1));
    int recognized_rows = 0;
    for (int r = 0; r < (int)m.row_names.size(); ++r) {
        if (r == m.obj_row || m.row_type[r] == 'N') continue;
        const string &nm = m.row_names[r];
        if (regex_match(nm, sm, rcopy)) {
            int i = stoi(sm[1]);
            if (i < 0 || i >= I || copy_row[i] >= 0 || m.row_type[r] != 'E') { err = "bad copy row"; return false; }
            copy_row[i] = r; recognized_rows++;
        } else if (regex_match(nm, sm, rsup)) {
            int b = stoi(sm[1]), k = stoi(sm[2]);
            if (b < 0 || b >= B || k < 0 || k >= R || sup_row[b][k] >= 0 || m.row_type[r] != 'L') { err = "bad supply row"; return false; }
            sup_row[b][k] = r; recognized_rows++;
        } else if (regex_match(nm, sm, rdef)) {
            int b = stoi(sm[1]), k = stoi(sm[2]);
            if (b < 0 || b >= B || k < 0 || k >= R || def_row[b][k] >= 0 || m.row_type[r] != 'G') { err = "bad deficit row"; return false; }
            def_row[b][k] = r; recognized_rows++;
        } else if (regex_match(nm, sm, rmax)) {
            int b = stoi(sm[1]), k = stoi(sm[2]);
            if (b < 0 || b >= B || k < 0 || k >= R || mx_row[b][k] >= 0 || m.row_type[r] != 'G') { err = "bad max deficit row"; return false; }
            mx_row[b][k] = r; recognized_rows++;
        } else { err = "unrecognized row " + nm; return false; }
    }
    int nonobj_rows = 0;
    for (int r = 0; r < (int)m.row_names.size(); ++r) if (r != m.obj_row && m.row_type[r] != 'N') nonobj_rows++;
    if (recognized_rows != nonobj_rows || nonobj_rows != I + B * R * 3) { err = "row count mismatch"; return false; }
    for (int i = 0; i < I; ++i) if (copy_row[i] < 0) { err = "missing copy row"; return false; }
    for (int b = 0; b < B; ++b) for (int k = 0; k < R; ++k)
        if (sup_row[b][k] < 0 || def_row[b][k] < 0 || mx_row[b][k] < 0) { err = "missing resource row"; return false; }

    for (int c = 0; c < (int)m.col_names.size(); ++c) {
        if (regex_match(m.col_names[c], sm, rd)) {
            int b = stoi(sm[1]), k = stoi(sm[2]);
            def_col[b][k] = c;
        } else if (regex_match(m.col_names[c], sm, rm)) {
            int k = stoi(sm[1]); max_col[k] = c;
        }
    }
    for (int b = 0; b < B; ++b) for (int k = 0; k < R; ++k) if (def_col[b][k] < 0) { err = "missing deficit var"; return false; }
    for (int k = 0; k < R; ++k) if (max_col[k] < 0) { err = "missing max var"; return false; }

    sd.n = I; sd.B = B; sd.R = R;
    sd.q.assign(I, {}); sd.a.assign(I, {});
    sd.qd.assign(I, {}); sd.ad.assign(I, {});
    sd.place_names.assign(B, vector<string>(I, ""));
    sd.place_col.assign(B, vector<int>(I, -1));
    for (int b = 0; b < B; ++b) for (int i = 0; i < I; ++i) {
        auto it = pcols.find(((long long)i << 32) ^ (unsigned int)b);
        if (it == pcols.end()) { err = "missing place var"; return false; }
        int c = it->second;
        sd.place_names[b][i] = m.col_names[c];
        sd.place_col[b][i] = c;
    }

    auto close = [](double x, double y, double tol = 1e-8) { return fabs(x - y) <= tol; };
    // First item/bin establishes symmetry template.
    for (int k = 0; k < R; ++k) {
        if (m.rhs[def_row[0][k]] < 0.0) { err = "negative target"; return false; }
    }
    for (int i = 0; i < I; ++i) {
        for (int k = 0; k < R; ++k) {
            double qv = m.coeff(pcols[((long long)i << 32)], def_row[0][k]);
            double av = m.coeff(pcols[((long long)i << 32)], sup_row[0][k]);
            if (!isfinite(qv) || !isfinite(av) || qv < -1e-12 || av < -1e-12 || fabs(qv) > 1e8 || fabs(av) > 1e8) {
                err = "bad coefficient"; return false;
            }
            sd.qd[i][k] = qv; sd.ad[i][k] = av;
            sd.q[i][k] = llround(qv * SCALE); sd.a[i][k] = llround(av * SCALE);
        }
    }
    for (int b = 0; b < B; ++b) for (int k = 0; k < R; ++k) {
        double tv = m.rhs[def_row[b][k]];
        double cv = m.rhs[sup_row[b][k]];
        if (!isfinite(tv) || !isfinite(cv) || tv < -1e-12 || cv < -1e-12 || tv > 1e8 || cv > 1e8) { err = "bad rhs"; return false; }
        if (!close(tv, m.rhs[def_row[0][k]], 1e-7) || !close(cv, m.rhs[sup_row[0][k]], 1e-7)) { err = "bins not symmetric"; return false; }
        for (int i = 0; i < I; ++i) {
            double qv = m.coeff(pcols[((long long)i << 32) ^ (unsigned int)b], def_row[b][k]);
            double av = m.coeff(pcols[((long long)i << 32) ^ (unsigned int)b], sup_row[b][k]);
            if (!close(qv, sd.qd[i][k], 2e-7) || !close(av, sd.ad[i][k], 2e-7)) { err = "bin coefficients not symmetric"; return false; }
        }
    }
    for (int k = 0; k < R; ++k) {
        sd.targetd[k] = m.rhs[def_row[0][k]];
        sd.capd[k] = m.rhs[sup_row[0][k]];
        sd.target[k] = llround(sd.targetd[k] * SCALE);
        sd.cap[k] = llround(sd.capd[k] * SCALE);
    }

    sd.deficit_name.assign(B, {});
    sd.deficit_col.assign(B, vector<int>(R, -1));
    for (int b = 0; b < B; ++b) {
        sd.deficit_name[b].resize(R);
        for (int k = 0; k < R; ++k) {
            sd.deficit_name[b][k] = m.col_names[def_col[b][k]];
            sd.deficit_col[b][k] = def_col[b][k];
        }
    }
    sd.max_names.resize(R);
    sd.max_col.resize(R);
    for (int k = 0; k < R; ++k) { sd.max_names[k] = m.col_names[max_col[k]]; sd.max_col[k] = max_col[k]; }

    // Verify complete column/row semantics.
    vector<char> seen_col(m.col_names.size(), 0);
    for (int i = 0; i < I; ++i) {
        if (!close(m.rhs[copy_row[i]], 1.0, 1e-9)) { err = "bad copy rhs"; return false; }
        if ((int)m.row_entries[copy_row[i]].size() != B) { err = "bad copy row size"; return false; }
        for (auto &[c, v] : m.row_entries[copy_row[i]]) {
            if (!close(v, 1.0, 1e-9) || !regex_match(m.col_names[c], sm, rp) || stoi(sm[1]) != i) { err = "bad copy coefficient"; return false; }
        }
        for (int b = 0; b < B; ++b) {
            int c = pcols[((long long)i << 32) ^ (unsigned int)b];
            if (seen_col[c]++) { err = "duplicate place var mapping"; return false; }
            if (m.obj[c] != 0.0 || !m.integral[c] || !close(m.lb[c], 0.0, 1e-12) || !close(m.ub[c], 1.0, 1e-12)) { err = "bad place bounds/obj"; return false; }
            if ((int)m.col_entries[c].size() != 1 + 2 * R) { err = "bad place col nnz"; return false; }
            if (!close(m.coeff(c, copy_row[i]), 1.0, 1e-9)) { err = "missing copy coeff"; return false; }
            for (int k = 0; k < R; ++k) {
                if (!close(m.coeff(c, sup_row[b][k]), sd.ad[i][k], 2e-7)) { err = "supply coeff"; return false; }
                if (!close(m.coeff(c, def_row[b][k]), sd.qd[i][k], 2e-7)) { err = "deficit coeff"; return false; }
            }
        }
    }
    for (int b = 0; b < B; ++b) for (int k = 0; k < R; ++k) {
        if (m.rhs[mx_row[b][k]] != 0.0 && fabs(m.rhs[mx_row[b][k]]) > 1e-9) { err = "max row rhs"; return false; }
        if ((int)m.row_entries[sup_row[b][k]].size() != I) { err = "bad supply row size"; return false; }
        if ((int)m.row_entries[def_row[b][k]].size() != I + 1) { err = "bad deficit row size"; return false; }
        if ((int)m.row_entries[mx_row[b][k]].size() != 2) { err = "bad max row size"; return false; }
        int dc = def_col[b][k], mc = max_col[k];
        if (seen_col[dc]++) { err = "duplicate deficit var mapping"; return false; }
        if (seen_col[mc]++ && b == 0) { /* checked below */ }
        if (!close(m.coeff(dc, def_row[b][k]), 1.0, 1e-9) || !close(m.coeff(dc, mx_row[b][k]), -1.0, 1e-9)) { err = "bad deficit coeff"; return false; }
        if ((int)m.col_entries[dc].size() != 2 || m.integral[dc] || fabs(m.lb[dc]) > 1e-12 || m.ub[dc] + 1e-9 < sd.targetd[k]) { err = "bad deficit bounds/entries"; return false; }
        if (!close(m.coeff(mc, mx_row[b][k]), 1.0, 1e-9)) { err = "bad max coeff"; return false; }
    }
    for (int k = 0; k < R; ++k) {
        int mc = max_col[k];
        if ((int)m.col_entries[mc].size() != B || m.integral[mc] || fabs(m.lb[mc]) > 1e-12 || m.ub[mc] + 1e-9 < sd.targetd[k]) { err = "bad max bounds/entries"; return false; }
        if (sd.wd[k] != 0.0) { err = "internal"; return false; }
    }
    // Objective weights per resource, all bins equal.
    for (int k = 0; k < R; ++k) {
        sd.wd[k] = m.obj[def_col[0][k]];
        sd.wm[k] = m.obj[max_col[k]];
        if (!isfinite(sd.wd[k]) || !isfinite(sd.wm[k]) || sd.wd[k] < -1e-12 || sd.wm[k] < -1e-12) { err = "bad objective weights"; return false; }
        for (int b = 0; b < B; ++b) if (!close(m.obj[def_col[b][k]], sd.wd[k], 1e-9)) { err = "nonuniform deficit cost"; return false; }
    }
    for (int c = 0; c < (int)m.col_names.size(); ++c) if (!seen_col[c]) { err = "unaccounted column"; return false; }
    return true;
}

struct State {
    const SolData *d = nullptr;
    vector<int> bin;
    vector<array<i64, 3>> load, aload;
    double obj = INF_D;

    State() = default;
    explicit State(const SolData &dd) : d(&dd), bin(dd.n, 0), load(dd.B), aload(dd.B) {}

    void rebuild() {
        for (auto &x : load) x.fill(0);
        for (auto &x : aload) x.fill(0);
        for (int i = 0; i < d->n; ++i) {
            int b = bin[i];
            for (int r = 0; r < d->R; ++r) {
                load[b][r] += d->q[i][r];
                aload[b][r] += d->a[i][r];
            }
        }
        obj = objective();
    }
    double objective() const {
        double v = 0.0;
        for (int r = 0; r < d->R; ++r) {
            double sd = 0.0, md = 0.0;
            for (int b = 0; b < d->B; ++b) {
                i64 x = d->target[r] - load[b][r];
                if (x < 0) x = 0;
                double dv = (double)x / (double)SCALE;
                sd += dv;
                if (dv > md) md = dv;
            }
            v += d->wd[r] * sd + d->wm[r] * md;
        }
        return v;
    }
    bool supplyFeasible(int b, int r, i64 extra = 0) const {
        return aload[b][r] + extra <= d->cap[r];
    }
};

struct PairMITM {
    struct Node {
        uint32_t l = 0, r = 0;
        int left = -1, right = -1;
        array<i64, 3> lo{}, hi{};
    };
    static constexpr int LEAF = 24;

    int m = 0, m1 = 0, m2 = 0;
    vector<int> items;
    vector<array<i64, 3>> S1, S2;
    vector<uint32_t> order;
    vector<Node> nodes;
    array<i64, 3> TQ{}, TA{}, actx{}, acty{};
    array<i64, 3> otherDef{}, otherMax{};
    array<i64, 3> cap{};
    array<double, 3> wd{}, wm{};
    array<i64, 3> halfQ{}, cconst{}, lowZero{};
    array<double, 3> wdS{}, wmS{};
    vector<uint32_t> order1;
    bool completed = true;
    double bestObj = INF_D;
    uint32_t bestMask1 = 0, bestMask2 = 0;
    array<i64, 3> bestASum{};
    bool haveBest = false;

    int build_tree(uint32_t l, uint32_t r) {
        int id = (int)nodes.size();
        nodes.emplace_back();
        array<i64, 3> lo{}, hi{};
        for (int k = 0; k < 3; ++k) { lo[k] = numeric_limits<i64>::max(); hi[k] = numeric_limits<i64>::min(); }
        for (uint32_t i = l; i < r; ++i) {
            const auto &p = S2[order[i]];
            for (int k = 0; k < 3; ++k) { lo[k] = min(lo[k], p[k]); hi[k] = max(hi[k], p[k]); }
        }
        nodes[id].l = l; nodes[id].r = r; nodes[id].lo = lo; nodes[id].hi = hi;
        if (r - l <= (uint32_t)LEAF) return id;
        int axis = 0;
        for (int k = 1; k < 3; ++k) if (hi[k] - lo[k] > hi[axis] - lo[axis]) axis = k;
        uint32_t mid = l + (r - l) / 2;
        nth_element(order.begin() + l, order.begin() + mid, order.begin() + r,
                    [&](uint32_t a, uint32_t b) { return S2[a][axis] < S2[b][axis]; });
        int left = build_tree(l, mid);
        int right = build_tree(mid, r);
        nodes[id].left = left; nodes[id].right = right;
        return id;
    }

    static i64 clampv(i64 x, i64 l, i64 h) { return x < l ? l : (x > h ? h : x); }

    double node_lb(const Node &nd, const array<i64, 3> &u) const {
        double val = 0.0;
        for (int r = 0; r < 3; ++r) {
            i64 lS = u[r] + nd.lo[r];
            i64 hS = u[r] + nd.hi[r];
            i64 C = cconst[r]; // d2 = max(0, C + s)
            i64 sMin = clampv(lowZero[r], lS, hS);
            i64 d1 = actx[r] - sMin; if (d1 < 0) d1 = 0;
            i64 d2 = C + sMin; if (d2 < 0) d2 = 0;
            i64 sumLB = d1 + d2;
            auto g = [&](i64 s) -> i64 {
                i64 x = actx[r] - s; if (x < 0) x = 0;
                i64 y = C + s; if (y < 0) y = 0;
                return max(x, y);
            };
            i64 m1v = g(clampv(halfQ[r], lS, hS));
            if (TQ[r] & 1LL) m1v = min(m1v, g(clampv(halfQ[r] + 1, lS, hS)));
            i64 maxLB = max(otherMax[r], m1v);
            val += wdS[r] * (double)(otherDef[r] + sumLB) + wmS[r] * (double)maxLB;
        }
        return val;
    }

    bool check_supply(uint32_t mask1, uint32_t mask2, array<i64, 3> *outA = nullptr) const {
        array<i64, 3> as{};
        uint32_t x = mask1;
        const SolData &d = *cur_data;
        while (x) {
            int bit = __builtin_ctz(x);
            int i = items[bit];
            for (int r = 0; r < 3; ++r) as[r] += d.a[i][r];
            x &= x - 1;
        }
        x = mask2;
        while (x) {
            int bit = __builtin_ctz(x);
            int i = items[m1 + bit];
            for (int r = 0; r < 3; ++r) as[r] += d.a[i][r];
            x &= x - 1;
        }
        bool ok = true;
        for (int r = 0; r < 3; ++r) {
            i64 bA = TA[r] - as[r];
            if (as[r] > cap[r] || bA > cap[r] || as[r] < 0 || bA < 0) ok = false;
        }
        if (outA) *outA = as;
        return ok;
    }

    const SolData *cur_data = nullptr;

    double leaf_eval(uint32_t, uint32_t mask2, const array<i64, 3> &u) const {
        const auto &v = S2[mask2];
        array<i64, 3> s{};
        for (int r = 0; r < 3; ++r) s[r] = u[r] + v[r];
        double val = 0.0;
        for (int r = 0; r < 3; ++r) {
            i64 d1 = actx[r] - s[r]; if (d1 < 0) d1 = 0;
            i64 d2 = actx[r] - TQ[r] + s[r]; if (d2 < 0) d2 = 0;
            i64 td = otherDef[r] + d1 + d2;
            i64 md = max(otherMax[r], max(d1, d2));
            val += wdS[r] * (double)td + wmS[r] * (double)md;
        }
        return val;
    }

    void query_rec(int ni, uint32_t mask1, const array<i64, 3> &u, double lb) {
        const Node &nd = nodes[ni];
        if (lb >= bestObj - 1e-12) return;
        if (nd.left < 0) {
            for (uint32_t j = nd.l; j < nd.r; ++j) {
                uint32_t mask2 = order[j];
                double val = leaf_eval(mask1, mask2, u);
                if (val < bestObj - 1e-12) {
                    array<i64, 3> as{};
                    if (check_supply(mask1, mask2, &as)) {
                        bestObj = val; bestMask1 = mask1; bestMask2 = mask2; bestASum = as; haveBest = true;
                    }
                }
            }
            return;
        }
        double lbL = node_lb(nodes[nd.left], u);
        double lbR = node_lb(nodes[nd.right], u);
        if (lbL < lbR) {
            if (lbL < bestObj - 1e-12) query_rec(nd.left, mask1, u, lbL);
            if (lbR < bestObj - 1e-12) query_rec(nd.right, mask1, u, lbR);
        } else {
            if (lbR < bestObj - 1e-12) query_rec(nd.right, mask1, u, lbR);
            if (lbL < bestObj - 1e-12) query_rec(nd.left, mask1, u, lbL);
        }
    }

    bool optimize(State &st, int a, int b, double deadline, uint64_t seed) {
        const SolData &d = *st.d;
        cur_data = &d;
        items.clear();
        for (int i = 0; i < d.n; ++i) if (st.bin[i] == a || st.bin[i] == b) items.push_back(i);
        m = (int)items.size();
        if (m <= 1 || m > 44) return false;
        mt19937_64 rng(seed);
        shuffle(items.begin(), items.end(), rng);
        m1 = m / 2; m2 = m - m1;
        if (m2 > 22) return false;
        TQ.fill(0); TA.fill(0); actx = d.target;
        for (int i : items) for (int r = 0; r < 3; ++r) { TQ[r] += d.q[i][r]; TA[r] += d.a[i][r]; }
        otherDef.fill(0); otherMax.fill(0);
        for (int k = 0; k < d.B; ++k) if (k != a && k != b) {
            for (int r = 0; r < 3; ++r) {
                i64 x = d.target[r] - st.load[k][r]; if (x < 0) x = 0;
                otherDef[r] += x; otherMax[r] = max(otherMax[r], x);
            }
        }
        cap = d.cap; wd = d.wd; wm = d.wm;
        for (int r = 0; r < 3; ++r) {
            halfQ[r] = TQ[r] / 2;
            cconst[r] = actx[r] - TQ[r];
            lowZero[r] = min(actx[r], TQ[r] - actx[r]);
            wdS[r] = wd[r] / (double)SCALE;
            wmS[r] = wm[r] / (double)SCALE;
        }
        size_t n1 = size_t(1) << m1, n2 = size_t(1) << m2;
        S1.resize(n1); S2.resize(n2);
        S1[0].fill(0); S2[0].fill(0);
        for (size_t mask = 1; mask < n1; ++mask) {
            int bit = __builtin_ctzll((unsigned long long)mask);
            size_t prev = mask & (mask - 1);
            const auto &w = d.q[items[bit]];
            for (int r = 0; r < 3; ++r) S1[mask][r] = S1[prev][r] + w[r];
        }
        for (size_t mask = 1; mask < n2; ++mask) {
            int bit = __builtin_ctzll((unsigned long long)mask);
            size_t prev = mask & (mask - 1);
            const auto &w = d.q[items[m1 + bit]];
            for (int r = 0; r < 3; ++r) S2[mask][r] = S2[prev][r] + w[r];
        }
        // Current subset masks.
        uint32_t curM1 = 0, curM2 = 0;
        for (int j = 0; j < m1; ++j) if (st.bin[items[j]] == a) curM1 |= (uint32_t(1) << j);
        for (int j = 0; j < m2; ++j) if (st.bin[items[m1 + j]] == a) curM2 |= (uint32_t(1) << j);
        bestObj = st.obj; bestMask1 = curM1; bestMask2 = curM2; haveBest = false;
        completed = true;

        order.resize(n2);
        iota(order.begin(), order.end(), 0);
        nodes.clear(); nodes.reserve(n2 / LEAF * 2 + 2);
        int root = build_tree(0, (uint32_t)n2);
        // Process first-half subsets from the most balanced toward the extremes.
        // All subsets are still queried, so this affects only early incumbents.
        static constexpr int NBUCK = 4096;
        vector<int> buckCnt(NBUCK, 0);
        i64 bw = max<i64>(1, SCALE / 1000);
        order1.resize(n1);
        for (uint32_t msk = 0; msk < n1; ++msk) {
            i64 dev = 0;
            for (int r = 0; r < 3; ++r) dev = max(dev, llabs(S1[msk][r] - halfQ[r]));
            int bk = (int)min<i64>(NBUCK - 1, dev / bw);
            ++buckCnt[bk];
        }
        int run = 0;
        for (int bk = 0; bk < NBUCK; ++bk) { int c = buckCnt[bk]; buckCnt[bk] = run; run += c; }
        for (uint32_t msk = 0; msk < n1; ++msk) {
            i64 dev = 0;
            for (int r = 0; r < 3; ++r) dev = max(dev, llabs(S1[msk][r] - halfQ[r]));
            int bk = (int)min<i64>(NBUCK - 1, dev / bw);
            order1[buckCnt[bk]++] = msk;
        }
        for (uint32_t qidx = 0; qidx < n1; ++qidx) {
            if ((qidx & 0x3FFF) == 0 && mono_now() >= deadline) { completed = false; break; }
            uint32_t mask1 = order1[qidx];
            array<i64, 3> u = S1[mask1];
            double rootLB = node_lb(nodes[root], u);
            if (rootLB >= bestObj - 1e-12) continue;
            query_rec(root, mask1, u, rootLB);
        }
        if (!haveBest) return false;
        // Reconstruct.
        for (int j = 0; j < m1; ++j) st.bin[items[j]] = ((bestMask1 >> j) & 1U) ? a : b;
        for (int j = 0; j < m2; ++j) st.bin[items[m1 + j]] = ((bestMask2 >> j) & 1U) ? a : b;
        st.rebuild();
        return true;
    }
};

static bool greedy_all_balanced(State &st, mt19937_64 &rng, bool randomize = false) {
    const SolData &d = *st.d;
    st.bin.assign(d.n, 0);
    for (auto &x : st.load) x.fill(0);
    for (auto &x : st.aload) x.fill(0);
    vector<int> ord(d.n);
    iota(ord.begin(), ord.end(), 0);
    vector<double> noise(d.n, 1.0);
    if (randomize) {
        uniform_real_distribution<double> u(0.75, 1.25);
        for (int i = 0; i < d.n; ++i) noise[i] = u(rng);
    }
    sort(ord.begin(), ord.end(), [&](int i, int j) {
        double wi = (d.q[i][0] + d.q[i][1] + d.q[i][2]) * noise[i];
        double wj = (d.q[j][0] + d.q[j][1] + d.q[j][2]) * noise[j];
        return wi > wj;
    });
    for (int i : ord) {
        int best = -1;
        long double bestScore = numeric_limits<long double>::infinity();
        for (int b = 0; b < d.B; ++b) {
            bool ok = true;
            for (int r = 0; r < d.R; ++r) if (st.aload[b][r] + d.a[i][r] > d.cap[r]) { ok = false; break; }
            if (!ok) continue;
            long double sc = 0;
            for (int r = 0; r < d.R; ++r) {
                long double oldv = (long double)(st.load[b][r] - d.target[r]) / SCALE;
                long double newv = (long double)(st.load[b][r] + d.q[i][r] - d.target[r]) / SCALE;
                sc += newv * newv - oldv * oldv;
            }
            if (randomize) sc += (long double)(rng() % 1000000000ULL) * 1e-12L;
            if (sc < bestScore) { bestScore = sc; best = b; }
        }
        if (best < 0) return false;
        st.bin[i] = best;
        for (int r = 0; r < d.R; ++r) { st.load[best][r] += d.q[i][r]; st.aload[best][r] += d.a[i][r]; }
    }
    st.obj = st.objective();
    return true;
}

struct Cand {
    array<int, 6> it{{-1, -1, -1, -1, -1, -1}};
    int cnt = 0;
    uint64_t lo = 0, hi = 0;
    array<i64, 3> qs{}, as{};
};

struct BigConfig {
    vector<int> id;
    double lb = INF_D;
};

struct BigOptimizer {
    const SolData &d;
    int K = 0, ns = 0, NB = 0;
    vector<int> big_ids, small_ids;
    vector<int> small_local; // global item -> local index or -1
    vector<array<i64, 3>> bigQ, bigA;
    array<i64, 3> totalQ{};
    array<i64, 3> deltaTotal{};
    vector<Cand> cands;
    vector<vector<int>> valid; // candidate ids per big bin
    vector<vector<array<i64, 3>>> cD, cE; // aligned with valid[k]
    vector<vector<int>> shortPos; // positions in valid[k], closest to target
    mt19937_64 rng;

    BigOptimizer(const SolData &dd, uint64_t seed) : d(dd), rng(seed) {
        for (int i = 0; i < d.n; ++i) {
            bool big = false;
            for (int r = 0; r < d.R; ++r) if (d.q[i][r] * 2 > d.target[r]) big = true;
            if (big) big_ids.push_back(i); else small_ids.push_back(i);
            for (int r = 0; r < d.R; ++r) totalQ[r] += d.q[i][r];
        }
        K = (int)big_ids.size();
        ns = (int)small_ids.size();
        NB = d.B - K;
        bigQ.resize(K); bigA.resize(K);
        small_local.assign(d.n, -1);
        for (int j = 0; j < ns; ++j) small_local[small_ids[j]] = j;
        for (int k = 0; k < K; ++k) {
            bigQ[k] = d.q[big_ids[k]];
            bigA[k] = d.a[big_ids[k]];
        }
        for (int r = 0; r < d.R; ++r) deltaTotal[r] = (i64)d.B * d.target[r] - totalQ[r];
    }

    void add_base_candidate(const int *its, int cnt, const array<i64, 3> &qs, const array<i64, 3> &as) {
        Cand c;
        c.cnt = cnt;
        c.qs = qs; c.as = as;
        for (int j = 0; j < cnt; ++j) {
            int loc = its[j];
            c.it[j] = loc;
            if (loc < 64) c.lo |= (uint64_t(1) << loc);
            else if (loc < 128) c.hi |= (uint64_t(1) << (loc - 64));
        }
        cands.push_back(c);
    }

    void build_base_candidates(double deadline) {
        cands.clear();
        valid.assign(K, {});
        array<i64, 3> z{};
        add_base_candidate(nullptr, 0, z, z);
        vector<array<i64, 3>> sq(ns), sa(ns);
        for (int j = 0; j < ns; ++j) { sq[j] = d.q[small_ids[j]]; sa[j] = d.a[small_ids[j]]; }
        for (int i = 0; i < ns; ++i) { int ii[1] = {i}; add_base_candidate(ii, 1, sq[i], sa[i]); }
        for (int i = 0; i < ns; ++i) for (int j = i + 1; j < ns; ++j) {
            int ii[2] = {i, j};
            array<i64, 3> q, a;
            for (int r = 0; r < d.R; ++r) { q[r] = sq[i][r] + sq[j][r]; a[r] = sa[i][r] + sa[j][r]; }
            add_base_candidate(ii, 2, q, a);
        }
        bool all_triples = ((long long)ns * (ns - 1) * (ns - 2) / 6 <= 2500000LL);
        if (all_triples) {
            for (int i = 0; i < ns; ++i) {
                if ((i & 7) == 0 && mono_now() >= deadline) break;
                for (int j = i + 1; j < ns; ++j) for (int k = j + 1; k < ns; ++k) {
                    int ii[3] = {i, j, k};
                    array<i64, 3> q, a;
                    for (int r = 0; r < d.R; ++r) { q[r] = sq[i][r] + sq[j][r] + sq[k][r]; a[r] = sa[i][r] + sa[j][r] + sa[k][r]; }
                    add_base_candidate(ii, 3, q, a);
                }
            }
        } else {
            // Large instance: keep all pairs and sample triples.
            int budget = 1000000;
            for (int t = 0; t < budget; ++t) {
                int i = rng() % ns, j = rng() % ns, k = rng() % ns;
                if (i == j || i == k || j == k) continue;
                int arr[3] = {i, j, k}; sort(arr, arr + 3);
                int ii[3] = {arr[0], arr[1], arr[2]};
                array<i64, 3> q, a;
                for (int r = 0; r < d.R; ++r) { q[r] = sq[ii[0]][r] + sq[ii[1]][r] + sq[ii[2]][r]; a[r] = sa[ii[0]][r] + sa[ii[1]][r] + sa[ii[2]][r]; }
                add_base_candidate(ii, 3, q, a);
            }
        }
        for (int k = 0; k < K; ++k) {
            valid[k].reserve(cands.size());
            for (int id = 0; id < (int)cands.size(); ++id) {
                bool ok = true;
                for (int r = 0; r < d.R; ++r) if (bigA[k][r] + cands[id].as[r] > d.cap[r]) { ok = false; break; }
                if (ok) valid[k].push_back(id);
            }
        }
    }

    void add_extra_candidates(double deadline) {
        if (ns < 4 || K <= 0) return;
        vector<int> order(ns);
        iota(order.begin(), order.end(), 0);
        for (int k = 0; k < K; ++k) {
            array<i64, 3> bound{};
            for (int r = 0; r < d.R; ++r) {
                i64 res = d.target[r] - bigQ[k][r];
                bound[r] = max((i64)(0.03 * SCALE), res + (i64)(0.08 * SCALE));
            }
            vector<long double> key(ns);
            for (int j = 0; j < ns; ++j) {
                long double mx = 0;
                for (int r = 0; r < d.R; ++r) mx = max(mx, (long double)d.q[small_ids[j]][r] / (long double)bound[r]);
                key[j] = mx;
            }
            sort(order.begin(), order.end(), [&](int x, int y) { return key[x] < key[y]; });
            int nodes = 0, added = 0;
            array<int, 8> stk{};
            function<void(int, int, array<i64, 3>, array<i64, 3>)> dfs;
            dfs = [&](int pos, int dep, array<i64, 3> qs, array<i64, 3> as) {
                if (nodes > 2000000 || added > 150000 || mono_now() >= deadline) return;
                for (int pp = pos; pp < ns; ++pp) {
                    ++nodes;
                    if ((nodes & 32767) == 0 && mono_now() >= deadline) return;
                    int loc = order[pp], gi = small_ids[loc];
                    array<i64, 3> nq = qs, na = as;
                    bool ok = true;
                    for (int r = 0; r < d.R; ++r) {
                        nq[r] += d.q[gi][r]; na[r] += d.a[gi][r];
                        if (nq[r] > bound[r] || bigA[k][r] + na[r] > d.cap[r]) { ok = false; break; }
                    }
                    if (!ok) continue;
                    stk[dep] = loc;
                    if (dep + 1 >= 4) {
                        Cand c;
                        c.cnt = dep + 1;
                        c.qs = nq; c.as = na;
                        for (int z = 0; z <= dep; ++z) {
                            c.it[z] = stk[z];
                            if (stk[z] < 64) c.lo |= (uint64_t(1) << stk[z]);
                            else if (stk[z] < 128) c.hi |= (uint64_t(1) << (stk[z] - 64));
                        }
                        int id = (int)cands.size();
                        cands.push_back(c);
                        valid[k].push_back(id);
                        ++added;
                    }
                    if (dep + 1 < 6) dfs(pp + 1, dep + 1, nq, na);
                }
            };
            dfs(0, 0, z_arr(), z_arr());
        }
    }

    static array<i64, 3> z_arr() { return array<i64, 3>{0, 0, 0}; }

    void build_de() {
        cD.assign(K, {}); cE.assign(K, {}); shortPos.clear();
        for (int k = 0; k < K; ++k) {
            cD[k].resize(valid[k].size()); cE[k].resize(valid[k].size());
            for (size_t j = 0; j < valid[k].size(); ++j) {
                const Cand &c = cands[valid[k][j]];
                for (int r = 0; r < d.R; ++r) {
                    i64 L = bigQ[k][r] + c.qs[r];
                    cD[k][j][r] = L < d.target[r] ? d.target[r] - L : 0;
                    cE[k][j][r] = L > d.target[r] ? L - d.target[r] : 0;
                }
            }
        }
        // Retain a generous neighborhood around the target. This removes wild
        // subsets without excluding any realistic assignment.
        const i64 slack = (i64)(0.18 * SCALE);
        for (int k = 0; k < K; ++k) {
            array<i64, 3> baseD{}, baseE{};
            for (int r = 0; r < d.R; ++r) {
                baseD[r] = max<i64>(0, d.target[r] - bigQ[k][r]);
                baseE[r] = max<i64>(0, bigQ[k][r] - d.target[r]);
            }
            vector<pair<double, int>> keep;
            keep.reserve(valid[k].size());
            for (size_t j = 0; j < valid[k].size(); ++j) {
                bool ok = true;
                double sc = 0;
                for (int r = 0; r < d.R; ++r) {
                    if (cD[k][j][r] > slack || cE[k][j][r] > baseE[r] + slack) { ok = false; break; }
                    sc += (double)(cD[k][j][r] + cE[k][j][r]) / SCALE;
                }
                if (ok) keep.push_back({sc, (int)j});
            }
            if (keep.empty()) {
                // Always retain the empty subset when feasible.
                for (size_t j = 0; j < valid[k].size(); ++j) if (cands[valid[k][j]].cnt == 0) keep.push_back({0.0, (int)j});
            }
            if ((int)keep.size() > 8000) {
                nth_element(keep.begin(), keep.begin() + 8000, keep.end(),
                            [](const auto &a, const auto &b) { return a.first < b.first; });
                keep.resize(8000);
            }
            vector<int> nv(keep.size());
            vector<array<i64, 3>> nd(keep.size()), ne(keep.size());
            for (size_t z = 0; z < keep.size(); ++z) {
                int j = keep[z].second;
                nv[z] = valid[k][j]; nd[z] = cD[k][j]; ne[z] = cE[k][j];
            }
            valid[k].swap(nv); cD[k].swap(nd); cE[k].swap(ne);
            vector<int> orderPos(valid[k].size());
            iota(orderPos.begin(), orderPos.end(), 0);
            sort(orderPos.begin(), orderPos.end(), [&](int a, int b) {
                double sa = 0, sb = 0;
                for (int r = 0; r < d.R; ++r) {
                    sa += (double)(cD[k][a][r] + cE[k][a][r]);
                    sb += (double)(cD[k][b][r] + cE[k][b][r]);
                }
                return sa < sb;
            });
            if ((int)orderPos.size() > 300) orderPos.resize(300);
            shortPos.push_back(move(orderPos));
        }
    }

    double agg_cost(const array<i64, 3> &D, const array<i64, 3> &E, const array<i64, 3> &M) const {
        double v = 0.0;
        for (int r = 0; r < d.R; ++r) {
            i64 diff = deltaTotal[r] + E[r] - D[r];
            i64 smallSum = max<i64>(0, diff);
            i64 totalDef = D[r] + smallSum;
            double smallAvg = (double)smallSum / (double)NB;
            double maxDef = max((double)M[r], smallAvg);
            v += d.wd[r] * (double)totalDef / (double)SCALE + d.wm[r] * maxDef / (double)SCALE;
        }
        return v;
    }

    bool overlaps(const Cand &c, uint64_t ulo, uint64_t uhi, const vector<int> &used) const {
        if (ns <= 128) return ((c.lo & ulo) != 0) || ((c.hi & uhi) != 0);
        for (int j = 0; j < c.cnt; ++j) if (used[c.it[j]]) return true;
        return false;
    }

    pair<double, vector<int>> coordinate_descent(vector<int> sel) const {
        // sel[k] is index within valid[k]
        array<i64, 3> D{}, E{}, M{};
        vector<array<i64, 3>> dsel(K), esel(K);
        for (int k = 0; k < K; ++k) { dsel[k] = cD[k][sel[k]]; esel[k] = cE[k][sel[k]]; }
        auto recompute = [&]() {
            D.fill(0); E.fill(0); M.fill(0);
            for (int k = 0; k < K; ++k) for (int r = 0; r < d.R; ++r) {
                D[r] += dsel[k][r]; E[r] += esel[k][r]; M[r] = max(M[r], dsel[k][r]);
            }
        };
        recompute();
        for (int sweep = 0; sweep < 30; ++sweep) {
            bool changed = false;
            for (int k = 0; k < K; ++k) {
                uint64_t ulo = 0, uhi = 0;
                vector<int> used;
                if (ns > 128) used.assign(ns, 0);
                for (int kk = 0; kk < K; ++kk) if (kk != k) {
                    const Cand &cc = cands[valid[kk][sel[kk]]];
                    ulo |= cc.lo; uhi |= cc.hi;
                    if (ns > 128) for (int z = 0; z < cc.cnt; ++z) used[cc.it[z]] = 1;
                }
                array<i64, 3> Do{}, Eo{}, Mo{};
                for (int kk = 0; kk < K; ++kk) if (kk != k) for (int r = 0; r < d.R; ++r) {
                    Do[r] += dsel[kk][r]; Eo[r] += esel[kk][r]; Mo[r] = max(Mo[r], dsel[kk][r]);
                }
                double bestCost = agg_cost(D, E, M);
                int bestj = sel[k];
                const auto &vlist = valid[k];
                for (size_t j = 0; j < vlist.size(); ++j) {
                    const Cand &cc = cands[vlist[j]];
                    if (overlaps(cc, ulo, uhi, used)) continue;
                    array<i64, 3> Dn{}, En{}, Mn{};
                    for (int r = 0; r < d.R; ++r) {
                        Dn[r] = Do[r] + cD[k][j][r];
                        En[r] = Eo[r] + cE[k][j][r];
                        Mn[r] = max(Mo[r], cD[k][j][r]);
                    }
                    double ccst = agg_cost(Dn, En, Mn);
                    if (ccst < bestCost - 1e-13) { bestCost = ccst; bestj = (int)j; }
                }
                if (bestj != sel[k]) {
                    sel[k] = bestj; dsel[k] = cD[k][bestj]; esel[k] = cE[k][bestj];
                    D.fill(0); E.fill(0); M.fill(0);
                    for (int kk = 0; kk < K; ++kk) for (int r = 0; r < d.R; ++r) {
                        D[r] += dsel[kk][r]; E[r] += esel[kk][r]; M[r] = max(M[r], dsel[kk][r]);
                    }
                    changed = true;
                }
            }
            if (!changed) break;
        }
        vector<int> ids(K);
        for (int k = 0; k < K; ++k) ids[k] = valid[k][sel[k]];
        return {agg_cost(D, E, M), ids};
    }

    pair<double, vector<int>> coordinate_descent_short(const vector<int> &initSel) const {
        vector<int> sel = initSel;
        array<i64, 3> D{}, E{}, M{};
        vector<array<i64, 3>> dsel(K), esel(K);
        for (int k = 0; k < K; ++k) { dsel[k] = cD[k][sel[k]]; esel[k] = cE[k][sel[k]]; }
        auto recompute = [&]() {
            D.fill(0); E.fill(0); M.fill(0);
            for (int k = 0; k < K; ++k) for (int r = 0; r < d.R; ++r) {
                D[r] += dsel[k][r]; E[r] += esel[k][r]; M[r] = max(M[r], dsel[k][r]);
            }
        };
        recompute();
        for (int sweep = 0; sweep < 20; ++sweep) {
            bool changed = false;
            for (int k = 0; k < K; ++k) {
                uint64_t ulo = 0, uhi = 0;
                vector<int> used(ns, 0);
                for (int kk = 0; kk < K; ++kk) if (kk != k) {
                    const Cand &cc = cands[valid[kk][sel[kk]]];
                    ulo |= cc.lo; uhi |= cc.hi;
                    if (ns > 128) for (int z = 0; z < cc.cnt; ++z) used[cc.it[z]] = 1;
                }
                array<i64, 3> Do{}, Eo{}, Mo{};
                for (int kk = 0; kk < K; ++kk) if (kk != k) for (int r = 0; r < d.R; ++r) {
                    Do[r] += dsel[kk][r]; Eo[r] += esel[kk][r]; Mo[r] = max(Mo[r], dsel[kk][r]);
                }
                double bestCost = agg_cost(D, E, M);
                int bestj = sel[k];
                for (int pos : shortPos[k]) {
                    const Cand &cc = cands[valid[k][pos]];
                    if (overlaps(cc, ulo, uhi, used)) continue;
                    array<i64, 3> Dn{}, En{}, Mn{};
                    for (int r = 0; r < d.R; ++r) {
                        Dn[r] = Do[r] + cD[k][pos][r];
                        En[r] = Eo[r] + cE[k][pos][r];
                        Mn[r] = max(Mo[r], cD[k][pos][r]);
                    }
                    double ccst = agg_cost(Dn, En, Mn);
                    if (ccst < bestCost - 1e-13) { bestCost = ccst; bestj = pos; }
                }
                if (bestj != sel[k]) {
                    sel[k] = bestj; dsel[k] = cD[k][bestj]; esel[k] = cE[k][bestj];
                    D.fill(0); E.fill(0); M.fill(0);
                    for (int kk = 0; kk < K; ++kk) for (int r = 0; r < d.R; ++r) {
                        D[r] += dsel[kk][r]; E[r] += esel[kk][r]; M[r] = max(M[r], dsel[kk][r]);
                    }
                    changed = true;
                }
            }
            if (!changed) break;
        }
        vector<int> ids(K);
        for (int k = 0; k < K; ++k) ids[k] = valid[k][sel[k]];
        return {agg_cost(D, E, M), ids};
    }

    double individual_score(int k, int j) const {
        double v = 0;
        for (int r = 0; r < d.R; ++r)
            v += d.wd[r] * (double)cD[k][j][r] / SCALE + d.wm[r] * (double)cD[k][j][r] / SCALE
               + 0.05 * (double)cE[k][j][r] / SCALE;
        return v;
    }

    vector<BigConfig> run(int max_configs, double deadline, int max_restarts) {
        build_base_candidates(deadline);
        add_extra_candidates(min(deadline, mono_now() + 10.0));
        build_de();
        for (int k = 0; k < K; ++k) {
            if (valid[k].empty() || shortPos[k].empty()) return {};
        }
        vector<BigConfig> top;
        auto add_top = [&](const vector<int> &ids, double val) {
            for (auto &bc : top) if (bc.id == ids) return;
            if ((int)top.size() < max_configs) {
                top.push_back({ids, val});
                sort(top.begin(), top.end(), [](const BigConfig &a, const BigConfig &b) { return a.lb < b.lb; });
            } else if (val < top.back().lb - 1e-12) {
                top.back() = {ids, val};
                sort(top.begin(), top.end(), [](const BigConfig &a, const BigConfig &b) { return a.lb < b.lb; });
            }
        };
        int restarts = 0;
        int full_target = min(max_restarts, 360);
        while (restarts < full_target && mono_now() < deadline) {
            vector<int> sel(K, 0);
            uint64_t ulo = 0, uhi = 0;
            vector<int> used(ns, 0);
            for (int k = 0; k < K; ++k) {
                int bestj = -1;
                double bestsc = INF_D;
                int samples = (restarts == 0) ? (int)valid[k].size() : min<int>((int)valid[k].size(), 400);
                for (int z = 0; z < samples; ++z) {
                    int j = (restarts == 0) ? z : (int)(rng() % valid[k].size());
                    if (overlaps(cands[valid[k][j]], ulo, uhi, used)) continue;
                    double sc = individual_score(k, j);
                    if (restarts > 0) sc += (double)(rng() % 1000000) * 1e-7;
                    if (sc < bestsc) { bestsc = sc; bestj = j; }
                }
                if (bestj < 0) for (int j = 0; j < (int)valid[k].size(); ++j) {
                    if (!overlaps(cands[valid[k][j]], ulo, uhi, used)) { bestj = j; break; }
                }
                if (bestj < 0) { sel.clear(); break; }
                sel[k] = bestj;
                const Cand &cc = cands[valid[k][bestj]];
                ulo |= cc.lo; uhi |= cc.hi;
                for (int z = 0; z < cc.cnt; ++z) used[cc.it[z]] = 1;
            }
            ++restarts;
            if (sel.empty()) continue;
            auto [val, ids] = coordinate_descent(sel);
            add_top(ids, val);
        }
        // Fast multi-start search on the closest candidates of each bin.
        while (restarts < max_restarts && mono_now() < deadline) {
            vector<int> sel(K, 0);
            uint64_t ulo = 0, uhi = 0;
            vector<int> used(ns, 0);
            for (int k = 0; k < K; ++k) {
                int bestj = -1;
                if (restarts == 0) {
                    for (int j : shortPos[k]) if (!overlaps(cands[valid[k][j]], ulo, uhi, used)) { bestj = j; break; }
                } else {
                    for (int tr = 0; tr < 50; ++tr) {
                        int j = shortPos[k][rng() % shortPos[k].size()];
                        if (!overlaps(cands[valid[k][j]], ulo, uhi, used)) { bestj = j; break; }
                    }
                }
                if (bestj < 0) {
                    for (int j : shortPos[k]) if (!overlaps(cands[valid[k][j]], ulo, uhi, used)) { bestj = j; break; }
                }
                if (bestj < 0) { sel.clear(); break; }
                sel[k] = bestj;
                const Cand &cc = cands[valid[k][bestj]];
                ulo |= cc.lo; uhi |= cc.hi;
                for (int z = 0; z < cc.cnt; ++z) used[cc.it[z]] = 1;
            }
            ++restarts;
            if (sel.empty()) continue;
            auto [val, ids] = coordinate_descent_short(sel);
            add_top(ids, val);
        }
        cerr << "big optimizer: restarts=" << restarts << " configs=" << top.size();
        if (!top.empty()) cerr << " bestLB=" << setprecision(12) << top[0].lb;
        cerr << "\n";
        if (getenv("SLV_VERBOSE")) {
            cerr << "candidate counts:";
            for (int k = 0; k < K; ++k) cerr << " " << valid[k].size();
            cerr << "\n";
        }
        return top;
    }
};

static bool build_state_from_config(const SolData &d, const BigOptimizer &bo, const BigConfig *cfg,
                                    State &st, mt19937_64 &rng, bool randomize) {
    st = State(d);
    st.bin.assign(d.n, -1);
    int K = bo.K;
    vector<char> fixed(d.n, 0);
    if (cfg) {
        for (int k = 0; k < K; ++k) {
            int bi = bo.big_ids[k];
            st.bin[bi] = k; fixed[bi] = 1;
            const Cand &c = bo.cands[cfg->id[k]];
            for (int z = 0; z < c.cnt; ++z) {
                int gi = bo.small_ids[c.it[z]];
                if (st.bin[gi] >= 0) return false;
                st.bin[gi] = k; fixed[gi] = 1;
            }
        }
    }
    vector<int> remaining;
    for (int i = 0; i < d.n; ++i) if (!fixed[i]) remaining.push_back(i);
    vector<double> noise(d.n, 1.0);
    if (randomize) {
        uniform_real_distribution<double> u(0.72, 1.28);
        for (int i : remaining) noise[i] = u(rng);
    }
    sort(remaining.begin(), remaining.end(), [&](int i, int j) {
        double wi = (d.q[i][0] + d.q[i][1] + d.q[i][2]) * noise[i];
        double wj = (d.q[j][0] + d.q[j][1] + d.q[j][2]) * noise[j];
        return wi > wj;
    });
    int firstFree = min(K, d.B - 1);
    for (int i : remaining) {
        int best = -1;
        long double bestScore = numeric_limits<long double>::infinity();
        for (int b = firstFree; b < d.B; ++b) {
            bool ok = true;
            for (int r = 0; r < d.R; ++r) if (st.aload[b][r] + d.a[i][r] > d.cap[r]) { ok = false; break; }
            if (!ok) continue;
            long double sc = 0;
            for (int r = 0; r < d.R; ++r) {
                long double oldv = (long double)(st.load[b][r] - d.target[r]) / SCALE;
                long double newv = (long double)(st.load[b][r] + d.q[i][r] - d.target[r]) / SCALE;
                sc += newv * newv - oldv * oldv;
            }
            if (randomize) sc += (long double)(rng() % 1000000000ULL) * 1e-12L;
            if (sc < bestScore) { bestScore = sc; best = b; }
        }
        if (best < 0) {
            // Try any free bin as a last resort.
            for (int b = 0; b < d.B; ++b) {
                if (b < K && cfg) continue;
                bool ok = true;
                for (int r = 0; r < d.R; ++r) if (st.aload[b][r] + d.a[i][r] > d.cap[r]) { ok = false; break; }
                if (ok) { best = b; break; }
            }
        }
        if (best < 0) return false;
        st.bin[i] = best;
        for (int r = 0; r < d.R; ++r) { st.load[best][r] += d.q[i][r]; st.aload[best][r] += d.a[i][r]; }
    }
    for (int i = 0; i < d.n; ++i) if (st.bin[i] < 0) return false;
    st.rebuild();
    return true;
}

static double eval_with_changes(const State &st, int a, int b, const array<i64, 3> &l1, const array<i64, 3> &l2) {
    const SolData &d = *st.d;
    double val = 0.0;
    for (int r = 0; r < d.R; ++r) {
        double sd = 0, md = 0;
        for (int k = 0; k < d.B; ++k) {
            i64 lv = st.load[k][r];
            if (k == a) lv = l1[r]; else if (k == b) lv = l2[r];
            i64 x = d.target[r] - lv; if (x < 0) x = 0;
            double dv = (double)x / (double)SCALE;
            sd += dv; if (dv > md) md = dv;
        }
        val += d.wd[r] * sd + d.wm[r] * md;
    }
    return val;
}

static bool cap_swap_state(const State &st, int i, int j) {
    const SolData &d = *st.d;
    int a = st.bin[i], b = st.bin[j];
    for (int r = 0; r < d.R; ++r) {
        if (st.aload[a][r] - d.a[i][r] + d.a[j][r] > d.cap[r]) return false;
        if (st.aload[b][r] - d.a[j][r] + d.a[i][r] > d.cap[r]) return false;
    }
    return true;
}

static bool cap_move_state(const State &st, int i, int b) {
    const SolData &d = *st.d;
    for (int r = 0; r < d.R; ++r) if (st.aload[b][r] + d.a[i][r] > d.cap[r]) return false;
    return true;
}

static void apply_swap_state(State &st, int i, int j) {
    const SolData &d = *st.d;
    int a = st.bin[i], b = st.bin[j];
    if (a == b) return;
    for (int r = 0; r < d.R; ++r) {
        st.load[a][r] += d.q[j][r] - d.q[i][r];
        st.load[b][r] += d.q[i][r] - d.q[j][r];
        st.aload[a][r] += d.a[j][r] - d.a[i][r];
        st.aload[b][r] += d.a[i][r] - d.a[j][r];
    }
    swap(st.bin[i], st.bin[j]);
    st.obj = eval_with_changes(st, a, b, st.load[a], st.load[b]);
}

static void apply_move_state(State &st, int i, int b) {
    const SolData &d = *st.d;
    int a = st.bin[i];
    if (a == b) return;
    for (int r = 0; r < d.R; ++r) {
        st.load[a][r] -= d.q[i][r]; st.load[b][r] += d.q[i][r];
        st.aload[a][r] -= d.a[i][r]; st.aload[b][r] += d.a[i][r];
    }
    st.bin[i] = b;
    st.obj = eval_with_changes(st, a, b, st.load[a], st.load[b]);
}

static void descent_moves(State &st, double deadline, bool all_items, bool only_small_bins = false, int Kbig = 0) {
    const SolData &d = *st.d;
    vector<char> big(d.n, 0);
    for (int i = 0; i < d.n; ++i) for (int r = 0; r < d.R; ++r) if (2 * d.q[i][r] > d.target[r]) big[i] = 1;
    while (mono_now() < deadline) {
        double cur = st.obj;
        double best = cur;
        int type = 0, mi = -1, mj = -1, mb = -1;
        for (int i = 0; i < d.n; ++i) {
            if (!all_items && big[i]) continue;
            int a = st.bin[i];
            if (only_small_bins && a < Kbig) continue;
            for (int b = (only_small_bins ? Kbig : 0); b < d.B; ++b) {
                if (b == a || !cap_move_state(st, i, b)) continue;
                array<i64, 3> l1, l2;
                for (int r = 0; r < d.R; ++r) { l1[r] = st.load[a][r] - d.q[i][r]; l2[r] = st.load[b][r] + d.q[i][r]; }
                double o = eval_with_changes(st, a, b, l1, l2);
                if (o < best - 1e-13) { best = o; type = 1; mi = i; mb = b; }
            }
        }
        for (int i = 0; i < d.n; ++i) {
            if (!all_items && big[i]) continue;
            if (only_small_bins && st.bin[i] < Kbig) continue;
            for (int j = i + 1; j < d.n; ++j) {
                if (!all_items && big[j]) continue;
                if (only_small_bins && st.bin[j] < Kbig) continue;
                int a = st.bin[i], b = st.bin[j];
                if (a == b || !cap_swap_state(st, i, j)) continue;
                array<i64, 3> l1, l2;
                for (int r = 0; r < d.R; ++r) {
                    l1[r] = st.load[a][r] + d.q[j][r] - d.q[i][r];
                    l2[r] = st.load[b][r] + d.q[i][r] - d.q[j][r];
                }
                double o = eval_with_changes(st, a, b, l1, l2);
                if (o < best - 1e-13) { best = o; type = 2; mi = i; mj = j; }
            }
        }
        if (!type) break;
        if (type == 1) apply_move_state(st, mi, mb); else apply_swap_state(st, mi, mj);
    }
}

struct QSub {
    int cnt = 0;
    int it[3] = {-1, -1, -1};
    array<i64, 3> q{}, a{};
};

static void build_qsubs(const State &st, int b, const vector<char> &blocked, int maxsz, vector<QSub> &out) {
    const SolData &d = *st.d;
    out.clear();
    QSub z; out.push_back(z);
    vector<int> its;
    for (int i = 0; i < d.n; ++i) if (st.bin[i] == b && !blocked[i]) its.push_back(i);
    for (int i : its) {
        QSub x; x.cnt = 1; x.it[0] = i; x.q = d.q[i]; x.a = d.a[i]; out.push_back(x);
    }
    if (maxsz >= 2) {
        for (size_t x = 0; x < its.size(); ++x) for (size_t y = x + 1; y < its.size(); ++y) {
            QSub s; s.cnt = 2; s.it[0] = its[x]; s.it[1] = its[y];
            for (int r = 0; r < d.R; ++r) { s.q[r] = d.q[s.it[0]][r] + d.q[s.it[1]][r]; s.a[r] = d.a[s.it[0]][r] + d.a[s.it[1]][r]; }
            out.push_back(s);
        }
    }
    if (maxsz >= 3) {
        for (size_t x = 0; x < its.size(); ++x) for (size_t y = x + 1; y < its.size(); ++y) for (size_t z = y + 1; z < its.size(); ++z) {
            QSub s; s.cnt = 3; s.it[0] = its[x]; s.it[1] = its[y]; s.it[2] = its[z];
            for (int r = 0; r < d.R; ++r) s.q[r] = d.q[s.it[0]][r] + d.q[s.it[1]][r] + d.q[s.it[2]][r];
            for (int r = 0; r < d.R; ++r) s.a[r] = d.a[s.it[0]][r] + d.a[s.it[1]][r] + d.a[s.it[2]][r];
            out.push_back(s);
        }
    }
}

static void descent_pair_subsets(State &st, const vector<int> &bins, int maxsz, double deadline, int maxApply, int Kbig) {
    const SolData &d = *st.d;
    vector<char> blocked(d.n, 0);
    for (int i = 0; i < d.n; ++i) {
        if (Kbig > 0 && st.bin[i] < Kbig) blocked[i] = 1;
        for (int r = 0; r < d.R; ++r) if (2 * d.q[i][r] > d.target[r]) blocked[i] = 1;
    }
    int applied = 0;
    while (applied < maxApply && mono_now() < deadline) {
        double cur = st.obj, best = cur;
        int ba = -1, bb = -1;
        QSub bA, bB;
        vector<vector<QSub>> subs(d.B);
        for (int b : bins) build_qsubs(st, b, blocked, maxsz, subs[b]);
        vector<array<i64, 3>> defs(d.B);
        for (int b = 0; b < d.B; ++b) for (int r = 0; r < d.R; ++r) defs[b][r] = max<i64>(0, d.target[r] - st.load[b][r]);
        for (size_t xi = 0; xi < bins.size(); ++xi) for (size_t yi = xi + 1; yi < bins.size(); ++yi) {
            int a = bins[xi], b = bins[yi];
            if (a == b) continue;
            if (mono_now() >= deadline) break;
            array<i64, 3> oDef{}, oMax{};
            for (int k = 0; k < d.B; ++k) if (k != a && k != b) for (int r = 0; r < d.R; ++r) {
                oDef[r] += defs[k][r]; oMax[r] = max(oMax[r], defs[k][r]);
            }
            for (const QSub &A : subs[a]) for (const QSub &B : subs[b]) {
                if (A.cnt == 0 && B.cnt == 0) continue;
                bool ok = true;
                for (int r = 0; r < d.R; ++r) {
                    if (st.aload[a][r] - A.a[r] + B.a[r] > d.cap[r] ||
                        st.aload[b][r] - B.a[r] + A.a[r] > d.cap[r]) { ok = false; break; }
                }
                if (!ok) continue;
                double val = 0;
                for (int r = 0; r < d.R; ++r) {
                    i64 l1 = st.load[a][r] - A.q[r] + B.q[r];
                    i64 l2 = st.load[b][r] - B.q[r] + A.q[r];
                    i64 d1 = max<i64>(0, d.target[r] - l1), d2 = max<i64>(0, d.target[r] - l2);
                    i64 td = oDef[r] + d1 + d2;
                    i64 md = max(oMax[r], max(d1, d2));
                    val += d.wd[r] * (double)td / SCALE + d.wm[r] * (double)md / SCALE;
                }
                if (val < best - 1e-13) {
                    best = val; ba = a; bb = b; bA = A; bB = B;
                }
            }
        }
        if (ba < 0) break;
        for (int r = 0; r < d.R; ++r) {
            st.load[ba][r] += bB.q[r] - bA.q[r]; st.load[bb][r] += bA.q[r] - bB.q[r];
            st.aload[ba][r] += bB.a[r] - bA.a[r]; st.aload[bb][r] += bA.a[r] - bB.a[r];
        }
        for (int z = 0; z < bA.cnt; ++z) st.bin[bA.it[z]] = bb;
        for (int z = 0; z < bB.cnt; ++z) st.bin[bB.it[z]] = ba;
        st.obj = best;
        ++applied;
    }
}

static vector<pair<int, int>> rank_pairs(const State &st, int maxPairItems) {
    const SolData &d = *st.d;
    vector<int> cnt(d.B, 0);
    vector<char> hasBig(d.B, 0);
    for (int i = 0; i < d.n; ++i) {
        ++cnt[st.bin[i]];
        for (int r = 0; r < d.R; ++r) if (2 * d.q[i][r] > d.target[r]) { hasBig[st.bin[i]] = 1; break; }
    }
    vector<array<double, 3>> def(d.B), exc(d.B);
    vector<double> bad(d.B, 0.0);
    for (int b = 0; b < d.B; ++b) for (int r = 0; r < d.R; ++r) {
        def[b][r] = (double)max<i64>(0, d.target[r] - st.load[b][r]) / (double)SCALE;
        exc[b][r] = (double)max<i64>(0, st.load[b][r] - d.target[r]) / (double)SCALE;
        bad[b] += d.wm[r] * def[b][r] + d.wd[r] * def[b][r];
    }
    vector<int> bmin(d.R, 0), bmax(d.R, 0);
    for (int r = 0; r < d.R; ++r) {
        for (int b = 1; b < d.B; ++b) {
            if (st.load[b][r] < st.load[bmin[r]][r]) bmin[r] = b;
            if (st.load[b][r] > st.load[bmax[r]][r]) bmax[r] = b;
        }
    }
    vector<pair<double, pair<int, int>>> scored;
    for (int a = 0; a < d.B; ++a) for (int b = a + 1; b < d.B; ++b) {
        int m = cnt[a] + cnt[b];
        if (m <= 1 || m > maxPairItems) continue;
        if ((m + 1) / 2 > 22) continue;
        double sc = bad[a] + bad[b];
        for (int r = 0; r < d.R; ++r) {
            sc += (d.wm[r] + d.wd[r]) * fabs(def[a][r] - def[b][r]);
            sc += 0.15 * d.wm[r] * (def[a][r] + def[b][r]);
            if (a == bmin[r] || b == bmin[r]) sc += 0.12 * d.wm[r];
            if (a == bmax[r] || b == bmax[r]) sc += 0.03 * d.wm[r];
        }
        if (hasBig[a] != hasBig[b]) sc += 0.8;
        scored.push_back({sc, {a, b}});
    }
    sort(scored.begin(), scored.end(), [](const auto &x, const auto &y) { return x.first > y.first; });
    vector<pair<int, int>> out;
    out.reserve(scored.size());
    for (auto &e : scored) out.push_back(e.second);
    return out;
}

static int pair_sweep(State &st, double deadline, int maxPairItems, int maxCalls, uint64_t seed,
                      bool *all_complete = nullptr) {
    const SolData &d = *st.d;
    PairMITM pm;
    int improvements = 0, calls = 0;
    double start_sweep = mono_now();
    if (all_complete) *all_complete = true;
    while (mono_now() < deadline && calls < maxCalls) {
        auto pairs = rank_pairs(st, maxPairItems);
        if (pairs.empty()) break;
        bool passImproved = false;
        for (auto [a, b] : pairs) {
            if (mono_now() >= deadline || calls >= maxCalls) break;
            int m = 0;
            for (int i = 0; i < d.n; ++i) if (st.bin[i] == a || st.bin[i] == b) ++m;
            if (m <= 1 || m > maxPairItems || (m + 1) / 2 > 22) continue;
            int half = (m + 1) / 2;
            double remain = deadline - mono_now();
            if (half >= 22 && remain < 15.0) { if (all_complete) *all_complete = false; continue; }
            if (half == 21 && remain < 8.0) { if (all_complete) *all_complete = false; continue; }
            double targetCap = (half <= 18 ? 4.0 : (half == 19 ? 8.0 : (half == 20 ? 12.0 : (half == 21 ? 20.0 : 30.0))));
            double cap = min(remain, targetCap);
            bool imp = pm.optimize(st, a, b, mono_now() + cap, seed + (uint64_t)calls * 1315423911ULL);
            if (!pm.completed && all_complete) *all_complete = false;
            ++calls;
            if (imp) {
                ++improvements;
                passImproved = true;
                if (getenv("SLV_VERBOSE")) {
                    cerr << "  pair " << a << "," << b << " m=" << m << " obj=" << setprecision(10)
                         << st.obj << " calls=" << calls << " t=" << setprecision(3) << (mono_now() - start_sweep) << "\n";
                }
                break;
            }
        }
        if (!passImproved) break;
    }
    return improvements;
}

static string json_escape(const string &s) {
    string o;
    o.reserve(s.size() + 2);
    o.push_back('"');
    for (char c : s) {
        unsigned char u = (unsigned char)c;
        if (c == '"' || c == '\\') { o.push_back('\\'); o.push_back(c); }
        else if (c == '\n') o += "\\n";
        else if (c == '\r') o += "\\r";
        else if (c == '\t') o += "\\t";
        else if (u < 32) { char buf[8]; snprintf(buf, sizeof(buf), "\\u%04x", u); o += buf; }
        else o.push_back(c);
    }
    o.push_back('"');
    return o;
}

static bool validate_values(const MPSModel &m, const vector<double> &x, string &err) {
    if ((int)x.size() != (int)m.col_names.size()) { err = "value size"; return false; }
    for (int c = 0; c < (int)x.size(); ++c) {
        double v = x[c];
        if (!isfinite(v)) { err = "nonfinite"; return false; }
        if (v < m.lb[c] - 5e-7 || v > m.ub[c] + 5e-7) { err = "bound " + m.col_names[c]; return false; }
        if (m.integral[c] && fabs(v - round(v)) > 1e-6) { err = "integrality " + m.col_names[c]; return false; }
    }
    for (int r = 0; r < (int)m.row_names.size(); ++r) {
        char typ = m.row_type[r];
        if (typ != 'E' && typ != 'L' && typ != 'G') continue;
        double lhs = 0.0;
        for (auto &[c, v] : m.row_entries[r]) lhs += v * x[c];
        double rhs = m.rhs[r];
        if (typ == 'E' && fabs(lhs - rhs) > 5e-7) { err = "row E " + m.row_names[r]; return false; }
        if (typ == 'L' && lhs > rhs + 5e-7) { err = "row L " + m.row_names[r]; return false; }
        if (typ == 'G' && lhs < rhs - 5e-7) { err = "row G " + m.row_names[r]; return false; }
    }
    return true;
}

static bool write_solution_json(const MPSModel &m, const SolData &sd, const State &st, const string &path, string &err) {
    vector<double> x(m.col_names.size(), 0.0);
    for (int i = 0; i < sd.n; ++i) {
        int b = st.bin[i];
        if (b < 0 || b >= sd.B) { err = "bad bin"; return false; }
        x[sd.place_col[b][i]] = 1.0;
    }
    vector<vector<double>> dval(sd.B, vector<double>(sd.R, 0.0));
    for (int b = 0; b < sd.B; ++b) {
        for (int r = 0; r < sd.R; ++r) {
            double load = 0.0;
            for (int i = 0; i < sd.n; ++i) if (st.bin[i] == b) load += sd.qd[i][r];
            double dv = max(0.0, sd.targetd[r] - load);
            if (dv > sd.targetd[r] + 1e-10) dv = sd.targetd[r];
            dval[b][r] = dv;
            x[sd.deficit_col[b][r]] = dv;
        }
    }
    for (int r = 0; r < sd.R; ++r) {
        double mv = 0.0;
        for (int b = 0; b < sd.B; ++b) mv = max(mv, dval[b][r]);
        x[sd.max_col[r]] = mv;
    }
    if (!validate_values(m, x, err)) return false;
    string tmp = path + ".tmp." + to_string((long long)getpid());
    ofstream out(tmp, ios::binary | ios::trunc);
    if (!out) { err = "open temp output"; return false; }
    out << "{";
    bool first = true;
    out << setprecision(15);
    for (int c = 0; c < (int)x.size(); ++c) {
        double v = x[c];
        if (fabs(v) < 1e-15) continue;
        if (!first) out << ",";
        first = false;
        out << json_escape(m.col_names[c]) << ":" << setprecision(15) << v;
    }
    out << "}\n";
    out.flush();
    if (!out.good()) { err = "write temp output"; out.close(); remove(tmp.c_str()); return false; }
    out.close();
    if (rename(tmp.c_str(), path.c_str()) != 0) { err = "atomic rename"; remove(tmp.c_str()); return false; }
    return true;
}

static void polish_state(State &st, double deadline, int maxsz3 = 1) {
    const SolData &d = *st.d;
    vector<int> allBins(d.B);
    iota(allBins.begin(), allBins.end(), 0);
    double p0 = mono_now();
    double o0 = st.obj;
    int rounds = 0;
    while (mono_now() < deadline && rounds < 16) {
        ++rounds;
        double before = st.obj;
        descent_moves(st, min(deadline, mono_now() + 0.5), false, false, 0);
        descent_pair_subsets(st, allBins, 2, min(deadline, mono_now() + 0.9), 40, 0);
        if (maxsz3 > 0) descent_pair_subsets(st, allBins, 3, min(deadline, mono_now() + 1.5), maxsz3, 0);
        if (st.obj >= before - 1e-10 || maxsz3 <= 0) break;
    }
    if (getenv("SLV_VERBOSE")) cerr << "    polish " << setprecision(8) << o0 << " -> " << st.obj
                                    << " rounds=" << rounds << " dt=" << setprecision(3) << (mono_now()-p0) << "\n";
}

static void polish_fixed_big(State &st, int Kbig, double deadline, int maxsz3 = 1) {
    const SolData &d = *st.d;
    vector<int> smallBins;
    for (int b = Kbig; b < d.B; ++b) smallBins.push_back(b);
    double p0 = mono_now();
    double o0 = st.obj;
    int rounds = 0;
    while (mono_now() < deadline && rounds < 24) {
        ++rounds;
        double before = st.obj;
        descent_moves(st, min(deadline, mono_now() + 0.7), false, true, Kbig);
        descent_pair_subsets(st, smallBins, 2, min(deadline, mono_now() + 1.0), 60, Kbig);
        if (maxsz3 > 0) descent_pair_subsets(st, smallBins, 3, min(deadline, mono_now() + 1.5), maxsz3, Kbig);
        if (st.obj >= before - 1e-10 || maxsz3 <= 0) break;
    }
    if (getenv("SLV_VERBOSE")) cerr << "    fixed polish " << setprecision(8) << o0 << " -> " << st.obj
                                    << " rounds=" << rounds << " dt=" << setprecision(3) << (mono_now()-p0) << "\n";
}

static bool solve_specialized(const SolData &sd, double work_deadline, State &best, uint64_t seed) {
    mt19937_64 rng(seed);
    double start = mono_now();
    BigOptimizer bo(sd, seed ^ 0x9e3779b97f4a7c15ULL);
    int K = bo.K;
    vector<BigConfig> configs;
    if (K > 0 && K < sd.B) {
        double budget = max(0.0, work_deadline - start);
        double cap = min(18.0, max(2.5, 0.08 * budget));
        configs = bo.run(30, min(work_deadline - 5.0, start + cap), 4000);
        if (getenv("SLV_VERBOSE")) {
            for (int ci = 0; ci < min<int>((int)configs.size(), 12); ++ci) {
                cerr << "cfg " << ci << " lb=" << setprecision(10) << configs[ci].lb << " :";
                for (int k = 0; k < K; ++k) {
                    const Cand &c = bo.cands[configs[ci].id[k]];
                    cerr << " [" << bo.big_ids[k] << "+";
                    for (int z = 0; z < c.cnt; ++z) cerr << (z ? "," : "") << bo.small_ids[c.it[z]];
                    cerr << "]";
                }
                cerr << "\n";
            }
        }
    }

    struct CandidateState { State st; double lb = INF_D; };
    vector<CandidateState> pool;
    auto consider = [&](State &st, double lb) {
        st.rebuild();
        pool.push_back({st, lb});
        if (!isfinite(best.obj) || st.obj < best.obj) best = st;
    };

    double totalBudget = max(1.0, work_deadline - start);
    int cfgCount = min<int>((int)configs.size(), totalBudget > 120.0 ? 24 : (totalBudget > 45.0 ? 8 : 4));
    if (cfgCount > 0) {
        for (int ci = 0; ci < cfgCount && mono_now() < work_deadline - 2.0; ++ci) {
            int modes = (ci < (totalBudget > 120.0 ? 4 : 2) ? 2 : 1);
            for (int md = 0; md < modes && mono_now() < work_deadline - 2.0; ++md) {
                State st;
                if (!build_state_from_config(sd, bo, &configs[ci], st, rng, md != 0)) continue;
                if (K > 0 && K < sd.B) {
                    double slice = (ci < 6 ? 5.5 : 0.9);
                    polish_fixed_big(st, K, min(work_deadline - 1.0, mono_now() + slice), ci < 6 ? 1 : 0);
                }
                else polish_state(st, min(work_deadline - 1.0, mono_now() + 5.0), 1);
                consider(st, configs[ci].lb);
            }
        }
    } else {
        for (int md = 0; md < 6 && mono_now() < work_deadline - 2.0; ++md) {
            State st(sd);
            if (!greedy_all_balanced(st, rng, md != 0)) continue;
            polish_state(st, min(work_deadline - 1.0, mono_now() + 5.0), 2);
            consider(st, INF_D);
        }
    }
    if (pool.empty()) return false;
    sort(pool.begin(), pool.end(), [](const CandidateState &a, const CandidateState &b) { return a.st.obj < b.st.obj; });
    cerr << "initial pool:";
    for (int i = 0; i < min<int>((int)pool.size(), 5); ++i) cerr << " " << setprecision(8) << pool[i].st.obj;
    cerr << "\n";
    int keepPool = min<int>((int)pool.size(), 6);
    if (keepPool > 1) pool.resize(keepPool);
    // Fully polish the selected configurations before pair optimization.
    for (int i = 0; i < (int)pool.size() && mono_now() < work_deadline - 2.0; ++i) {
        if (K > 0 && K < sd.B) polish_fixed_big(pool[i].st, K, min(work_deadline - 1.0, mono_now() + 4.5), 1);
        if (pool[i].st.obj < best.obj) best = pool[i].st;
    }
    sort(pool.begin(), pool.end(), [](const CandidateState &a, const CandidateState &b) { return a.st.obj < b.st.obj; });

    // Devote the largest initial slice to the strongest starting state, then
    // check the next best configurations while time remains.
    for (int i = 0; i < (int)pool.size() && mono_now() < work_deadline - 2.0; ++i) {
        double rem = max(0.0, work_deadline - mono_now());
        double slice = (i == 0 ? min(110.0, rem * 0.55) : min(20.0, rem * 0.15));
        double t0 = mono_now();
        int nimp = pair_sweep(pool[i].st, min(work_deadline - 1.5, t0 + slice), 44, 240, seed + 1000 + i * 97);
        polish_state(pool[i].st, min(work_deadline - 1.0, mono_now() + 3.0), 1);
        cerr << "config sweep " << i << ": obj=" << setprecision(10) << pool[i].st.obj
             << " imp=" << nimp << " dt=" << setprecision(3) << (mono_now() - t0) << "\n";
        if (pool[i].st.obj < best.obj) best = pool[i].st;
    }

    // Intensify the best solution with increasingly broad pair sweeps.
    int round = 0;
    int failed = 0;
    bool best_pair_checked = false;
    while (mono_now() < work_deadline - 2.0) {
        ++round;
        if (!best_pair_checked) {
            State trial = best;
            double trialStart = mono_now();
            double allow = min(work_deadline - 1.2, trialStart + 45.0);
            bool full_check = true;
            pair_sweep(trial, allow, 44, 500, seed + 5000 + round * 1009, &full_check);
            polish_state(trial, min(work_deadline - 0.8, mono_now() + 4.0), 1);
            if (trial.obj < best.obj - 1e-10) {
                best = trial;
                failed = 0;
                cerr << "intensify round " << round << " improved to " << setprecision(10) << best.obj
                     << " dt=" << setprecision(3) << (mono_now() - trialStart) << "\n";
                continue;
            }
            best_pair_checked = full_check;
        }
        // Random kick from best, then descend and optimize pairs briefly.
        State kicked = best;
        int kicks = (failed % 4 == 3 ? 8 + (int)(rng() % 16) : 2 + (int)(rng() % 9));
        for (int q = 0; q < kicks; ++q) {
            int i = (int)(rng() % sd.n), j = (int)(rng() % sd.n);
            if (kicked.bin[i] == kicked.bin[j] || !cap_swap_state(kicked, i, j)) continue;
            apply_swap_state(kicked, i, j);
        }
        polish_state(kicked, min(work_deadline - 1.0, mono_now() + 5.0), 1);
        if (kicked.obj < best.obj) { best = kicked; failed = 0; best_pair_checked = false; continue; }
        double rem = work_deadline - mono_now();
        if (rem > 5.0) {
            double cap = min(work_deadline - 1.0, mono_now() + min(16.0, rem * 0.22));
            pair_sweep(kicked, cap, 44, 160, seed + 9000 + round * 193);
            polish_state(kicked, min(work_deadline - 0.8, mono_now() + 3.0), 1);
            if (kicked.obj < best.obj) { best = kicked; failed = 0; best_pair_checked = false; continue; }
        }
        ++failed;
        // Occasionally restart the small-bin allocation for a near-optimal config.
        if (!configs.empty() && failed % 4 == 0 && work_deadline - mono_now() > 12.0) {
            int ci = (round / 4) % min<int>((int)configs.size(), 8);
            State fresh;
            if (build_state_from_config(sd, bo, &configs[ci], fresh, rng, true)) {
                polish_fixed_big(fresh, K, min(work_deadline - 2.0, mono_now() + 0.45 * max(0.0, work_deadline - mono_now())), 1);
                pair_sweep(fresh, min(work_deadline - 1.0, mono_now() + 18.0), 44, 160, seed + 13000 + round * 71);
                polish_state(fresh, min(work_deadline - 0.8, mono_now() + 3.0), 1);
                if (fresh.obj < best.obj) { best = fresh; best_pair_checked = false; }
            }
        }
    }
    return true;
}

int main(int argc, char **argv) {
    if (argc < 3) return 2;
    string input = argv[1], output = argv[2];
    double start = mono_now();
    double deadline = start + 295.0;
    if (const char *ds = getenv("MEB_CASE_DEADLINE")) {
        char *endp = nullptr;
        double v = strtod(ds, &endp);
        if (endp != ds && isfinite(v)) deadline = v;
    }
    double work_deadline = deadline - 1.8;
    try {
        MPSModel m = parse_mps(input);
        SolData sd;
        string err;
        if (!detect_structure(m, sd, err)) {
            cerr << "specialized detection failed: " << err << "\n";
            return 10;
        }
        if (const char *ps = getenv("SLV_PAIR")) {
            State dbg(sd);
            mt19937_64 rng(1);
            const char *hf = getenv("SLV_HINT");
            if (hf) { ifstream in(hf); for (int i = 0; i < sd.n; ++i) in >> dbg.bin[i]; dbg.rebuild(); }
            else if (!greedy_all_balanced(dbg, rng, false)) return 11;
            int a = 0, b = 1; sscanf(ps, "%d,%d", &a, &b);
            PairMITM pm; double t0 = mono_now();
            bool imp = pm.optimize(dbg, a, b, mono_now() + 120.0, 1);
            cerr << "pair " << a << "," << b << " imp=" << imp << " obj=" << setprecision(12) << dbg.obj
                 << " time=" << (mono_now() - t0) << "\n";
            return 0;
        }
        State best(sd);
        best.obj = INF_D;
        if (mono_now() < work_deadline) {
            solve_specialized(sd, work_deadline, best, 20261223ULL);
        }
        if (!isfinite(best.obj) && mono_now() < deadline - 0.25) {
            State quick(sd);
            mt19937_64 rng(20261223ULL);
            if (greedy_all_balanced(quick, rng, false)) best = quick;
        }
        if (!isfinite(best.obj)) {
            cerr << "no specialized solution\n";
            return 10;
        }
        if (!write_solution_json(m, sd, best, output, err)) {
            cerr << "specialized solution failed validation: " << err << "\n";
            return 10;
        }
        cerr << "specialized solved obj=" << setprecision(12) << best.obj
             << " time=" << setprecision(3) << (mono_now() - start) << "\n";
        return 0;
    } catch (const exception &e) {
        cerr << "error: " << e.what() << "\n";
        return 10;
    }
}

