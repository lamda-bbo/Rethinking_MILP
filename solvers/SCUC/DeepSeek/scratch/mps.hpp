#pragma once
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

struct MpsEntry {
    int row;
    int col;
    double val;
};

struct MpsModel {
    std::vector<std::string> row_names;
    std::vector<char> row_type;          // N, E, L, G
    std::vector<double> rhs;
    std::vector<double> rng;
    std::vector<char> has_rng;
    std::vector<double> row_lo, row_hi;

    std::vector<std::string> col_names;
    std::unordered_map<std::string,int> col_id;
    std::unordered_map<std::string,int> row_id;
    std::vector<double> lb, ub;
    std::vector<double> cost;
    std::vector<char> is_int;

    // Sparse constraint matrix, both CSR and CSC. The N (objective) row is empty.
    std::vector<int> row_ptr;
    std::vector<int> row_col;
    std::vector<double> row_val;
    std::vector<int> col_ptr;
    std::vector<int> col_row;
    std::vector<double> col_val;

    int obj_row = -1;
    int num_rows = 0;
    int num_cols = 0;

    int find_row(const std::string& s) const {
        auto it = row_id.find(s);
        return it == row_id.end() ? -1 : it->second;
    }
    int find_col(const std::string& s) const {
        auto it = col_id.find(s);
        return it == col_id.end() ? -1 : it->second;
    }
};

inline void split_ws(const std::string& s, std::vector<std::string>& out) {
    out.clear();
    const char* p = s.c_str();
    while (*p) {
        while (*p && std::isspace(static_cast<unsigned char>(*p))) ++p;
        if (!*p) break;
        const char* q = p;
        while (*q && !std::isspace(static_cast<unsigned char>(*q))) ++q;
        out.emplace_back(p, q - p);
        p = q;
    }
}

inline bool parse_mps(const std::string& path, MpsModel& m) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    static char filebuf[1 << 20];
    in.rdbuf()->pubsetbuf(filebuf, sizeof(filebuf));

    std::string line;
    std::vector<std::string> tok;
    tok.reserve(12);
    enum Sec { NONE, ROWS, COLUMNS, RHS, RANGES, BOUNDS, DONE } sec = NONE;
    bool int_mode = false;
    std::vector<MpsEntry> entries;
    entries.reserve(2000000);
    m.row_names.reserve(300000);
    m.col_names.reserve(150000);
    m.row_id.reserve(400000);
    m.col_id.reserve(200000);

    // Bound construction flags
    std::vector<char> has_lb, has_ub, fixed, binary;

    while (std::getline(in, line)) {
        size_t a = 0, b = line.size();
        while (a < b && std::isspace(static_cast<unsigned char>(line[a]))) ++a;
        while (b > a && std::isspace(static_cast<unsigned char>(line[b-1]))) --b;
        if (a == b) continue;

        // Fast section detection
        size_t len = b - a;
        const char* p = line.data() + a;
        auto is_keyword = [&](const char* kw) {
            size_t kl = std::strlen(kw);
            if (len < kl || std::memcmp(p, kw, kl) != 0) return false;
            return len == kl || p[kl] == ' ' || p[kl] == '\t';
        };
        if (is_keyword("NAME")) { sec = NONE; continue; }
        if (len == 4 && std::memcmp(p, "ROWS", 4) == 0) { sec = ROWS; continue; }
        if (len == 7 && std::memcmp(p, "COLUMNS", 7) == 0) { sec = COLUMNS; continue; }
        if (len == 3 && std::memcmp(p, "RHS", 3) == 0) { sec = RHS; continue; }
        if (len == 6 && std::memcmp(p, "RANGES", 6) == 0) { sec = RANGES; continue; }
        if (len == 6 && std::memcmp(p, "BOUNDS", 6) == 0) { sec = BOUNDS; continue; }
        if (len == 6 && std::memcmp(p, "ENDATA", 6) == 0) { sec = DONE; break; }

        std::string s(line.data() + a, len);
        split_ws(s, tok);
        if (tok.empty()) continue;

        if (sec == ROWS) {
            if (tok.size() < 2) continue;
            char rt = tok[0][0];
            int id = (int)m.row_names.size();
            m.row_id.emplace(tok[1], id);
            m.row_names.push_back(tok[1]);
            m.row_type.push_back(rt);
            m.rhs.push_back(0.0);
            m.rng.push_back(0.0);
            m.has_rng.push_back(0);
            if (rt == 'N' && m.obj_row < 0) m.obj_row = id;
        } else if (sec == COLUMNS) {
            if ((tok.size() >= 3 && tok[1] == "'MARKER'") || tok[0] == "MARKER") {
                const std::string& tag = (tok.back().find("INTORG") != std::string::npos) ? tok.back() : tok[tok.size()-1];
                if (tag.find("INTORG") != std::string::npos) int_mode = true;
                else if (tag.find("INTEND") != std::string::npos) int_mode = false;
                continue;
            }
            if (tok.size() < 3) continue;
            const std::string& cn = tok[0];
            auto cit = m.col_id.find(cn);
            int cid;
            if (cit == m.col_id.end()) {
                cid = (int)m.col_names.size();
                m.col_id.emplace(cn, cid);
                m.col_names.push_back(cn);
                m.lb.push_back(0.0);
                m.ub.push_back(std::numeric_limits<double>::infinity());
                m.cost.push_back(0.0);
                m.is_int.push_back(int_mode ? 1 : 0);
                has_lb.push_back(0); has_ub.push_back(0); fixed.push_back(0); binary.push_back(0);
            } else cid = cit->second;
            for (size_t k = 1; k + 1 < tok.size(); k += 2) {
                int rid = m.find_row(tok[k]);
                if (rid < 0) continue;
                double v = std::strtod(tok[k+1].c_str(), nullptr);
                if (rid == m.obj_row) m.cost[cid] += v;
                else entries.push_back({rid, cid, v});
            }
        } else if (sec == RHS) {
            size_t start = (tok.size() % 2 == 1) ? 1 : 0;
            for (size_t k = start; k + 1 < tok.size(); k += 2) {
                int rid = m.find_row(tok[k]);
                if (rid >= 0) m.rhs[rid] = std::strtod(tok[k+1].c_str(), nullptr);
            }
        } else if (sec == RANGES) {
            size_t start = (tok.size() % 2 == 1) ? 1 : 0;
            for (size_t k = start; k + 1 < tok.size(); k += 2) {
                int rid = m.find_row(tok[k]);
                if (rid >= 0) { m.rng[rid] = std::strtod(tok[k+1].c_str(), nullptr); m.has_rng[rid] = 1; }
            }
        } else if (sec == BOUNDS) {
            if (tok.size() < 3) continue;
            const std::string& bt = tok[0];
            auto cit = m.col_id.find(tok[2]);
            if (cit == m.col_id.end()) continue;
            int cid = cit->second;
            double val = (tok.size() >= 4) ? std::strtod(tok[3].c_str(), nullptr) : 0.0;
            if (bt == "LO") { m.lb[cid] = val; has_lb[cid] = 1; }
            else if (bt == "UP") { m.ub[cid] = val; has_ub[cid] = 1; }
            else if (bt == "FX") { m.lb[cid] = m.ub[cid] = val; has_lb[cid] = has_ub[cid] = 1; fixed[cid] = 1; }
            else if (bt == "FR") { m.lb[cid] = -std::numeric_limits<double>::infinity(); m.ub[cid] = std::numeric_limits<double>::infinity(); has_lb[cid] = has_ub[cid] = 1; }
            else if (bt == "MI") { m.lb[cid] = -std::numeric_limits<double>::infinity(); m.ub[cid] = 0.0; has_lb[cid] = has_ub[cid] = 1; }
            else if (bt == "PL") { m.ub[cid] = std::numeric_limits<double>::infinity(); has_ub[cid] = 1; }
            else if (bt == "BV") { binary[cid] = 1; m.is_int[cid] = 1; }
            else if (bt == "LI") { m.lb[cid] = val; has_lb[cid] = 1; m.is_int[cid] = 1; }
            else if (bt == "UI") { m.ub[cid] = val; has_ub[cid] = 1; m.is_int[cid] = 1; }
        }
    }
    m.num_rows = (int)m.row_names.size();
    m.num_cols = (int)m.col_names.size();

    // Binary type supplies [0,1] only when explicit bounds did not already constrain the variable.
    for (int j = 0; j < m.num_cols; ++j) {
        if (binary[j] && !fixed[j]) {
            if (!has_lb[j] && m.lb[j] < 0.0) m.lb[j] = 0.0;
            if (!has_ub[j] && m.ub[j] > 1.0) m.ub[j] = 1.0;
        }
    }

    m.row_lo.assign(m.num_rows, -std::numeric_limits<double>::infinity());
    m.row_hi.assign(m.num_rows,  std::numeric_limits<double>::infinity());
    for (int i = 0; i < m.num_rows; ++i) {
        char rt = m.row_type[i];
        double r = m.rhs[i];
        if (rt == 'N') continue;
        if (rt == 'E') {
            m.row_lo[i] = r; m.row_hi[i] = r;
            if (m.has_rng[i]) {
                if (m.rng[i] >= 0) m.row_hi[i] = r + m.rng[i];
                else m.row_lo[i] = r + m.rng[i];
            }
        } else if (rt == 'L') {
            m.row_hi[i] = r;
            if (m.has_rng[i]) m.row_lo[i] = r - std::fabs(m.rng[i]);
        } else if (rt == 'G') {
            m.row_lo[i] = r;
            if (m.has_rng[i]) m.row_hi[i] = r + std::fabs(m.rng[i]);
        }
    }

    // Build CSR and CSC.
    m.row_ptr.assign(m.num_rows + 1, 0);
    m.col_ptr.assign(m.num_cols + 1, 0);
    for (const auto& e : entries) { ++m.row_ptr[e.row + 1]; ++m.col_ptr[e.col + 1]; }
    for (int i = 0; i < m.num_rows; ++i) m.row_ptr[i+1] += m.row_ptr[i];
    for (int j = 0; j < m.num_cols; ++j) m.col_ptr[j+1] += m.col_ptr[j];
    m.row_col.resize(entries.size());
    m.row_val.resize(entries.size());
    m.col_row.resize(entries.size());
    m.col_val.resize(entries.size());
    std::vector<int> rcur(m.row_ptr.begin(), m.row_ptr.end() - 1);
    std::vector<int> ccur(m.col_ptr.begin(), m.col_ptr.end() - 1);
    for (const auto& e : entries) {
        int rp = rcur[e.row]++;
        m.row_col[rp] = e.col; m.row_val[rp] = e.val;
        int cp = ccur[e.col]++;
        m.col_row[cp] = e.row; m.col_val[cp] = e.val;
    }
    return true;
}

struct VerifyResult {
    int bound_viol = 0, row_viol = 0, int_viol = 0, nonfinite = 0;
    double max_bound_err = 0.0, max_row_err = 0.0, max_int_err = 0.0;
    double objective = 0.0;
};

inline VerifyResult verify_solution(const MpsModel& m, const std::vector<double>& x, double tol=1e-6) {
    VerifyResult vr;
    int n = m.num_cols;
    for (int j = 0; j < n; ++j) {
        double v = x[j];
        if (!std::isfinite(v)) { vr.nonfinite++; continue; }
        double e1 = m.lb[j] > -1e290 ? std::max(0.0, m.lb[j] - v) : 0.0;
        double e2 = m.ub[j] <  1e290 ? std::max(0.0, v - m.ub[j]) : 0.0;
        double e = std::max(e1, e2);
        if (e > vr.max_bound_err) vr.max_bound_err = e;
        if (e > tol) vr.bound_viol++;
        if (m.is_int[j]) {
            double ie = std::fabs(v - std::round(v));
            if (ie > vr.max_int_err) vr.max_int_err = ie;
            if (ie > tol) vr.int_viol++;
        }
        vr.objective += m.cost[j] * v;
    }
    for (int i = 0; i < m.num_rows; ++i) {
        if (m.row_type[i] == 'N') continue;
        double a = 0.0;
        for (int p = m.row_ptr[i]; p < m.row_ptr[i+1]; ++p) a += m.row_val[p] * x[m.row_col[p]];
        double e1 = (m.row_lo[i] > -1e290) ? std::max(0.0, m.row_lo[i] - a) : 0.0;
        double e2 = (m.row_hi[i] <  1e290) ? std::max(0.0, a - m.row_hi[i]) : 0.0;
        double e = std::max(e1, e2);
        if (e > vr.max_row_err) vr.max_row_err = e;
        if (e > tol) vr.row_viol++;
    }
    return vr;
}
