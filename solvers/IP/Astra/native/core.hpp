#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <tuple>
#include <vector>
using namespace std;
using Clock = chrono::steady_clock;
using Mask = __uint128_t;
constexpr double INF = 1e60;
inline const auto started = Clock::now();
inline double seconds() {return chrono::duration<double>(Clock::now()-started).count();}
struct V {
    double v[3];
    constexpr V() : v{} {}
    constexpr V(double x) : v{x,x,x} {}
    constexpr V(double x,double y,double z) : v{x,y,z} {}
    constexpr double operator[](int k) const {return v[k];}
    constexpr double& operator[](int k) {return v[k];}
    constexpr V operator+(V a) const {return {v[0]+a[0],v[1]+a[1],v[2]+a[2]};}
    constexpr V operator-(V a) const {return {v[0]-a[0],v[1]-a[1],v[2]-a[2]};}
    constexpr V operator*(double a) const {return {v[0]*a,v[1]*a,v[2]*a};}
    constexpr V operator/(double a) const {return *this*(1/a);}
    constexpr V& operator+=(V a) {return *this = *this + a;}
    constexpr V& operator-=(V a) {return *this = *this - a;}
    constexpr double dot(V a) const {return v[0]*a[0]+v[1]*a[1]+v[2]*a[2];}
    constexpr double sum() const {return v[0]+v[1]+v[2];}
    constexpr double low() const {return min({v[0],v[1],v[2]});}
    constexpr double high() const {return max({v[0],v[1],v[2]});}
    constexpr V cmax(V a) const {return {max(v[0],a[0]),max(v[1],a[1]),max(v[2],a[2])};}
    constexpr V pos() const {return cmax(V());}
};
inline istream &operator>>(istream& s,V& a) {return s >> a[0] >> a[1] >> a[2];}
inline ostream &operator<<(ostream& s,V a) {return s << '(' << a[0] << ' ' << a[1] << ' ' << a[2] << ')';}
struct Instance {
    int n,b,h,m;
    V c,p,def;
    vector<int> big,small;
    vector<V> w;
    bool read() {
        if(!(cin >> n >> b >> c >> p)) return false;
        w.resize(n);
        def = V(b);
        for(int i=0;i<n;++i){
            if(!(cin >> w[i])) return false;
            def-=w[i];
            (w[i].low()>.5?big:small).push_back(i);
        }
        h=big.size();
        m=b-h;
        return h<=10 && m>=1 && n<=128;
    }
};
inline Mask bitFor(int i) {return Mask(1)<<i;}
