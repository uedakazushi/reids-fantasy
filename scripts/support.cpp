// Exact nonexistence check for the three exceptional vectors in support.py.
// Each scalar hash is additive modulo 2^64. Collisions can only add matches.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using I = std::int64_t;
using U = std::uint64_t;
struct Value {
    U h = 0;
    int c = 0;
    I d = 0;
};
int add[125][125], neg[125];
Value operator+(Value a, Value b) { return {a.h+b.h, add[a.c][b.c], a.d+b.d}; }
Value operator-(Value a, Value b) { return {a.h-b.h, add[a.c][neg[b.c]], a.d-b.d}; }
using Var = std::array<Value, 3>;
Var v[102];
Value goal;

// Start at the cheapest assignment. Each noninitial choice occurs at a
// distinct index in increasing order. Entries are sorted by second cost.
template<class F> void generate(const std::vector<Var>& cols, int first, Value val, F& f) {
    f(val);
    for (int j = first; j < int(cols.size()); ++j) {
        if (val.d+cols[j][1].d > goal.d/2) break;
        generate(cols, j+1, val+cols[j][1], f);
        if (val.d+cols[j][2].d <= goal.d/2)
            generate(cols, j+1, val+cols[j][2], f);
    }
}

constexpr int M = 1<<20;
std::array<int, M> pos;
struct Item { U h; int c, idx; };
std::vector<Item> tab;
I passed, hits;

void split(int cut) {
    // Swap the first 'cut' pairs and omit the pair at 'cut'. For at least
    // one cut both remaining sides fit half the budget of any solution.
    std::vector<Var> left, right;
    for (int j = 0; j < 51; ++j) if (j != cut) {
        left.push_back(v[2*j+(j < cut)]);
        right.push_back(v[2*j+(j > cut)]);
    }
    pos.fill(-1);
    tab.clear();
    auto record = [](Value a) {
        int j = a.h & (M-1);
        assert(tab.size() < (1u<<30));
        tab.push_back({a.h, a.c, pos[j]});
        pos[j] = int(tab.size())-1;
        ++passed;
    };
    generate(left, 0, {}, record);
    std::vector<Value> targets;
    for (auto x : v[2*cut]) for (auto y : v[2*cut+1])
        if (x.d+y.d <= goal.d) targets.push_back(goal-x-y);
    // Left cost is already bounded by half. Dropping it from the final
    // sum-of-costs test can only add matches. We require zero matches.
    auto compare = [&](Value b) {
        ++passed;
        for (auto w : targets) {
            Value a = w-b;
            if (a.d < 0) continue;
            for (int j = pos[a.h & (M-1)]; j != -1; j = tab[j].idx)
                if (tab[j].h == a.h && tab[j].c == a.c) ++hits;
        }
    };
    generate(right, 0, {}, compare);
}

int main() {
    for (int a = 0; a < 125; ++a) for (int b = 0; b < 125; ++b) {
        int r = 0;
        for (int k : {1,5,25}) r += k*((a/k+b/k)%5);
        add[a][b] = r;
        if (!r) neg[a] = b;
    }
    for (int n = 0; n < 3; ++n) {
        goal = {};
        if (!(std::cin >> goal.d >> goal.h) || goal.d < 0 || goal.d >= (I(1)<<32)) return 1;
        std::array<bool, 101> seen{};
        for (int j = 0; j < 101; ++j) {
            int idx, d, u, w;
            U h;
            if (!(std::cin >> idx >> h >> d >> u >> w)) return 1;
            if (idx < 0 || idx >= 101 || seen[idx]) return 1;
            seen[idx] = true;
            for (int x : {d,u,w}) if (x < 0 || x >= 5) return 1;
            int t = d+5*u+25*w;
            v[j] = {Value{h,t}, Value{0-h,neg[t]}, Value{}};
            for (auto &x : v[j])
                if (!(std::cin >> x.d) || x.d < 0 || x.d >= (I(1)<<32)) return 1;
            std::sort(v[j].begin(), v[j].end(), [](Value a, Value b){ return a.d < b.d; });
            if (v[j][0].d || (j && v[j][1].d < v[j-1][1].d)) return 1;
            goal = goal-v[j][0];
            for (int l : {1,2}) v[j][l] = v[j][l]-v[j][0];
            v[j][0] = {};
        }
        // v[101] is a dummy with zero cost and image.
        hits = passed = 0;
        for (int i = 0; i < 51; ++i) split(i);
        std::cout << n << " enumerated " << passed << " hits " << hits << std::endl;
        if (hits) return 1;
    }
}
