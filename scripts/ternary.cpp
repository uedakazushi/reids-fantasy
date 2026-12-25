// For each of the 3^5 cosets of the first 16 rows, count weights exactly.
// Entry j is a pair of bit masks for the coordinates equal to 1 and 2.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using Bits = uint64_t;
struct Word {
    Bits x[2]{}, y[2]{};
    Word operator+(const Word &b) const {
        Word c;
        for (int i=0; i<2; ++i) {
            Bits a0 = ~(x[i] | y[i]), b0 = ~(b.x[i] | b.y[i]);
            c.x[i] = (a0 & b.x[i]) | (x[i] & b0) | (y[i] & b.y[i]);
            c.y[i] = (a0 & b.y[i]) | (y[i] & b0) | (x[i] & b.x[i]);
        }
        return c;
    }
    int distance(const Word &b) const {
        int w = 0;
        for (int i=0; i<2; ++i)
            w += __builtin_popcountll((x[i]^b.x[i]) | (y[i]^b.y[i]));
        return w;
    }
};
array<Word,21> rows;
vector<Word> span_rows(int begin, int end) {
    vector<Word> out(1);
    for (int i=end-1; i>=begin; --i) {
        auto n = out.size();
        out.resize(3*n);
        for (size_t j=0; j<2*n; ++j) out[j+n] = out[j]+rows[i];
    }
    return out;
}
int main() {
    for (auto &a: rows) for (int j=0; j<101; ++j) {
        int v;
        if (!(cin >> v) || v<0 || v>2) return 1;
        if (v) (v==1 ? a.x : a.y)[j/64] |= Bits(1) << (j%64);
    }
    auto a = span_rows(0,8), b = span_rows(8,16), c = span_rows(16,21);
    vector<array<int,102>> counts(c.size());
    // The two opposite cosets have identical distributions.
    #pragma omp parallel for schedule(dynamic)
    for (int r=0; r<243; ++r) {
        int first=r;
        while (first>=3) first/=3;
        if (first==2) continue;
        auto &z=counts[r];
        for (const auto &v:b) {
            auto t=v+c[r];
            for (const auto &u:a) ++z[u.distance(t)];
        }
        int neg=0;
        for (int i=1; i<243; i*=3) neg+=i*((3-r/i%3)%3);
        counts[neg]=z;
    }
    for (auto &z:counts) {
        int total=0;
        for (int x:z) { cout << x << ' '; total+=x; }
        assert(total==43046721);
        cout << '\n';
    }
}
