// Check positive comparisons on at most eight distinct indices, modulo simultaneous sign.
// Input rows: node, G, d, u, v, 11 scaled large-prime values, t, Psi, L2, L3, L5.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

using I = std::int64_t;
using U = std::uint64_t;
constexpr int N = 101, R = 20;
using Row = std::array<I, R>;
std::array<Row, N> columns;
int node[N];
U weight[N];
I passed[9]{}, with_line[9]{}, full[9]{};

struct Term {
    std::uint32_t key, word;
};
std::vector<Term> bucket;

// Hash only exact integer coordinates, modulo 2^64 with unsigned arithmetic.
// Equal sums up to sign have identical keys. The converse is never assumed.
void generate(unsigned shard, int start, int depth, U value, std::uint32_t word) {
    if (depth) {
        U h = std::min(value, U(0)-value);
        U upper = h >> 29;
        if ((upper & 3) == shard)
            bucket.push_back({std::uint32_t(upper >> 2), word});
    }
    if (depth == 4) return;
    for (int j = start; j < N; ++j) {
        auto w = (word << 8) | (j+1);
        generate(shard, j+1, depth+1, value+weight[j], w);
        if (depth) generate(shard, j+1, depth+1, value-weight[j], w | 128);
    }
}

struct Part {
    int size = 0;
    int id[4]{}, sign[4]{};
    explicit Part(std::uint32_t w) {
        // Recover indices in descending order.
        for (; w; w >>= 8) {
            id[size] = (w & 127)-1;
            sign[size++] = w & 128 ? -1 : 1;
        }
    }
    I sum(int i) const {
        I s = 0;
        for (int j = 0; j < size; ++j) s += sign[j]*columns[id[j]][i];
        return s;
    }
    void print(int factor) const {
        for (int j = size-1; j >= 0; --j)
            std::cout << (factor*sign[j] > 0 ? " +" : " -") << node[id[j]];
    }
};

void check(const Part& left, const Part& right) {
    // Unique split into the first floor(n/2) terms and the remaining terms.
    if (left.size > right.size || right.size-left.size > 1 ||
        left.id[0] >= right.id[right.size-1]) return;
    int n = left.size+right.size;
    for (int sign : {1,-1}) {
        Row s;
        bool ok = true;
        for (int i = 0; i < R; ++i) {
            s[i] = left.sum(i)+sign*right.sum(i);
            if (i >= 1 && i <= 3) s[i] %= 5;
            if (i < 15 && s[i]) { ok = false; break; }
        }
        if (!ok) continue;
        ++passed[n];
        if (s[15]) ++with_line[n];
        else if (s[16] || s[17] || s[18] || s[19]) continue;
        else ++full[n];
        std::cout << (s[15] ? "line" : "full");
        left.print(1);
        right.print(sign);
        std::cout << '\n';
    }
}

int main() {
    U seed = 123456789, factors[R];
    for (int i = 0; i < R; ++i) {
        seed = seed*6364136223846793005ULL+1442695040888963407ULL;
        factors[i] = seed;
    }
    for (int j = 0; j < N; ++j) {
        if (!(std::cin >> node[j]) || (j && node[j] <= node[j-1])) return 1;
        for (int i = 0; i < R; ++i) {
            auto& x = columns[j][i];
            if (!(std::cin >> x) || x <= -(I(1)<<58) || x >= (I(1)<<58)) return 1;
            if (i == 0 || (i >= 4 && i < 15)) weight[j] += factors[i]*U(x);
        }
        if (!columns[j][0]) return 1;  // no one-term solution
    }
    bucket.reserve(8500000);
    I total = 0;
    for (unsigned shard = 0; shard < 4; ++shard) {
        bucket.clear();
        generate(shard, 0, 0, 0, 0);
        total += bucket.size();
        std::sort(bucket.begin(), bucket.end(),
                  [](Term a, Term b){return a.key < b.key;});
        for (std::size_t i = 0; i < bucket.size(); ++i) {
            for (auto j = i+1; j < bucket.size() && bucket[i].key == bucket[j].key; ++j) {
                Part a(bucket[i].word), b(bucket[j].word);
                check(a,b);
                check(b,a);
            }
        }
    }
    assert(total == 33340201);
    const I expected[9]{0,0,0,0,0,0,4,2,1922};
    for (int n = 1; n <= 8; ++n)
        assert(passed[n] == expected[n] && !with_line[n] && full[n] == (n == 8 ? 4 : 0));
    std::cout << "Part count " << total << '\n';
    for (int n = 1; n <= 8; ++n)
        std::cout << n << ' ' << passed[n] << ' ' << with_line[n] << ' ' << full[n] << '\n';
}
