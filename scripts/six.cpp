// Injectivity on all six-element sets. A collision in this coarser
// projection is a reason to stop, never a certificate of dependence.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using U = std::uint64_t;
constexpr unsigned shards=1024, size=1<<21;
struct Triple {
    U a;
    std::array<unsigned,4> b;
    int last;
};
Triple plus(Triple x, const Triple &y) {
    x.a+=y.a;
    for (int i=0; i<4; ++i) x.b[i]+=y.b[i];
    return x;
}
U code(const Triple &x) {
    U z=0;
    for (auto b:x.b) z=27*z+b%27;
    return z;
}
struct Entry { U a; unsigned b; };
int main() {
    Triple a[101]{};
    for (auto &x:a) {
        if (!(std::cin>>x.a)) return 1;
        for (auto &b:x.b) if (!(std::cin>>b) || b>=27) return 1;
    }
    std::vector<Triple> prefix[shards], suffix[shards];
    for (int i=0; i<101; ++i) for (int j=i+1; j<101; ++j)
        for (int k=j+1; k<101; ++k) {
            auto t=plus(plus(a[i],a[j]),a[k]);
            t.last=k;
            prefix[t.a%shards].push_back(t);
            t.last=i;
            suffix[t.a%shards].push_back(t);
        }
    U total=0, hits=0;
    #pragma omp parallel reduction(+:total,hits)
    {
        std::vector<Entry> table(size);
        #pragma omp for schedule(dynamic)
        for (unsigned r=0; r<shards; ++r) {
            for (auto &e:table) e.b=0;
            unsigned used=0;
            for (unsigned s=0; s<shards; ++s) {
                auto &back=suffix[(r+shards-s)%shards];
                for (auto &x:prefix[s]) {
                    // The suffix list is sorted by its first index.
                    for (auto it=back.rbegin(); it!=back.rend() && it->last>x.last; ++it) {
                        auto v=plus(x,*it);
                        unsigned b=1+code(v);
                        unsigned p=(v.a>>10)%size;
                        while (table[p].b && !(table[p].a==v.a && table[p].b==b))
                            p=(p+1)%size;
                        if (table[p].b) ++hits;
                        else {
                            table[p]={v.a,b};
                            ++used;
                            assert(used<size);
                        }
                        ++total;
                    }
                }
            }
        }
    }
    std::cout << total << " sums, " << hits << " repeated\n";
    return hits ? 2 : 0;
}
