// Compare projected sums of seven distinct columns. Recheck hits using full rows.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using U = std::uint64_t;
// Compile without -DSEVEN for the smaller six-element check.
#ifdef SEVEN
constexpr unsigned shards=8192, size=1<<22;
#define SHIFT 13
#else
constexpr unsigned shards=1024, size=1<<21;
#define SHIFT 10
#endif
struct Triple {
    U a;
    std::array<unsigned,4> b;
    unsigned last,word;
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
struct Entry { U a; unsigned b,head; };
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
            t.word=((i*128+j)*128+k);
            prefix[t.a%shards].push_back(t);
#ifdef SEVEN
            for (int l=k+1; l<101; ++l) {
                auto u=plus(t,a[l]);
                u.last=i;
                u.word=t.word*128+l;
                suffix[u.a%shards].push_back(u);
            }
#else
            t.last=i;
            suffix[t.a%shards].push_back(t);
#endif
        }
    U total=0, hits=0;
    #pragma omp parallel reduction(+:total,hits)
    {
        std::vector<Entry> table(size);
        std::vector<unsigned> tail(size);
        #pragma omp for schedule(dynamic)
        for (unsigned r=0; r<shards; ++r) {
            if (r%512==0) std::cerr<<"Block "<<r<<std::endl;
            for (auto &e:table) e.b=0;
            unsigned used=0;
            for (unsigned s=0; s<shards; ++s) {
                auto &back=suffix[(r+shards-s)%shards];
                for (auto &x:prefix[s]) {
                    // The suffix list is sorted by its first index.
                    for (auto it=back.rbegin(); it!=back.rend() && it->last>x.last; ++it) {
                        auto v=plus(x,*it);
                        unsigned b=1+code(v);
                        unsigned p=(v.a>>SHIFT)%size;
                        while (table[p].b && !(table[p].a==v.a && table[p].b==b))
                            p=(p+1)%size;
                        if (table[p].b) {
                            ++hits;
                            #pragma omp critical
                            std::cout << table[p].head << ' ' << tail[p] << ' '
                                      << x.word << ' ' << it->word << std::endl;
                        }
                        else {
                            table[p]={v.a,b,x.word};
                            tail[p]=it->word;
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
#ifdef SEVEN
    assert(total==17199613200ULL);
    return hits == 4 ? 0 : 1;
#else
    assert(total==1267339920ULL);
    return hits ? 1 : 0;
#endif
}
