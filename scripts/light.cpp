// Light words in the rank-30 ternary code, up to sign.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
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
array<Word,30> rows;
set<array<Bits,4>> seen;
void record(Word w){
   array<Bits,4> a={w.x[0],w.x[1],w.y[0],w.y[1]};
   array<Bits,4> b={w.y[0],w.y[1],w.x[0],w.x[1]};
   seen.insert(min(a,b));
}
template<int k> void visit(Word v={},int p=0){
    for(int i=p;i<31-k;i++){
        auto b=rows[i];
        if constexpr(k>1){
            visit<k-1>(v+b,i+1);
            if(p) visit<k-1>(v+(b+b),i+1);
        }else{
            if(v.distance(b)<=26)record(v+(b+b));
            if(p && v.distance(b+b)<=26)record(v+b);
        }
    }
}
int main(){
    for(int t=0;t<3;++t){
        rows={};
        for (auto &a: rows) for (int j=0; j<101; ++j) {
            char v;
            if (!(cin >> v) || v<'0' || v>'2') return 1;
            if (v!='0') (v=='1' ? a.x : a.y)[j/64] |= Bits(1) << (j%64);
        }
        visit<1>();visit<2>();visit<3>();visit<4>();
        visit<5>();visit<6>();visit<7>();visit<8>();
    }
    array<int,27> counts{};
    for(auto a:seen){
        ++counts[__builtin_popcountll(a[0]|a[2])+__builtin_popcountll(a[1]|a[3])];
    }
    for(int i=0;i<27;++i)cout << counts[i] << " ";
    cout << endl;
}
