// Input from toric.py. C++17, GCC/Clang, 128-bit integer extension.
// Optional arguments: first and last interval, limit per interval (0 = all).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Mask = __uint128_t;
using Word = uint64_t;
using Point = array<int,4>;
constexpr int n=126;
constexpr Mask bit(int i) { return Mask(1)<<i; }
constexpr Mask all=bit(n)-1;
int first(Mask s) {
    return uint64_t(s) ? __builtin_ctzll(s) : 64+__builtin_ctzll(s>>64);
}
int size_of(Mask s) {
    return __builtin_popcountll(s)+__builtin_popcountll(s>>64);
}
int dot(Point x,Point y) {
    int r=0;
    for(int j=0;j<4;j++) r+=x[j]*y[j];
    return r;
}
Word powers[3][n+1];
vector<Word> values;
struct Summary {
    int h, correction;
    Word invariant;
};
struct Stats {
    // Flags 1 = occurs, 2 = polynomially complete, 4 = both sides complete.
    unsigned char seen[128][128]={};
    void record(Summary a, Summary b, bool iso, bool dual_iso) {
        assert(0<a.h && a.h<128 && 0<b.h && b.h<128);
        int mask=1;
        if(!a.correction) mask|=2;
        if(!a.correction && !b.correction) mask|=4;
        // Additional flags for the fixed quintic models (smooth is included).
        if(iso) mask|=8;
        if(iso && dual_iso) mask|=16;
        if(!iso) mask|=32;
        seen[b.h][a.h]|=mask;
    }
    void print() const {
        for(int k:{1,2,4,8,16,32}) {
            int count=0;
            for(auto &row:seen) for(auto h:row) count+=bool(h&k);
            cout<<' '<<count;
        }
        cout<<endl;
    }
} total;
struct Interval {
    Point X[n];
    Mask allowed[n]={}, level[3][n]={}, lines[n][n]={};
    // For each pair i<j: monomials not double along the line spanned
    // by i,j; then monomials contributing to each of the two tests
    // on the plane x_i=x_j=0.
    Mask hits[30]={};
    Stats stats;
    vector<Word> records;
    uint64_t count=0, limit;
    bool stopped=false;
    Interval(const array<Point,4> &B,uint64_t bound):limit(bound) {
        int k=0;
        for(int a=-1;a<=4;a++) for(int b=-1;b<=3-a;b++)
        for(int c=-1;c<=2-a-b;c++) for(int d=-1;d<=1-a-b-c;d++)
            X[k++]={a,b,c,d};
        assert(k==n);
        int w[n]={};
        Point Y[n];
        for(int i=0;i<4;i++) for(int j=0;j<4;j++) assert(B[i][j]==B[j][i]);
        for(int i=0;i<n;i++) for(int j=0;j<4;j++) Y[i][j]=dot(B[j],X[i]);
        // Increasing count of incompatible points, then lexicographic.
        array<int,n> order;
        for(int i=0;i<n;i++) {
            order[i]=i;
            for(Point y:Y) w[i]+=dot(X[i],y)<-1;
        }
        stable_sort(order.begin(),order.end(),[&](int i,int j){return w[i]<w[j];});
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
            int h=dot(X[order[i]],Y[order[j]])+1;
            if(h>=0) allowed[i]|=bit(j);
            if(h>=0 && h<3) level[h][i]|=bit(j);
        }
        for(int i=0;i<n;i++) {
            assert((i<6)==(allowed[i]==all));
            int m[5]={0,0,0,0,5}, t=0;
            for(int j=0;j<4;j++) {
                m[j]=X[order[i]][j]+1;
                m[4]-=m[j];
            }
            assert(m[4]>=0);
            for(int j=0;j<5;j++) for(int k=j+1;k<5;k++,t++) {
                if(m[j]+m[k]>=4) hits[t]|=bit(i);
                if(m[j]==0 && m[k]<=1) hits[t+10]|=bit(i);
                if(m[k]==0 && m[j]<=1) hits[t+20]|=bit(i);
            }
        }
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) {
            Point a=X[order[i]], b=X[order[j]];
            int t=0;
            while(a[t]==b[t]) t++;
            for(int r=j+1;r<n;r++) {
                Point c=X[order[r]];
                bool good=true;
                for(int s=0;s<4;s++) if((c[s]-a[s])*(b[t]-a[t])!=(c[t]-a[t])*(b[s]-a[s]))
                    good=false;
                if(good) lines[i][j]|=bit(r);
            }
        }
    }

    bool isolated(Mask P) const {
        for(Mask test:hits) if(!(test&P)) return false;
        return true;
    }

    // Q is in the same coordinates as P, since B is symmetric.
    Summary side(Mask P,Mask Q) const {
        int h=size_of(P)-5, corr=0;
        Word sum=0;
        for(;P;P&=P-1) {
            int i=first(P);
            Mask f=level[0][i]&Q;
            int k=size_of(f);
            sum+=powers[0][k]*powers[1][size_of(level[1][i]&Q)]
                             *powers[2][size_of(level[2][i]&Q)];
            if(k==1) h--;  // facet interior
            if(k<3) continue;
            int a=first(f); f&=f-1;
            int b=first(f); f&=f-1;
            if(!(f & ~lines[a][b])) corr+=k-2; // interior points on dual edge
        }
        return {h+corr,corr,sum};
    }

    // P = all minus left. For a canonical extension i must be the
    // first point added by closing P union {i} under double polarity.
    void visit(Mask left,Mask Q,int start) {
        if(limit && count==limit) {stopped=true; return;}
        Mask P=all^left;
        Summary a=side(P,Q), b=side(Q,P);
        count++;
        bool iso=isolated(P), dual_iso=isolated(Q);
        stats.record(a,b,iso,dual_iso);
        stats.record(b,a,dual_iso,iso); // include mirrors also for a truncated run
        records.push_back(a.invariant+1000003ULL*b.invariant);
        for(Mask choices=left & ~(bit(start)-1);choices;choices&=choices-1) {
            int i=first(choices);
            Mask Qnew=Q & allowed[i],added=left;
            for(Mask r=Qnew;r;r&=r-1) added&=allowed[first(r)];
            if(first(added)==i) visit(left^added,Qnew,i+1);
            if(stopped) return;
        }
    }
};
int main(int argc,char** argv) {
    int lo=argc>1?stoi(argv[1]):1,hi=argc>2?stoi(argv[2]):59;
    uint64_t limit=argc>3?stoull(argv[3]):0;
    for(int j=0;j<3;j++) {
        powers[j][0]=1;
        for(int k=1;k<=n;k++) powers[j][k]=powers[j][k-1]*(3+2*j);
    }
    int id;
    vector<array<Point,4>> inputs;
    array<Point,4> B;
    while(cin>>id) {
        for(auto &row:B) for(auto &v:row) if(!(cin>>v)) return 1;
        if(id<lo || id>hi) continue;
        if(id!=lo+int(inputs.size())) return 1;
        inputs.push_back(B);
    }
    if(inputs.empty() || int(inputs.size())!=hi-lo+1) return 1;
    vector<vector<Word>> results(inputs.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) ordered
#endif
    for(int k=0;k<int(inputs.size());k++) {
        int index=lo+k;
        uint64_t cap=argc>3?limit:(1ULL<<(index<=21?24:20));
        Interval search(inputs[k],cap);
        search.visit(all^(bit(6)-1),all,6);
        results[k].swap(search.records);
#ifdef _OPENMP
#pragma omp ordered
#endif
        {
            cout<<index<<' '<<search.count<<(search.stopped?" prefix":" full");
            search.stats.print();
            for(int i=0;i<128;i++) for(int j=0;j<128;j++)
                total.seen[i][j]|=search.stats.seen[i][j];
        }
    }
    size_t count=0;
    for(auto &v:results) count+=v.size();
    values.reserve(count);
    for(auto &v:results) {
        values.insert(values.end(),v.begin(),v.end());
        vector<Word>().swap(v);
    }
    cout<<"combined "<<values.size();
    total.print();
    sort(values.begin(),values.end());
    cout<<"inequivalent >= "<<(unique(values.begin(),values.end())-values.begin())<<endl;
}
