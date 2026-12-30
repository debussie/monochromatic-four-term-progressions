#ifdef NDEBUG
#error "Assertions must be enabled for the verifier"
#endif
// Exact minima from raw coefficients. All histories are literal signs, newest in bit 0.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#include <utility>
using namespace std;
using Int=int64_t;
using Row=vector<Int>;
constexpr Int INF=Int(1)<<61;
Int num,den,wt[3][33];
int bit(int w,int j){return (w>>j)&1;}
Int weight(int h,int c){
    Int x=num*96*h;
    if(x>=32*den)return wt[c][32]*den;
    int k=x/den;
    return wt[c][k]*(den-x%den)+wt[c][k+1]*(x%den);
}
// Masks in the window tables compare older signs to the new one.
struct Term {int d,m; Row cost;};
Term matching(int h,int d){
    Row tab;
    for(int v=0;v<8;++v){
        int a=1-2*bit(v,0),b=1-2*bit(v,1),c=1-2*bit(v,2);
        Int r=(v==0?40000*den:0)-weight(h,0)*(a+b*c)
              -weight(h,1)*(b+a*c)-weight(h,2)*(c+a*b);
        assert(r>=0 && r<=40000*den);
        tab.push_back(r);
    }
    return {d,4,tab};
}
struct Rules {
    vector<Term> terms;
    int memory=0;
    vector<Row> fare;
    void add(Term z){
        memory=max(memory,(z.m-1)*z.d);
        assert(memory<=12);
        terms.push_back(z);
    }
    void prepare(){
        assert(terms.size()<=16);
        for(int p=0;p<=memory;++p){
            Row a(1<<(p+1),0);
            for(const auto &z:terms)if((z.m-1)*z.d<=p){
                for(int i=0;i<int(a.size());++i){
                    int v=0;
                    for(int j=1;j<z.m;++j)v|=(bit(i,j*z.d)^bit(i,0))<<(j-1);
                    a[i]+=z.cost.at(v);
                }
            }
            fare.push_back(std::move(a));
        }
    }
    Row forward(int L){
        prepare();
        Row state(1,0),mins(1,0),next;
        for(int u=0;u<L;++u){
            int p=min(u,memory);
            const Row &charge=fare[p];
            int n=1<<min(u+1,memory);
            next.assign(n,INF);
            for(int w=0;w<int(charge.size());w++){
                Int z=state[w>>1]+charge[w];
                if(next[w&(n-1)]>z)next[w&(n-1)]=z;
            }
            mins.push_back(*min_element(next.begin(),next.end()));
            state.swap(next);
        }
        return mins;
    }
};
struct Lane {
    // Conditional suffix minima converted to nonnegative increments.
    vector<Row> delta;
    Int root=0;
    void make(const Rules &r,int L){
        delta.resize(L);
        int mask=(1<<r.memory)-1;
        Row val(1<<min(L,r.memory),0);
        for(int u=L-1;u>=0;--u){
            const Row &cost=r.fare[min(u,r.memory)];
            Row &d=delta[u];d.resize(cost.size());
            Row now(cost.size()/2);
            for(int i=0;i<int(cost.size());i+=2){
                Int x=cost[i]+val[i&mask],y=cost[i+1]+val[(i+1)&mask];
                now[i/2]=min(x,y);
                d[i]=x-now[i/2];d[i+1]=y-now[i/2];
            }
            val.swap(now);
        }
        root=val[0];
    }
};
struct Entry {const Int *diff; unsigned mask; int stride;};
struct Word {
    int L,ng;
    array<array<Entry,32>,64> action;
    // store pre-shifted prefix for the next position in this lane
    unsigned prev[64][32]{};
    Int optimum=INF,visited=0;
    uint64_t witness=0;
    void extend(int x,Int value,uint64_t word){
        if(value>=optimum)return;
        if(x==L){optimum=value;witness=word;return;}
        ++visited;
        Int a=value,b=value;
        for(int k=0;k<ng;++k){
            const Entry &z=action[x][k];
            unsigned h=(x<z.stride?0u:prev[x-z.stride][k]);
            a+=z.diff[h];b+=z.diff[h+1];
            prev[x][k]=(h<<1)&z.mask;
        }
        int first=b<a;
        for(int z=0;z<2;++z){
            unsigned letter=first^z;
            if(!x && letter)continue; // global sign inversion
            Int candidate=letter?b:a;
            if(candidate>=optimum)continue;
            for(int k=0;k<ng;++k)prev[x][k]=(prev[x][k]&~2u)|(letter<<1);
            extend(x+1,candidate,word|(uint64_t(letter)<<x));
        }
    }
    void solve(int length, const vector<int> &steps){
        L=length;
        map<int,Rules> by;
        for(int h:steps)if(h*3<L){
            int d=4;
            while(h%d)--d;
            by[h/d].add(matching(h,d));
        }
        map<pair<int,int>,Lane> dp;
        ng=0;
        Int initial=0;
        for(auto &[g,r]:by){
            assert(ng<32 && r.memory>0);
            r.prepare();
            for(int a=0;a<g;++a){
                int len=1+(L-1-a)/g;
                auto key=make_pair(g,len);
                if(!dp.count(key))dp[key].make(r,len);
                auto &lane=dp.at(key);
                initial+=lane.root;
                for(int x=a;x<L;x+=g){
                    auto &v=lane.delta[x/g];
                    action[x][ng]={v.data(),(2u<<r.memory)-1,g};
                }
            }
            ++ng;
        }
        extend(0,initial,0);
        assert(optimum<INF);
    }
};
int main(){
    for(auto &a:wt)for(auto &b:a)cin>>b;
    int count;cin>>count;
    while(count--){
        int family,nj,np;
        cin>>family>>num>>den>>nj>>np;
        assert(cin && den>0 && den<=10000000 && num>=0 && num*3<=den);
        vector<pair<int,int>> jobs(nj);
        for(auto &[l,need]:jobs){cin>>l>>need;assert(l>=3 && l<=4096 && (!need||l<=62));}
        int maxL=jobs.back().first;
        map<int,Rules> plain;
        vector<int> steps;
        for(int b:{1,3,9,27})for(int a:{1,2,4,8}){
            int h=a*b, g=a==8?2*b:b;
            plain[g].add(matching(h,h/g));
            for(int m:{1,5,7})if(m<=family)steps.push_back(h*m);
        }
        auto priced=plain;
        for(int i=0;i<np;i++){
            int g,q,m;cin>>g>>q>>m;
            assert(m>=4 && m<=7 && q>=2 && q<=3);
            Row w(1<<(m-1));
            for(auto &u:w){cin>>u;assert(abs(u)<=10000);u*=den;}
            priced.at(g).add({q,m,w});
            for(auto &u:w)u=-u;
            priced.at(g*q).add({1,m,w});
        }
        assert(cin);
        Row baseline(maxL+1),transfer(maxL+1);
        auto collect=[&](map<int,Rules> &groups,Row &out){
            for(auto &[g,r]:groups){
                Row v=r.forward((maxL+g-1)/g);
                for(auto [L,need]:jobs)out[L]+=(g-L%g)*v.at(L/g)+(L%g)*v.at((L+g-1)/g);
            }
        };
        if(family==1){
            collect(plain,baseline);
            if(np)collect(priced,transfer);else transfer=baseline;
        }
        for(auto [L,need]:jobs){
            Word w;
            if(need)w.solve(L,steps);
            if(need && family==1)assert(w.optimum>=max(baseline[L],transfer[L]));
            cout<<family<<" "<<num<<" "<<den<<" "<<L<<" "<<baseline[L]<<" "<<transfer[L]<<" "
                <<(need?w.optimum:-1)<<" "<<w.witness<<" "<<w.visited<<"\n";
        }
        cout.flush();
    }
    string extra;assert(!(cin>>extra));
}
