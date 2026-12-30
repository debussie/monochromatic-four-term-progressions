#ifdef NDEBUG
#error "Assertions must be enabled for the verifier"
#endif
// Separate orientation. Extend a fixed suffix on the left, tracking signs relative to its first letter.
#include <iostream>
#include <vector>
#include <array>
#include <cassert>
#include <algorithm>
#include <map>
#include <numeric>
using namespace std;
using N=long long;
using V=vector<N>;
const N infinity=1LL<<61;
int field(int n){return (1<<min(n,12))-1;}
struct Term {int gap,size;V w;};
struct Group {
    vector<Term> items;
    array<V,13> price;
    int reach=0;
    void setup(){
        assert(items.size()<=16);
        for(auto &p:items)reach=max(reach,p.gap*(p.size-1));
        assert(reach<=12);
        for(int d=0;d<=reach;d++){
            V &row=price[d];
            row.assign(1<<d,0);
            for(auto &t:items){
                int span=t.gap*(t.size-1);
                if(span>d)continue;
                // z: positions 1 to d relative to first. Prices index relative to last.
                for(int z=0;z<(1<<d);z++){
                    int w=z<<1, ref=(w>>span)&1, v=0;
                    for(int j=0;j<span;j+=t.gap)v=2*v+(((w>>j)&1)^ref);
                    row[z]+=t.w.at(v);
                }
            }
        }
    }
    V relax(int length){
        setup();
        V r{0},v{0};
        for(int n=0;n<length;n++){
            int d=min(n,reach),mask=field(d);
            const V &a=price[d];
            V b(1<<min(n,max(0,reach-1)),infinity);
            for(int z=0;z<=mask;z++){
                // undo prepending, restore normalization at second position
                int prev=(z^(z&1?mask:0))>>1;
                auto &entry=b[z&(int(b.size())-1)];
                entry=min(entry,v[prev]+a[z]);
            }
            r.push_back(*min_element(b.begin(),b.end()));
            v.swap(b);
        }
        return r;
    }
};
struct Prefix {
    V cost[63];
    N start=0;
    void construct(const Group &G,int n){
        V future(1<<min(n-1,G.reach-1));
        for(int d=n-1;d>=0;--d){
            int width=min(d,G.reach);
            int low=field(G.reach-1);
            const V &p=G.price[width];
            V &r=cost[d];r.resize(1<<width);
            for(int k=0;k<int(r.size());k++)r[k]=p[k]+future[k&low];
            V back(1<<max(0,width-1));
            for(int j=0;j<int(back.size());j++){
                int a=j*2,b=a^field(width);
                N val=back[j]=min(r[a],r[b]);
                r[a]-=val;if(b!=a)r[b]-=val;
            }
            future.swap(back);
        }
        start=future[0];
    }
};
struct Charge{int g,mask;const N *p;};
struct Optim {
    vector<Charge> touches[62];
    int stored[63][32]{};
    N minimum=infinity,visits=0;
    // rightmost letter set to zero. Suffix word read with the nearest bit low.
    void visit(int pos,uint64_t suffix,N value){
        if(pos<0){minimum=min(minimum,value);return;}
        ++visits;
        N choice[2]={value,value};
        int a=0;
        for(auto &w:touches[pos]){
            // empty suffix in this lane gives zero mask
            int y=(w.mask==0?0:stored[pos+w.g][a]<<1)&w.mask;
            int same=(suffix>>(w.g-1))&1;
            choice[same]+=w.p[y];choice[1-same]+=w.p[y^w.mask];
            stored[pos][a]=y^(same?w.mask:0);
            ++a;
        }
        for(int u=0;u<2;u++){
            // prefer zero in a tie, complementary masks give the other letter
            if(u){
                int b=0;
                for(auto &z:touches[pos])stored[pos][b++]^=z.mask;
            }
            if(choice[u]<minimum)visit(pos-1,2*suffix+u,choice[u]);
        }
    }
    void run(int L,const map<int,V> &M){
        map<int,Group> block;
        for(auto &it:M)if(3*it.first<L){
            int h=it.first;
            int s=h<=4?h:(h%4==0?4:(h%3==0?3:(h%2==0?2:1)));
            block[h/s].items.push_back({s,4,it.second});
        }
        N charge=0;
        map<pair<int,int>,Prefix> cache;
        for(auto &[g,group]:block){
            group.setup();
            for(int last=L-1;last>=L-g;--last){
                int l=1+last/g;
                auto key=make_pair(g,l);
                if(!cache.count(key))cache[key].construct(group,l);
                auto &P=cache.at(key);
                charge+=P.start;
                for(int k=last,d=0;k>=0;k-=g,++d){
                    touches[k].push_back({g,int(P.cost[d].size())-1,P.cost[d].data()});
                }
            }
        }
        assert(block.size()<32);
        visit(L-2,0,charge);
    }
};
int main(){
    int m,x,y,n;
    while(cin>>m>>x>>y>>n){
        vector<int> L(n);for(int &k:L)cin>>k;
        assert(n>0 && L.back()<=4096 && y<=10000000);
        int cnt;cin>>cnt;map<int,V> M;
        for(int i=0;i<cnt;i++){
            int h;cin>>h;V w(8);for(N &a:w)cin>>a;
            M[h]=w;
        }
        map<int,Group> A,B;
        if(m==1)for(auto &[h,w]:M){
            int g=h;
            for(int s=0;s<2 && g%2==0;s++)g/=2;
            A[g].items.push_back({h/g,4,w});
        }
        B=A;
        int r;cin>>r;
        for(int j=0;j<r;j++){
            int a,b,c;cin>>a>>b>>c;V p(1<<(c-1));
            for(auto &v:p)cin>>v;
            B.at(a).items.push_back({b,c,p});
            for(auto &v:p)v=-v;
            B.at(a*b).items.push_back({1,c,p});
        }
        assert(cin);
        auto calc=[&](map<int,Group>& G){
            V v(L.back()+1);
            for(auto &[g,s]:G){
                auto F=s.relax(1+L.back()/g);
                for(int l:L)for(int first=0;first<min(l,g);++first)
                    v[l]+=F[1+(l-1-first)/g];
            }
            return v;
        };
        V plain=calc(A),modified=r?calc(B):plain;
        for(int l:L){
            Optim test;
            if(l<=62)test.run(l,M);
            cout<<m<<" "<<x<<" "<<y<<" "<<l<<" "<<plain[l]<<" "<<modified[l]<<" "
                <<(l<=62?test.minimum:-1)<<" "<<test.visits<<"\n";
        }
        cout.flush();
    }
}
