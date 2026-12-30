#ifdef NDEBUG
#error "Assertions must be enabled for the verifier"
#endif
// Exact independent construction of the full block from integer midpoint indices.
// L is supplied as a row-major int32 array. Never use floating point here.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
using I=int64_t;
using Wide=__int128;
int main(){
    int m,mode;
    long long slack;
    assert(scanf("%d%d%lld",&m,&mode,&slack)==3);
    assert((m==2880 || m==5760) && mode>=1 && mode<=3 && slack>0 && slack<=1000000000000LL);
    int W[3][33],D[12];
    for(auto &row:W)for(int &v:row){assert(scanf("%d",&v)==1 && 0<=v && v<=10000);}
    for(int &v:D)assert(scanf("%d",&v)==1 && v>0 && v<30000);
    assert(getchar()=='\n');
    const I scale=I(30000)*m*30000*m;
    assert(scale%10000000==0);
    std::vector<int32_t> L(m*m);
    assert(fread(L.data(),sizeof(int32_t),L.size(),stdin)==L.size());
    assert(getchar()==EOF);
    I peak=0;
    for(int i=0;i<m;i++)for(int j=0;j<m;j++){
        I v=L[i*m+j];
        assert(j<=i || v==0);
        peak=std::max<I>(peak,std::abs(v));
    }
    assert(peak<=20000000);
    Wide norm=0;
    I worst=0;
    for(int r=0;r<m;r++){
        auto y=2*r+1;
        for(int c=0;c<=r;c++){
            auto x=2*c+1;
            I entry=0;
            for(int i=0;i<3;i++)for(int j=i+1;j<=3;j++){
                int h=j-i;
                if(mode!=1 && mode!=h)continue;
                if(h*x<i*(y-x) || h*(2*m-y)<(3-j)*(y-x))continue;
                int ch=(i==1 && j==2)?2:h-1;
                int den=h*m;
                int z=96*(r-c),k=z/den,u=z%den;
                assert(k<32 || (k==32 && u==0));
                I numer=I(den-u)*W[ch][k]+I(u)*W[ch][std::min(k+1,32)];
                entry+=numer*(45000/(h*h));
            }
            assert(entry>=0 && entry<1000000000000000LL);
            if(r==c){
                int diagonal=m==2880?17000:D[std::min(r,m-1-r)/240];
                entry+=(scale/10000000)*diagonal-slack;
            }
            I product=0;
            const auto *a=L.data()+r*m,*b=L.data()+c*m;
            for(int k=0;k<=c;k++)product+=I(a[k])*I(b[k]);
            I rem=entry-product;
            worst=std::max<I>(worst,std::abs(rem));
            // Abort well before any squared error can overflow.
            if(std::abs(rem)>=slack){fprintf(stderr,"reject %d %d\n",r,c);return 1;}
            norm+=Wide(rem)*rem*(1+(c!=r));
        }
    }
    Wide lim=Wide(slack)*slack;
    auto show=[](Wide x){
        char s[48];int n=0;
        do{s[n++]=char(48+x%10);x/=10;}while(x);
        while(n)putchar(s[--n]);
    };
    printf("M %d mode %d peak %lld max_residual %lld norm_squared ",m,mode,(long long)peak,(long long)worst);
    show(norm);printf(" versus ");show(lim);printf("\n");
    return norm<lim?0:1;
}
