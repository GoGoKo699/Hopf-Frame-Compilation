// Exact certified lower envelope for the Choi probabilities of four-bit tree frames.
// Compile: g++ -std=c++17 -O3 -march=native local_envelope.cpp -o /tmp/local-envelope
#include <algorithm>
#include <array>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
constexpr int s=4, R=1<<s, D=R*R, SCALE=100;
const int roots[R+1]={0,100,141,173,200,223,244,264,282,300,316,331,346,360,374,387,400};
using Row=array<unsigned short,D>;
int hdr[9],nbas=0,fail=0,threshold=45;
long long best=LLONG_MAX;
int worstbasis[8],worstd=0;
long long hist[9][1001]{};
int nfail[9]{};
int rep[D];
int bitcnt(int v){return __builtin_popcount(static_cast<unsigned>(v));}

void certify(int dim,int k,int const* basis) {
    if (dim>=6) {hist[dim][1<<dim]++; nbas++;return;}
    int index[D],nr=0;
    int pivotmask=0;for(int j=0;j<dim;j++)pivotmask|=(-basis[j]&basis[j]);
    for(int w=0;w<D;w++)if(!(w&pivotmask))index[w]=nr++;
    for(int v=0;v<D;v++){
        int w=v;
        for(int j=0;j<dim;j++)if(w&(-basis[j]&basis[j]))w^=basis[j];
        rep[v]=index[w];
    }
    // dp[p][t][h]: lower bound on SCALE*S for coset h on subtree p, if
    // its incoming token/old input column is t. Only ancestor t can occur.
    // rs[p][t][h],cs[p][t][h]: #admissible ancestors on best single row,
    // and #admissible rows on column t, respectively. Recompute here
    // directly at s=4; a child-only row/column offer need not use other vertices.
    static Row dp[2*R][R];
    for(int y=0;y<R;y++)for(int t=0;t<R;t++){
        fill_n(dp[R+y][t].data(),nr,0);
        dp[R+y][t][rep[R*y+t]]=SCALE;
    }
    for(int d=s-1;d>=0;d--)for(int p=0;p<(1<<d);p++){
        int node=(1<<d)+p, first=p<<(s-d),size=1<<(s-d),fresh=first+size/2;
        int ancestors[6]={0};
        for(int j=0;j<d;j++)ancestors[j+1]=((first>>(s-j))<<(s-j))+(1<<(s-j-1));
        for(int a=0;a<=d;a++){
            int t=ancestors[a];
            auto &dst=dp[node][t];
            auto &lt=dp[2*node][t],&lf=dp[2*node][fresh],&rt=dp[2*node+1][t],&rf=dp[2*node+1][fresh];
            for(int h=0;h<nr;h++)dst[h]=max(lt[h]+rf[h],lf[h]+rt[h]);
            int ncol[D]={};
            for(int y=first;y<first+size;y++){
                ncol[rep[R*y+t]]++;
                int list[6];list[0]=rep[R*y+t];
                for(int j=d;j<s;j++){
                    int i=((y>>(s-j))<<(s-j))+(1<<(s-j-1));
                    list[j-d+1]=rep[R*y+i];
                }
                for(int u=0;u<=s-d;u++){
                    int count=0;for(int v=0;v<=s-d;v++)count+=(list[v]==list[u]);
                    dst[list[u]]=max<int>(dst[list[u]],roots[(count+1)/2]);
                }
            }
            for(int h=0;h<nr;h++)dst[h]=max<int>(dst[h],roots[ncol[h]]);
        }
    }
    long long total=0;
    for(int h=0;h<nr;h++)total+=dp[1][0][h]*dp[1][0][h];
    nbas++;
    if(total<best){best=total;worstd=dim;copy_n(basis,dim,worstbasis);}
    if(total<1LL*threshold*SCALE*SCALE){fail++;nfail[dim]++;
        printf("EX %d %lld",dim,total);for(int j=0;j<dim;j++)printf(" %d",basis[j]);puts("");
    }
    hist[dim][min<long long>(1000,total/(SCALE*SCALE))]++;
}

int main(int argc,char**argv){
    if(argc>1)threshold=atoi(argv[1]);
    for(int mask=0;mask<D;mask++){
        int piv[8],free_r[64],free_c[64],nfree=0,d=0;
        for(int i=0;i<8;i++)if(mask>>i&1){
            piv[d]=i;
            for(int j=i+1;j<8;j++)if(!(mask>>j&1)){free_r[nfree]=d;free_c[nfree]=j;nfree++;}
            d++;
        }
        int b[8];
        for(int sidx=0;sidx<(1<<nfree);sidx++){
            for(int i=0;i<d;i++)b[i]=1<<piv[i];
            for(int l=0;l<nfree;l++)if(sidx>>l&1)b[free_r[l]]|=1<<free_c[l];
            certify(d,0,b);
        }
    }
    printf("Subspaces %d; failing threshold %d: %d. Global min %.6f. Witness dim %d, basis",nbas,threshold,fail,best/double(SCALE*SCALE),worstd);
    for(int i=0;i<worstd;i++)printf(" %d",worstbasis[i]);puts("");
    for(int i=0;i<9;i++){
        int minv=0, cnt=0;while(minv<=1000 && !hist[i][minv])minv++;
        for(auto v:hist[i])cnt+=v;
        printf("dim %d count %d floor(min) %d failcount %d\n",i,cnt,minv,nfail[i]);
    }
}
