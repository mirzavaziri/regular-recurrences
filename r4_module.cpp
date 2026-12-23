// Section 4: shift relations for the r=4 atom formula, dimension of the quotient
// modulo a prime (n random), and Krylov rank of the class of A_n.
// Usage: ./r4_module k DR [n0] [row_factor]      (DR = degree truncation)
//        CHK=1 ./r4_module k DR n                (checks every relation on the actual sums)
#include <bits/stdc++.h>
#include <thread>
using namespace std; typedef unsigned long long u; typedef unsigned U; typedef long long ll;
u P=2097143; u pw(u b,ll e){u r=1;b%=P;for(;e;e>>=1,b=b*b%P)if(e&1)r=r*b%P;return r;} u inv(u a){return pw(a,P-2);} u md(ll x){x%=(ll)P;return x<0?x+P:x;}
typedef array<int,3> M; typedef map<M,u> Po;
Po add(const Po&a,const Po&b,u s=1){Po r=a;for(auto&x:b){u&v=r[x.first];v=(v+s*x.second)%P;}return r;}
Po mul(const Po&a,const Po&b){Po r;for(auto&x:a)if(x.second)for(auto&y:b)if(y.second){u&v=r[{x.first[0]+y.first[0],x.first[1]+y.first[1],x.first[2]+y.first[2]}];v=(v+x.second*y.second)%P;}return r;}
Po C(u c){return Po{{{0,0,0},c%P}};} Po sc(const Po&a,u s){return mul(a,C(s));}
Po lin(ll a,ll b,ll c,ll d){Po r;if(a)r[{1,0,0}]=md(a);if(b)r[{0,1,0}]=md(b);if(c)r[{0,0,1}]=md(c);if(md(d))r[{0,0,0}]=md(d);return r;}
Po pwr(const Po&a,int e){Po r=C(1);while(e--)r=mul(r,a);return r;}
int k; u n0;
struct T{int d1,d2,d3;vector<int>r1,r2;bool hasp;};
int main(int ac,char**av){k=atoi(av[1]);int DR=atoi(av[2]);n0=ac>3?atoll(av[3]):777123;double fac=ac>4?atof(av[4]):1.15;
 // types a,b,c,d,e
 T ty[5]={{4,0,0,{1,2,3},{},true},{2,1,0,{1},{1},true},{0,2,0,{},{1,2},false},{1,0,1,{},{},true},{0,0,0,{},{},false}};
 u i8=inv(8);
 Po c20=sc(mul(lin(0,1,0,0),lin(0,1,0,-1)),i8), c21=sc(lin(3,-2,-3,-2),P-i8); // c^2 = c20 + c21 c ; M=m1-m3
 // images 1->al+be c, c->ga+de c
 Po al[5],be[5],ga[5],de[5];
 Po a0=lin(6,-12,-6,0);al[0]=a0;be[0]=C(24);ga[0]=sc(c20,24);de[0]=add(a0,sc(c21,24));
 Po b0=lin(0,4,0,0);al[1]=b0;be[1]=C(P-8);ga[1]=sc(c20,P-8);de[1]=add(b0,sc(c21,P-8));
 al[2]=Po{};be[2]=C(8);ga[2]=sc(c20,8);de[2]=add(sc(c21,8),C(P-8));
 // sym matrices F[t][l][j]
 vector<vector<vector<Po>>>F(5,vector<vector<Po>>(k+1,vector<Po>(k+1)));
 Po e4=add(C(4*n0),lin(-1,-2,-3,0)); // 4e
 for(int t=0;t<3;t++){u sg=t==0?1:t==1?inv(pw(2,k-1))*(P-1)%P:inv(pw(4,k-1));
  for(int j=0;j<=k;j++){ // (x al+y ga)^{k-j}(x be+y de)^j
   vector<Po> q{C(1)};auto mm=[&](const Po&A,const Po&B){vector<Po>r(q.size()+1);for(size_t i=0;i<q.size();i++){r[i]=add(r[i],mul(q[i],A));r[i+1]=add(r[i+1],mul(q[i],B));}q=r;};
   for(int i=0;i<k-j;i++)mm(al[t],ga[t]);for(int i=0;i<j;i++)mm(be[t],de[t]);
   for(int l=0;l<=k;l++)F[t][l][j]=sc(q[l],sg);}}
 for(int l=0;l<=k;l++){F[3][l][l]=lin(0,0,3,0);F[4][l][l]=sc(e4,P-1);}

 int s=k-1,s2=ac>5?atoi(av[5]):k-1;struct Col{int i,j,h,l,deg;bool pole;};vector<Col>cs;
 for(int i=0;i<=DR+s+s2;i++)for(int j=0;i-s+j-s2<=DR;j++)for(int h=0;i-s+j-s2+h<=DR;h++)for(int l=0;l<=k&&i-s+j-s2+h+l<=DR;l++)cs.push_back({i,j,h,l,i-s+j-s2+h+l,i<s||j<s2});
 for(int i=0;i<=DR+s;i++)for(int h=0;i-s+h<=DR;h++)cs.push_back({i,-1,h,0,i-s+h,true}); // delta on m2=0
 for(int j=0;j<=DR+s2;j++)cs.push_back({-2,j,0,0,j-s2,true}); cs.push_back({-3,0,0,0,0,true});
 vector<u> bi(k+1,1);{u h2=inv(2);for(int q=1;q<=k;q++)bi[q]=bi[q-1]*(k-q+1)%P*inv(q)%P*h2%P;}
 stable_sort(cs.begin(),cs.end(),[](const Col&a,const Col&b){if(a.pole!=b.pole)return a.pole;return a.deg>b.deg;});
 map<array<int,4>,int>ix;for(size_t q=0;q<cs.size();q++)ix[{cs[q].i,cs[q].j,cs[q].h,cs[q].l}]=q;int N=cs.size();
 vector<vector<pair<int,U>>>rows;
 vector<int> D1[5]={{1,2,3},{1},{},{},{}},D2[5]={{},{},{1},{},{}};
 vector<pair<int,int>>pr={{3,4},{1,3},{0,3},{0,1},{2,3},{2,4},{1,2},{1,4},{0,2}};
 for(int strat=0;strat<2;strat++)for(auto pq:pr){
  if(strat&&!((pq.first==3&&pq.second==4)||(pq.first==0&&pq.second==3)))continue;
  set<int>R1,R2;int tt[2]={pq.first,pq.second};for(int t:tt){for(int x:D1[t])R1.insert(x);for(int x:D2[t])R2.insert(x);}
  vector<vector<Po>>B[2];
  for(int w=0;w<2;w++){int t=tt[w];Po f=C(1);
   for(int x:R1){if(find(D1[t].begin(),D1[t].end(),x)!=D1[t].end()||(ty[t].hasp&&x==ty[t].d1))continue;f=mul(f,pwr(lin(1,0,0,x-ty[t].d1),k-1));}
   bool p2=(t==1||t==2);
   for(int x:R2){if(find(D2[t].begin(),D2[t].end(),x)!=D2[t].end()||(p2&&x==ty[t].d2))continue;f=mul(f,pwr(lin(0,1,0,x-ty[t].d2),k-1));}
   if(!(ty[t].hasp&&!R1.count(ty[t].d1)))f=mul(f,pwr(lin(1,0,0,0),s));
   int po2=(p2&&!R2.count(ty[t].d2))?k-1:0; f=mul(f,pwr(lin(0,1,0,0),s2-po2));
   B[w].assign(k+1,vector<Po>(k+1));for(int l=0;l<=k;l++)for(int j=0;j<=k;j++)B[w][l][j]=mul(F[t][l][j],f);}
  for(int l=0;l<=(strat?0:k);l++){int dm=0;for(int w=0;w<2;w++)for(int j=0;j<=k;j++)for(auto&x:B[w][l][j])if(x.second)dm=max(dm,x.first[0]+x.first[1]+x.first[2]-s-s2+j);
   for(int i=0;i+dm<=DR;i++)for(int j=0;i+j+dm<=DR&&!(strat&&j);j++)for(int h=0;i+j+h+dm<=DR;h++){map<int,u>r;
    for(int w=0;w<2;w++){int t=tt[w];u sg=w?P-1:1;
     Po G=mul(mul(pwr(lin(1,0,0,-ty[t].d1),i),pwr(lin(0,1,0,-ty[t].d2),j)),pwr(lin(0,0,1,-ty[t].d3),h));
     for(int q=0;q<=k;q++){Po z=mul(B[w][l][q],G);for(auto&x:z)if(x.second){auto e=x.first;u val=sg*x.second%P;
       bool r0=(e[1]==s2&&q==0);
       if(!strat){u&v=r[ix.at({e[0],e[1],e[2],q})];v=(v+val)%P;if(r0){u&d=r[ix.at({e[0],-1,e[2],0})];d=(d+P-val)%P;}}
       bool z0=(e[0]==s&&e[2]==0);
       auto E=[&](u c){u&d=r[ix.at({-2,e[1]+q,0,0})];d=(d+c*bi[q])%P;};auto O=[&](u c){u&d=r[ix.at({-3,0,0,0})];d=(d+c)%P;};
       if(!strat){if(z0&&e[1]>=s2){E(P-val);if(r0)O(P-val);} if(z0&&(t==2||t==4))E(val);}
       if(z0&&r0&&t==4)O(val);
       if(r0&&(t==0||t>=3)){u&d=r[ix.at({e[0],-1,e[2],0})];d=(d+val)%P;}}}}
    vector<pair<int,U>>v;for(auto&x:r)if(x.second)v.push_back({x.first,(U)x.second});if(v.size())rows.push_back(v);}}}
 for(int g=0;g+k<=DR;g++){map<int,u>r;Po a=sc(mul(lin(0,1,0,0),pwr(lin(0,1,0,-2),g)),4),b=mul(mul(lin(0,-2,0,4*n0),pwr(lin(0,1,0,1),k-1)),pwr(lin(0,1,0,0),g));
  for(auto&x:add(a,b))if(x.second)r[ix.at({-2,x.first[1]+s2,0,0})]=x.second;if(g==0)r[ix.at({-3,0,0,0})]=4*n0%P;
  vector<pair<int,U>>v(r.begin(),r.end());rows.push_back(v);}

 if(getenv("CHK")){int n=n0;vector<u>f(4*n+5,1),fi(4*n+5,1);for(int i=1;i<4*n+5;i++){f[i]=f[i-1]*i%P;fi[i]=inv(f[i]);}
  vector<u>S(N,0);for(int m3=0;3*m3<=4*n;m3++)for(int m2=0;3*m3+2*m2<=4*n;m2++)for(int e=0;3*m3+2*m2+4*e<=4*n;e++){int m1=4*n-3*m3-2*m2-4*e,Mx=m1-m3;if(Mx<0||(Mx-2*m2)%4)continue;
   u W0=0,W1=0;for(int c=0;2*c<=m2;c++){int b=m2-2*c,a=(Mx-2*b);if(a<0||a%4)continue;a/=4;u w=pw(inv(24),a)*pw(inv(4),b)%P*pw(inv(8),c)%P*fi[a]%P*fi[b]%P*fi[c]%P;W0=(W0+w)%P;W1=(W1+c*w)%P;}
   u o=fi[m3]*pw(inv(3),m3)%P*fi[e]%P*pw(inv(4),e)%P;W0=W0*o%P;W1=W1*o%P;
   u z=f[m1]*f[m2]%P*pw(2,m2)%P*f[m3]%P*pw(3,m3)%P*f[e]%P*pw(4,e)%P;u T=pw(z,k-1);if((m2+e)&1)T=(P-T)%P;
   vector<u>El(k+1);u bn=1;for(int l=0;l<=k;l++){El[l]=bn*pw(W0,k-l)%P*pw(W1,l)%P*T%P;bn=bn*(k-l)%P*inv(l+1)%P;}
   auto pp=[&](int b,int q){return b?pw(b,((ll)q+(ll)(P-1))%(ll)(P-1)):(u)(q==0);};
   for(int q=0;q<N;q++){auto&C=cs[q];u v=0;if(C.i>=0&&C.j>=0){bool g=!C.pole;
      bool base=(m1>=1&&m2>=1);
      if(base)v=pp(m1,C.i-s)*pp(m2,C.j-s2)%P*pp(m3,C.h)%P*El[C.l]%P;
      else if(g)v=pp(m1,C.i-s)*pp(m2,C.j-s2)%P*pp(m3,C.h)%P*El[C.l]%P;
      else if(m1>=1&&m2==0&&C.j>=s2)v=pp(m1,C.i-s)*pp(m2,C.j-s2)%P*pp(m3,C.h)%P*El[C.l]%P;
     }else if(C.i>=0&&C.j==-1){if(m1>=1&&m2==0)v=pp(m1,C.i-s)*pp(m3,C.h)%P*El[0]%P;}
     else if(C.i==-2){if(m1==0&&m2>=1)v=pp(m2,C.j-s2)*El[0]%P;}
     else if(m1==0&&m2==0)v=El[0];
     S[q]=(S[q]+v)%P;}}
  int bad=0;for(auto&r:rows){u t=0;for(auto&x:r)t=(t+S[x.first]*x.second)%P;if(t)bad++;}
  printf("CHK k=%d n=%d rows=%d bad=%d  A_n*n!^k mod P=%llu\n",k,n,(int)rows.size(),bad,S[ix.at({s,s2,0,0})]*pw(f[n],k)%P);return 0;}
 int R0=rows.size();mt19937_64 rg(5);int R=min<ll>(R0,(ll)(N*fac)+50);
 vector<vector<u>>A(R,vector<u>(N));
 if(R==R0){for(int i=0;i<R;i++)for(auto&x:rows[i])A[i][x.first]=x.second;}
 else for(int i=0;i<R0;i++)for(int c=0;c<6;c++){auto&t=A[rg()%R];u q=rg()%P;for(auto&x:rows[i])t[x.first]=(t[x.first]+q*x.second)%P;}
 fprintf(stderr,"k%d DR%d cols %d rows %d\n",k,DR,N,R0);
 vector<char>pv(N,0);map<int,vector<U>>PR;int r=0;vector<U>y(N);
 for(int c=0;c<N&&r<R;c++){int p=-1;for(int i=r;i<R;i++){A[i][c]%=P;if(p<0&&A[i][c])p=i;}if(p<0)continue;swap(A[p],A[r]);u iv=inv(A[r][c]);for(int j=c;j<N;j++)y[j]=A[r][j]%P*iv%P;pv[c]=1;if(!cs[c].pole&&cs[c].deg<=DR-1)PR[c]=vector<U>(y.begin(),y.end());
  auto f=[&](int s0){for(int i=r+1+s0;i<R;i+=2){U q=(P-A[i][c])%P;if(!q)continue;u*x=A[i].data();const U*yy=y.data();for(int j=c;j<N;j++)x[j]+=(u)q*yy[j];}};
  if((ll)(R-r)*(N-c)>400000){thread a(f,0);f(1);a.join();}else{f(0);f(1);}vector<u>().swap(A[r]);r++;}
 map<int,int>cnt;for(int c=0;c<N;c++)if(!cs[c].pole&&!pv[c])cnt[cs[c].deg]++;
 printf("k=%d DR=%d cols=%d nonpivot by degree:",k,DR,N);int sum=0;for(int d=0;d<=DR;d++){printf(" %d",cnt[d]);}
 for(int d=0;d<=DR;d++){if(!cnt[d]){printf("  | first gap at degree %d, sum below = %d",d,sum);break;}sum+=cnt[d];}puts("");

 // cyclic rank
 {auto red=[&](vector<u>&v){for(int c=0;c<N;c++)if(v[c]&&PR.count(c)){u q=P-v[c];auto&w=PR[c];for(int j=c;j<N;j++)v[j]=(v[j]+q*w[j])%P;}};
 vector<u>v(N,0);v[ix.at({s,s2,0,0})]=1;vector<pair<int,vector<u>>>E;int rk=0;
 for(int j=0;j<400;j++){red(v);auto w=v;for(auto&p:E)if(w[p.first]){u q=P-w[p.first];for(int i=0;i<N;i++)w[i]=(w[i]+q*p.second[i])%P;}
  int q=-1;for(int i=0;i<N;i++)if(w[i]){q=i;break;}if(q<0)break;u iv=inv(w[q]);for(auto&x:w)x=x*iv%P;E.push_back({q,w});rk++;
  vector<u>z(N,0);bool ok=true;for(int i=0;i<N;i++)if(v[i]){auto C=cs[i];auto ad=[&](int a,int b,int h,ll co){auto it=ix.find({C.i+a,C.j+b,C.h+h,C.l});if(it==ix.end()){ok=false;return;}z[it->second]=(z[it->second]+md(co)*v[i])%P;};
   ad(0,0,0,4*(ll)n0-4*j);ad(1,0,0,-1);ad(0,1,0,-2);ad(0,0,1,-3);}
  if(!ok){puts("overflow");break;}v=z;}
 printf("   cyclic rank from A_n: %d  => order <= %d (whole lattice)\n",rk,rk);}
}
