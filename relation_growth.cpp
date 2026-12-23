// Nullity of the order-R, degree-D recurrence ansatz for A_n = a_k^{(r)}(n)/n!^k
// modulo a prime (used for k=3, r=4: growth rate R-40 => minimal order 41).
// Usage: ./relation_growth k r N prime R1 D1 R2 D2 ...
#include <bits/stdc++.h>
#include <thread>
using namespace std; typedef unsigned long long u; typedef unsigned U; typedef long long ll;
u P; u pw(u b,u e){u r=1;b%=P;for(;e;e>>=1,b=b*b%P)if(e&1)r=r*b%P;return r;} u inv(u a){return pw(a,P-2);}
vector<u> fa,fi; vector<u> pows(u b,int n){vector<u>v(n+1,1);b%=P;for(int i=1;i<=n;i++)v[i]=v[i-1]*b%P;return v;}
vector<u> ex(u c,int N){auto q=pows(c,N);vector<u>v(N);for(int i=0;i<N;i++)v[i]=q[i]*fi[i]%P;return v;}
vector<u> conv(const vector<u>&a,const vector<u>&b){int n=a.size();vector<u>c(n);for(int i=0;i<n;i++){u s=0;for(int j=0;j<=i;j++)s+=a[j]*b[i-j];c[i]=s%P;}return c;}
vector<u> seq(int k,int r,int N){vector<u>Z(N,0);
 if(r==3){auto e=ex(P-inv(2),N);vector<u>t(3*N+1);for(int i=0;i<=3*N;i++)t[i]=pw(fa[i],k-1);
  for(int a=0;a<N;a++){u c=pw(fi[a],k)*inv(pw(6,(ll)a*k))%P;for(int b=0;a+b<N;b++)Z[a+b]=(Z[a+b]+c*t[3*a+b]%P*e[b])%P;}return conv(Z,ex(inv(3),N));}
 auto A=ex(inv(24),N),B=ex(inv(4),2*N>fi.size()?N:2*N),C=ex(inv(8),N),e3=ex(inv(3),N);auto p2=pows(2,2*N);
 vector<U>t(4*N+1),E(e3.begin(),e3.end());for(int i=0;i<=4*N;i++)t[i]=pw(fa[i],k-1);
 int T=2;vector<vector<u>>Y(T,vector<u>(N,0));vector<thread>th;
 for(int q=0;q<T;q++)th.emplace_back([&,q]{auto&W=Y[q];vector<U>wt(N);
  for(int s=q;s<N;s+=T)for(int m=0;m<=2*s;m++){u g=0;for(int c=max(0,m-s);2*c<=m;c++)g+=(A[s-m+c]*B[m-2*c]%P)*C[c];g%=P; // a=s-b-c
   if(!g)continue;u w=pw(g,k)*pw(p2[m]*fa[m]%P,k-1)%P;if(m&1)w=(P-w)%P;U ww=w;int M=4*s-2*m;const U*tt=&t[M];u*o=&W[s];
   int L=N-s;for(int d=0;d<L;d++){o[d]+=((u)tt[d]*E[d]%P)*ww;}
   if(m%256==255)for(auto&x:W)x%=P;}
  for(auto&x:W)x%=P;});
 for(auto&x:th)x.join();for(int i=0;i<N;i++)Z[i]=(Y[0][i]+Y[1][i])%P;return conv(Z,ex(P-inv(4),N));}
int nul(const vector<u>&A,int R,int D){int C=(R+1)*(D+1),n=C+30;if(n+R>(int)A.size())return -1;
 vector<vector<u>>B(n,vector<u>(C));for(int i=0;i<n;i++){u x=1;for(int j=0;j<=D;j++){for(int h=0;h<=R;h++)B[i][j*(R+1)+h]=A[i+h]*x%P;x=x*i%P;}}
 int r=0;vector<U>y(C);for(int c=0;c<C&&r<n;c++){int p=-1;for(int i=r;i<n;i++){B[i][c]%=P;if(p<0&&B[i][c])p=i;}if(p<0)continue;swap(B[p],B[r]);u iv=inv(B[r][c]);
  for(int j=c;j<C;j++)y[j]=B[r][j]%P*iv%P;
  auto f=[&](int s){for(int i=r+1+s;i<n;i+=2){U q=(P-B[i][c])%P;if(!q)continue;u*x=B[i].data();const U*yy=y.data();for(int j=c;j<C;j++)x[j]+=(u)q*yy[j];}};
  if((ll)(n-r)*(C-c)>400000){thread a(f,0);f(1);a.join();}else{f(0);f(1);}r++;}
 return C-r;}
int main(int ac,char**av){int k=atoi(av[1]),r=atoi(av[2]),N=atoi(av[3]);P=atoll(av[4]);for(u q=2;q*q<=P;q++)if(P%q==0){puts("np");return 1;}
 int L=4*N+10;fa.assign(L,1);fi=fa;for(int i=1;i<L;i++)fa[i]=fa[i-1]*i%P;for(int i=0;i<L;i++)fi[i]=inv(fa[i]);
 auto t0=time(0);auto A=seq(k,r,N);printf("k=%d r=%d (%lds):",k,r,time(0)-t0);for(int n=0;n<6;n++)printf(" %llu",A[n]*pw(fa[n],k)%P);puts("");fflush(stdout);
 for(int i=5;i+1<ac;i+=2){int R=atoi(av[i]),D=atoi(av[i+1]);t0=time(0);int z=nul(A,R,D);printf(" (R=%d,D=%d) null %d  (%lds)\n",R,D,z,time(0)-t0);fflush(stdout);}}
