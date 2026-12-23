// Guess the minimal order of a recurrence for A_n = a_k^{(r)}(n)/n!^k, r in {2,3}
// (and r=4), from N terms modulo a prime.
// Usage: ./guess_min_order k r N Rmax [prime] [Rstart]
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u; typedef long long ll;
u P; u pw(u b,u e){u r=1;b%=P;for(;e;e>>=1,b=b*b%P)if(e&1)r=r*b%P;return r;}
vector<u> fa,fi; u inv(u a){return pw(a,P-2);}
vector<u> pows(u b,int n){vector<u>v(n+1,1);for(int i=1;i<=n;i++)v[i]=v[i-1]*(b%P)%P;return v;}
vector<u> conv(const vector<u>&a,const vector<u>&b){int n=a.size();vector<u>c(n,0);for(int i=0;i<n;i++)for(int j=0;i+j<n;j++)c[i+j]=(c[i+j]+a[i]*b[j])%P;return c;}
vector<u> ex(u c,int N){vector<u>v(N);auto q=pows(c,N);for(int i=0;i<N;i++)v[i]=q[i]*fi[i]%P;return v;}
// A_n = a/n!^k
vector<u> seq(int k,int r,int N){
 vector<u> U(N,0);
 if(r==2){for(int a=0;a<N;a++)U[a]=pw(fa[2*a],k-1)*pw(fi[a],k)%P*inv(pw(2,(ll)a*k))%P;return conv(U,ex(P-inv(2),N));}
 if(r==3){auto e=ex(P-inv(2),N);vector<u> t(3*N+1);for(int i=0;i<=3*N;i++)t[i]=pw(fa[i],k-1);
  for(int a=0;a<N;a++){u c=pw(fi[a],k)*inv(pw(6,(ll)a*k))%P;for(int b=0;a+b<N;b++)U[a+b]=(U[a+b]+c*t[3*a+b]%P*e[b])%P;}
  return conv(U,ex(inv(3),N));}
 // r==4
 auto i24=pows(inv(24),N),i4=pows(inv(4),2*N),i8=pows(inv(8),N),p2=pows(2,2*N);auto e3=ex(inv(3),N);
 vector<u> t(4*N+1);for(int i=0;i<=4*N;i++)t[i]=pw(fa[i],k-1);
 for(int s=0;s<N;s++)for(int m=0;m<=2*s;m++){u g=0;for(int c=0;2*c<=m;c++){int b=m-2*c,a=s-b-c;if(a<0)continue;g=(g+i24[a]*i4[b]%P*i8[c]%P*fi[a]%P*fi[b]%P*fi[c])%P;}
  u w=pw(g,k)*pw(p2[m]*fa[m]%P,k-1)%P;if(m&1)w=(P-w)%P;int M=4*s-2*m;for(int d=0;s+d<N;d++)U[s+d]=(U[s+d]+w*t[M+d]%P*e3[d])%P;}
 return conv(U,ex(P-inv(4),N));}
bool dep(const vector<u>&A,int R,int D){ // relation exists?
 int C=(R+1)*(D+1),rows=min((int)A.size()-R,C+25);if(rows<C+15)return false;
 vector<vector<u>>M; vector<int> pv;
 vector<vector<u>> B(rows,vector<u>(C));
 for(int n=0;n<rows;n++){u x=1;for(int j=0;j<=D;j++){for(int i=0;i<=R;i++)B[n][j*(R+1)+i]=A[n+i]*x%P;x=x*n%P;}}
 int r=0;for(int c=0;c<C;c++){int p=-1;for(int i=r;i<rows;i++)if(B[i][c]){p=i;break;}if(p<0)return true;swap(B[p],B[r]);u iv=inv(B[r][c]);for(int j=c;j<C;j++)B[r][j]=B[r][j]*iv%P;
  for(int i=r+1;i<rows;i++)if(B[i][c]){u q=P-B[i][c];u*x=B[i].data();u*y=B[r].data();for(int j=c;j<C;j++)x[j]=(x[j]+q*y[j])%P;}r++;}
 return false;}
int main(int ac,char**av){int k=atoi(av[1]),r=atoi(av[2]),N=atoi(av[3]),Rm=atoi(av[4]);P=ac>5?atoll(av[5]):2147483647ULL;
 int L=4*N+10;fa.assign(L,1);fi=fa;for(int i=1;i<L;i++)fa[i]=fa[i-1]*i%P;for(int i=0;i<L;i++)fi[i]=inv(fa[i]);
 auto A=seq(k,r,N);printf("k=%d r=%d a mod P:",k,r);for(int n=0;n<7;n++)printf(" %llu",A[n]*pw(fa[n],k)%P);puts("");
 for(int R=(ac>6?atoi(av[6]):1);R<=Rm;R++){int D=(N-R-16)/(R+1)-1; if(!dep(A,R,D)){printf(" order %d: none, degree<=%d\n",R,D);fflush(stdout);continue;}
  int lo=0,hi=D;while(lo<hi){int m=(lo+hi)/2;if(dep(A,R,m))hi=m;else lo=m+1;}printf(" order %d: FOUND, min degree %d\n",R,lo);break;}
}
