// Brute force: number of subsets of [n]^k meeting every slice in exactly r points.
// Usage: ./brute k r n
#include <bits/stdc++.h>
using namespace std;int k,n,r,C;long long cnt;int d[8][8];
void go(int c,int left){if(!left){cnt++;return;}if(C-c<left)return;int x=c;bool ok=1;int v[8];for(int i=0;i<k;i++){v[i]=x%n;x/=n;if(d[i][v[i]]>=r)ok=0;}
 if(ok){for(int i=0;i<k;i++)d[i][v[i]]++;go(c+1,left-1);for(int i=0;i<k;i++)d[i][v[i]]--;}go(c+1,left);}
int main(int a,char**v){k=atoi(v[1]);r=atoi(v[2]);n=atoi(v[3]);C=pow(n,k)+.5;go(0,r*n);printf("brute k=%d r=%d n=%d: %lld\n",k,r,n,cnt);}
