/* An engine written from Definitions 2.1, 2.2 and 2.30 of version 8 only.
   Usage: <the compiled program> n prune part nparts check
   n: marks (multiple of 3); prune=1 skips chords between circle neighbours (Lemma 2.23), 0 enumerates all lines;
   items (c1,c_last,c2) with c1<c_last are dealt round robin: item t is done when t % nparts == part;
   check=1 also recomputes the 2-exchange search by the generic reconnection code and aborts on disagreement.
   Marks are labels 1..n; index v = label mod n. Triangle n/3, 2n/3, n. Scalar: closed line through the rest, from 1. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n, m, prune, part, nparts, check;
static int M[32];                 /* marks off the triangle, M[0]=1 */
static unsigned char cr[32][32][32][32] ; /* crossing of chords {a,b},{c,d}: share no end, ends alternate */
static int tri[3];
static int c[32];                 /* the line, c[0]=1 */
static int used[32];
static long long leaves=0, adm=0, Xh[400], dh[400][6];
static int minX=1<<30;
static int okc(int a,int b){ if(!prune) return 1; int d=((b-a)%n+n)%n; return !(d==1||d==n-1); }
static int fwd(int a,int b){ return ((b-a)%n+n)%n; }
static void initcr(void){
  for(int a=0;a<n;a++)for(int b=0;b<n;b++)for(int x=0;x<n;x++)for(int y=0;y<n;y++){
    int v=0;
    if(a!=b&&x!=y&&a!=x&&a!=y&&b!=x&&b!=y){ int db=fwd(a,b),dx=fwd(a,x),dy=fwd(a,y);
      int ix=dx<db, iy=dy<db; v=(ix!=iy); }
    cr[a][b][x][y]=v; }
}
/* stroke with every switch open; nbA,nbB the two chord partners of each mark (index mod n) */
static int stroke(const int*nbA,const int*nbB){
  int near[32],far[32];
  for(int v=0;v<n;v++){ int a=nbA[v],b=nbB[v]; if(fwd(v,a)<fwd(v,b)){near[v]=a;far[v]=b;}else{near[v]=b;far[v]=a;} }
  /* travel the arc v -> v+1 forward; arriving at w by its backward end, which pairs with the farther chord */
  int v=1%n, cnt=0; int dir=+1; /* dir +1: we just traversed arc (v-1 -> v) forward, at v by backward end */
  int start=v;
  for(;;){
    cnt++; if(cnt>n+1) return 0;
    int u;
    if(dir==+1){ u=far[v]; /* go along farther chord to u */
      if(near[u]==v){ v=(u+1)%n; dir=+1; } else if(far[u]==v){ v=(u-1+n)%n; dir=-1; } else { fprintf(stderr,"bad\n"); exit(2);} }
    else { /* arrived at v by its forward end (arc from v+1 to v), which pairs with the nearer chord */
      u=near[v];
      if(near[u]==v){ v=(u+1)%n; dir=+1; } else if(far[u]==v){ v=(u-1+n)%n; dir=-1; } else { fprintf(stderr,"bad2\n"); exit(2);} }
    if(v==start && dir==+1) break;
  }
  return cnt==n;
}
static void adjof(const int*cy,int*nbA,int*nbB){
  for(int i=0;i<m;i++){ int a=cy[i]%n, b=cy[(i+1)%m]%n, p=cy[(i-1+m)%m]%n; nbA[a]=b; nbB[a]=p; }
  for(int i=0;i<3;i++){ int a=tri[i],b=tri[(i+1)%3],p=tri[(i+2)%3]; nbA[a]=b; nbB[a]=p; }
}
static int ispoly(const int*cy){ /* the polygon of the circle on the m marks, either direction */
  int pos=-1; for(int i=0;i<m;i++) if(cy[i]==M[0]) pos=i;
  int f=1,b=1; for(int i=0;i<m;i++){ if(cy[(pos+i)%m]!=M[i]) f=0; if(cy[(pos-i+m*2)%m]!=M[(m-i)%m]) b=0; }
  return f||b;
}
static int crossings(const int*cy){
  int ch[40][2],k=0; for(int i=0;i<m;i++){ch[k][0]=cy[i]%n;ch[k][1]=cy[(i+1)%m]%n;k++;}
  for(int i=0;i<3;i++){ch[k][0]=tri[i];ch[k][1]=tri[(i+1)%3];k++;}
  int X=0; for(int i=0;i<k;i++)for(int j=i+1;j<k;j++) X+=cr[ch[i][0]][ch[i][1]][ch[j][0]][ch[j][1]];
  return X;
}
static int admissible(const int*cy){ int A[32],Bb[32]; adjof(cy,A,Bb); return !ispoly(cy) && stroke(A,Bb); }
/* generic: is there an admissible line with fewer than X crossings reached by removing exactly j edges and reconnecting */
static int perm[8],ori[8],fs[8],fe[8],fl[8][32],rem[8];
static int generic_j(const int*cy,int X,int j){
  int idx[8]; for(int t=0;t<j;t++) idx[t]=t;
  for(;;){
    /* fragments: t from cy[idx[t]+1] to cy[idx[t+1]] cyclically */
    for(int t=0;t<j;t++){ int s=idx[t]+1, e=(t+1<j)?idx[t+1]:idx[0]+m; int L=0; for(int q=s;q<=e;q++) fl[t][L++]=cy[q%m]; fs[t]=L; }
    /* permutations of 1..j-1 and orientations */
    int p[8]; for(int t=0;t<j-1;t++) p[t]=t+1;
    for(;;){
      for(int o=0;o<(1<<(j-1));o++){
        int ny[32],L=0; for(int q=0;q<fs[0];q++) ny[L++]=fl[0][q];
        for(int t=0;t<j-1;t++){ int f=p[t]; if((o>>t)&1) for(int q=fs[f]-1;q>=0;q--) ny[L++]=fl[f][q]; else for(int q=0;q<fs[f];q++) ny[L++]=fl[f][q]; }
        if(crossings(ny)<X && admissible(ny)) return 1;
      }
      /* next permutation */
      int a=j-3; while(a>=0 && p[a]>p[a+1]) a--; if(a<0) break;
      int b=j-2; while(p[b]<p[a]) b--; int tt=p[a];p[a]=p[b];p[b]=tt;
      for(int l=a+1,r=j-2;l<r;l++,r--){tt=p[l];p[l]=p[r];p[r]=tt;}
    }
    int t=j-1; while(t>=0 && idx[t]==m-j+t) t--; if(t<0) break; idx[t]++; for(int u=t+1;u<j;u++) idx[u]=idx[u-1]+1;
  }
  return 0;
}
/* fast 2-exchange: remove edges i and j (not sharing a mark), add (c_i,c_j) and (c_i+1,c_j+1) */
static int fast2(const int*cy,int X){
  int ch[40][2],k=0; for(int i=0;i<m;i++){ch[k][0]=cy[i]%n;ch[k][1]=cy[(i+1)%m]%n;k++;}
  for(int i=0;i<3;i++){ch[k][0]=tri[i];ch[k][1]=tri[(i+1)%3];k++;}
  int cnt[40]; for(int i=0;i<k;i++){cnt[i]=0; for(int j=0;j<k;j++) cnt[i]+=cr[ch[i][0]][ch[i][1]][ch[j][0]][ch[j][1]];}
  int A0[32],B0[32]; adjof(cy,A0,B0);
  for(int i=0;i<m;i++) for(int j=i+2;j<m;j++){ if(i==0&&j==m-1) continue;
    int a=ch[i][0],b=ch[i][1],x=ch[j][0],y=ch[j][1];      /* a=c_i b=c_i+1 x=c_j y=c_j+1 */
    int Xn=X-cnt[i]-cnt[j]+cr[a][b][x][y];
    int s=0; for(int f=0;f<k;f++){ if(f==i||f==j) continue; s+=cr[a][x][ch[f][0]][ch[f][1]]+cr[b][y][ch[f][0]][ch[f][1]]; }
    Xn+=s+cr[a][x][b][y];
    if(Xn>=X) continue;
    int A[32],Bb[32]; memcpy(A,A0,sizeof A); memcpy(Bb,B0,sizeof Bb);
    /* patch: a loses b gains x; b loses a gains y; x loses y gains a; y loses x gains b */
    #define REP(v,o,nw) do{ if(A[v]==(o)) A[v]=(nw); else if(Bb[v]==(o)) Bb[v]=(nw); else {fprintf(stderr,"patch\n");exit(3);} }while(0)
    REP(a,b,x); REP(b,a,y); REP(x,y,a); REP(y,x,b);
    if(stroke(A,Bb)) return 1;   /* the result is not the polygon: it would have X=0+12 only if... checked below */
  }
  return 0;
}
static int dval(const int*cy,int X){
  int f2=fast2(cy,X);
  if(check){ int g2=generic_j(cy,X,2); if(f2!=g2){fprintf(stderr,"fast2 %d generic %d disagree\n",f2,g2);exit(4);} }
  if(f2) return 2;
  if(generic_j(cy,X,3)) return 3;
  if(generic_j(cy,X,4)) return 4;
  return 5;
}
static void leaf(int X){
  leaves++;
  int A[32],Bb[32]; adjof(c,A,Bb);
  if(ispoly(c) || !stroke(A,Bb)) return;
  adm++; Xh[X]++; if(X<minX) minX=X;
  int d=dval(c,X); dh[X][d]++;
  if(d>=4){ printf("LINE d=%s X=%d :",d==5?"none<=4":"4",X); for(int i=0;i<m;i++) printf(" %d",c[i]); printf("\n"); }
}
static int clast;
static void dfs(int depth,int X){ /* c[0..depth-1] placed; c[m-1]=clast reserved */
  int prev=c[depth-1]%n;
  if(depth==m-1){ /* place clast */
    int z=clast%n; if(!okc(prev,z)) return;
    int X2=X; for(int i=0;i+1<depth;i++) X2+=cr[prev][z][c[i]%n][c[i+1]%n];
    for(int t=0;t<3;t++) X2+=cr[prev][z][tri[t]][tri[(t+1)%3]];
    /* closing chord clast-1 */
    int o=c[0]%n; for(int i=1;i+1<depth;i++) X2+=cr[z][o][c[i]%n][c[i+1]%n];
    X2+=cr[z][o][prev][z]; for(int t=0;t<3;t++) X2+=cr[z][o][tri[t]][tri[(t+1)%3]];
    c[m-1]=clast; leaf(X2); return; }
  for(int q=1;q<m;q++){ int w=M[q]; if(used[q]||w==clast) continue; if(!okc(prev,w%n)) continue;
    int X2=X; for(int i=0;i+1<depth;i++) X2+=cr[prev][w%n][c[i]%n][c[i+1]%n];
    for(int t=0;t<3;t++) X2+=cr[prev][w%n][tri[t]][tri[(t+1)%3]];
    used[q]=1; c[depth]=w; dfs(depth+1,X2); used[q]=0; }
}
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage\n");return 1;}
  n=atoi(argv[1]); prune=atoi(argv[2]); part=atoi(argv[3]); nparts=atoi(argv[4]); check=atoi(argv[5]);
  tri[0]=(n/3)%n; tri[1]=(2*n/3)%n; tri[2]=0; m=0;
  for(int L=1;L<=n;L++) if(L%(n/3)!=0) M[m++]=L;
  initcr();
  long long item=0;
  for(int a=1;a<m;a++) for(int b=a+1;b<m;b++){
    int c1=M[a], cl=M[b]; if(!okc(1,c1)||!okc(cl%n,1)) continue;
    for(int q=1;q<m;q++){ if(q==a||q==b) { continue; }
      int c2=M[q];
      if(m==4){ /* not reached for n>=9 */ }
      if(!okc(c1%n,c2%n)) continue;
      long long t=item++; if(t%nparts!=part) continue;
      memset(used,0,sizeof used); used[0]=1; used[a]=1; used[q]=1;
      c[0]=1; c[1]=c1; c[2]=c2; clast=cl;
      int X=cr[1][c1%n][c1%n][c2%n]; for(int t3=0;t3<3;t3++){ X+=cr[1][c1%n][tri[t3]][tri[(t3+1)%3]]+cr[c1%n][c2%n][tri[t3]][tri[(t3+1)%3]]; }

      dfs(3,X);
    }
  }
  printf("n=%d prune=%d part=%d/%d leaves=%lld admissible=%lld minX=%d\n",n,prune,part,nparts,leaves,adm,minX);
  for(int X=0;X<400;X++) if(Xh[X]) printf("X %d adm %lld d2 %lld d3 %lld d4 %lld none %lld\n",X,Xh[X],dh[X][2],dh[X][3],dh[X][4],dh[X][5]);
  return 0;
}
