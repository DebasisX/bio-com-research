#include <cstdio>
#include <cmath>
#include <algorithm>
#include <cstdint>
using namespace std;
using big = __uint128_t;
int w(int a,int b) {return a==b ? 297 : 1;}
int lookup(int val, int i) {return (val>>(i*2))&3;}
int main() {
    big mass=0, correct=0, selected=0, bad=0, cnt=0;
    big hist[1000][4]={};
    // sum over the 64 explicit assignments of the three hidden variables
    uint64_t leaf[64][3][64]={}, internal[64][4]={};
    for(int h=0;h<64;h++) {
       for(int r=0;r<4;r++) internal[h][r]=w(r,h&3)*w(r,lookup(h,1))*w(r,lookup(h,2));
       for(int k=0;k<3;k++) for(int a=0;a<64;a++) {
          int v=lookup(h,k);
          leaf[h][k][a]=w(v,a&3)*w(v,lookup(a,1))*w(v,lookup(a,2));
       }
    }
    for(int s=0;s<(1<<18);s++) {
       big z[4]={};
       for(int h=0;h<64;h++){
          big a=big(leaf[h][0][s&63])*leaf[h][1][(s>>6)&63]*leaf[h][2][s>>12];
          for(int r=0;r<4;r++) z[r]+=internal[h][r]*a;
       }
       big best=*max_element(z,z+4), tot=z[0]+z[1]+z[2]+z[3];
       mass+=tot;
       correct+=best;
       if(100*best>=99*tot) { selected+=tot; bad+=tot-best; }
       int num=0, tok[4]={1,10,100,0};
       for(int i=0;i<9;i++) num+=tok[lookup(s,i)];
       for(int r=0;r<4;r++) hist[num][r]+=z[r];
    }
    for(auto &row:hist) cnt+=*max_element(row,row+4);
    big expected=4;
    for(int j=0;j<12;j++) expected*=300;
    if(mass!=expected) return 1;
    printf("error %.10Lf%% exact %.10Lf%% counts %.10Lf%% coverage %.10Lf%% selective %.10Lf%%\n",
        100.L*(mass-correct)/mass, 100.L*powl((long double)correct/mass,1000),100.L*(mass-cnt)/mass,100.L*selected/mass,100.L*bad/selected);
}
