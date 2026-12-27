/* a_9(n): nine nonattacking queens on an n x n board, by direct enumeration; the last two rows are counted by popcounts.
   cc -O3 -march=native count9.c -o count9 ; ./count9 n first_col   (first occupied row's column; -1 = all) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static int n; static uint32_t all;
#define PC __builtin_popcount
static uint64_t go(int rows,int left,uint32_t c,uint32_t l,uint32_t r){
  uint32_t a=all&~(c|l|r);
  if(left>rows) return 0;
  if(rows==2){ uint32_t b=all&~(c|l<<1|r>>1);
    if(left==2) return (uint64_t)PC(a)*PC(b)-PC(a&b)-PC((a<<1)&b)-PC((a>>1)&b);
    if(left==1) return PC(a)+PC(b);
    return left==0; }
  if(left==0) return 1;
  uint64_t s=go(rows-1,left,c,l<<1,r>>1);
  while(a){uint32_t b=a&-a;a^=b;s+=go(rows-1,left-1,c|b,(l|b)<<1,(r|b)>>1);}
  return s;
}
int main(int k,char**v){ n=atoi(v[1]); int j=atoi(v[2]); all=(1u<<n)-1; uint64_t s=0;
  for(int i=0;i+9<=n;i++) for(int c=0;c<n;c++) if(j<0||c==j){uint32_t b=1u<<c; s+=go(n-1-i,8,b,b<<1,b>>1);}
  printf("%llu\n",(unsigned long long)s); }
