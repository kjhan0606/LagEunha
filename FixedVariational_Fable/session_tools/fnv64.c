#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
int main(int c,char**v){FILE*f=fopen(v[1],"rb");long skip=atol(v[2]);fseek(f,0,SEEK_END);long n=ftell(f)-skip;fseek(f,skip,SEEK_SET);unsigned char*b=malloc(n);if(fread(b,1,n,f)!=(size_t)n)return 1;
uint64_t h=14695981039346656037ULL;for(long i=0;i<n;i++){h^=b[i];h*=1099511628211ULL;}printf("%lu %lu\n",(unsigned long)h,(unsigned long)n);
fseek(f,56,SEEK_SET);uint64_t s;if(fread(&s,8,1,f)!=1)return 1;printf("header %lu\n",(unsigned long)s);return 0;}
