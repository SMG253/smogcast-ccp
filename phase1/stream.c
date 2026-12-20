#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
int main(int c,char**v){size_t n=atol(v[1]);int reps=atoi(v[2]);double*a=malloc(n*8),*b=malloc(n*8),*cc=malloc(n*8);
#pragma omp parallel for
for(size_t i=0;i<n;i++){a[i]=1;b[i]=2;cc[i]=0;}
double best=1e9;for(int r=0;r<reps;r++){double t=omp_get_wtime();
#pragma omp parallel for
for(size_t i=0;i<n;i++)cc[i]=a[i]+3.0*b[i];
t=omp_get_wtime()-t;if(t<best)best=t;}
printf("n=%zu threads=%d triad_best=%.4f s  BW=%.1f GB/s (24 B/elem, no write-allocate counted)\n",n,omp_get_max_threads(),best,24.0*n/best/1e9);return 0;}
