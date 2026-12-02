#ifndef LAG_VARIATIONAL_COMMON_RATE_H
#define LAG_VARIATIONAL_COMMON_RATE_H
#include <float.h>
#include <math.h>
#include <stddef.h>

/* Diagonal upper bound on sum K_ij (w'_i-w'_j)^2, minimized over one
 * common rate. Fixed-mass materials and a closed force/work ledger are
 * required. lo and hi bound G eta' in the native SSP stage. */
typedef struct {
    double load, impedance, base, lower, upper;
} CommonWeightCell;
typedef struct {
    double rate, travel, reaction, heat;
} CommonWeightStep;

static inline int common_weight_cell(double eta,double cap,double base,double load,
                                     double impedance,double h,CommonWeightCell *s)
{
    if (!(cap>0 && impedance>0 && eta>=0 && eta<=1 && h>=0) ||
        !isfinite(cap) || !isfinite(impedance) || !isfinite(load) ||
        !isfinite(base) || !isfinite(h)) return 0;
    s->load=load; s->impedance=impedance; s->base=base;
    s->lower=h>0 ? -eta*cap/h : (eta==0 ? 0 : -INFINITY);
    s->upper=h>0 ? (1-eta)*cap/h : (eta==1 ? 0 : INFINITY);
    return isfinite(load/impedance);
}

static inline int common_weight_origin(const CommonWeightCell *s,int n,
                                       double *shift,int *iterations)
{
    double max_lower=-INFINITY,min_upper=INFINITY;
    long double net_load=0,load_norm=0;
    for(int i=0;i<n;i++){
        const double free_rel=s[i].load/s[i].impedance-s[i].base;
        max_lower=fmax(max_lower,s[i].lower-free_rel);
        min_upper=fmin(min_upper,s[i].upper-free_rel);
        net_load+=s[i].load;
        load_norm+=fabs(s[i].load);
    }
    if(n<=0 || fabsl(net_load)>2e-12L*fmaxl(load_norm,1e-24L)) return 0;
    *iterations=0;
    if(max_lower<=min_upper){
        *shift=fmax(max_lower,fmin(0.,min_upper));
        return isfinite(*shift);
    }
    /* At both endpoints the net reaction has opposite signs. Within an
     * active set it is affine, with derivative sum of active impedances. */
    double a=min_upper,b=max_lower;
    double x=fmax(a,fmin(0.,b));
    if(!isfinite(a)||!isfinite(b)) return 0;
    for(int it=1;it<=96;it++){
        long double net=0,derivative=0,norm=0;
        for(int i=0;i<n;i++){
            double rel=x+(s[i].load/s[i].impedance-s[i].base);
            double bound=rel<s[i].lower ? s[i].lower : s[i].upper;
            if(rel>=s[i].lower && rel<=s[i].upper) continue;
            long double reaction=(long double)s[i].impedance*(rel-bound);
            net+=reaction; norm+=fabsl(reaction); derivative+=s[i].impedance;
        }
        if(fabsl(net-net_load)<=32*DBL_EPSILON*fmaxl(load_norm+norm,1e-24L)){
            *iterations=it; *shift=x; return 1;
        }
        if(net>net_load) b=x; else a=x;
        double y=derivative>0 ? (double)(x-(net-net_load)/derivative) : NAN;
        if(!(y>a && y<b))y=.5*a+.5*b;
        if(y==x) return 0;
        x=y;
    }
    return 0;
}

static inline int common_weight_step(const CommonWeightCell *s,double shift,
                                     CommonWeightStep *out)
{
    double free=s->load/s->impedance;
    double rel=shift+(free-s->base);
    double travel=fmax(s->lower,fmin(rel,s->upper));
    double rate=shift+free, response=free, reaction=0;
    if(travel!=rel){
        rate=s->base+travel;
        response=rate-shift;
        reaction=s->impedance*(rel-travel);
    }
    double heat=s->impedance*response*response+reaction*travel;
    *out=(CommonWeightStep){rate,travel,reaction,heat};
    return heat>=0 && isfinite(heat) && isfinite(rate) && isfinite(travel);
}
#endif
