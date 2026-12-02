/* For i<k<j, d_ij=d_ik+d_kj. If ell_k is strictly smaller than
   ell_i throughout this stage, the two shorter constraints imply the
   one for i,j with strict slack. The analogous argument holds to the
   left. No weight, acceptance tolerance or contact law is changed. */
#include <stdint.h>
static int has_line_edge(const uint64_t *table,size_t mask,int i,int j){
    if(abs(i-j)==1)return 1;
    uint64_t key=((uint64_t)(uint32_t)i<<32)|(uint32_t)j;
    size_t slot=((key^(key>>29))*UINT64_C(11400714819323198485))&mask;
    while(table[slot] && table[slot]!=key)slot=(slot+1)&mask;
    return table[slot]==key;
}
static void screen_line_cuts(GfsVarPressureWorkspace *w,const GfsVarPressureState *origin,
        const GfsVarPressureState *s,double h,unsigned char *keep) {
    int n=w->c.n;
    memset(keep,1,(size_t)w->cut_count);
    if(!w->cut_count)return;
    size_t cap=8;
    while(cap<=2*(size_t)w->cut_count)cap*=2;
    uint64_t table[cap];memset(table,0,sizeof(table));size_t mask=cap-1;
    for(int k=0;k<w->cut_count;k++){
        uint64_t key=((uint64_t)(uint32_t)w->line_cuts[k][0]<<32)|(uint32_t)w->line_cuts[k][1];
        size_t slot=((key^(key>>29))*UINT64_C(11400714819323198485))&mask;
        while(table[slot])slot=(slot+1)&mask;
        table[slot]=key;
    }
    double low[n],high[n];
    for(int i=0;i<n;i++){
        double lower=HUGE_VAL,upper=HUGE_VAL;
        for(int k=i-1;k<=i;k++){
            SupportBond b=support_bond(&w->c,origin,s,k);
            if(b.wall && gfs_fv_boundary_type(w->c.bc[0],b.wall>0)!=GFS_FV_REFLECT)continue;
            double end=b.length+h*b.speed;
            lower=fmin(lower,fmin(b.length,end));
            upper=fmin(upper,fmax(b.length,end));
        }
        if(!(lower>0))return;
        low[i]=lower;high[i]=upper;
    }
    for(int k=0;k<w->cut_count;k++){
        int i=w->line_cuts[k][0],j=w->line_cuts[k][1],sign=i<j?1:-1;
        keep[k]=1;
        for(int l=i+sign;l!=j;l+=sign){
            double scale=fabs(high[l])+fabs(low[i])+fabs(origin[l].x[0])+fabs(origin[i].x[0])
                         +h*(fabs(s[l].v[0])+fabs(s[i].v[0]));
            if(high[l]+128*DBL_EPSILON*scale<low[i] && has_line_edge(table,mask,i,l) && has_line_edge(table,mask,l,j)){keep[k]=0;break;}
        }
    }
}