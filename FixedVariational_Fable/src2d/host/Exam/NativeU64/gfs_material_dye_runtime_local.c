/* Dye table of GFS_MATERIAL_REYNOLDS runs (passive scalar). Same functions and behaviour as the prebuilt
 * diffusion_runtime.o of the main tree (Research/.../kh/host/Exam/NativeU64/gfs_material_diffusion_runtime.c), plus a
 * RANK-LOCAL mode for the distributed runner (v268, 2026-12-09, user: "염료 표 수정하시오"):
 *   gfs_material_dye_set_local(1): the table holds the records of the own particles of this rank only. A restart
 *   companion (all particles) is read once and filtered to the own ids. The records follow their particles at every
 *   migration (gfs_material_dye_records / gfs_material_dye_replace; the routing is the caller's, along the k-section
 *   hierarchy). The accept report is made by the caller from gfs_material_dye_sums (global sums).
 * No MPI here. */
#include "../gfs_material_diffusion.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
static GfsMaterialDyeRecord *dye;
static double *base,*rate;
static int count,local_mode;
static double accepted_time,initial_amount;
static char restart_path[4096];
double gfs_material_diff_dt,gfs_material_dye_dt;
int gfs_material_diff_enabled(void){const char*s=getenv("GFS_MATERIAL_REYNOLDS");return s&&*s&&strcmp(s,"0");}
double gfs_material_diff_coefficient(void){
 const char*s=getenv("GFS_MATERIAL_REYNOLDS");if(!gfs_material_diff_enabled())return 0;
 char*end;double re=strtod(s,&end);return end!=s&&!*end&&re>0&&isfinite(re)?2/re:NAN;
}
static int compare(const void*a,const void*b){int64_t i=((const GfsMaterialDyeRecord*)a)->id,j=((const GfsMaterialDyeRecord*)b)->id;return(i>j)-(i<j);}
static int compare_id(const void*a,const void*b){int64_t i=*(const int64_t*)a,j=*(const int64_t*)b;return(i>j)-(i<j);}
static int locate(int64_t id){GfsMaterialDyeRecord key={id,0,0};GfsMaterialDyeRecord*p=bsearch(&key,dye,count,sizeof(*dye),compare);return p?(int)(p-dye):-1;}
static double initial_c(double y){return 1-.5*(tanh((y-.5)/.05)-tanh((y-1.5)/.05));}
void gfs_material_dye_set_local(int on){local_mode=on!=0;}
void gfs_material_dye_restart(const char*path){
 if(!gfs_material_diff_enabled())return;
 if(!path||strlen(path)>=sizeof(restart_path)){fprintf(stderr,"[MATERIAL_DYE] restart path too long\n");abort();}
 strcpy(restart_path,path);
}
int gfs_material_dye_get(int64_t id,double mass,double y,double time,double*c){
 if(!c||!(mass>0))return 0;
 if(!count){if(time!=0)return 0;*c=initial_c(y);return isfinite(*c);}
 int i=locate(id);if(i<0||dye[i].mass!=mass)return 0;*c=dye[i].c;return 1;
}
static int alloc_table(int n){
 free(dye);free(base);free(rate);
 dye=calloc((size_t)(n>0?n:1),sizeof(*dye));base=calloc((size_t)(n>0?n:1),sizeof(*base));rate=calloc((size_t)(n>0?n:1),sizeof(*rate));
 return dye&&base&&rate;
}
int gfs_material_dye_begin(int n,const int64_t*ids,const double*m,const double*y,double time){
 if(!gfs_material_diff_enabled())return 1;
 if(n<0||(n>0&&(!ids||!m||!y))||!isfinite(gfs_material_diff_coefficient()))return 0;
 if(!local_mode&&n<1)return 0;
 if(!count){
  if(!alloc_table(n))return 0;
  for(int i=0;i<n;i++)dye[i]=(GfsMaterialDyeRecord){ids[i],m[i],initial_c(y[i])};
  qsort(dye,n,sizeof(*dye),compare);for(int i=1;i<n;i++)if(dye[i].id==dye[i-1].id)return 0;
  const char*path=getenv("GFS_MATERIAL_DYE_RESTART");if(!path)path=restart_path;
  FILE*f=*path?fopen(path,"rb"):NULL;
  if(f){
   unsigned char magic[8];uint64_t size;double stamp,coefficient;int ok=1;
   ok=fread(magic,8,1,f)==1&&!memcmp(magic,"GFSDYE01",8)&&fread(&size,8,1,f)==1&&(local_mode||size==(uint64_t)n)
       &&fread(&stamp,8,1,f)==1&&stamp==time&&fread(&coefficient,8,1,f)==1&&coefficient==gfs_material_diff_coefficient();
   if(!local_mode){
    for(int i=0;i<n&&ok;i++){GfsMaterialDyeRecord a;ok=fread(&a,sizeof(a),1,f)==1&&a.id==dye[i].id&&a.mass==dye[i].mass
       &&isfinite(a.c)&&a.c>=-256*DBL_EPSILON&&a.c<=1+256*DBL_EPSILON;if(ok)dye[i].c=a.c;}
   }else{      /* local: the companion holds every particle (sorted by id); keep the own records, all must be found */
    int found=0;count=n;      /* locate() searches count entries */
    for(uint64_t k=0;k<size&&ok;k++){GfsMaterialDyeRecord a;ok=fread(&a,sizeof(a),1,f)==1;if(!ok)break;
     const int i=locate(a.id);if(i<0)continue;
     ok=a.mass==dye[i].mass&&isfinite(a.c)&&a.c>=-256*DBL_EPSILON&&a.c<=1+256*DBL_EPSILON;if(ok){dye[i].c=a.c;found++;}}
    if(found!=n)ok=0;
   }
   if(fgetc(f)!=EOF||ferror(f))ok=0;fclose(f);if(!ok){count=0;fprintf(stderr,"[MATERIAL_DYE] invalid restart companion %s\n",path);return 0;}
  }else if(time!=0){fprintf(stderr,"[MATERIAL_DYE] missing companion at nonzero time %.17g: %s\n",time,path);return 0;}
  count=n;accepted_time=time;long double amount=0;for(int i=0;i<n;i++)amount+=(long double)dye[i].mass*dye[i].c;
  initial_amount=(double)amount;
  if(!local_mode)fprintf(stderr,"[MATERIAL_DIFFUSION] Re=%.17g nu=%.17g chi=%.17g dye_D=%.17g cells=%d restart=%d time=%.17g\n",
    2/gfs_material_diff_coefficient(),gfs_material_diff_coefficient(),gfs_material_diff_coefficient(),gfs_material_diff_coefficient(),n,f!=NULL,time);
  if(local_mode&&n==0)count=0;
 }
 if(count!=n||accepted_time!=time)return 0;
 for(int i=0;i<n;i++){int k=locate(ids[i]);if(k<0||dye[k].mass!=m[i])return 0;}
 for(int i=0;i<n;i++)base[i]=dye[i].c;
 return 1;
}
/* local mode: the records of the table (sorted by id) and their replacement after a migration */
int gfs_material_dye_count(void){return count;}
const GfsMaterialDyeRecord*gfs_material_dye_records(void){return dye;}
int gfs_material_dye_replace(int n,const GfsMaterialDyeRecord*r){
 if(!local_mode||n<0||(n>0&&!r))return 0;
 GfsMaterialDyeRecord*d=malloc((size_t)(n>0?n:1)*sizeof(*d));if(!d)return 0;
 if(n)memcpy(d,r,(size_t)n*sizeof(*d));qsort(d,n,sizeof(*d),compare);
 for(int i=1;i<n;i++)if(d[i].id==d[i-1].id){free(d);return 0;}
 if(!alloc_table(n)){free(d);return 0;}
 memcpy(dye,d,(size_t)n*sizeof(*d));free(d);count=n;
 for(int i=0;i<n;i++)base[i]=dye[i].c;
 return 1;
}
/* local mode: whether the table holds exactly the given ids (sorted copy compared) */
int gfs_material_dye_holds(int n,const int64_t*ids){
 if(n!=count)return 0;if(!n)return 1;
 int64_t*s=malloc((size_t)n*sizeof(int64_t));if(!s)return 0;memcpy(s,ids,(size_t)n*sizeof(int64_t));qsort(s,n,sizeof(int64_t),compare_id);
 int ok=1;for(int i=0;i<n&&ok;i++)ok=s[i]==dye[i].id;free(s);return ok;
}
void gfs_material_dye_sums(long double*amount,long double*second,double*lo,double*hi,double*initial){
 long double a=0,v=0;double l=HUGE_VAL,h=-HUGE_VAL;
 for(int i=0;i<count;i++){double c=dye[i].c;a+=(long double)dye[i].mass*c;v+=(long double)dye[i].mass*c*c;l=fmin(l,c);h=fmax(h,c);}
 *amount=a;*second=v;*lo=l;*hi=h;if(initial)*initial=initial_amount;
}
void gfs_material_dye_rewind(void){for(int i=0;i<count;i++)dye[i].c=base[i];}
void gfs_material_dye_zero_rates(void){if(count)memset(rate,0,(size_t)count*sizeof(*rate));}
int gfs_material_dye_set_rate(int64_t id,double value){int i=locate(id);if(i<0||!isfinite(value))return 0;rate[i]=value;return 1;}
double *gfs_material_dye_rates(int*n){*n=count;return rate;}
int gfs_material_dye_stage(int stage,double h){
 if(!gfs_material_diff_enabled())return 1;
 if((!count&&!local_mode)||(stage!=1&&stage!=2)||!(h>0))return 0;
 if(gfs_material_dye_dt>0&&h>gfs_material_dye_dt){fprintf(stderr,"[MATERIAL_DYE_DT_REJECT] stage=%d h=%.17g bound=%.17g\n",stage,h,gfs_material_dye_dt);return 0;}
 for(int i=0;i<count;i++){
  double c=dye[i].c+h*rate[i]/dye[i].mass;if(stage==2)c=.5*base[i]+.5*c;
  if(!isfinite(c)||c< -256*DBL_EPSILON||c>1+256*DBL_EPSILON){
   fprintf(stderr,"[MATERIAL_DYE_REJECT] stage=%d id=%lld c=%.17g dt=%.17g\n",stage,(long long)dye[i].id,c,h);return 0;
  }
  dye[i].c=c;
 }return 1;
}
void gfs_material_dye_accept(double time,int report){
 if(!gfs_material_diff_enabled())return;
 accepted_time=time;if(local_mode)return;      /* local: the caller reports the global sums */
 long double amount=0,variance=0;double lo=HUGE_VAL,hi=-HUGE_VAL;
 for(int i=0;i<count;i++){double c=dye[i].c;amount+=(long double)dye[i].mass*c;variance+=(long double)dye[i].mass*c*c;lo=fmin(lo,c);hi=fmax(hi,c);}
 if(report)fprintf(stderr,"[MATERIAL_DYE_ACCEPT] t=%.17g amount=%.17Lg drift=%.17Lg cmin=%.17g cmax=%.17g second_moment=%.17Lg\n",time,amount,amount-initial_amount,lo,hi,variance);
}
int gfs_material_dye_write(const char*path,double time,int n,GfsMaterialDyeRecord*a){
 if(!gfs_material_diff_enabled())return 1;
 if(!path||n<1||!a||!isfinite(time)||time<0||!isfinite(gfs_material_diff_coefficient()))return 0;
 qsort(a,n,sizeof(*a),compare);
 for(int i=0;i<n;i++)if(!(a[i].mass>0)||!isfinite(a[i].c)||a[i].c< -256*DBL_EPSILON||a[i].c>1+256*DBL_EPSILON||(i&&a[i].id==a[i-1].id))return 0;
 FILE*f=fopen(path,"wbx");if(!f)return 0;
 uint64_t size=n;double coefficient=gfs_material_diff_coefficient();
 int ok=fwrite("GFSDYE01",8,1,f)==1&&fwrite(&size,8,1,f)==1&&fwrite(&time,8,1,f)==1&&fwrite(&coefficient,8,1,f)==1&&fwrite(a,sizeof(*a),(size_t)n,f)==(size_t)n;
 if(fclose(f))ok=0;return ok;
}
