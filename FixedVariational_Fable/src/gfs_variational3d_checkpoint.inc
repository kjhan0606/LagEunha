/* Independent native-format restart for the material entropy and bounded weight fraction. */
typedef struct {
    uint64_t magic, cells, initial_hash, state_hash;
    int64_t step, snapshot;
    double time, previous_dt;
} Var3Checkpoint;

/* The optional trailer records the accepted CFL slope. Legacy files end after the state. */
#define V3_SAVED_CFL_SLOPE UINT64_C(0x10)
static uint64_t v3_checkpoint_hash(Var3Checkpoint meta,const GfsVarPressureState *u,double slope){
    meta.state_hash=0;
    uint64_t seed=m3_hash(UINT64_C(14695981039346656037),&meta,sizeof(meta));
    uint64_t hash=m3_hash(seed,u,meta.cells*sizeof(*u));
    return (meta.magic & V3_SAVED_CFL_SLOPE)?m3_hash(hash,&slope,sizeof(slope)):hash;
}
static int v3_save_checkpoint(Var3Checkpoint meta,const GfsVarPressureState *u,double slope){
    if(!isfinite(slope))return 0;
    meta.state_hash=v3_checkpoint_hash(meta,u,slope);
    FILE *f=fopen("variational.chk.tmp","wb");
    if(!f)return 0;
    int ok=fwrite(&meta,sizeof(meta),1,f)==1 && fwrite(u,sizeof(*u),meta.cells,f)==meta.cells &&
           (!(meta.magic & V3_SAVED_CFL_SLOPE) || fwrite(&slope,sizeof(slope),1,f)==1) &&
           fflush(f)==0 && fsync(fileno(f))==0;
    if(fclose(f)!=0)ok=0;
    return ok && rename("variational.chk.tmp","variational.chk")==0;
}
static int v3_restore(g3sim *s,Var3 *b,GfsVarPressureState *u,Var3Checkpoint *meta,double *slope){
    FILE *f=fopen("variational.chk","rb");
    if(!f)return errno==ENOENT?0:-1;
    Var3Checkpoint saved={0};
    double saved_slope=0;
    uint64_t write_magic=meta->magic;
    int header_ok=fread(&saved,sizeof(saved),1,f)==1;
    uint64_t saved_physics=saved.magic & ~V3_SAVED_CFL_SLOPE;
    int converting=header_ok && b->extensive_energy && saved_physics==UINT64_C(0x5641523343484b02)
                   && g3_env_on("LAG3D_IMPORT_BOUNDED_WEIGHT");
    int ok=header_ok && (saved_physics==(write_magic & ~V3_SAVED_CFL_SLOPE) || converting) &&
           saved.cells==meta->cells && saved.initial_hash==meta->initial_hash &&
           saved.step>0 && saved.snapshot>0 && saved.snapshot<INT_MAX &&
           saved.time>0 && saved.time<=s->tend && saved.previous_dt>0 && saved.previous_dt<=saved.time &&
           fread(u,sizeof(*u),saved.cells,f)==saved.cells &&
           (!(saved.magic & V3_SAVED_CFL_SLOPE) || fread(&saved_slope,sizeof(saved_slope),1,f)==1) &&
           fgetc(f)==EOF && !ferror(f) && isfinite(saved_slope) &&
           v3_checkpoint_hash(saved,u,saved_slope)==saved.state_hash;
    fclose(f);
    if(!ok)return -1;
    double *vol=g3_alloc(s->n*sizeof(*vol));
    for(long i=0;i<s->n;i++){
        vol[i]=u[i].V;
        if(!(vol[i]>0 && u[i].m==s->m[i] && u[i].K>0 && isfinite(u[i].W) && (!converting || (u[i].fraction>=0 && u[i].fraction<=1))))ok=0;
        if(b->extensive_energy){
            double thermal=u[i].K*pow(u[i].m/vol[i],s->gamma)*vol[i]/(s->gamma-1);
            if(!(u[i].U>0 && isfinite(u[i].U) && fabs(u[i].U-thermal)<=1e-11*u[i].U))ok=0;
        }
        for(int d=0;d<3;d++)if(!isfinite(u[i].x[d])||!isfinite(u[i].v[d]))ok=0;
    }
    b->converting=converting;
    if(ok)ok=v3_geometry(s,b,u,0);
    if(ok && converting)for(long i=0;i<s->n;i++)u[i].W=s->w2[i];
    b->converting=0;
    for(long i=0;i<s->n && ok;i++)if(!(fabs(u[i].V-vol[i])<=1e-11*vol[i]))ok=0;
    free(vol);
    if(!ok)return -1;
    *meta=saved;meta->magic=write_magic;
    *slope=(write_magic & V3_SAVED_CFL_SLOPE) && !converting?saved_slope:0;
    if(converting)printf("[var3d] converted fractional weights to physical W and verified each material volume\n");
    return 1;
}
