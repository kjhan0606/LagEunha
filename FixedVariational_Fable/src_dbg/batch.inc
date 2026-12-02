/* Coincident contacts share the same event time. Insert their already
 * known rows together, then enforce all multiplier signs in contact_project.
 * A dependent Gram matrix falls back to single-row pivots. */
static int contact_seed(OwnershipSet *set,SharedGraph *g,const GfsVarPressureState *u,
                        const double *W,const double *z,const double *zdot,double t,int *solves){
    for(int e=0;e<g->nf+set->w->cut_count;e++){
        if(set->active_edge[e] || duplicate_face_constraint(set,g,e))continue;
        SharedEdge face=cut_edge(set,g,e);int i=face.i,j=face.j;
        double G,dG,vv;stage_cut_kinematics(set,g,e,u,t,&G,&dG,&vv);
        double dw=W[i]-W[j],dz=z[i]-z[j],ddz=zdot[i]-zdot[j];
        double tol=128*DBL_EPSILON*(G+fabs(W[i])+fabs(W[j]));
        double btol=128*DBL_EPSILON*(fabs(dG)+fabs(z[i])+fabs(z[j]));
        for(int sign=(e<g->nf?-1:1);sign<=1;sign+=2){
            double root=contact_root(G-sign*dw,dG-sign*dz,vv-.5*sign*ddz,tol,btol);
            if(root==0. && !contact_add(set,g,e,sign,solves,0,1))return 0;
        }
    }
    return 1;
}
