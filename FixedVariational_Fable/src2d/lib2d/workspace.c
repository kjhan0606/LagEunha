/* Read the directed faces of the same workspace used for the measured force. */
#include "src/operator.c"

int gfs_export_workspace_faces(GfsVarPressureWorkspace *w,int capacity,int *labels,double *values)
{
    int count=0;
    for(int i=0;i<w->c.n;i++){
        GfsFvGeometry *cell=w->mesh.geometry+i;
        for(int k=0;k<cell->faces;k++){
            if(count>=capacity)return -1;
            const GfsFvNativeFace *face=cell->face+k;
            int *row=labels+3*count;double *x=values+10*count;
            row[0]=i;row[1]=face->j;row[2]=face->mirror;
            x[0]=face->r[0];x[1]=face->r[1];x[2]=face->centroid[0];x[3]=face->centroid[1];
            x[4]=face->area;x[5]=face->distance;x[6]=face->normal[0];x[7]=face->normal[1];
            x[8]=cell->centroid[0];x[9]=cell->centroid[1];
            count++;
        }
    }
    return count;
}
