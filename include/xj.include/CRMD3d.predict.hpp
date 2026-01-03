/*
    Multiple wave prediction and suppression of seismic data.
    Clear up in 2022.11.05, by Xiang Jian, WPI.

*/

#ifndef CRMD_predict_HPP
#define CRMD_predict_HPP

#include "../xjc.h"

cx_fmat timeBaseGlobalDf;
cx_fmat timeBaseGlobalConjHalfDf;
fvec layerPrimaryRayTimeIsReady;
fmat* layerPrimaryRayTime;
bool use2dLayerPrimaryRayTrace=false;

bool timeBaseGlobalIsReady=false;
bool timeBaseGlobalConjIsReady=false;
bool globalFlatLayer=false;
fcube VelGradientToVrms3d(fmat &waterDepthNtr, float VrmsGrad, \
    float waterVel, float nt, float dt, int ncpu=1)
{
    int ny(waterDepthNtr.n_cols), nx(waterDepthNtr.n_rows);
    fcube vrms3d(nx,ny,nt);
ncpu=min(ncpu,nx);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<nx;i++){
    for(int j=0;j<ny;j++){
        float td=2.0*waterDepthNtr(i,j)/waterVel;
    for(int k=0;k<nt;k++){
        if(k*dt<=td){
            vrms3d(i,j,k)=waterVel;
        }else{
            vrms3d(i,j,k)=waterVel+(k*dt-td)*VrmsGrad;
        }
    }}}
    return vrms3d;
}

fcube VelDepthToVrms3d(fcube const&vel3d, int nt, float dt, float dz, \
    fcube &baseDepthVel, int ncpu=1)
{
    int nz(vel3d.n_slices),ny(vel3d.n_cols),\
        nx(vel3d.n_rows);
    int izBeg=round(baseDepthVel.slice(0).min()/dz);
    if(izBeg<0)izBeg=0;
    fcube t03d,vrmsDep3d;
    t03d.zeros(nx,ny,nz);
    vrmsDep3d.zeros(nx,ny,nz);
ncpu=min(ncpu,nx);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int ix=0;ix<nx;ix++){
    for(int iy=0;iy<ny;iy++){
        int n=ceil(baseDepthVel(ix,iy,0)/dz)+1;
        if(n>=(nz-1))n=nz-1;
        if(n<0)n=0;
        baseDepthVel(ix,iy,1)=vel3d(ix,iy,n);
        float t0=0.0;
        float vrms=0.0;
    for(int iz=izBeg;iz<nz;iz++){
        float vi=vel3d(ix,iy,iz);
        float ti=dz/vi;
        t0+=ti;
        vrms+=(ti*vi*vi);
        vrmsDep3d(ix,iy,iz)=sqrt(vrms/t0);
        t03d(ix,iy,iz)=2.0*t0;
    }}}
    baseDepthVel+=1e-6;

    fcube vrms3d,t0Weight3d;
    t0Weight3d.zeros(nx,ny,nt);
    vrms3d.zeros(nx,ny,nt);
omp_set_num_threads(ncpu);
    for(int ix=0;ix<nx;ix++){
    for(int iy=0;iy<ny;iy++){
    for(int iz=izBeg;iz<nz;iz++){
        float t0max,t0min;
        if(iz==izBeg)t0min=0.0;
        else t0min=t03d(ix,iy,iz-1);
        if(iz==(nz-1))t0max=t03d(ix,iy,(nz-1));
        else t0max=t03d(ix,iy,iz+1);
        for(int it=int(t0min/dt);it<=int(t0max/dt);it++){
            float dt0=dt*it-t03d(ix,iy,iz);
            float w=1.0/(dt0*dt0+1e-8);
            if(it<nt-1){
                vrms3d(ix,iy,it)+=w*vrmsDep3d(ix,iy,iz);
                t0Weight3d(ix,iy,it)+=w;
            }
        }
    }}}
    t0Weight3d+=1e-6;

omp_set_num_threads(ncpu);
    for(int ix=0;ix<nx;ix++){
    for(int iy=0;iy<ny;iy++){
    for(int it=0;it<nt;it++){
        vrms3d(ix,iy,it)=vrms3d(ix,iy,it)/t0Weight3d(ix,iy,it);
    }}}
omp_set_num_threads(ncpu);
    for(int ix=0;ix<nx;ix++){
    for(int iy=0;iy<ny;iy++){
    for(int it=1;it<nt;it++){
        if(vrms3d(ix,iy,it)<1.0)vrms3d(ix,iy,it)=vrms3d(ix,iy,it-1);
    }}}
    return  vrms3d;
}

void getLayerVrms2d(fmat &vrms2d, fmat &t0Double2d,\
    fcube& layerVel3d, fmat layerDepth, float dz, int ncpu=1)
{
    //float maxDepth=layerDepth.max();
    //int n3=round(maxDepth/dz)+2;
    //cout<<"Max depth is: "<<layerDepth.max()<<endl;
    int n1(layerVel3d.n_rows),n2(layerVel3d.n_cols);
    vrms2d.zeros(n1,n2);
    t0Double2d.zeros(n1,n2);
ncpu=min(ncpu,n1);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i1=0;i1<n1;i1++){
    for(int i2=0;i2<n2;i2++){
        int nz=floor(layerDepth(i1,i2)/dz);
        float t0=0.0;
        float vrms=0.0;
    for(int i3=0;i3<=nz;i3++){
        float vi=layerVel3d(i1,i2,i3);
        float ti=dz/vi;
        t0+=ti;
        vrms+=(ti*vi*vi);
    }
        float vi=layerVel3d(i1,i2,nz+1);
        float ti=(layerDepth(i1,i2)-nz*dz)/vi;
        t0+=ti;
        vrms+=(ti*vi*vi);
        vrms2d(i1,i2)=sqrt(vrms/t0);
        t0Double2d(i1,i2)=2.0*t0;
    }}
}

void getMultipleLayerMiddlePointTravelTimeMWD(fmat& travelTime, \
    fmat& coordxData, fmat& coordyData, fmat& weightWin, \
    fmat& vrms2d, fmat& t0Double2d, fmat& isDiffraction2d, \
    float coordxMul, float coordyMul, float waterVel)
{
    int n1(travelTime.n_rows),n2(travelTime.n_cols);
    travelTime.fill(0.0);
    float l_min(0.001);
    int iMulx, jMuly;
    getPointIndex2d(iMulx, jMuly,\
        coordxMul, coordyMul,\
        coordxData, coordyData);
    ivec begix(n2),endix(n2);
    for(int j=0;j<n2;j++){
        begix(j)=0;
        endix(j)=0;
    for(int i=0;i<n1-1;i++){
        if(weightWin(i,j)>0.000001 && begix(j)<0.5){
            begix(j)=i;
            endix(j)=n1;
        }
        if(weightWin(i,j)>0.000001 && weightWin(i+1,j)<=0.000001){
            endix(j)=i+1;
        }
    }}
    for(int j=0;j<n2;j++){
        int j1=round((jMuly+j)/2.0);
        j1=max(j1,0);j1=min(j1,n2-1);
    for(int i=begix(j);i<endix(j);i++){
        int i1=round((iMulx+i)/2.0);
        i1=max(i1,0);i1=min(i1,n1-1);
        float fi=(coordxMul+coordxData(i,j))/2.0;
        float fj=(coordyMul+coordyData(i,j))/2.0;
        float half_offset=(fi-coordxMul)*(fi-coordxMul)\
            +(fj-coordyMul)*(fj-coordyMul);
        float vrms=vrms2d(i1,j1);
        float t0=t0Double2d(i1,j1);
        travelTime(i,j)=sqrt(t0*t0+4.0*half_offset/vrms/vrms);
        weightWin(i,j)*=(1.0/(travelTime(i,j)*vrms));
    }}
}
void getMultipleLayerMinimumTravelTimeAndGeometricalSpread( \
    fmat& travelTime, fmat& incidentPx, fmat& incidentPy, \
    fmat coordxData, fmat coordyData, fmat& weightWin, \
    fmat& vrms2d, fmat& t0Double2d, fmat& isDiffraction2d, \
    float coordxMul, float coordyMul, float waterVel)
{
    int n1(travelTime.n_rows),n2(travelTime.n_cols),iMulx, jMuly;
    int dn1=round(50.0/(abs(coordxData.max()-coordxData.min())/n1));
    int dn2=round(50.0/(abs(coordyData.max()-coordyData.min())/n2));
    dn1=min(dn1,n1-1);dn2=min(dn2,n2-1);
    dn1=max(dn1,1);dn2=max(dn2,1);
    //cout<<dn1<<","<<dn2<<endl;
    travelTime.fill(0.0);
    getPointIndex2d(iMulx, jMuly,\
        coordxMul, coordyMul,\
        coordxData, coordyData);
    ivec begix(n2),endix(n2);
    for(int j=0;j<n2;j++){
        begix(j)=0;
        endix(j)=0;
    for(int i=0;i<n1-1;i++){
        if(weightWin(i,j)>0.000001 && begix(j)<0.5){
            begix(j)=i;
            endix(j)=n1;
        }
        if(weightWin(i,j)>0.000001 && weightWin(i+1,j)<=0.000001){
            endix(j)=i+1;
        }
    }}
    for(int j=0;j<n2;j++){
        int fj=round((jMuly+j)/2.0);
        fj=max(fj,0);fj=min(fj,n2-1);
    for(int i=begix(j);i<endix(j);i++){  
        int fi=round((iMulx+i)/2.0);
        fi=max(fi,0);fi=min(fi,n1-1);
        float mulOffsetX=coordxData(fi,fj)-coordxMul;
        float mulOffsetY=coordyData(fi,fj)-coordyMul;
        float offsetMulMin=mulOffsetX*mulOffsetX\
            +mulOffsetY*mulOffsetY;
        float dataOffsetX=coordxData(fi,fj)-coordxData(i,j);
        float dataOffsetY=coordyData(fi,fj)-coordyData(i,j);
        float offsetDataMin=dataOffsetX*dataOffsetX\
            +dataOffsetY*dataOffsetY;

        float vrms=vrms2d(fi,fj);
        float t0=t0Double2d(fi,fj);
        float l_min=0.5*sqrt(t0*t0+4.0*offsetMulMin/vrms/vrms)\
            +0.5*sqrt(t0*t0+4.0*offsetDataMin/vrms/vrms);
        for(int j1=0;j1<n2;j1=j1+dn2){
        for(int i1=begix(j1);i1<endix(j1);i1=i1+dn1){
            float offsetMul=(coordxData(i1,j1)-coordxMul)\
                *(coordxData(i1,j1)-coordxMul)\
                +(coordyData(i1,j1)-coordyMul)\
                *(coordyData(i1,j1)-coordyMul);
            float offsetData=(coordxData(i1,j1)-coordxData(i,j))\
                *(coordxData(i1,j1)-coordxData(i,j))\
                +(coordyData(i1,j1)-coordyData(i,j))\
                *(coordyData(i1,j1)-coordyData(i,j));
            vrms=vrms2d(i1,j1);
            t0=t0Double2d(i1,j1);
            float l_trace=0.5*sqrt(t0*t0+4.0*offsetMul/vrms/vrms)\
                +0.5*sqrt(t0*t0+4.0*offsetData/vrms/vrms);
            if(l_trace<l_min){
                l_min=l_trace;
                offsetMulMin=offsetMul;
                offsetDataMin=offsetData;
                fi=i1;fj=j1;
            }
        }}
        int minix(fi),minjy(fj);
        for(int j2=max(fj-dn2,0);j2<=min(fj+dn2,n2-1);j2++){
        for(int i2=max(fi-dn1,0);i2<=min(fi+dn1,n1-1);i2++){
            float offsetMul=(coordxData(i2,j2)-coordxMul)\
                *(coordxData(i2,j2)-coordxMul)\
                +(coordyData(i2,j2)-coordyMul)\
                *(coordyData(i2,j2)-coordyMul);
            float offsetData=(coordxData(i2,j2)-coordxData(i,j))\
                *(coordxData(i2,j2)-coordxData(i,j))\
                +(coordyData(i2,j2)-coordyData(i,j))\
                *(coordyData(i2,j2)-coordyData(i,j));
            vrms=vrms2d(i2,j2);
            t0=t0Double2d(i2,j2);
            float l_trace=0.5*sqrt(t0*t0+4.0*offsetMul/vrms/vrms)\
                +0.5*sqrt(t0*t0+4.0*offsetData/vrms/vrms);
            if(l_trace<l_min){
                l_min=l_trace;
                offsetMulMin=offsetMul;
                offsetDataMin=offsetData;
                minix=i2;
                minjy=j2;
            }
        }}

        travelTime(i,j)=l_min;
        float geometricalSpread=0.0;
        int numPoint=0;
        for(int j2=max(minjy-5,0);j2<=min(minjy+5,n2-1);j2++){
        for(int i2=max(minix-5,0);i2<=min(minix+5,n1-1);i2++){
            numPoint++;
            geometricalSpread+=isDiffraction2d(i2,j2);
        }}
        geometricalSpread=(geometricalSpread\
            -isDiffraction2d(minix,minjy))/(numPoint-1);
        geometricalSpread=max(geometricalSpread,0.5f);
        geometricalSpread=pow(1.0/(l_min*vrms2d(minix,minjy)),\
            1.0/geometricalSpread);
        weightWin(i,j)*=geometricalSpread;
    }}
}
void get2dLayerPrimaryRayTraceTimeAndGeometricalSpread( \
    fmat& travelTime, fmat& incidentPx, fmat& incidentPy, \
    fmat coordxData, fmat coordyData, fmat& weightWin, \
    fmat& vrms2d, fmat& t0Double2d, fmat& isDiffraction2d, \
    float coordxMul, float coordyMul, int layerIndex)
{
    int n1(travelTime.n_rows),n2(travelTime.n_cols),iMulx, jMuly;
    int dn1=round(50.0/(abs(coordxData.max()-coordxData.min())/n1));
    int dn2=round(50.0/(abs(coordyData.max()-coordyData.min())/n2));
    dn1=min(dn1,n1-1);dn2=min(dn2,n2-1);
    dn1=max(dn1,1);dn2=max(dn2,1);
    travelTime.fill(0.0);
    getPointIndex2d(iMulx, jMuly,\
        coordxMul, coordyMul,\
        coordxData, coordyData);
    ivec begix(n2),endix(n2);
    for(int j=0;j<n2;j++){
        begix(j)=0;
        endix(j)=0;
    for(int i=0;i<n1-1;i++){
        if(weightWin(i,j)>0.000001 && begix(j)<0.5){
            begix(j)=i;
            endix(j)=n1;
        }
        if(weightWin(i,j)>0.000001 && weightWin(i+1,j)<=0.000001){
            endix(j)=i+1;
        }
    }}
    //GetOneLayerPriRefTravelTime2d(allSufPriRef,\
        obj.vp2d, layerDepVec, 0, obj.dx, obj.dz, obj.ncpu,0,0);
    fmat onelayerPrimaryRayTime=layerPrimaryRayTime[layerIndex];
    fmat priTime(1,onelayerPrimaryRayTime.n_cols);
    priTime.row(0)=onelayerPrimaryRayTime.row(iMulx);
    priTime=priTime.st();

    for(int j=0;j<n2;j++){
        int fj=round((jMuly+j)/2.0);
        fj=max(fj,0);fj=min(fj,n2-1);
    for(int i=begix(j);i<endix(j);i++){  
        int fi=round((iMulx+i)/2.0);
        fi=max(fi,0);fi=min(fi,n1-1);
        float mulOffsetX=coordxData(fi,fj)-coordxMul;
        float mulOffsetY=coordyData(fi,fj)-coordyMul;
        float offsetMulMin=mulOffsetX*mulOffsetX\
            +mulOffsetY*mulOffsetY;
        float dataOffsetX=coordxData(fi,fj)-coordxData(i,j);
        float dataOffsetY=coordyData(fi,fj)-coordyData(i,j);
        float offsetDataMin=dataOffsetX*dataOffsetX\
            +dataOffsetY*dataOffsetY;

        float vrms=vrms2d(fi,fj);
        float t0=t0Double2d(fi,fj);
        float l_min=0.5*sqrt(t0*t0+4.0*offsetMulMin/vrms/vrms)\
            +0.5*sqrt(t0*t0+4.0*offsetDataMin/vrms/vrms);
        for(int j1=0;j1<n2;j1=j1+dn2){
        for(int i1=begix(j1);i1<endix(j1);i1=i1+dn1){
            float offsetMul=(coordxData(i1,j1)-coordxMul)\
                *(coordxData(i1,j1)-coordxMul)\
                +(coordyData(i1,j1)-coordyMul)\
                *(coordyData(i1,j1)-coordyMul);
            float offsetData=(coordxData(i1,j1)-coordxData(i,j))\
                *(coordxData(i1,j1)-coordxData(i,j))\
                +(coordyData(i1,j1)-coordyData(i,j))\
                *(coordyData(i1,j1)-coordyData(i,j));
            vrms=vrms2d(i1,j1);
            t0=t0Double2d(i1,j1);
            float l_trace=0.5*sqrt(t0*t0+4.0*offsetMul/vrms/vrms)\
                +0.5*sqrt(t0*t0+4.0*offsetData/vrms/vrms);
            if(l_trace<l_min){
                l_min=l_trace;
                offsetMulMin=offsetMul;
                offsetDataMin=offsetData;
                fi=i1;fj=j1;
            }
        }}
        int minix(fi),minjy(fj);
        for(int j2=max(fj-dn2,0);j2<=min(fj+dn2,n2-1);j2++){
        for(int i2=max(fi-dn1,0);i2<=min(fi+dn1,n1-1);i2++){
            float offsetMul=(coordxData(i2,j2)-coordxMul)\
                *(coordxData(i2,j2)-coordxMul)\
                +(coordyData(i2,j2)-coordyMul)\
                *(coordyData(i2,j2)-coordyMul);
            float offsetData=(coordxData(i2,j2)-coordxData(i,j))\
                *(coordxData(i2,j2)-coordxData(i,j))\
                +(coordyData(i2,j2)-coordyData(i,j))\
                *(coordyData(i2,j2)-coordyData(i,j));
            vrms=vrms2d(i2,j2);
            t0=t0Double2d(i2,j2);
            float l_trace=0.5*sqrt(t0*t0+4.0*offsetMul/vrms/vrms)\
                +0.5*sqrt(t0*t0+4.0*offsetData/vrms/vrms);
            if(l_trace<l_min){
                l_min=l_trace;
                offsetMulMin=offsetMul;
                offsetDataMin=offsetData;
                minix=i2;
                minjy=j2;
            }
        }}
        
        travelTime(i,j)=priTime(i,0);
        float geometricalSpread=0.0;
        int numPoint=0;
        for(int j2=max(minjy-5,0);j2<=min(minjy+5,n2-1);j2++){
        for(int i2=max(minix-5,0);i2<=min(minix+5,n1-1);i2++){
            numPoint++;
            geometricalSpread+=isDiffraction2d(i2,j2);
        }}
        geometricalSpread=(geometricalSpread\
            -isDiffraction2d(minix,minjy))/(numPoint-1);
        geometricalSpread=max(geometricalSpread,0.5f);
        geometricalSpread=pow(1.0/(l_min*3000.0),\
            1.0/geometricalSpread);
        weightWin(i,j)*=geometricalSpread;
    }}
}
void getMultiplePredictionAperture(fmat& weightWin,\
    fmat coordxData, fmat coordyData, \
    float coordxMul, float coordyMul, \
    float sourceCoordx, float sourceCoordy, \
    float eccentricity, float maxAperture, \
    float aModify, float bModify, float weightPow, \
    float offsetEnhance,float focusEnhance,float weightMax)
{
    int n1(coordxData.n_rows),n2(coordxData.n_cols);
    weightWin.copy_size(coordxData);
    float gx=sourceCoordx;
    float gy=sourceCoordy;
    float gx2=coordxMul;
    float gy2=coordyMul;
    float dgx=(gx-gx2);
    if(abs(dgx)<0.001){
        if(dgx<0){dgx=-0.001;}
        else{dgx=0.001;}
    }
    float theta=-atan((gy-gy2)/dgx);
    fmat coordxRota=cos(theta)*coordxData-sin(theta)*coordyData;
    fmat coordyRota=sin(theta)*coordxData+cos(theta)*coordyData;
    float gxrota=cos(theta)*gx-sin(theta)*gy;
    float gyrota=sin(theta)*gx+cos(theta)*gy;
    float gx2rota=cos(theta)*gx2-sin(theta)*gy2;
    float gy2rota=sin(theta)*gx2+cos(theta)*gy2;
    float c=focusEnhance*abs(gx2rota-gxrota)/2.0;
    c=min(c,float(maxAperture));
    float a=eccentricity*c;
    float b=sqrt(a*a-c*c);
    a=a+aModify;
    b=b+bModify;
    float gxmid=((gx2rota+gxrota)*0.5\
        +(gx2rota-gxrota)*offsetEnhance);
    //cout<<(gx2rota+gxrota)*0.5<<" | "<<gxmid<<endl;
    float gymid=gyrota;
    coordxRota=coordxRota-gxmid;
    coordyRota=coordyRota-gymid;
    a=a*a;b=b*b;
    for(int k2=0;k2<n2;k2++){
    for(int k1=0;k1<n1;k1++){
        coordxRota(k1,k2)=(coordxRota(k1,k2)*coordxRota(k1,k2))/a;
        coordyRota(k1,k2)=(coordyRota(k1,k2)*coordyRota(k1,k2))/b;
        weightWin(k1,k2)=(1.0-coordxRota(k1,k2)-coordyRota(k1,k2));
        if(weightWin(k1,k2)<0.0){
            weightWin(k1,k2)=0.0;
        }else if(weightWin(k1,k2)>weightMax){
            weightWin(k1,k2)=weightMax;
        }
    }}
    //weightWin-=weightWin.min();
    weightWin/=weightWin.max();
    weightWin=pow(weightWin,weightPow);
    for(int k2=0;k2<n2;k2++){
    for(int k1=0;k1<n1;k1++){
        weightWin(k1,k2)=Blackman(weightWin(k1,k2),1.0);
    }}
}
float Gauss1d(float n, float N)
{
    float f=exp(-4.5*n*n/N/N);
    return f;
}
void multiplePrediction3dMWD_onepoint_allfrequence(\
 cx_fcube* uMulti, int indexMul, float coordxMul, float coordyMul, \
 int layerIndex, cx_fcube* uData, fmat* vrms2d, fmat* t0Double2d, \
 fmat* isDiffraction2d, fmat *coordxData, fmat *coordyData, \
 cx_fmat* timeBase, float sourceCoordx, float sourceCoordy, \
 float eccentricity, float maxAperture, \
 float aModify, float bModify, float weightPow, \
 float offsetEnhance,float focusEnhance,float weightMax, \
 float df, int fn1, int fn2, float waterVel, \
 float dtn, bool *end_of_thread)
{
    int n1(uData[0].n_rows),n2(uData[0].n_cols),n3(uData[0].n_slices);
    int ntr=uMulti->n_cols*uMulti->n_rows;
    fmat travelTime(n1,n2),weightWin(n1,n2);
    fmat incidentPx(n1,n2),incidentPy(n1,n2);
    getMultiplePredictionAperture(weightWin,\
        coordxData[0], coordyData[0], \
        coordxMul, coordyMul, \
        sourceCoordx, sourceCoordy, \
        eccentricity, maxAperture, \
        aModify, bModify, weightPow, \
        offsetEnhance, focusEnhance, weightMax);
    if(globalFlatLayer){
        getMultipleLayerMiddlePointTravelTimeMWD(travelTime, \
            coordxData[0], coordyData[0], weightWin, \
            vrms2d[0], t0Double2d[0], isDiffraction2d[0], \
            coordxMul, coordyMul, waterVel);
    }else if(use2dLayerPrimaryRayTrace){
        get2dLayerPrimaryRayTraceTimeAndGeometricalSpread(\
            travelTime, incidentPx, incidentPy, \
            coordxData[0], coordyData[0], weightWin, \
            vrms2d[0], t0Double2d[0], isDiffraction2d[0], \
            coordxMul, coordyMul, layerIndex);
    }else{
        getMultipleLayerMinimumTravelTimeAndGeometricalSpread(\
            travelTime, incidentPx, incidentPy, \
            coordxData[0], coordyData[0], weightWin, \
            vrms2d[0], t0Double2d[0], isDiffraction2d[0], \
            coordxMul, coordyMul, waterVel);
    }

    imat timeIndex(n1,n2,fill::zeros);
    ivec begix(n2),endix(n2);
    for(int j=0;j<n2;j++){
        begix(j)=0; endix(j)=0;
    for(int i=0;i<n1-1;i++){
        if(travelTime(i,j)>0.0001 && begix(j)<0.5){
            begix(j)=i;
            endix(j)=n1;
        }
        if(travelTime(i,j)>0.0001 && travelTime(i+1,j)<=0.0001){
            endix(j)=i+1;
        }
        timeIndex(i,j)=round(travelTime(i,j)/dtn);
        if(timeIndex(i,j)>(timeBase[0].n_rows-1)){timeIndex(i,j)=0;}
    }}
     
    cx_float a,b,c;
    c.real(0.0);c.imag(1.0);
    for(int k=fn1;k<fn2;k++){
        float w=-2.0*3.1415926*df*k;
        b=c*w;
        int kfn=k-fn1;
    for(int j=0;j<n2;j++){
    for(int i=begix(j);i<endix(j);i++){
        a=timeBase[0](timeIndex(i,j),kfn)*weightWin(i,j);
        uMulti[0](indexMul,0,k)+=(a*uData[0](i,j,k));
    }}
        uMulti[0](indexMul,0,k)=uMulti[0](indexMul,0,k)*b;
    }

    end_of_thread[0]=true;
}
cx_fmat getTimeCodeingBase(float maxTime,\
    float df, int fn1, int fn2, \
    int ncpu=1,float dtn=1e-4)
{
    int nfn=fn2-fn1;
    int ntn=maxTime/dtn;
    cx_fmat timeBase(ntn,nfn);
    timeBase.fill(0.0);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int k=fn1;k<fn2;k++){
        cx_float a,b;
        float w=-2.0*3.1415926*df*k;
        a.real(0.0);a.imag(1.0);
        for(int i=1;i<ntn;i++){
            b=a*w*dtn*float(i);
            timeBase(i,k-fn1)=exp(b);
            //timeBase(i,k-fn1)=conj(exp(b));
        }
    }
    return timeBase;
}
void multiplePrediction3dMWD(\
 cx_fcube& multiple3d, fmat& coordxMul, fmat& coordyMul, \
 cx_fcube& data3d, fmat& coordxData, fmat& coordyData, \
 fmat& vrms2d, fmat& t0Double2d, int layerIndex,\
 fmat& isDiffraction2d, cx_fmat& timeBase,float waterVel, \
 float sourceCoordx, float sourceCoordy, \
 float eccentricity, float maxAperture, \
 float aModify, float bModify, float weightPow, \
 float offsetEnhance,float focusEnhance,float weightMax, \
 float df, int fn1, int fn2, int ncpu, float dtn=1e-4)
{
    int ntr=multiple3d.n_rows;
    ncpu=max(ncpu,1);
    ncpu=min(ncpu,ntr);
    multiple3d.fill(0.0);
    cx_fcube *pMul(&multiple3d);
    cx_fcube *pData(&data3d);
    fmat *pCoordx(&coordxData);
    fmat *pCoordy(&coordyData);
    fmat *pVrms(&vrms2d);
    fmat *pT0Double(&t0Double2d);
    fmat *pLayer(&isDiffraction2d);
    thread *pcal;
    bool *end_of_thread;
    end_of_thread=new bool[ncpu];
    pcal=new thread[ncpu];

    for(int kcpu=0;kcpu<ncpu;kcpu++){
        end_of_thread[kcpu]=false;
        pcal[kcpu]=thread(multiplePrediction3dMWD_onepoint_allfrequence,\
            pMul,kcpu,coordxMul(kcpu,0),coordyMul(kcpu,0),\
            layerIndex,pData,pVrms,pT0Double,pLayer,pCoordx,pCoordy,&timeBase, \
            sourceCoordx,sourceCoordy,eccentricity,maxAperture, \
            aModify, bModify, weightPow, \
            offsetEnhance, focusEnhance, weightMax, \
            df,fn1,fn2,waterVel,dtn,&(end_of_thread[kcpu]));
    }
    int taskCount=ncpu;
    int percentage;
    while(taskCount<ntr){
        for(int kcpu=0;kcpu<ncpu;kcpu++){
        if(!end_of_thread[kcpu]){continue;}
        else if(end_of_thread[kcpu] && pcal[kcpu].joinable()){
            pcal[kcpu].join();
            end_of_thread[kcpu]=false;
            pcal[kcpu]=thread(multiplePrediction3dMWD_onepoint_allfrequence,\
                pMul,taskCount,coordxMul(taskCount,0),coordyMul(taskCount,0),\
                layerIndex,pData,pVrms,pT0Double,pLayer,pCoordx,pCoordy,&timeBase, \
                sourceCoordx,sourceCoordy,eccentricity,maxAperture, \
                aModify, bModify, weightPow, \
                offsetEnhance, focusEnhance, weightMax, \
                df,fn1,fn2,waterVel,dtn,&(end_of_thread[kcpu]));
            if(taskCount%(ntr/10)==0){
                percentage=round(100*float(taskCount)/ntr);
                cout<<percentage<<"%"<<std::flush;
            }
            taskCount++;
        }
        if(taskCount>=ntr){break;}
        }
    }
    for(int kcpu=0;kcpu<ncpu;kcpu++){
        if(pcal[kcpu].joinable()){
        pcal[kcpu].join();}
    }
    delete[] pcal;
    pcal=nullptr;
    delete[] end_of_thread;
    end_of_thread=nullptr;
}
void multiplePrediction3dMWD_OneThread(\
 cx_fcube& multiple3d, fmat& coordxMul, fmat& coordyMul, \
 cx_fcube& data3d, fmat& coordxData, fmat& coordyData, \
 fmat& vrms2d, fmat& t0Double2d, int layerIndex,\
 fmat& isDiffraction2d, cx_fmat& timeBase,float waterVel, \
 float sourceCoordx, float sourceCoordy, \
 float eccentricity, float maxAperture, \
 float aModify, float bModify, float weightPow, \
 float offsetEnhance,float focusEnhance,float weightMax, \
 float df, int fn1, int fn2, float dtn=1e-4)
{
    int ntr=multiple3d.n_rows;
    multiple3d.fill(0.0);
    cx_fcube *pMul(&multiple3d);
    cx_fcube *pData(&data3d);
    fmat *pCoordx(&coordxData);
    fmat *pCoordy(&coordyData);
    fmat *pVrms(&vrms2d);
    fmat *pT0Double(&t0Double2d);
    fmat *pLayer(&isDiffraction2d);
    bool end_of_thread;

    for(int k=0;k<ntr;k++){
        end_of_thread=false;
        multiplePrediction3dMWD_onepoint_allfrequence(\
            pMul,k,coordxMul(k,0),coordyMul(k,0),layerIndex,\
            pData,pVrms,pT0Double,pLayer,pCoordx,pCoordy,&timeBase, \
            sourceCoordx,sourceCoordy,eccentricity,maxAperture, \
            aModify, bModify, weightPow, \
            offsetEnhance, focusEnhance, weightMax, \
            df,fn1,fn2,waterVel,dtn,&end_of_thread);
    }
}
void mul3dLayerCode(\
    fcube& data3dCut, float fmin, float fmax, bool useHeadWaterDepthOnly,\
    fcube const& vel3d, fcube& layerRefDepth3d, fmat& velCoordxNtr,fmat& velCoordyNtr,\
    int layerIndex, fcube& datumDepth3d, fmat& coordxNtr,fmat& coordyNtr, \
    int ntOrig, float dtOrig, int ntr, int nx, int ny, float dx, float dy,float dz,\
    int interTimesByRow, int interTimesByCol, int dataMeshSizeModify,\
    float xLeftWinWide, float xRightWinWide,float yUpWinWide,float yDownWinWide,\
    float waterVelocity, float VrmsGrad, int NumCoordxExtra, float delayTime,\
    float maxAperture, float aModify, float bModify, \
    float eccentricity, float offsetEnhance, float focusEnhance,\
    float weightMax, float weightPow, bool doBaseConjFocus, int ncpu)
{
    fcube VrmsForRegularization,VrmsFromDepthVel;
    float dt=dataNtrfftTrans(data3dCut,dtOrig,ncpu);
    int nt=data3dCut.n_slices;
    float df=1.0/dt/nt;

    float maxTime=min(float(dt*nt),8.0f);
    if(!timeBaseGlobalIsReady && !doBaseConjFocus){
        timeBaseGlobalDf=getTimeCodeingBase(maxTime, df, fmin/df, fmax/df, ncpu);
        timeBaseGlobalIsReady=true;
    }
    if(!timeBaseGlobalConjIsReady && doBaseConjFocus){
        float dfHalf=df/2.0;
        maxTime=min(float(maxTime*2.0),8.0f);
        timeBaseGlobalConjHalfDf=getTimeCodeingBase\
            (maxTime, dfHalf, fmin/dfHalf, fmax/dfHalf, ncpu);
        timeBaseGlobalConjHalfDf=conj(timeBaseGlobalConjHalfDf);
        timeBaseGlobalConjIsReady=true;
    }

//cout<<"Step - <Data matrixing> is running."<<endl;
    if(useHeadWaterDepthOnly){
        fmat seabaseDepthNtr=layerRefDepth3d.slice(0);
        VrmsForRegularization=VelGradientToVrms3d(seabaseDepthNtr,VrmsGrad,\
            waterVelocity,nt,dt,ncpu);
    }else{
        VrmsFromDepthVel=VelDepthToVrms3d(vel3d,nt,dt,dz,datumDepth3d,ncpu);
        VrmsForRegularization.copy_size(data3dCut);
        matchVelLayerNtr(VrmsForRegularization,coordxNtr,coordyNtr,\
            VrmsFromDepthVel,velCoordxNtr,velCoordyNtr,ncpu);
    }
//cout<<"ok1"<<endl;

    if(dataMeshSizeModify){
        nx=5+round((coordxNtr.max()-coordxNtr.min())/dx);
        ny=5+round((coordyNtr.max()-coordyNtr.min())/dy);
    }
    //cout<<"(nx, ny) = ("<<nx<<", "<<ny<<")"<<endl;
    fmat coordxOrig(nx,ny,fill::zeros),coordyOrig(nx,ny,fill::zeros),\
        vrms2d(nx,ny,fill::zeros),t0Double2d(nx,ny,fill::zeros),\
        coordx,coordy,mulLayerDepth,isDiffractionPoint;
    fcube data3dOrig,velOrig3d,layerRefDepthOrig3d,\
        Vrms3dForInterpolation,datumDepthOrig;
    datumDepthOrig.zeros(nx,ny,2);
    data3dOrig.zeros(nx,ny,nt);
    Vrms3dForInterpolation.zeros(nx,ny,nt);
    layerRefDepthOrig3d.zeros(nx,ny,2);
    velOrig3d.zeros(nx,ny,vel3d.n_slices);
    sortNtrDataByCoord(\
        data3dOrig,Vrms3dForInterpolation,coordxOrig,coordyOrig,\
        data3dCut, VrmsForRegularization, coordxNtr, coordyNtr, \
        ntr, nx, ny, nt, dx, dy, dt, ncpu);
    VrmsForRegularization.clear();
//cout<<"ok2"<<endl;

    if(!useHeadWaterDepthOnly){
        matchVelLayerNtr(Vrms3dForInterpolation,coordxOrig,coordyOrig,\
            VrmsFromDepthVel,velCoordxNtr,velCoordyNtr,ncpu);
    }
    VrmsFromDepthVel.clear();
    matchVelLayerNtr(datumDepthOrig,coordxOrig,coordyOrig,\
        datumDepth3d,velCoordxNtr,velCoordyNtr,ncpu);
    matchVelLayerNtr(velOrig3d,coordxOrig,coordyOrig,\
        vel3d,velCoordxNtr,velCoordyNtr,ncpu);
    matchVelLayerNtr(layerRefDepthOrig3d,coordxOrig,coordyOrig,\
        layerRefDepth3d,velCoordxNtr,velCoordyNtr,ncpu);
    mulLayerDepth=layerRefDepthOrig3d.slice(0);
    mulLayerDepth=fmatsmooth(mulLayerDepth,mulLayerDepth.n_rows,\
            mulLayerDepth.n_cols,3);
    isDiffractionPoint=layerRefDepthOrig3d.slice(1);
    layerRefDepthOrig3d.clear();
    coordx=coordxOrig;
    coordy=coordyOrig;
//cout<<"ok3"<<endl;

    if(NumCoordxExtra>0){
        dataMatColExtra(data3dOrig, velOrig3d, \
            coordx, coordy, datumDepthOrig, dx, dt, \
            NumCoordxExtra, Vrms3dForInterpolation, \
            mulLayerDepth, isDiffractionPoint);
        coordxOrig=coordx;
        coordyOrig=coordy;
    }
    getLayerVrms2d(vrms2d, t0Double2d, velOrig3d, mulLayerDepth, dz);
//cout<<"ok4"<<endl;

    float dxInter(dx),dyInter(dy);
    for(int k=0;k<interTimesByRow;k++){
        fmatLinearInterpolation2dByRow(coordx);
        fmatLinearInterpolation2dByRow(coordy);
        fmatLinearInterpolation2dByRow(vrms2d);
        fmatLinearInterpolation2dByRow(t0Double2d);
        fmatLinearInterpolation2dByRow(mulLayerDepth);
        fmatLinearInterpolation2dByRow(isDiffractionPoint);
        fcubeLinearInterpolation3dByRow(Vrms3dForInterpolation, ncpu);
        fcubeLinearInterpolation3dByRow(datumDepthOrig, ncpu);
        fcubeLinearInterpolation3dByRow(velOrig3d, ncpu);
        vrmsSpaceInterData3dtxByRow(data3dOrig, \
            coordx, coordy, Vrms3dForInterpolation, data3dOrig, \
            datumDepthOrig, dt, ncpu);
        coordxOrig=coordx;
        coordyOrig=coordy;
        dxInter*=0.5;
    }
    for(int k=0;k<interTimesByCol;k++){
        fcube data3dOrigSwap;
        fmatLinearInterpolation2dByCol(coordx);
        fmatLinearInterpolation2dByCol(coordy);
        fmatLinearInterpolation2dByCol(vrms2d);
        fmatLinearInterpolation2dByCol(t0Double2d);
        fmatLinearInterpolation2dByCol(mulLayerDepth);
        fmatLinearInterpolation2dByCol(isDiffractionPoint);
        fcubeLinearInterpolation3dByCol(Vrms3dForInterpolation, ncpu);
        fcubeLinearInterpolation3dByCol(datumDepthOrig, ncpu);
        fcubeLinearInterpolation3dByCol(velOrig3d, ncpu);
        vrmsSpaceInterData3dtxByCol(data3dOrigSwap, \
            coordx, coordy, Vrms3dForInterpolation, data3dOrig, \
            datumDepthOrig, dt, ncpu);
        coordxOrig=coordx;
        coordyOrig=coordy;
        data3dOrig=data3dOrigSwap;
        dyInter*=0.5;
    }
    datumDepthOrig.clear();
    Vrms3dForInterpolation.clear();
    for(int k=interTimesByRow;k<0;k++){
        fcubeAntiLinearInterpolation3dByRow(velOrig3d);
        fcubeAntiLinearInterpolation3dByRow(data3dOrig);
        fmatAntiLinearInterpolation2dByRow(coordx);
        fmatAntiLinearInterpolation2dByRow(coordy);
        fmatAntiLinearInterpolation2dByRow(vrms2d);
        fmatAntiLinearInterpolation2dByRow(t0Double2d);
        fmatAntiLinearInterpolation2dByRow(mulLayerDepth);
        fmatAntiLinearInterpolation2dByRow(isDiffractionPoint);
        coordxOrig=coordx;
        coordyOrig=coordy;
        dxInter*=2.0;
    }
    for(int k=interTimesByCol;k<0;k++){
        fcubeAntiLinearInterpolation3dByCol(velOrig3d);
        fcubeAntiLinearInterpolation3dByCol(data3dOrig);
        fmatAntiLinearInterpolation2dByCol(coordx);
        fmatAntiLinearInterpolation2dByCol(coordy);
        fmatAntiLinearInterpolation2dByCol(vrms2d);
        fmatAntiLinearInterpolation2dByCol(t0Double2d);
        fmatAntiLinearInterpolation2dByCol(mulLayerDepth);
        fmatAntiLinearInterpolation2dByCol(isDiffractionPoint);
        coordxOrig=coordx;
        coordyOrig=coordy;
        dyInter*=2.0;
    }
    for(int k1=0;k1<isDiffractionPoint.n_rows;k1++){
    for(int k2=0;k2<isDiffractionPoint.n_cols;k2++){
        if(isDiffractionPoint(k1,k2)<0.9)isDiffractionPoint(k1,k2)=0.0;
    }}
//cout<<"ok5"<<endl;

    if(use2dLayerPrimaryRayTrace){
        if(layerPrimaryRayTimeIsReady(layerIndex)<0.5){
            fmat vel2d=velOrig3d.col(int(velOrig3d.n_cols)/2);
            vel2d=vel2d.st();
            fmat allSufPriRef(vel2d.n_cols,vel2d.n_cols,fill::zeros);
            fvec layerDepVec(mulLayerDepth.n_rows,fill::zeros);
            for(int k=0;k<mulLayerDepth.n_rows;k++){
                layerDepVec(k)=mulLayerDepth(k,int(mulLayerDepth.n_cols)/2);
            }
            GetOneLayerPriRefTravelTime2d(allSufPriRef,\
                vel2d, layerDepVec, 0, dxInter, dz, ncpu, 0, 2);
            layerPrimaryRayTime[layerIndex]=allSufPriRef;
            layerPrimaryRayTimeIsReady(layerIndex)=1.0;
        }
    }
    //datawrite3d_bycol_transpose(data3dOrig,data3dOrig.n_slices,\
            data3dOrig.n_rows,"./swap/data3d.inter.col.dat");
    //datawrite3d_byrow_transpose(data3dOrig,data3dOrig.n_slices,\
        data3dOrig.n_cols,"./swap/data3d.inter.row.dat");
/////////////////multiple prediction in FX-domain/////////////////
    cx_fcube data3dFx1, data3dFx2;
    int reSize(1);
    if(doBaseConjFocus){reSize=2;}
    nt=nt*reSize; ntOrig=ntOrig*reSize;
    df=df/reSize;
    data3dOrig.resize(data3dOrig.n_rows,data3dOrig.n_cols,\
        reSize*data3dOrig.n_slices);
    data3dFx1.zeros(1,1,1);
    tx2fx3dCompress(data3dFx1,data3dOrig, fmax/df+1, ncpu);
    data3dOrig.zeros(1,1,1);

    data3dFx2.set_size(data3dCut.n_rows,data3dCut.n_cols,\
        reSize*data3dCut.n_slices);
    data3dCut.zeros(1,1,1);

    for(int k=0;k<data3dFx1.n_slices;k++){
        data3dFx1.slice(k)=get_blackman_upwin2d\
            (data3dFx1.slice(k),xLeftWinWide/dxInter);
        data3dFx1.slice(k)=get_blackman_downwin2d\
            (data3dFx1.slice(k),xRightWinWide/dxInter);
        data3dFx1.slice(k)=get_blackman_leftwin2d\
            (data3dFx1.slice(k),yUpWinWide/dyInter);
        data3dFx1.slice(k)=get_blackman_rightwin2d\
            (data3dFx1.slice(k),yDownWinWide/dyInter);
    }
    data3dFx2.fill(0.0);
//cout<<"ok6"<<endl;

    cx_fmat* expTimeBase;
    if(!doBaseConjFocus){expTimeBase=&timeBaseGlobalDf;}
    else{expTimeBase=&timeBaseGlobalConjHalfDf;}
    if(ncpu>1){
        multiplePrediction3dMWD(\
            data3dFx2, coordxNtr, coordyNtr, \
            data3dFx1, coordx, coordy, \
            vrms2d, t0Double2d, layerIndex, \
            isDiffractionPoint, expTimeBase[0], \
            waterVelocity, 0.0, 0.0, \
            eccentricity, maxAperture, \
            aModify, bModify, weightPow, \
            offsetEnhance, focusEnhance, weightMax, \
            df, fmin/df, fmax/df, ncpu);
    }else{
        multiplePrediction3dMWD_OneThread(\
            data3dFx2, coordxNtr, coordyNtr, \
            data3dFx1, coordx, coordy, \
            vrms2d, t0Double2d, layerIndex, \
            isDiffractionPoint, expTimeBase[0], \
            waterVelocity, 0.0, 0.0, \
            eccentricity, maxAperture, \
            aModify, bModify, weightPow, \
            offsetEnhance, focusEnhance, weightMax, \
            df, fmin/df, fmax/df);
    }
    
    if(dt!=dtOrig){
        data3dFx1.zeros(data3dFx2.n_rows,data3dFx2.n_cols,ntOrig);
        data3dFx1(span::all,span::all,span(0,ntOrig/2-1))\
            =data3dFx2(span::all,span::all,span(0,ntOrig/2-1));
        data3dFx2=data3dFx1;
        dt=dtOrig;nt=ntOrig;
    }
    data3dFx1.zeros(1,1,1);
    data3dCut.copy_size(data3dFx2);
    fx2tx_3d_thread(data3dCut,data3dFx2, ncpu);
    data3dFx2.zeros(1,1,1);
    if(data3dCut.n_slices!=ntOrig){
        int ntSwap=min(int(data3dCut.n_slices),ntOrig);
        fcube dataSwap(data3dCut.n_rows,data3dCut.n_cols,ntOrig);
        dataSwap.fill(0.0);
        dataSwap(span::all,span::all,span(0,ntSwap-1))\
            =data3dCut(span::all,span::all,span(0,ntSwap-1));
        data3dCut=dataSwap;
        nt=ntOrig;
    }
cout<<" (nt,dt)?=("<<nt<<","<<dt<<") End..."<<endl;
}

fcube PredictMultipleKirchhoff(\
    fcube& data3dNtrOrig, float fmin, float fmax,\
    float sxCoordOri, float syCoordOri,\
    fmat& coordxNtr,fmat& coordyNtr,\
    fmat& headWaterDepthNtr,\
    float waterVelocity, float VrmsGrad, fvec vel1D, \
    fcube const& vel3d, fcube const& layerDepth3d, \
    fcube const& isDiffractionPoint3d, \
    fmat velCoordxNtr,fmat velCoordyNtr,\
    int ntOrig, float dtOrig, int ntr, \
    int nx, int ny, float dx, float dy, float dz,\
    int interTimesByRow, int interTimesByCol, \
    float xLeftWinWide, float xRightWinWide,\
    float yUpWinWide,float yDownWinWide,\
    float nearOffsetExpand, float imageOffset,\
    fvec cutSlopeMinVel, fvec cutSlopeMaxVel, \
    float systemDelayTime, float cutTimeWinWide,\
    float minAperture, float offsetEnhance, int nthread,\
    int iDeepRef, int iShallowRef,\
    int dataMeshSizeModify,\
    int useHeadWaterDepthOnly,\
    int predictIndexLayerOnly,\
    int doSufaceMultiplePrediction,\
    int doInterbedMultiplePrediction,\
    string fileMiddleSwap \
)
{
    float maxAperture=800000000.0;
    float aModify=minAperture;
    float bModify=minAperture;
    float eccentricity=1.0; 
    float focusEnhance=1.0;
    float weightPow=1.5;
    float weightMax=0.99;

    fmat coordxSwap=coordxNtr;
    fmat coordySwap=coordyNtr;
    float theta0=getCoordRotateTheta(coordxNtr,coordyNtr,0.0);
    theta0=theta0+180.0;
    float theta=theta0*3.1415926/180.0;
    float sxCoord=rotateCoordx(sxCoordOri, syCoordOri, theta);
    float syCoord=rotateCoordy(sxCoordOri, syCoordOri, theta);
    MakeGlobalCoordToLocalCoord(coordxSwap,coordySwap,\
        coordxNtr,coordyNtr,sxCoord,syCoord,theta);

    float minSRx=abs(coordxSwap.min()-0.0);
    float maxSRx=abs(coordxSwap.max()-0.0);
    float ratioSRx=max(minSRx/maxSRx,maxSRx/minSRx);
    float minSRy=abs(coordySwap.min()-0.0);
    float maxSRy=abs(coordySwap.max()-0.0);
    float ratioSRy=max(minSRy/maxSRy,maxSRy/minSRy);
    if(!dataMeshSizeModify){theta0=0.0;}
    else if(ratioSRx<ratioSRy && maxSRy>100.0 && maxSRx>100.0){
        theta0=theta0+90.0;
        cout<<"  Check for Rotate Coord: (theta0)?=("<<theta0<<")"<<endl;
    }
    theta=theta0*3.1415926/180.0;
    sxCoord=rotateCoordx(sxCoordOri, syCoordOri, theta);
    syCoord=rotateCoordy(sxCoordOri, syCoordOri, theta);
    MakeGlobalCoordToLocalCoord(coordxSwap,coordySwap,\
        coordxNtr,coordyNtr,sxCoord,syCoord,theta);
    MakeGlobalCoordToLocalCoord(velCoordxNtr,velCoordyNtr,\
        velCoordxNtr,velCoordyNtr,sxCoord,syCoord,theta);
    coordxNtr=coordxSwap;
    coordyNtr=coordySwap;

    cout<<"(Dx, Dy, traceNum) = ("<<coordxNtr.max()-coordxNtr.min()\
        <<", "<<coordyNtr.max()-coordyNtr.min()<<", "<<coordxNtr.n_elem<<")"<<endl;

    for(int i=0;i<interTimesByRow;i++){nearOffsetExpand*=2.0;}
    int NumCoordxExtra=round(nearOffsetExpand/dx);
    float delayTime=systemDelayTime;
    delayTime=max(delayTime,dtOrig);
    fcube data3dMul=data3dNtrOrig;
    if(doInterbedMultiplePrediction<1){
        cutDataBySlope(data3dNtrOrig,coordxNtr,coordyNtr,dtOrig, \
            cutSlopeMinVel(0), cutSlopeMaxVel(0), delayTime,nthread);
        cutDataBySlopeWin(data3dNtrOrig,coordxNtr,coordyNtr,dtOrig, \
            cutSlopeMaxVel(0), delayTime, round(cutTimeWinWide/dtOrig),nthread);
    }else if(doInterbedMultiplePrediction>=1){
        decayDataByOffsetWin(data3dNtrOrig,coordxNtr,coordyNtr,imageOffset,nthread);
    }

    fcube layerRefDepth3d,datumDepth3d;
    datumDepth3d.zeros(layerDepth3d.n_rows,layerDepth3d.n_cols,2);
    datumDepth3d.slice(1).fill(waterVelocity);
    int nlayer=layerDepth3d.n_slices;
    fvec impedance(nlayer);
    impedance.fill(1.0);
    for(int i=0;i<nlayer;i++){
        impedance(i)=(vel1D(i+1)-vel1D(i))/(vel1D(i+1)+vel1D(i));
        if(abs(vel1D(i+1)-vel1D(i))<1.0)impedance(i)=1.0;
    }

    string fileSwap=fileMiddleSwap;
    if(useHeadWaterDepthOnly>=1){
        fcube data3dNtrIO=(data3dNtrOrig/data3dNtrOrig.max())*1000.0;
        if(doInterbedMultiplePrediction>=1){
            datumDepth3d.zeros(headWaterDepthNtr.n_rows,1,2);
            datumDepth3d.slice(1).fill(waterVelocity);
            layerRefDepth3d.zeros(headWaterDepthNtr.n_rows,1,2);
            for(int i=0;i<headWaterDepthNtr.n_rows;i++){
                layerRefDepth3d(i,0,0)=headWaterDepthNtr(i,0);
            }
            layerRefDepth3d.slice(1).fill(0.1);
            velCoordxNtr=coordxNtr;
            velCoordyNtr=coordyNtr;
            mul3dLayerCode(\
                data3dNtrIO, fmin, fmax, useHeadWaterDepthOnly,\
                vel3d, layerRefDepth3d, velCoordxNtr,velCoordyNtr,\
                0, datumDepth3d, coordxNtr, coordyNtr, \
                ntOrig, dtOrig, ntr, nx, ny, dx, dy, dz,\
                interTimesByRow, interTimesByCol, dataMeshSizeModify,\
                xLeftWinWide, xRightWinWide, yUpWinWide, yDownWinWide,\
                waterVelocity, VrmsGrad, NumCoordxExtra, delayTime,\
                maxAperture, aModify, bModify, \
                eccentricity, offsetEnhance, focusEnhance,\
                weightMax, weightPow, true, nthread);
            data3dNtrIO=data3dNtrIO(span::all,span::all,\
                span(0,data3dNtrIO.n_slices/2-1));
            cutDataBySlope(data3dNtrIO,coordxNtr,coordyNtr,dtOrig, \
                cutSlopeMinVel(0), cutSlopeMaxVel(0), delayTime,nthread);
            cutDataBySlopeWin(data3dNtrIO,coordxNtr,coordyNtr,dtOrig, \
                cutSlopeMaxVel(0), delayTime, round(cutTimeWinWide/dtOrig),nthread);
        }
        datumDepth3d.zeros(headWaterDepthNtr.n_rows,1,2);
        datumDepth3d.slice(1).fill(waterVelocity);
        layerRefDepth3d.zeros(headWaterDepthNtr.n_rows,1,2);
        for(int i=0;i<headWaterDepthNtr.n_rows;i++){
            layerRefDepth3d(i,0,0)=headWaterDepthNtr(i,0);
        }
        layerRefDepth3d.slice(1).fill(0.1);
        velCoordxNtr=coordxNtr;
        velCoordyNtr=coordyNtr;
        mul3dLayerCode(\
            data3dNtrIO, fmin, fmax, useHeadWaterDepthOnly,\
            vel3d, layerRefDepth3d, velCoordxNtr,velCoordyNtr,\
            0, datumDepth3d, coordxNtr, coordyNtr, \
            ntOrig, dtOrig, ntr, nx, ny, dx, dy, dz,\
            interTimesByRow, interTimesByCol, dataMeshSizeModify,\
            xLeftWinWide, xRightWinWide, yUpWinWide, yDownWinWide,\
            waterVelocity, VrmsGrad, NumCoordxExtra, delayTime,\
            maxAperture, aModify, bModify, \
            eccentricity, offsetEnhance, focusEnhance,\
            weightMax, weightPow, false, nthread);
        cutDataBySlope(data3dNtrIO,coordxNtr,coordyNtr,dtOrig, \
            cutSlopeMinVel(0), cutSlopeMaxVel(0), delayTime,nthread);
        data3dMul=data3dNtrIO/data3dNtrIO.max();
    }else if(doInterbedMultiplePrediction>=1){
        int iShallowBeg,iShallowEnd,iDeepBeg,iDeepEnd;
        int ilayerDeepRef=iDeepRef;
        int ilayerShallowRef=iShallowRef;
        if(predictIndexLayerOnly>=1){
            iShallowBeg=iShallowRef;
            iShallowEnd=iShallowRef+1;
            iDeepBeg=iDeepRef;
            iDeepEnd=iDeepRef+1;
        }else{
            iShallowBeg=0;
            iShallowEnd=layerDepth3d.n_slices-1;
            iDeepBeg=1+ilayerShallowRef;
            iDeepEnd=layerDepth3d.n_slices;
        }
        data3dMul.fill(0.0);
        fcube mul3dSwap=data3dMul;
        for(ilayerShallowRef=iShallowBeg;ilayerShallowRef<iShallowEnd;ilayerShallowRef++){
        cout<<"  Interbed Multiple Prediction Shallow Ref: "<<ilayerShallowRef<<endl;
            fcube data3dNtrIO=(data3dNtrOrig/data3dNtrOrig.max())*1000.0;
            layerRefDepth3d.zeros(layerDepth3d.n_rows,layerDepth3d.n_cols,2);
            layerRefDepth3d.slice(0)=layerDepth3d.slice(ilayerShallowRef);
            layerRefDepth3d.slice(1)=isDiffractionPoint3d.slice(ilayerShallowRef);
            datumDepth3d.slice(0).fill(1.0);datumDepth3d.slice(1).fill(waterVelocity);
            mul3dLayerCode(\
                data3dNtrIO, fmin, fmax, useHeadWaterDepthOnly,\
                vel3d, layerRefDepth3d, velCoordxNtr,velCoordyNtr,\
                ilayerShallowRef, datumDepth3d, coordxNtr, coordyNtr, \
                ntOrig, dtOrig, ntr, nx, ny, dx, dy, dz,\
                interTimesByRow, interTimesByCol, dataMeshSizeModify,\
                xLeftWinWide, xRightWinWide, yUpWinWide, yDownWinWide,\
                waterVelocity, VrmsGrad, NumCoordxExtra, delayTime,\
                maxAperture, aModify, bModify, \
                eccentricity, offsetEnhance, focusEnhance,\
                weightMax, weightPow, true, nthread);

            string fileMiddle=fileSwap+numtostr(ilayerShallowRef+1,5)+".middle";
            ofstream ofs(fileMiddle.c_str(),ios::app);
            datawrite3d_bycol_transpose(data3dNtrIO,ofs);
            ofs.close();
            data3dNtrIO=data3dNtrIO(span::all,span::all,\
                span(0,data3dNtrIO.n_slices/2-1));
            cutDataBySlope(data3dNtrIO,coordxNtr,coordyNtr,\
                dtOrig, cutSlopeMinVel(ilayerShallowRef), \
                cutSlopeMaxVel(ilayerShallowRef), delayTime,nthread);
            cutDataBySlopeWin(data3dNtrIO,coordxNtr,coordyNtr,\
                dtOrig, cutSlopeMaxVel(ilayerShallowRef), delayTime,\
                round(cutTimeWinWide/dtOrig),nthread);
            decayDataByOffsetWin(data3dNtrIO,coordxNtr,coordyNtr,imageOffset,nthread);
            fileMiddle=fileSwap+numtostr(ilayerShallowRef+1,5)+".cut";
            ofs.open(fileMiddle.c_str(),ios::app);
            datawrite3d_bycol_transpose(data3dNtrIO,ofs);
            ofs.close();
            
            if(predictIndexLayerOnly<1){
                iDeepBeg=1+ilayerShallowRef;
                iDeepEnd=layerDepth3d.n_slices;
            }
            fcube data3dSwap=data3dNtrIO;
            mul3dSwap.fill(0.0);
            for(ilayerDeepRef=iDeepBeg;ilayerDeepRef<iDeepEnd;ilayerDeepRef++){
            cout<<"    Interbed Multiple Prediction Deep Ref: "<<ilayerDeepRef<<endl;
                data3dNtrIO=data3dSwap;
                layerRefDepth3d.zeros(layerDepth3d.n_rows,layerDepth3d.n_cols,2);
                layerRefDepth3d.slice(0)=layerDepth3d.slice(ilayerDeepRef);
                layerRefDepth3d.slice(1)=isDiffractionPoint3d.slice(ilayerDeepRef);
                datumDepth3d.slice(0)=layerDepth3d.slice(ilayerShallowRef);
                mul3dLayerCode(\
                    data3dNtrIO, fmin, fmax, useHeadWaterDepthOnly,\
                    vel3d, layerRefDepth3d, velCoordxNtr,velCoordyNtr,\
                    ilayerDeepRef, datumDepth3d, coordxNtr, coordyNtr, \
                    ntOrig, dtOrig, ntr, nx, ny, dx, dy, dz,\
                    interTimesByRow, interTimesByCol, dataMeshSizeModify,\
                    xLeftWinWide, xRightWinWide, yUpWinWide, yDownWinWide,\
                    waterVelocity, VrmsGrad, NumCoordxExtra, delayTime,\
                    maxAperture, aModify, bModify, \
                    eccentricity, offsetEnhance, focusEnhance,\
                    weightMax, weightPow, false, nthread);
                cutDataBySlope(data3dNtrIO,coordxNtr,coordyNtr,\
                    dtOrig, cutSlopeMinVel(ilayerShallowRef), \
                    cutSlopeMaxVel(ilayerShallowRef), delayTime,nthread);
                float imp=(impedance(ilayerShallowRef)*impedance(ilayerDeepRef));
                data3dNtrIO*=imp;
                data3dMul+=data3dNtrIO;
                mul3dSwap+=data3dNtrIO;
            }
            string fileOut=fileSwap+numtostr(ilayerShallowRef+1,5);
            ofstream outf(fileOut.c_str(),ios::app);
            datawrite3d_bycol_transpose(mul3dSwap,outf);
            outf.close();
        }
    }else if(doSufaceMultiplePrediction>=1){
        int ilayerDeepRef=iDeepRef;
        int iDeepBeg,iDeepEnd;
        if(predictIndexLayerOnly>=1){
            iDeepBeg=iDeepRef;
            iDeepEnd=iDeepRef+1;
        }else{
            iDeepBeg=0;
            iDeepEnd=layerDepth3d.n_slices;
        }
        data3dMul.fill(0.0);
        for(ilayerDeepRef=iDeepBeg;ilayerDeepRef<iDeepEnd;ilayerDeepRef++){
        cout<<"  Suface Multiple Prediction Ref: "<<ilayerDeepRef<<endl;
            fcube data3dNtrIO=(data3dNtrOrig/data3dNtrOrig.max())*1000.0;
            layerRefDepth3d.zeros(layerDepth3d.n_rows,layerDepth3d.n_cols,2);
            layerRefDepth3d.slice(0)=layerDepth3d.slice(ilayerDeepRef);
            layerRefDepth3d.slice(1)=isDiffractionPoint3d.slice(ilayerDeepRef);
            datumDepth3d.slice(0).fill(1.0);datumDepth3d.slice(1).fill(waterVelocity);
            mul3dLayerCode(\
                data3dNtrIO, fmin, fmax, useHeadWaterDepthOnly,\
                vel3d, layerRefDepth3d, velCoordxNtr,velCoordyNtr,\
                ilayerDeepRef, datumDepth3d, coordxNtr, coordyNtr, \
                ntOrig, dtOrig, ntr, nx, ny, dx, dy, dz,\
                interTimesByRow, interTimesByCol, dataMeshSizeModify,\
                xLeftWinWide, xRightWinWide, yUpWinWide, yDownWinWide,\
                waterVelocity, VrmsGrad, NumCoordxExtra, delayTime,\
                maxAperture, aModify, bModify, \
                eccentricity, offsetEnhance, focusEnhance,\
                weightMax, weightPow, false, nthread);
            cutDataBySlope(data3dNtrIO,coordxNtr,coordyNtr,dtOrig, \
                cutSlopeMinVel(0), cutSlopeMaxVel(0), delayTime,nthread);
            float imp=impedance(ilayerDeepRef);
            data3dNtrIO*=imp;
            data3dMul+=data3dNtrIO;
            string fileOut=fileSwap+numtostr(ilayerDeepRef+1,5);
            ofstream outf(fileOut.c_str(),ios::app);
            datawrite3d_bycol_transpose(data3dNtrIO,outf);
            outf.close();
        }
    }
    return data3dMul;
}

#endif
