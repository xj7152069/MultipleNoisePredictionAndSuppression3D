
#ifndef CALTIME_2D_HPP
#define CALTIME_2D_HPP

#include <iostream>
#include <stdio.h>
#include <string.h>
#include <fstream>
#include <iomanip>
#include <math.h>

#include "../../xjc.h"
extern"C"
{
    void traveltime_2d_(int* ,int* ,int* ,int* ,\
        float* ,float* ,float* ,float* ,float* ,\
        float* ,float* );
}

class traveltime2d
{
private:
    int nz,nx;
    fmat vel2d,time2d;
    float dz,dx;
    int nxInterNum,nzInterNum;

public:
    float szCoord,sxCoord;
    int sxIndix,szIndix;
    float dxInter,dzInter;

    traveltime2d();
    ~traveltime2d();
    void fmatAntiLinearInterpolationByRow(fmat& data2d);
    void fmatAntiLinearInterpolationByCol(fmat& data2d);
    void fmatLinearInterpolationByRow(fmat& data2d);
    void fmatLinearInterpolationByCol(fmat& data2d);
    void GetVelModel(fmat vp2d, float dx, float dz);
    void UpdateVelModel(int nxInterNum,int nzInterNum);

    fmat caltraveltime2d();
    
};
void traveltime2d::UpdateVelModel(int nxInterNum,int nzInterNum)
{
    this->nxInterNum = nxInterNum;
    this->nzInterNum = nzInterNum;
    dxInter = dx;
    dzInter = dz;
    for(int i=0;i<nxInterNum;i++){
        dxInter = dxInter/2.0;
        this->fmatLinearInterpolationByCol(vel2d);
    }
    for(int i=0;i<nzInterNum;i++){
        dzInter = dzInter/2.0;
        this->fmatLinearInterpolationByRow(vel2d);
    }
    sxIndix = round(sxCoord/dxInter);
    szIndix = round(szCoord/dzInter);
    this->nz=vel2d.n_rows;
    this->nx=vel2d.n_cols;
}
void traveltime2d::GetVelModel(fmat vp2d, float dx, float dz)
{
    if(vp2d.min()<0.001){vp2d+=0.001;}
    this->vel2d=vp2d;
    this->dz=dz;
    this->dx=dx;
    this->nz=vp2d.n_rows;
    this->nx=vp2d.n_cols;
    dxInter = dx;
    dzInter = dz;
    sxIndix = round(sxCoord/dxInter);
    szIndix = round(szCoord/dzInter);
}
fmat traveltime2d::caltraveltime2d()
{
    float dzs=dzInter;
    float dxs=dxInter;
    int n=nz*nx;
    float depth,*vel1dp,*time1dp;
    depth=dzInter*nz;
    vel1dp=new float[n];
    time1dp=new float[n];

    for(int i=0;i<nx;i++){
    for(int j=0;j<nz;j++){
        vel1dp[i*nz+j]=vel2d(j,i);
    }}
    szIndix=max(1,szIndix);
    sxIndix=max(1,sxIndix);
    traveltime_2d_(&szIndix,&sxIndix,&nz,&nx,\
        &depth,&dzInter,&dxInter,&dzs,&dxs,vel1dp,time1dp);
    
    this->time2d.copy_size(this->vel2d);
    for(int i=0;i<nx;i++){
    for(int j=0;j<nz;j++){
        time2d(j,i)=time1dp[i*nz+j];
    }}
    delete [] time1dp;
    delete [] vel1dp;

    fmat time2dInter=this->time2d;
    for(int i=0;i<nxInterNum;i++){
        this->fmatAntiLinearInterpolationByCol(time2dInter);
    }
    for(int i=0;i<nzInterNum;i++){
        this->fmatAntiLinearInterpolationByRow(time2dInter);
    }
    return time2dInter;
}

traveltime2d::traveltime2d()
{
}
traveltime2d::~traveltime2d()
{
    vel2d.clear();
    time2d.clear();
}
void traveltime2d::fmatAntiLinearInterpolationByRow(fmat& data2d)
{
    int n1(data2d.n_rows),n2(data2d.n_cols),kinter;
    fmat data2dInter;
    int nAntiInter((n1+1)/2);
    data2dInter.zeros(nAntiInter,n2);
    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data2dInter.row(kinter)=data2d.row(i);
    }
    data2d=data2dInter;
}
void traveltime2d::fmatAntiLinearInterpolationByCol(fmat& data2d)
{
    int n1(data2d.n_rows),n2(data2d.n_cols),kinter;
    fmat data2dInter;
    int nAntiInter((n2+1)/2);
    data2dInter.zeros(n1,nAntiInter);
    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data2dInter.col(kinter)=data2d.col(i);
    }
    data2d=data2dInter;
}
void traveltime2d::fmatLinearInterpolationByRow(fmat& data2d)
{
    int n1(data2d.n_rows),n2(data2d.n_cols),i;
    fmat data2dInter;
    int nInter(n1*2-1);
    data2dInter.zeros(nInter,n2);
    data2dInter.row(0)=data2d.row(0);
    for(i=1;i<n1;i++){
        int kinter=2*i;
        data2dInter.row(kinter)=data2d.row(i);
        data2dInter.row(kinter-1)=(data2dInter.row(kinter)\
            +data2dInter.row(kinter-2));
        data2dInter.row(kinter-1)=data2dInter.row(kinter-1)/2.0;
    }
    data2d=data2dInter;
}
void traveltime2d::fmatLinearInterpolationByCol(fmat& data2d)
{
    int n1(data2d.n_rows),n2(data2d.n_cols),i;
    fmat data2dInter;
    int nInter(n2*2-1);
    data2dInter.zeros(n1,nInter);
    data2dInter.col(0)=data2d.col(0);
    for(i=1;i<n2;i++){
        int kinter=2*i;
        data2dInter.col(kinter)=data2d.col(i);
        data2dInter.col(kinter-1)=(data2dInter.col(kinter)\
            +data2dInter.col(kinter-2));
        data2dInter.col(kinter-1)=data2dInter.col(kinter-1)/2.0;
    }
    data2d=data2dInter;
}
fcube GetOneLayerPriRefTravelTime2d(fmat& allSufPriRef,\
    fmat vp2dOrig, fvec layerDep, int izObsSuf, float dx, float dz, \
    int nthread=1, int interNumX=0, int interNumZ=1)
{
    for(int i=0;i<layerDep.n_elem;i++){
        if(layerDep(i)>((vp2dOrig.n_rows-12)*dz)){
            layerDep(i)=-999.0;
        }
    }
    int nzMax=layerDep.max()/dz+10;
    fmat vp2d=vp2dOrig(span(0,nzMax-1),span::all);
    int nx(vp2d.n_cols),nz(vp2d.n_rows);
    int srxBge(0),srxEnd(nx);
    fvec dep=layerDep;
    fcube time3d(nx,nx,nz,fill::zeros);
    izObsSuf=max(0,izObsSuf);
omp_set_num_threads(nthread);
#pragma omp parallel for
    for(int sx=srxBge;sx<srxEnd;sx++){
        int i=(sx);
        sx=max(2,sx);
        sx=min(nx-2,sx);
        cout<<"||sx="<<sx<<std::flush;
        traveltime2d time2d;
        time2d.sxCoord=sx*dx; 
        time2d.szCoord=dep(sx)+dz*(izObsSuf);
        if(time2d.szCoord>0){
            time2d.GetVelModel(vp2d, dx, dz);
            time2d.UpdateVelModel(interNumX,interNumZ);
            fmat time2dmat=time2d.caltraveltime2d();
            time3d.col(i)=time2dmat.st();
        }
    }
    //datawrite3d_bycol_transpose(time3d, time3d.n_slices, \
        time3d.n_rows, "./4.swap/time3d.dat");
    for(int k=0;k<nx;k++){
        float tmax=time3d.col(k).max();
        if(tmax<0.001 || tmax>999.0){time3d.col(k).fill(999.0);}
    }

    fmat priRefTime(nx,nx,fill::zeros);
    for(int i=0;i<nx;i++){
        int i1=max(i,1);
    for(int j=0;j<nx;j++)
    {
        int j1=max(j,1);
        float tmin=999.9;
        for(int k=0;k<nx;k++){
            float ts=time3d(i1-1,k,izObsSuf);
            float tr=time3d(j1-1,k,izObsSuf);
            float tall=ts+tr;
            if(tall<tmin){tmin=tall;}
        }
        priRefTime(i,j)=tmin;
    }}
    //datawrite(priRefTime, "./4.swap/time2d.dat");
    allSufPriRef=priRefTime;
    return time3d;
}
fmat GetOneShotPriRefTravelTime2d(fmat allSufPriRef, int nt, float dt,\
    int isx, float delayTime=0.05, int wide=10)
{
    //isx=isx+1;
    int nx(allSufPriRef.n_rows);
    fmat timeOneShot(nt,nx,fill::zeros);
    for(int i=0;i<nx;i++){
        int jt=round((allSufPriRef(isx,i)+delayTime)/dt);
    if(jt<nt-wide && jt>wide){
        for(int j=jt-wide;j<jt+wide;j++){
            timeOneShot(j,i)=1.0;
        }
    }}
    return timeOneShot;
}
//SUBROUTINE TRAVELTIME_2D(NS_Z,NS_X,nvz,nvx,DEPTH,\
                DVZ,DVX,dzs,dxs,VEL,TIME2)		

#endif