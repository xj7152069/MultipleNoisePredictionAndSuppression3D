
#ifndef CRMD_matrixing_HPP
#define CRMD_matrixing_HPP

#include "../xjc.h"

void getSourceIndes(int& sxindex,int& syindex,\
    fmat coordx, fmat coordy)
{
    int i,j;
    float offset,d(1e30);
    for(j=0;j<coordx.n_cols;j++){
    for(i=0;i<coordx.n_rows;i++){
        offset=coordx(i,j)*coordx(i,j)+coordy(i,j)*coordy(i,j);
        if(offset<d){
            d=offset;
            sxindex=i;
            syindex=j;
    }}}
}
void getPointIndex2d(int& sxindex,int& syindex,\
 float pointx, float pointy,\
 fmat coordx, fmat coordy)
{
    int i,j;
    float offset,d(1e30),dx,dy;
    for(j=0;j<coordx.n_cols;j++){
    for(i=0;i<coordx.n_rows;i++){
        dx=coordx(i,j)-pointx;
        dy=coordy(i,j)-pointy;
        offset=sqrt(dx*dx+dy*dy);
        if(offset<d){
            d=offset;
            sxindex=i;
            syindex=j;
    }}}
}

//Match the velocity model coord with the data-coord;
//The coord of these two should already have good consistency before matching;
void matchVelLayerNtr(fcube& velLayerNtr3d, fmat &coordxNtr, fmat &coordyNtr, \
    fcube const& velAll3d, fmat &coordxAll, fmat &coordyAll, int ncpu=1)
{
    int n1all(velAll3d.n_rows),n2all(velAll3d.n_cols);
    int n1ntr(velLayerNtr3d.n_rows),n2ntr(velLayerNtr3d.n_cols);
    int n3=min(int(velAll3d.n_slices),int(velLayerNtr3d.n_slices));
    velLayerNtr3d.fill(0.0);
ncpu=min(ncpu,n1ntr);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int ntri1=0;ntri1<n1ntr;ntri1++){
    for(int ntri2=0;ntri2<n2ntr;ntri2++){
        float minOffset=1e30;
        int n1min(0),n2min(0);
        float xntr(coordxNtr(ntri1,ntri2)),\
            yntr(coordyNtr(ntri1,ntri2));
    for(int alli1=0;alli1<n1all;alli1++){
    for(int alli2=0;alli2<n2all;alli2++){
        float offset=(coordxAll(alli1,alli2)-xntr)\
            *(coordxAll(alli1,alli2)-xntr)\
            +(coordyAll(alli1,alli2)-yntr)\
            *(coordyAll(alli1,alli2)-yntr);
        if(offset<minOffset){
            minOffset=offset;
            n1min=alli1;
            n2min=alli2;
        }
    }}
        for(int k=0;k<n3;k++){
            velLayerNtr3d(ntri1,ntri2,k)=velAll3d(n1min,n2min,k);
        }
    }}
}

//Get a best Coord-Grid for the following Data Interpolation;
void getBestCoord(fmat &coordxSort, fmat &coordySort, \
    const fmat &coordx, const fmat &coordy, \
    int nx, int ny, float dx, float dy)
{
    float sxCoordmin=coordx.min();
    float syCoordmin=coordy.min();
    float sxCoordmax=coordx.max();
    float syCoordmax=coordy.max();
    float sxSortmax=(sxCoordmin+nx*dx-dx);
    float sySortmax=(syCoordmin+ny*dy-dy);
    float ibeg=((sxSortmax-sxCoordmax)/2.0);
    float jbeg=((sySortmax-syCoordmax)/2.0);
    ibeg=max(ibeg,0.0f);jbeg=max(jbeg,0.0f);
//////////////////////////////////////////////////////////////////
    int k,i,j,ntr(coordx.n_rows);
    for(j=0;j<ny;j++){
    for(i=0;i<nx;i++){
        coordxSort(i,j)=sxCoordmin+(i)*dx-ibeg-dx;
        coordySort(i,j)=syCoordmin+(j)*dy-jbeg-dy;
    }}
    fmat coordxMoid,coordyMoid;
    coordxMoid=coordxSort;
    coordyMoid=coordySort;
    float coordErr,errmin(1e30);
    for(k=0;k<8*dx;k++){
        //if(coordxMoid.max()>sxCoordmax){break;}
        coordxMoid+=0.25;
        float coord0=coordxMoid.min();
        coordErr=0;
        j=0;
        for(i=0;i<ntr;i++){
            float coordMap=(coordx(i,j)-coord0)/dx;
            int ix=round(coordMap);
            ix=min(ix,nx-1);ix=max(ix,0);
            coordErr+=abs(ix-coordMap);
        }
        if(coordErr<errmin){
            errmin=coordErr;
            coordxSort=coordxMoid;
        }
    }
    errmin=(1e30);
    for(k=0;k<8*dy;k++){
        //if(coordyMoid.max()>syCoordmax){break;}
        coordyMoid+=0.25;
        float coord0=coordyMoid.min();
        coordErr=0;
        j=0;
        for(i=0;i<ntr;i++){
            float coordMap=(coordy(i,j)-coord0)/dy;
            int jy=round(coordMap);
            jy=min(jy,ny-1);jy=max(jy,0);
            coordErr+=abs(jy-coordMap);
        }
        if(coordErr<errmin){
            //cout<<k<<",";
            errmin=coordErr;
            coordySort=coordyMoid;
        }
    }
}

//Interpolation of One-Shot-Gather based on 1d RMS-Velocity model;
//The 1d RMS-Velocity model has a constant velocity gradient below the seabed;
//Interpolation uses one data trace closest to the missing trace;
fmat sortNtrDataByCoord(fcube &data3dSort,\
    fcube &Vrms3dSort, fmat& coordxOut, fmat& coordyOut, \
    fcube &data3dOrig, fcube &Vrms3dOrig, fmat coordx, fmat coordy,\
    int ntr, int n1, int n2, int nt, float d1, float d2, float dt,int ncpu=1);
fmat sortNtrDataByCoord(fcube &data3dSort,\
    fcube &Vrms3dSort, fmat& coordxOut, fmat& coordyOut, \
    fcube &data3dOrig, fcube &Vrms3dOrig, fmat coordx, fmat coordy,\
    int ntr, int n1, int n2, int nt, float d1, float d2, float dt,int ncpu)
{
    int nx(n1),ny(n2);
    float dx(d1),dy(d2);
    fmat coordxSort(nx,ny,fill::zeros),coordySort(nx,ny,fill::zeros);
    fmat foldSort(nx,ny,fill::zeros),offsetSort(nx,ny,fill::zeros);
    float dxy=min(dx,dy);
    coordxOut=coordxSort;
    coordyOut=coordySort;
////////////////data sort by sx-sy///////////////////////////////////
    getBestCoord(coordxSort,coordySort,\
        coordx,coordy,nx,ny,dx,dy);
    float sxCoordmin=coordxSort.min();
    float syCoordmin=coordySort.min();
    float sxCoordmax=coordxSort.max();
    float syCoordmax=coordySort.max();
///////////////////////////////////////////////////////////////////////
    foldSort.fill(0.0);
    offsetSort.fill(0.0);
    for(int i=0;i<ntr;i++){
        int j=0;
        int ix=round((coordx(i,j)-sxCoordmin)/dx);
        int jy=round((coordy(i,j)-syCoordmin)/dy);
        ix=min(ix,nx-1),ix=max(ix,0);
        jy=min(jy,ny-1),jy=max(jy,0);
        if(foldSort(ix,jy)<0.5){
            coordxOut(ix,jy)=coordx(i,j);
            coordyOut(ix,jy)=coordy(i,j);
            for(int k=0;k<nt;k++){
                data3dSort(ix,jy,k)=data3dOrig(i,j,k);
                Vrms3dSort(ix,jy,k)=Vrms3dOrig(i,j,k);
            }
            offsetSort(ix,jy)=(coordx(i,j)-coordxSort(ix,jy))\
                *(coordx(i,j)-coordxSort(ix,jy))\
                +(coordy(i,j)-coordySort(ix,jy))\
                *(coordy(i,j)-coordySort(ix,jy));
            foldSort(ix,jy)=1;
        }else{
            float offset=(coordx(i,j)-coordxSort(ix,jy))\
                *(coordx(i,j)-coordxSort(ix,jy))\
                +(coordy(i,j)-coordySort(ix,jy))\
                *(coordy(i,j)-coordySort(ix,jy));
            if(offset<offsetSort(ix,jy)){
                coordxOut(ix,jy)=coordx(i,j);
                coordyOut(ix,jy)=coordy(i,j);
                for(int k=0;k<nt;k++){
                    data3dSort(ix,jy,k)=data3dOrig(i,j,k);
                    Vrms3dSort(ix,jy,k)=Vrms3dOrig(i,j,k);
                }
                offsetSort(ix,jy)=offset;
            }
        }
    }

ncpu=min(ncpu,nx);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<nx;i++){
    for(int j=0;j<ny;j++){
    if(foldSort(i,j)>0.5){continue;}
    else{
        float d(1e30);
        int jy(0),kix(-1);
        for(int ix=0;ix<ntr;ix++){
            float offset=(coordx(ix,jy)-coordxSort(i,j))\
                *(coordx(ix,jy)-coordxSort(i,j))\
                +(coordy(ix,jy)-coordySort(i,j))\
                *(coordy(ix,jy)-coordySort(i,j));
            if(offset<d){
                d=offset;
                kix=ix;
            }
        }
        if(kix>=0){
            coordxOut(i,j)=coordx(kix,jy);
            coordyOut(i,j)=coordy(kix,jy);
            for(int k=0;k<nt;k++){
                data3dSort(i,j,k)=data3dOrig(kix,jy,k);
                Vrms3dSort(i,j,k)=Vrms3dOrig(kix,jy,k);
            }
            if(sqrt(d)<=dxy){foldSort(i,j)=1.0;}
            else{foldSort(i,j)=-1.0;}
        }
    }}}

/**/
    fcube& vrms3d=Vrms3dSort;
    int isx,jsy;
    getSourceIndes(isx,jsy,coordxOut,coordyOut);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<nx;i++){
    for(int j=0;j<ny;j++){
    //if(foldSort(i,j)<0.0){
        fmat dataTrace(nt,1),dataWeight(nt,1);
        dataTrace.fill(0.0);
        dataWeight.fill(0.0);
        int ixMid=round(float(i+isx)/2.0);
        int jyMid=round(float(j+jsy)/2.0);
        float offset1=(coordxOut(i,j)*coordxOut(i,j)\
            +coordyOut(i,j)*coordyOut(i,j));
        float offset=(coordxSort(i,j)*coordxSort(i,j)\
            +coordySort(i,j)*coordySort(i,j));
        for(int k=-nt;k<nt;k++){
            int kAnti=max(k,1);
            float kSign=sqrt(float(k*k+1e-8));
            float t=(k*kSign*dt*dt+offset/\
                vrms3d(ixMid,jyMid,kAnti)/vrms3d(ixMid,jyMid,kAnti));
            if(t<1e-8f){continue;}
            else{t=sqrt(t);}
            float t1=(k*kSign*dt*dt+offset1/\
                vrms3d(ixMid,jyMid,kAnti)/vrms3d(ixMid,jyMid,kAnti));
            if(t1<1e-8f){continue;}
            else{t1=sqrt(t1);}
            float kt(t/dt),kt1(t1/dt);
            int dkt(floor(t/dt)),dkt1(floor(t1/dt));
            int ukt(ceil(t/dt)),ukt1(ceil(t1/dt));
            float weight(1.0),dat1,wu,wd;
            if(ukt>=nt || ukt1>=nt || dkt<2 || dkt1<2){continue;}
            else{
                wd=1.0/sqrt((dkt1-kt1)*(dkt1-kt1)+1e-8);
                wu=1.0/sqrt((ukt1-kt1)*(ukt1-kt1)+1e-8);
                dat1=(data3dSort(i,j,dkt1)*wd\
                    +data3dSort(i,j,ukt1)*wu)\
                    /(wu+wd);
                wd=1.0/sqrt((dkt-kt)*(dkt-kt)+1e-8);
                wu=1.0/sqrt((ukt-kt)*(ukt-kt)+1e-8);
                dataTrace(ukt,0)+=wu*(dat1);
                dataTrace(dkt,0)+=wd*(dat1);
                dataWeight(ukt,0)+=(wu);
                dataWeight(dkt,0)+=(wd);
            }
        }
        coordxOut(i,j)=coordxSort(i,j);
        coordyOut(i,j)=coordySort(i,j);
        for(int k=1;k<nt;k++){
            if(dataWeight(k,0)<0.5){
                data3dSort(i,j,k)=0.0;
            }else{
                data3dSort(i,j,k)=dataTrace(k,0)/dataWeight(k,0);
            }
        }
    }}
    return foldSort;
}

//Compensate for near offset missing data;
//Using the 1d RMS-Velocity model to estimate the missing data;
void dataMatColExtra(fcube & data3dtx, fcube & vel3d,\
    fmat& coordx, fmat& coordy, fcube& baseDepthVel, \
    float dx, float dt, int NumCoordxExtra, \
    fcube &Vrms3dOrig, fmat& mulDepth, fmat& isDiffraction)
{
    int nx(coordx.n_rows),ny(coordx.n_cols),nz(vel3d.n_slices),\
        nxExtra(nx+NumCoordxExtra),nt(data3dtx.n_slices);
    fmat vrms2d(nt,ny);
    fmat coordxExtra(nxExtra,ny);
    fmat coordyExtra(nxExtra,ny);
    fmat mulDepthExtra(nxExtra,ny);
    fmat isDiffractionExtra(nxExtra,ny);
    fcube baseDepthVelExtra(nxExtra,ny,2);
    fcube data3dtxExtra(nxExtra,ny,data3dtx.n_slices);
    fcube vel3dExtra(nxExtra,ny,vel3d.n_slices);
    fcube Vrms3dExtra(nxExtra,ny,Vrms3dOrig.n_slices);
    if(abs(coordx(nx-1,0))<abs(coordx(0,0))){
        coordyExtra(span(0,nx-1),span::all)=coordy;
        coordxExtra(span(0,nx-1),span::all)=coordx;
        mulDepthExtra(span(0,nx-1),span::all)=mulDepth;
        isDiffractionExtra(span(0,nx-1),span::all)=isDiffraction;
        baseDepthVelExtra(span(0,nx-1),span::all,span::all)=baseDepthVel;
        data3dtxExtra(span(0,nx-1),span::all,span::all)=data3dtx;
        Vrms3dExtra(span(0,nx-1),span::all,span::all)=Vrms3dOrig;
        vel3dExtra(span(0,nx-1),span::all,span::all)=vel3d;
        int isx,jsy;
        fmat dataTrace(nt,1);
        for(int k=nx;k<nxExtra;k++){
            vel3dExtra.row(k)=vel3d.row(nx-1);
            Vrms3dExtra.row(k)=Vrms3dOrig.row(nx-1);
            mulDepthExtra.row(k)=mulDepthExtra.row(nx-1);
            isDiffractionExtra.row(k)=isDiffraction.row(nx-1);
            coordyExtra.row(k)=coordyExtra.row(nx-1);
            baseDepthVelExtra.row(k)=baseDepthVel.row(nx-1);
            coordxExtra.row(k)=coordxExtra.row(k-1)+dx;
        }
        getSourceIndes(isx,jsy,coordxExtra,coordyExtra);
        for(int i=0;i<ny;i++){
        for(int j=0;j<nt;j++){
            vrms2d(j,i)=Vrms3dOrig(nx-1,i,j);
        }}
        for(int k=nx;k<nxExtra;k++){
        for(int i=0;i<ny;i++){
            dataTrace.fill(0.0);
            int kxMid=round(float(k+isx)/2.0);
            int iyMid=round(float(i+jsy)/2.0);
            float offset=(coordxExtra(k,i)*coordxExtra(k,i)\
                +coordyExtra(k,i)*coordyExtra(k,i));
            float offset1=(coordxExtra(nx-1,i)*coordxExtra(nx-1,i)\
                +coordyExtra(nx-1,i)*coordyExtra(nx-1,i));
            for(int j=1;j<nt;j++){
                float t=sqrt(j*j*dt*dt+offset/\
                    vrms2d(j,iyMid)/vrms2d(j,iyMid));
                float t1=sqrt(j*j*dt*dt+offset1/\
                    vrms2d(j,iyMid)/vrms2d(j,iyMid));
                float kt(t/dt),kt1(t1/dt);
                int dkt(floor(t/dt)),dkt1(floor(t1/dt));
                int ukt(ceil(t/dt)),ukt1(ceil(t1/dt));
                float weight(1.0),dat1,wu,wd;
                if(ukt>=nt || ukt1>=nt){continue;}
                else{
                    wd=1.0/sqrt((dkt1-kt1)*(dkt1-kt1)+1e-8);
                    wu=1.0/sqrt((ukt1-kt1)*(ukt1-kt1)+1e-8);
                    dat1=(data3dtxExtra(nx-1,i,dkt1)*wd\
                        +data3dtxExtra(nx-1,i,ukt1)*wu)\
                        /(wu+wd);
                    wd=1.0/sqrt((dkt-kt)*(dkt-kt)+1e-8);
                    wu=1.0/sqrt((ukt-kt)*(ukt-kt)+1e-8);
                    data3dtxExtra(k,i,ukt)+=wu*(dat1);
                    data3dtxExtra(k,i,dkt)+=wd*(dat1);
                    dataTrace(ukt,0)+=(wu);
                    dataTrace(dkt,0)+=(wd);
                }
            }
            for(int j=1;j<nt;j++){
                if(dataTrace(j,0)<0.5){
                    //data3dtxExtra(k,i,j)=data3dtxExtra(nx-1,i,j);
                    data3dtxExtra(k,i,j)=0.0;
                }else{
                    data3dtxExtra(k,i,j)/=dataTrace(j,0);
                }
            }
        }
        }
    }else{
        coordyExtra(span(NumCoordxExtra,nxExtra-1),span::all)=coordy;
        coordxExtra(span(NumCoordxExtra,nxExtra-1),span::all)=coordx;
        baseDepthVelExtra(span(NumCoordxExtra,nxExtra-1),span::all,span::all)=baseDepthVel;
        data3dtxExtra(span(NumCoordxExtra,nxExtra-1),span::all,span::all)=data3dtx;
        Vrms3dExtra(span(NumCoordxExtra,nxExtra-1),span::all,span::all)=Vrms3dOrig;
        vel3dExtra(span(NumCoordxExtra,nxExtra-1),span::all,span::all)=vel3d;
        mulDepthExtra(span(NumCoordxExtra,nxExtra-1),span::all)=mulDepth;
        isDiffractionExtra(span(NumCoordxExtra,nxExtra-1),span::all)=isDiffraction;
        int isx,jsy;
        fmat dataTrace(nt,1);
        for(int k=NumCoordxExtra-1;k>=0;k--){
            vel3dExtra.row(k)=vel3d.row(NumCoordxExtra);
            Vrms3dExtra.row(k)=Vrms3dOrig.row(NumCoordxExtra);
            mulDepthExtra.row(k)=mulDepthExtra.row(NumCoordxExtra);
            isDiffractionExtra.row(k)=isDiffractionExtra.row(NumCoordxExtra);
            coordyExtra.row(k)=coordyExtra.row(NumCoordxExtra);
            baseDepthVelExtra.row(k)=baseDepthVel.row(NumCoordxExtra);
            coordxExtra.row(k)=coordxExtra.row(k+1)-dx;
        }
        getSourceIndes(isx,jsy,coordxExtra,coordyExtra);
        for(int i=0;i<ny;i++){
        for(int j=0;j<nt;j++){
            vrms2d(j,i)=Vrms3dOrig(NumCoordxExtra,i,j);
        }}
        for(int k=NumCoordxExtra-1;k>=0;k--){
        for(int i=0;i<ny;i++){
            dataTrace.fill(0.0);
            int kxMid=round(float(k+isx)/2.0);
            int iyMid=round(float(i+jsy)/2.0);
            float offset=(coordxExtra(k,i)*coordxExtra(k,i)\
                +coordyExtra(k,i)*coordyExtra(k,i));
            float offset1=(coordxExtra(NumCoordxExtra,i)*coordxExtra(NumCoordxExtra,i)\
                +coordyExtra(NumCoordxExtra,i)*coordyExtra(NumCoordxExtra,i));
            for(int j=1;j<nt;j++){
                float t=sqrt(j*j*dt*dt+offset/\
                    vrms2d(j,iyMid)/vrms2d(j,iyMid));
                float t1=sqrt(j*j*dt*dt+offset1/\
                    vrms2d(j,iyMid)/vrms2d(j,iyMid));
                float kt(t/dt),kt1(t1/dt);
                int dkt(floor(t/dt)),dkt1(floor(t1/dt));
                int ukt(ceil(t/dt)),ukt1(ceil(t1/dt));
                float weight(1.0),dat1,wu,wd;
                if(ukt>=nt || ukt1>=nt){continue;}
                else{
                    wd=1.0/sqrt((dkt1-kt1)*(dkt1-kt1)+1e-8);
                    wu=1.0/sqrt((ukt1-kt1)*(ukt1-kt1)+1e-8);
                    dat1=(data3dtxExtra(NumCoordxExtra,i,dkt1)*wd\
                        +data3dtxExtra(NumCoordxExtra,i,ukt1)*wu)\
                        /(wu+wd);
                    wd=1.0/sqrt((dkt-kt)*(dkt-kt)+1e-8);
                    wu=1.0/sqrt((ukt-kt)*(ukt-kt)+1e-8);
                    data3dtxExtra(k,i,ukt)+=wu*(dat1);
                    data3dtxExtra(k,i,dkt)+=wd*(dat1);
                    dataTrace(ukt,0)+=(wu);
                    dataTrace(dkt,0)+=(wd);
                }
            }
            for(int j=1;j<nt;j++){
                if(dataTrace(j,0)<0.5){
                    //data3dtxExtra(k,i,j)=data3dtxExtra(NumCoordxExtra,i,j);
                    data3dtxExtra(k,i,j)=0.0;
                }else{
                    data3dtxExtra(k,i,j)/=dataTrace(j,0);
                }
            }
        }
        }
    }
    coordx=coordxExtra;
    coordy=coordyExtra;
    baseDepthVel=baseDepthVelExtra;
    data3dtx=data3dtxExtra;
    Vrms3dOrig=Vrms3dExtra;
    vel3d=vel3dExtra;
    mulDepth=mulDepthExtra;
    isDiffraction=isDiffractionExtra;
}

fmat cutDataBySlope(fcube &data3d, fmat &coordx, fmat &coordy,\
    float dt, float cutSlopeMin, float cutSlopeMax, float delayTime, int ncpu=1)
{
    int nx(data3d.n_rows),ny(data3d.n_cols),nt(data3d.n_slices),\
        delayNt(delayTime/dt);
    fmat coordfold(nx,ny);
    coordfold.fill(1.0);
ncpu=min(ncpu,nx);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<nx;i++){
    for(int j=0;j<ny;j++){
        float offset=sqrt(coordx(i,j)*coordx(i,j)\
            +coordy(i,j)*coordy(i,j)+1e-6);
        int nCutMin(floor(offset/dt/cutSlopeMax)+delayNt);
        int nCutMax(floor(offset/dt/cutSlopeMin)+1+delayNt);
        for(int k=max(nCutMin,1);k<min(nCutMax,nt);k++){
            //data3dCut(i,j,k)=data3dOrig(i,j,k);
            float nslope=(float(k-delayNt)/offset)*dt;
            nslope=1.0/(nslope+1e-9);
            nslope=min(nslope,float(cutSlopeMax));
            nslope=max(nslope,float(cutSlopeMin));
            float w_black=Blackman(cutSlopeMax-nslope,\
                abs(cutSlopeMax-cutSlopeMin));
            data3d(i,j,k)*=w_black;
        }
        for(int k=0;k<min(nt,nCutMin);k++){
            data3d(i,j,k)=0;
        }
        if(nCutMin>=nt)
            coordfold(i,j)=0;
    }}
    return coordfold;
}
fmat cutDataBySlopeWin(fcube &data3d, fmat &coordx, fmat &coordy,\
    float dt, float cutSlopeVelMax, float delayTime,int nWin, int ncpu=1)
{
    int nx(data3d.n_rows),ny(data3d.n_cols),nt(data3d.n_slices),\
        delayNt(delayTime/dt);
    fmat coordfold(nx,ny);
    coordfold.fill(1.0);
ncpu=min(ncpu,nx);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<nx;i++){
    for(int j=0;j<ny;j++){
        float offset=sqrt(coordx(i,j)*coordx(i,j)\
            +coordy(i,j)*coordy(i,j)+1e-6);
        int nCutMin(floor(offset/dt/cutSlopeVelMax)+1+delayNt);
        int nk=nWin;
        for(int k=min(nCutMin+nWin,nt-1);k>=max(nCutMin,0);k--){
            //data3dCut(i,j,k)=data3dOrig(i,j,k);
            float w_black=Blackman(nk,nWin);
            data3d(i,j,k)*=w_black;
            nk--;
        }
        for(int k=0;k<min(nt,nCutMin);k++){
            data3d(i,j,k)=0;
        }
        if(nCutMin>=nt)
            coordfold(i,j)=0;
    }}
    return coordfold;
}
void decayDataByOffsetWin(fcube &data3d, fmat &coordx, fmat &coordy, \
    float winWide, int ncpu=1)
{
    int nx(data3d.n_rows),ny(data3d.n_cols),nt(data3d.n_slices);
ncpu=min(ncpu,nx);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<nx;i++){
    for(int j=0;j<ny;j++){
        float offset=sqrt(coordx(i,j)*coordx(i,j)\
            +coordy(i,j)*coordy(i,j)+1e-6);
        float w_black=Blackman(winWide-offset,winWide);
        for(int k=0;k<nt;k++){
            if(offset<winWide)data3d(i,j,k)*=w_black;
            else data3d(i,j,k)=0;
        }
    }}
}
double rotateCoordx(double coordx, double coordy, double theta)
{
    double xRota=cos(theta)*coordx-sin(theta)*coordy;
    return xRota;
}
double rotateCoordy(double coordx, double coordy, double theta)
{
    double yRota=sin(theta)*coordx+cos(theta)*coordy;
    return yRota;
}
void rotateCoord2d(fmat& coordx2d, fmat& coordy2d, \
    fmat coordx2dOri, fmat coordy2dOri, float theta)
{
    int n1(coordx2dOri.n_rows),n2(coordx2dOri.n_cols);
    float xRota1xCos=cos(theta);
    float xRota2ySin=-sin(theta);
    float yRota1xSin=sin(theta);
    float yRota2yCos=cos(theta);
    coordx2d.copy_size(coordx2dOri);
    coordy2d.copy_size(coordy2dOri);
    int k1,k2;
    for(k2=0;k2<n2;k2++){
    for(k1=0;k1<n1;k1++){
        coordx2d(k1,k2)=xRota1xCos*coordx2dOri(k1,k2)+
            xRota2ySin*coordy2dOri(k1,k2);
        coordy2d(k1,k2)=yRota1xSin*coordx2dOri(k1,k2)+
            yRota2yCos*coordy2dOri(k1,k2);
    }}
}

float getCoordRotateTheta(fmat coordx, fmat coordy, float theta0)
{
    fmat xNoise,yNoise;
    xNoise.randu(coordx.n_rows,coordx.n_cols);
    yNoise.randu(coordx.n_rows,coordx.n_cols);
    xNoise*=0.001;yNoise*=0.001;
    coordx+=xNoise;
    coordy+=yNoise;
    double theta(theta0);
    int ntr(coordx.n_rows);
    fmat x(ntr,2),h(2,2);
    double avgx=accu(coordx)/coordx.n_elem;
    double avgy=accu(coordy)/coordx.n_elem;
    coordx-=avgx;
    coordy-=avgy;
    x.col(0)=coordx.col(0);
    x.col(1)=coordy.col(0);
    h=x.t()*x;
    double a=h(0,0);
    double b=h(0,1);
    double c=h(1,1);
    double m=(a+c)/2.0;
    double p=a*c-b*b;
    if(m*m-p>=0.0){
        double lmd=m+sqrt(m*m-p);
        double x1=b/((c-lmd)*(a-lmd)-b*b);
        double x2=1.0/(b*b/(a-lmd)-(c-lmd));
        theta = -1.0*atan(x2/x1);
        theta=theta*180.0/3.1415926;
    }
    if(theta!=theta){
        cout<<"  Warning: System Rotate Theta Can't Calculate!"<<endl;
        theta=theta0;
    }
    return theta0=theta;
}

int getfftNumMWD(int num){
    int n(1);
    while(n<num){
        n*=2;
    }
    n=n/2;
    return n;
}
void tx2fx3dCompress(cx_fcube &data3dfx,fcube &data3dtx,int fn,int ncpu=1)
{
    int n1(data3dtx.n_rows),n2(data3dtx.n_cols),n3(data3dtx.n_slices);
    data3dfx.zeros(n1,n2,fn);
    int nf0=min(n3,fn);

omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<n1;i++){
        fmat data2dtx=data3dtx.row(i);
        cx_fmat data2dfx;
        data2dfx.copy_size(data2dtx);
        for(int j=0;j<n2;j++){
            data2dfx.row(j)=fft(data2dtx.row(j));
        }
        data3dfx(span(i,i),span::all,span(0,nf0/2-1))\
            =data2dfx(span::all,span(0,nf0/2-1));
    }
}
void datafftCompress(fcube& data3dNtr, int nt2, int ncpu)
{
    cx_fcube data3dfx;
    tx2fx3dCompress(data3dfx,data3dNtr, nt2, ncpu);
    for(int k=nt2/2;k<nt2;k++){
        data3dfx.slice(k).fill(0.0);
    }
    data3dNtr.copy_size(data3dfx);
    fx2tx_3d_thread(data3dNtr,data3dfx,ncpu);
    data3dNtr*=2.0;
}

float dataNtrfftTrans(fcube& data3dNtr, float dt, int ncpu=1)
{
    fcube data3d;
    int nt=data3dNtr.n_slices;
    int nt2,det(round(0.05*nt));
    nt2=getfftNumMWD(nt);
    int nt3=nt2*2;
    if(nt==(nt3)){return dt;}
    if((nt-nt2)<det && nt>nt2){
        data3d.zeros(data3dNtr.n_rows,data3dNtr.n_cols,nt2);
        data3d(span::all,span::all,span(0,nt2-1))\
            =data3dNtr(span::all,span::all,span(0,nt2-1));
        data3dNtr=data3d;
    }else if((nt3-nt)<det && nt3>nt){
        data3d.zeros(data3dNtr.n_rows,data3dNtr.n_cols,nt3);
        data3d(span::all,span::all,span(0,nt-1))\
            =data3dNtr(span::all,span::all,span(0,nt-1));
        data3dNtr=data3d;
    }else if(nt3>nt){
        cx_fcube data3dfx2,data3dfx;
        data3dfx.copy_size(data3dNtr);
        tx2fx_3d_thread(data3dfx,data3dNtr, ncpu);
        data3dfx2.zeros(data3dNtr.n_rows,data3dNtr.n_cols,nt3);
        data3dfx2(span::all,span::all,span(0,nt/2-1))\
            =data3dfx(span::all,span::all,span(0,nt/2-1));
        data3dfx.zeros(1,1,1);
        data3d.copy_size(data3dfx2);
        fx2tx_3d_thread(data3d,data3dfx2,ncpu);
        data3dNtr=data3d*2.0;
        double dt2=double(dt)*double(nt)/double(nt3);
        dt=float(dt2);
    }
    return dt;
}

uvec sortDataNtrByOffset(fcube& data3dSort, \
    fcube data3dOri, fmat coordxNtr, fmat coordyNtr)
{
    int ntr=data3dOri.n_rows;
    fvec offset(ntr,fill::zeros);
    data3dSort.copy_size(data3dOri);
    data3dSort.fill(0.0);
    for(int k=0; k<ntr; k++){
        offset(k)=sqrt(coordxNtr(k,0)*coordxNtr(k,0) \
            +coordyNtr(k,0)*coordyNtr(k,0));
    }
    uvec indexSort = sort_index(offset);
    for(int k=0; k<ntr; k++){
        data3dSort.row(k)=data3dOri.row(indexSort(k));
    }
    return indexSort;
}

//Some Linear-Interpolation function for 2D/3D data;
//These functions do not contain velocity correction;
//Some functions may no longer be used;
void cxfcubeLinearInterpolation3dByCol(cx_fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),i;
    cx_fcube data3dInter;
    int nInter(n2*2-1);
    data3dInter.zeros(n1,nInter,n3);

    data3dInter.col(0)=data3d.col(0);
    for(i=1;i<n2;i++){
        int kinter=2*i;
        data3dInter.col(kinter)=data3d.col(i);
        data3dInter.col(kinter-1)=(data3dInter.col(kinter)\
            +data3dInter.col(kinter-2));
        data3dInter.col(kinter-1)=data3dInter.col(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void cxfcubeLinearInterpolation3dByCol(cx_fcube& data3d, int ncpu)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),i;
    cx_fcube data3dInter;
    int nInter(n2*2-1);
    data3dInter.zeros(n1,nInter,n3);
    data3dInter.col(0)=data3d.col(0);
    for(i=1;i<n2;i++){
        int kinter=2*i;
        data3dInter.col(kinter)=data3d.col(i);
    }
    ncpu=min(ncpu,n2-1);
    ncpu=max(ncpu,1);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(i=1;i<n2;i++){
        int kinter=2*i;
        data3dInter.col(kinter-1)=(data3dInter.col(kinter)\
            +data3dInter.col(kinter-2));
        data3dInter.col(kinter-1)=data3dInter.col(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void cxfcubeLinearInterpolation3dByRow(cx_fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),i;
    cx_fcube data3dInter;
    int nInter(n1*2-1);
    data3dInter.zeros(nInter,n2,n3);

    data3dInter.row(0)=data3d.row(0);
    for(i=1;i<n1;i++){
        int kinter=2*i;
        data3dInter.row(kinter)=data3d.row(i);
        data3dInter.row(kinter-1)=(data3dInter.row(kinter)\
            +data3d.row(i-1));
        data3dInter.row(kinter-1)=data3dInter.row(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void cxfcubeLinearInterpolation3dByRow(cx_fcube& data3d, int ncpu)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),i;
    cx_fcube data3dInter;
    int nInter(n1*2-1);
    data3dInter.zeros(nInter,n2,n3);
    data3dInter.row(0)=data3d.row(0);
    for(i=1;i<n1;i++){
        int kinter=2*i;
        data3dInter.row(kinter)=data3d.row(i);
    }
    ncpu=min(ncpu,n1-1);
    ncpu=max(ncpu,1);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(i=1;i<n1;i++){
        int kinter=2*i;
        data3dInter.row(kinter-1)=(data3dInter.row(kinter)\
            +data3d.row(i-1));
        data3dInter.row(kinter-1)=data3dInter.row(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void cxfcubeAntiLinearInterpolation3dByRow(cx_fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),kinter;
    cx_fcube data3dInter;
    int nAntiInter((n1+1)/2);
    data3dInter.zeros(nAntiInter,n2,n3);

    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data3dInter.row(kinter)=data3d.row(i);
    }
    data3d=data3dInter;
}
void cxfcubeAntiLinearInterpolation3dByCol(cx_fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),kinter;
    cx_fcube data3dInter;
    int nAntiInter((n2+1)/2);
    data3dInter.zeros(n1,nAntiInter,n3);

    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data3dInter.col(kinter)=data3d.col(i);
    }
    data3d=data3dInter;
}
void fcubeLinearInterpolation3dByRow(fcube& data3d, int ncpu=1)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices);
    fcube data3dInter;
    int nInter(n1*2-1);
    data3dInter.zeros(nInter,n2,n3);
    data3dInter.row(0)=data3d.row(0);

ncpu=min(ncpu,n1-1);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=1;i<n1;i++){
        int kinter=2*i;
        data3dInter.row(kinter)=data3d.row(i);
        data3dInter.row(kinter-1)=(data3dInter.row(kinter)\
            +data3d.row(i-1));
        data3dInter.row(kinter-1)=data3dInter.row(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void fcubeLinearInterpolation3dByCol(fcube& data3d, int ncpu=1)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),i;
    fcube data3dInter;
    int nInter(n2*2-1);
    data3dInter.zeros(n1,nInter,n3);
    data3dInter.col(0)=data3d.col(0);

ncpu=min(ncpu,n2-1);
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(i=1;i<n2;i++){
        int kinter=2*i;
        data3dInter.col(kinter)=data3d.col(i);
        data3dInter.col(kinter-1)=(data3dInter.col(kinter)\
            +data3d.col(i-1));
        data3dInter.col(kinter-1)=data3dInter.col(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void fmatAntiLinearInterpolation2dByCol(fmat& data2d)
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
void fcubeAntiLinearInterpolation3dByCol(fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),kinter;
    fcube data3dInter;
    int nAntiInter((n2+1)/2);
    data3dInter.zeros(n1,nAntiInter,n3);

    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data3dInter.col(kinter)=data3d.col(i);
    }
    data3d=data3dInter;
}
void fmatDownSampleLinearInterpol2dByCol(fmat& data2d)
{
    int n1(data2d.n_rows),n2(data2d.n_cols),kinter;
    fmat data2dInter;
    int nAntiInter((n2+1)/2);
    data2dInter.zeros(n1,nAntiInter);
    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        int ki=min(i+1,n2-1);
        data2d.col(i)+=data2d.col(ki);
        data2dInter.col(kinter)=data2d.col(i)*0.5;
    }
    data2d=data2dInter;
}
void fmatDownSampleLinearInterpol2dByRow(fmat& data2d)
{
    int n1(data2d.n_rows),n2(data2d.n_cols),kinter;
    fmat data2dInter;
    int nAntiInter((n1+1)/2);
    data2dInter.zeros(nAntiInter,n2);
    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        int ki=min(i+1,n1-1);
        data2d.row(i)+=data2d.row(ki);
        data2dInter.row(kinter)=data2d.row(i)*0.5;
    }
    data2d=data2dInter;
}
void fmatAntiLinearInterpolation2dByRow(fmat& data2d)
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
void fcubeAntiLinearInterpolation3dByRow(fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices),kinter;
    fcube data3dInter;
    int nAntiInter((n1+1)/2);
    data3dInter.zeros(nAntiInter,n2,n3);
    for(kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data3dInter.row(kinter)=data3d.row(i);
    }
    data3d=data3dInter;
}
void fmatLinearInterpolation2dByRow(fmat& data2d)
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
void fmatLinearInterpolation2dByCol(fmat& data2d)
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

//Interpolation of One-Shot-Gather based on 1d RMS-Velocity model;
//The 1d RMS-Velocity model has a constant velocity gradient below the seabed;
//Interpolation is performed between cols of the data matrix;
void vrmsSpaceInterData3dtxByCol(fcube& data3dtxRegular, \
    fmat& coordxRegular, fmat& coordyRegular, \
    fcube& Vrms3dRegular, fcube& data3dtxOri, \
    fcube& baseDepthVelRegular, float dt, int ncpu)
{
    int nx1(data3dtxOri.n_rows),ny1(data3dtxOri.n_cols),\
        nx2(coordxRegular.n_rows),ny2(coordxRegular.n_cols),\
        nt(data3dtxOri.n_slices),isx,jsy;
    if(ny2!=(ny1*2-1) || nx1!=nx2)
        {cout<<"Error: Coordinate mismatch of regularized data!"<<endl;}
    data3dtxRegular.zeros(nx2,ny2,nt);
    fcube& vrmsRegular=Vrms3dRegular;
/*
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int i=0;i<nx2;i++){
    for(int j=0;j<ny2;j++){
        float td=2.0*seaDepth(i,j)/velWater;
    for(int k=0;k<nt;k++){
        if(k*dt<=td){
            vrmsRegular(i,j,k)=velWater;
        }else{
            vrmsRegular(i,j,k)=velWater+(k*dt-td)*velDt;
        }
    }}}*/
    getSourceIndes(isx,jsy,coordxRegular,coordyRegular);
    data3dtxRegular.col(0)=data3dtxOri.col(0);
    for(int j=1;j<ny1;j++){
        data3dtxRegular.col(2*j)=data3dtxOri.col(j);
    }
omp_set_num_threads(ncpu);
#pragma omp parallel for
    for(int j=1;j<ny1;j++){
        int jInter=2*j-1;
        fmat dataTrace(nt,1);
        for(int i=0;i<nx1;i++){
            float depMinMax=baseDepthVelRegular(i,jInter+1,0)\
                -baseDepthVelRegular(i,jInter-1,0);
            float coordMinMax=0.2*abs(coordxRegular(i,jInter+1)\
                -coordxRegular(i,jInter-1));
            depMinMax=min(depMinMax,coordMinMax);
            depMinMax=max(depMinMax,-coordMinMax);
            float dtBase=0.5*(depMinMax)/(baseDepthVelRegular(i,jInter,1));
            dtBase=min(dtBase,0.01f);
            dtBase=max(dtBase,-0.01f);

            int ixMid=round(float(i+isx)/2.0);
            int jyMid=round(float(jInter+jsy)/2.0);
            float offset=(coordxRegular(i,jInter)*coordxRegular(i,jInter)\
                +coordyRegular(i,jInter)*coordyRegular(i,jInter));
            float offset1=(coordxRegular(i,jInter-1)*coordxRegular(i,jInter-1)\
                +coordyRegular(i,jInter-1)*coordyRegular(i,jInter-1));
            float offset2=(coordxRegular(i,jInter+1)*coordxRegular(i,jInter+1)\
                +coordyRegular(i,jInter+1)*coordyRegular(i,jInter+1));
            dataTrace.fill(0.0);
            for(int k=-nt;k<nt;k++){
                int kAnti=max(k,1);
                float kSign=sqrt(float(k*k+1e-8));
                float t0=k*kSign*dt*dt;
                float t=(t0+offset/vrmsRegular(ixMid,jyMid,kAnti)\
                    /vrmsRegular(ixMid,jyMid,kAnti));
                if(t<1e-8f){continue;}
                else{t=sqrt(t);}
                float t1=(dtBase)+(t0+offset1/vrmsRegular(ixMid,jyMid,kAnti)\
                    /vrmsRegular(ixMid,jyMid,kAnti));
                if(t1<1e-8f){continue;}
                else{t1=sqrt(t1);}
                float t2=(-dtBase)+(t0+offset2/vrmsRegular(ixMid,jyMid,kAnti)\
                    /vrmsRegular(ixMid,jyMid,kAnti));
                if(t2<1e-8f){continue;}
                else{t2=sqrt(t2);}
                float kt(t/dt),kt1(t1/dt),kt2(t2/dt);
                int dkt(floor(t/dt)),dkt1(floor(t1/dt)),dkt2(floor(t2/dt));
                int ukt(ceil(t/dt)),ukt1(ceil(t1/dt)),ukt2(ceil(t2/dt));
                float weight(1.0),dat1,dat2,wu,wd;
                if(ukt>=nt || ukt1>=nt || ukt2>=nt || \
                   dkt<2 || dkt1<2 || dkt2<2){continue;}
                else{
                    wd=1.0/sqrt((dkt1-kt1)*(dkt1-kt1)+1e-8);
                    wu=1.0/sqrt((ukt1-kt1)*(ukt1-kt1)+1e-8);
                    dat1=(data3dtxRegular(i,jInter-1,dkt1)*wd\
                        +data3dtxRegular(i,jInter-1,ukt1)*wu)\
                        /(wu+wd);
                    wd=1.0/sqrt((dkt2-kt2)*(dkt2-kt2)+1e-8);
                    wu=1.0/sqrt((ukt2-kt2)*(ukt2-kt2)+1e-8);
                    dat2=(data3dtxRegular(i,jInter+1,dkt2)*wd\
                        +data3dtxRegular(i,jInter+1,ukt2)*wu)\
                        /(wu+wd);
                    wd=1.0/sqrt((dkt-kt)*(dkt-kt)+1e-8);
                    wu=1.0/sqrt((ukt-kt)*(ukt-kt)+1e-8);
                    data3dtxRegular(i,jInter,ukt)+=\
                        wu*(dat1+dat2)/2.0;
                    data3dtxRegular(i,jInter,dkt)+=\
                        wd*(dat1+dat2)/2.0;
                    dataTrace(ukt,0)+=(wu);
                    dataTrace(dkt,0)+=(wd);
                }
            }
            for(int k=1;k<nt;k++){
                if(dataTrace(k,0)<0.5){
                    data3dtxRegular(i,jInter,k)=(data3dtxRegular(i,jInter-1,k)\
                        +data3dtxRegular(i,jInter+1,k))/2.0;
                }else{
                    data3dtxRegular(i,jInter,k)/=dataTrace(k,0);
                }
            }
        }
    }
}

//Interpolation is performed between rows of the data matrix
void vrmsSpaceInterData3dtxByRow(fcube& data3dtxRegular, \
    fmat& coordxRegular, fmat& coordyRegular, \
    fcube& Vrms3dRegular, fcube& data3dtxOri,  \
    fcube& baseDepthVelRegular, float dt,  int ncpu)
{
    int nx0(data3dtxOri.n_rows),ny0(data3dtxOri.n_cols),\
        nt(data3dtxOri.n_slices);
    fcube data3dtxOriSwap(ny0,nx0,nt),data3dtxRegularSwap,\
        Vrms3dSwap(Vrms3dRegular.n_cols,Vrms3dRegular.n_rows,nt),\
        baseDepthVelSwap(Vrms3dRegular.n_cols,Vrms3dRegular.n_rows,2);
    fmat coordxSwap(ny0,nx0),coordySwap(ny0,nx0);
    coordxSwap=coordxRegular.st();
    coordySwap=coordyRegular.st();
    for(int k=0;k<nt;k++){
        data3dtxOriSwap.slice(k)=data3dtxOri.slice(k).st();
        Vrms3dSwap.slice(k)=Vrms3dRegular.slice(k).st();
    }
    for(int k=0;k<2;k++){
        baseDepthVelSwap.slice(k)=baseDepthVelRegular.slice(k).st();
    }
    vrmsSpaceInterData3dtxByCol(data3dtxRegularSwap, \
        coordxSwap, coordySwap, Vrms3dSwap, data3dtxOriSwap,  \
        baseDepthVelSwap, dt,  ncpu);
    coordxSwap.clear(); coordySwap.clear();
    Vrms3dSwap.clear();data3dtxOriSwap.clear();
    baseDepthVelSwap.clear();
    int nx1(data3dtxRegularSwap.n_rows),ny1(data3dtxRegularSwap.n_cols);
    data3dtxRegular.zeros(ny1,nx1,nt);
    for(int k=0;k<nt;k++){
        data3dtxRegular.slice(k)=data3dtxRegularSwap.slice(k).st();
    }
}

#endif
