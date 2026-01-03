
#ifndef TRAVELTIME_3D_HPP
#define TRAVELTIME_3D_HPP

#include <iostream>
#include <stdio.h>
#include <string.h>
#include <fstream>
#include <iomanip>
#include <math.h>
#include <thread>
#include <future>
#include <time.h>
#include <algorithm>
#include <omp.h>
#include "../xjc.h"

using namespace std;
using namespace arma;

#include <list>
#include <iterator>
/////////////////////////////////////////////////////
void cubecopy(fcube& cube2, dcube& cube1)
{
    cube2.copy_size(cube1);
    for(int i=0;i<cube1.n_rows;i++){
    for(int j=0;j<cube1.n_cols;j++){
    for(int k=0;k<cube1.n_slices;k++){
        cube2(i,j,k)=cube1(i,j,k);
    }}}
}
class TravelTime3d{ 
private:
public:
    fcube vp3dOrig,vp3dInter;
    fcube coord3dx,coord3dy,coord3dz;
    dcube time3dOrig,timeInter3d;
    fcube haveCovered3d,mark3d;
    int nxInterNum,nyInterNum,nzInterNum;
    int sxIndix,syIndix,szIndix;
    double dx,dy,dz,sx,sy,sz;
    double dxInter,dyInter,dzInter;
    double maxTime;

    std::list<double> listTime;
    std::list<double> listTime2;
    std::list<int> listI1, listI2, listI3;
    std::list<int> listI12, listI22, listI32;

    TravelTime3d();
    ~TravelTime3d();
    void ClearData();
    void fcubeLinearInterpolationByRow(fcube& data3d);
    void fcubeLinearInterpolationByCol(fcube& data3d);
    void fcubeLinearInterpolationBySlice(fcube& data3d);
    void fcubeAntiLinearInterpolationByRow(dcube& data3d);
    void fcubeAntiLinearInterpolationByCol(dcube& data3d);
    void fcubeAntiLinearInterpolationBySlice(dcube& data3d);
    void GetVelModel(fcube vp3d,float dx,float dy,float dz,\
        float sx,float sy,float sz);
    void UpdateVelModel(int nxInterNum,int nyInterNum,int nzInterNum);
    void UpdateTimeInter3d(int i1,int i2,int i3, \
        int i1New,int i2New,int i3New, double distance);
    int GetTimeInter3dMinIndex(int &i1, int &i2, int &i3);
    fcube GetTravelTime();
};
fcube TravelTime3d::GetTravelTime()
{
    float maxNum=this->vp3dInter.n_elem;
    this->timeInter3d.copy_size(this->vp3dInter);
    this->haveCovered3d.copy_size(this->vp3dInter);
    this->mark3d.copy_size(this->vp3dInter);
    this->timeInter3d.fill(maxTime);
    this->haveCovered3d.fill(0.0);
    this->mark3d.fill(-1.0);
    this->timeInter3d(this->sxIndix,this->syIndix,this->szIndix)=0.0;
    this->listTime.push_back(0.0);
    this->listI1.push_back(this->sxIndix);
    this->listI2.push_back(this->syIndix);
    this->listI3.push_back(this->szIndix);

    double dis_x1=this->dxInter;
    cout<<"dis_x1="<<dis_x1<<endl;
    double dis_y1=this->dyInter;
    cout<<"dis_y1="<<dis_y1<<endl;
    double dis_z1=this->dzInter;
    cout<<"dis_z1="<<dis_z1<<endl;
    double dis_x1_y1=sqrt(this->dxInter*this->dxInter+this->dyInter*this->dyInter);
    cout<<"dis_x1_y1="<<dis_x1_y1<<endl;
    double dis_x1_z1=sqrt(this->dxInter*this->dxInter+this->dzInter*this->dzInter);
    cout<<"dis_x1_z1="<<dis_x1_z1<<endl;
    double dis_y1_z1=sqrt(this->dyInter*this->dyInter+this->dzInter*this->dzInter);
    cout<<"dis_y1_z1="<<dis_y1_z1<<endl;
    double dis_x1_y1_z1=sqrt(this->dxInter*this->dxInter+this->dyInter*this->dyInter\
        +this->dzInter*this->dzInter);
    cout<<"dis_x1_y1_z1="<<dis_x1_y1_z1<<endl;
    long long countLoop=0;
    while(true){
        int i1,i2,i3,minIndex,numList=listTime.size();

        auto it=listTime.begin();
        auto it1=listI1.begin();
        auto it2=listI2.begin();
        auto it3=listI3.begin();
        i1=*it1; i2=*it2; i3=*it3;
        this->haveCovered3d(i1,i2,i3)=1.0;
        for(int i=1;i<numList;i++){
            it1++; it2++; it3++;
            i1=*it1; i2=*it2; i3=*it3;
            this->haveCovered3d(i1,i2,i3)=1.0;
        }

        for(int i=0;i<numList;i++){
            minIndex=GetTimeInter3dMinIndex(i1,i2,i3);
            it=listTime.begin();
            it1=listI1.begin();
            it2=listI2.begin();
            it3=listI3.begin();
            for(int i=0;i<minIndex;i++){
                it++; it1++; it2++; it3++;
            }
            listTime.erase(it);
            listI1.erase(it1);
            listI2.erase(it2);
            listI3.erase(it3);

            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2+1, i3+1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2+1, i3-1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2-1, i3+1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2-1, i3-1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2, i3+1, dis_x1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2, i3-1, dis_x1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2+1, i3, dis_x1_y1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2-1, i3, dis_x1_y1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1+1, i2, i3, dis_x1);

            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2+1, i3+1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2+1, i3-1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2-1, i3+1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2-1, i3-1, dis_x1_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2, i3+1, dis_x1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2, i3-1, dis_x1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2+1, i3, dis_x1_y1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2-1, i3, dis_x1_y1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1-1, i2, i3, dis_x1);

            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2+1, i3+1, dis_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2+1, i3-1, dis_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2-1, i3+1, dis_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2-1, i3-1, dis_y1_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2, i3+1, dis_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2, i3-1, dis_z1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2+1, i3, dis_y1);
            UpdateTimeInter3d(i1, i2, i3, \
                i1, i2-1, i3, dis_y1);
        }

        //this->timeInter3d(i1,i2,i3)+=maxTime;
        listTime=listTime2;
        listI1=listI12;
        listI2=listI22;
        listI3=listI32;
        listTime2.clear();
        listI12.clear();
        listI22.clear();
        listI32.clear();
        countLoop++;
        if(listTime.empty()){break;}
        if(countLoop%1000==0)cout<<countLoop<<" / "<<maxNum<<endl;
        if(countLoop>=maxNum && this->haveCovered3d.min()>0.5)break;
    }
    //this->timeInter3d-=maxTime;
    this->time3dOrig = this->timeInter3d;
    for(int i=0;i<this->nxInterNum;i++){
        this->fcubeAntiLinearInterpolationByRow(this->time3dOrig);
    }
    for(int i=0;i<this->nyInterNum;i++){
        this->fcubeAntiLinearInterpolationByCol(this->time3dOrig);
    }
    for(int i=0;i<this->nzInterNum;i++){
        this->fcubeAntiLinearInterpolationBySlice(this->time3dOrig);
    }
    fcube time3d;
    time3d.copy_size(this->time3dOrig);
    time3d.fill(maxTime);
    cubecopy(time3d,this->time3dOrig);
    return time3d;
}
void TravelTime3d::UpdateTimeInter3d(int i1,int i2,int i3, \
    int i1New,int i2New,int i3New, double distance)
{

    if(i1New>=0 && i1New<this->timeInter3d.n_rows &&\
        i2New>=0 && i2New<this->timeInter3d.n_cols &&\
        i3New>=0 && i3New<this->timeInter3d.n_slices)
    {
        double vel=(this->vp3dInter(i1,i2,i3)+this->vp3dInter(i1New,i2New,i3New))/2.0;
        double timeAdd=distance/vel;
        double timeNew=this->timeInter3d(i1,i2,i3)+timeAdd;
        if(timeNew<this->timeInter3d(i1New,i2New,i3New) \
            && this->haveCovered3d(i1New,i2New,i3New)<0.5)
        {
            this->timeInter3d(i1New,i2New,i3New)=timeNew;
            listTime2.push_back(timeNew);
            listI12.push_back(i1New);
            listI22.push_back(i2New);
            listI32.push_back(i3New);
        }
    }
}

int TravelTime3d::GetTimeInter3dMinIndex(int &i1, int &i2, int &i3)
{
    bool find=false;
    int minIndex=0;
    i1=0; i2=0; i3=0;
    //while(!listTime.empty()){
        auto min_it = std::min_element(listTime.begin(), listTime.end());
        auto dist_from_begin = std::distance(listTime.begin(), min_it);
        auto it1=listI1.begin();
        auto it2=listI2.begin();
        auto it3=listI3.begin();
        for(int i=0;i<dist_from_begin;i++){
            it1++; it2++; it3++;
        }
        i1=*it1; i2=*it2; i3=*it3;
        minIndex=dist_from_begin;
/*
        if(haveCovered3d(i1,i2,i3)<0.5){
            find=true;
            break;
        }else{
            listTime.erase(min_it);
            listI1.erase(it1);
            listI2.erase(it2);
            listI3.erase(it3);
            i1=0; i2=0; i3=0;
            minIndex=0;
        }
        */
    //}
    return minIndex;
/*
    uword n=this->timeInter3d.index_min();
    i3=floor(n/float(this->timeInter3d.n_rows*this->timeInter3d.n_cols));
    n=n-i3*this->timeInter3d.n_rows*this->timeInter3d.n_cols;
    i2=floor(n/float(this->timeInter3d.n_rows));
    i1=n-i2*this->timeInter3d.n_rows;
*/
}
void TravelTime3d::GetVelModel(fcube vp3d,float dx,float dy,float dz,\
    float sx,float sy,float sz)
{
    if(vp3d.min()<0.001){vp3d+=0.001;}
    this->vp3dOrig = vp3d;
    this->dx = dx;
    this->dy = dy;
    this->dz = dz;
    this->sx = sx;
    this->sy = sy;
    this->sz = sz;
}
void TravelTime3d::UpdateVelModel(int nxInterNum,int nyInterNum,int nzInterNum)
{
    this->nxInterNum = nxInterNum;
    this->nyInterNum = nyInterNum;
    this->nzInterNum = nzInterNum;
    dxInter = dx;
    dyInter = dy;
    dzInter = dz;
    vp3dInter=vp3dOrig;
    for(int i=0;i<nxInterNum;i++){
        dxInter = dxInter/2.0;
        this->fcubeLinearInterpolationByRow(vp3dInter);
    }
    for(int i=0;i<nyInterNum;i++){
        dyInter = dyInter/2.0;
        this->fcubeLinearInterpolationByCol(vp3dInter);
    }
    for(int i=0;i<nzInterNum;i++){
        dzInter = dzInter/2.0;
        this->fcubeLinearInterpolationBySlice(vp3dInter);
    }
    sxIndix = round(sx/dxInter);
    syIndix = round(sy/dyInter);
    szIndix = round(sz/dzInter);
}

void TravelTime3d::fcubeLinearInterpolationByRow(fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices);
    fcube data3dInter;
    int nInter(n1*2-1);
    data3dInter.zeros(nInter,n2,n3);

    data3dInter.row(0)=data3d.row(0);
    for(int i=1;i<n1;i++){
        int kinter=2*i;
        data3dInter.row(kinter)=data3d.row(i);
        data3dInter.row(kinter-1)=(data3dInter.row(kinter)\
            +data3dInter.row(kinter-2));
        data3dInter.row(kinter-1)=data3dInter.row(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void TravelTime3d::fcubeLinearInterpolationByCol(fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices);
    fcube data3dInter;
    int nInter(n2*2-1);
    data3dInter.zeros(n1,nInter,n3);

    data3dInter.col(0)=data3d.col(0);
    for(int i=1;i<n2;i++){
        int kinter=2*i;
        data3dInter.col(kinter)=data3d.col(i);
        data3dInter.col(kinter-1)=(data3dInter.col(kinter)\
            +data3dInter.col(kinter-2));
        data3dInter.col(kinter-1)=data3dInter.col(kinter-1)/2.0;
    }
    data3d=data3dInter;
}
void TravelTime3d::fcubeLinearInterpolationBySlice(fcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices);
    fcube data3dInter;
    int nInter(n3*2-1);
    data3dInter.zeros(n1,n2,nInter);

    data3dInter.slice(0)=data3d.slice(0);
    for(int i=1;i<n3;i++){
        int kinter=2*i;
        data3dInter.slice(kinter)=data3d.slice(i);
        data3dInter.slice(kinter-1)=(data3dInter.slice(kinter)\
            +data3dInter.slice(kinter-2));
        data3dInter.slice(kinter-1)=data3dInter.slice(kinter-1)/2.0;
    }
    data3d=data3dInter;
}

void TravelTime3d::fcubeAntiLinearInterpolationByRow(dcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices);
    dcube data3dInter;
    int nAntiInter((n1+1)/2);
    data3dInter.zeros(nAntiInter,n2,n3);
    for(int kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data3dInter.row(kinter)=data3d.row(i);
    }
    data3d=data3dInter;
}
void TravelTime3d::fcubeAntiLinearInterpolationByCol(dcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices);
    dcube data3dInter;
    int nAntiInter((n2+1)/2);
    data3dInter.zeros(n1,nAntiInter,n3);

    for(int kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data3dInter.col(kinter)=data3d.col(i);
    }
    data3d=data3dInter;
}
void TravelTime3d::fcubeAntiLinearInterpolationBySlice(dcube& data3d)
{
    int n1(data3d.n_rows),n2(data3d.n_cols),n3(data3d.n_slices);
    dcube data3dInter;
    int nAntiInter((n3+1)/2);
    data3dInter.zeros(n1,n2,nAntiInter);

    for(int kinter=0;kinter<nAntiInter;kinter++){
        int i=2*kinter;
        data3dInter.slice(kinter)=data3d.slice(i);
    }
    data3d=data3dInter;
}

TravelTime3d::TravelTime3d(){
    maxTime=10.0;
}
TravelTime3d::~TravelTime3d(){
    vp3dInter.clear();
    vp3dOrig.clear();
    coord3dx.clear();
    coord3dy.clear();
    coord3dz.clear();
    time3dOrig.clear();
    timeInter3d.clear();
    haveCovered3d.clear();
    mark3d.clear();
    listTime.clear();
    listI1.clear();
    listI2.clear();
    listI3.clear();
}
void TravelTime3d::ClearData(){
}
fcube GetConstantVelTime3d(fcube vp3d,float dx,float dy,float dz,\
    float sx,float sy,float sz)
{
    fcube time3d(vp3d.n_rows,vp3d.n_cols,vp3d.n_slices);
    time3d.fill(0.0);
    for(int i=0;i<vp3d.n_rows;i++){
    for(int j=0;j<vp3d.n_cols;j++){
    for(int k=0;k<vp3d.n_slices;k++){
        float vel=vp3d(i,j,k);
        float distance=sqrt(pow(i*dx-sx,2)+pow(j*dy-sy,2)+pow(k*dz-sz,2));
        float time=distance/vel;
        time3d(i,j,k)=time;
    }}}
    return time3d;
}
#endif
