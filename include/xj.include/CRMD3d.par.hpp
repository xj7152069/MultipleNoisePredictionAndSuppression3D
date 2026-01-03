/*
    Multiple wave prediction and suppression of seismic data.
    Clear up in 2024.09.08, by Xiang Jian, WPI.
*/

#ifndef CRMD_par_HPP
#define CRMD_par_HPP

#include "../xjc.h"

//////////////// ParList Struct //////////////////
struct CRMD3d_ParList
{
//Input/Output file-path + file-name
    string fileinVel,\
        fileinLayerDepth,\
        fileinDataCS;
    string fileoutMultiplePrediction,\
        fileoutDeMultipleData,\
        fileoutMatchedMultiple;
    string fileDataSwap;

//.su head key words
    string keySx, keySy, keyGx, keyGy,\
        keyWaterDepth, keyNodeDepth;

//Flow process control parameters;
    int isInputSuFile;
    int use2dLayerPrimaryRayTrace;
    int predictIndexLayerOnly;
    int useHeadWaterDepthOnly;
    int doSufaceMultiplePrediction;
    int doInterbedMultiplePrediction;
    int doAdaptiveSubtraction;
    int doDataGridSizeModify;
    int dataGroupBegIndex, dataGroupGap;
    int dataGroupProcNum;

//Regularization parameters of data grid;
    float timeUnitTrans, spaceUnitTrans;
    int interTimesByRow, interTimesByCol;
    float nearOffsetExpand, imageOffsetAperture;
    float VrmsGradient, cutTimeWinWide,\
        xLeftWinWide,xRightWinWide,\
        yUpWinWide,yDownWinWide;
    int nx, ny, nz, nt;
    float dx, dy, dz, dt;

//Multiple prediction parameters;
    int nthread, maxOneBatchNumTrace, batchNum; 
    float fmin, fmax, systemDelayTime, \
        waterVelocity;
    int nlayer, ilayerDeepRef, ilayerShallowRef;

//Data aperture parameters for multiple prediction;
    float maxAperture, weightMax, \
        eccentricity, focusEnhance, \
        offsetEnhance, weightPow, \
        aModify, bModify,minAperture;
        
//Adaptive subtraction parameters
    int matchLoopNum,matchLevelNum;
    int wienerFilterLength, wienerTimeSlideGap, \
        wienerDataTimeLength, wienerMultiTraceNum,\
        wienerMulPhaseShiftNum, wienerMulTimeShiftNum,\
        wienerMulTimeShiftGap;
    float wienerTikhonovFactor;
    fvec vel1D,cutSlopeMaxVel, cutSlopeMinVel;
};

void InitialCRMD3dParList(struct CRMD3d_ParList& par)
{
    par.fileinVel="null";
    par.fileinLayerDepth="null";
    par.fileinDataCS="null";
    par.fileoutMultiplePrediction="null";
    par.fileoutDeMultipleData="null";
    par.fileoutMatchedMultiple="null";
    par.fileDataSwap="./don't_output_middle_file/";
    par.keySx="sx";
    par.keySy="sy";
    par.keyGx="gx";
    par.keyGy="gy";
    par.keyWaterDepth="gwdep";
    par.keyNodeDepth="sdepth";

    par.isInputSuFile=0;
    par.use2dLayerPrimaryRayTrace=0;
    par.useHeadWaterDepthOnly=0;
    par.predictIndexLayerOnly=0;
    par.doDataGridSizeModify=1;
    par.doSufaceMultiplePrediction=0;
    par.doInterbedMultiplePrediction=1;
    par.doAdaptiveSubtraction=0;
    par.dataGroupBegIndex=0;
    par.dataGroupGap=1;
    par.dataGroupProcNum=999999999;

    par.timeUnitTrans=1000000.0;  //us -> s
    par.spaceUnitTrans=10.0;  //0.1m -> m
    par.interTimesByRow=0;
    par.interTimesByCol=0;
    par.nearOffsetExpand=0;
    par.imageOffsetAperture=1600.0;
    par.VrmsGradient=200.0;
    par.xLeftWinWide=-10.0;
    par.xRightWinWide=-10.0;
    par.yUpWinWide=-10.0;
    par.yDownWinWide=-10.0;
    par.nx=1, par.ny=1;
    par.nt=1, par.nz=1;
    par.dx=1, par.dy=1;
    par.dz=1, par.dt=0.001;

    par.maxOneBatchNumTrace=1000000000;
    par.batchNum=1;
    par.nthread=1;
    par.nlayer=1;
    par.ilayerDeepRef=-1;
    par.ilayerShallowRef=-1;
    par.fmin=0.1;
    par.fmax=150.0;
    par.waterVelocity=1520.0;
    par.cutTimeWinWide=0.1;
    par.systemDelayTime=0.05;

    par.maxAperture=8000000.0;
    par.weightMax=0.99;
    par.eccentricity=1.0;
    par.focusEnhance=1.0;
    par.offsetEnhance=0.25;
    par.weightPow=1.5;
    par.aModify=350.0;
    par.bModify=350.0;
    par.minAperture=350.0;

    par.matchLoopNum=1;
    par.matchLevelNum=0;
    par.wienerFilterLength=3;
    par.wienerTimeSlideGap=10; 
    par.wienerDataTimeLength=30; 
    par.wienerMultiTraceNum=5;
    par.wienerMulPhaseShiftNum=4;
    par.wienerMulTimeShiftNum=0;
    par.wienerMulTimeShiftGap=5;
    par.wienerTikhonovFactor=0.01;
    par.vel1D.zeros(1024);
    par.vel1D.fill(1.0);
    par.cutSlopeMaxVel.zeros(1024);
    par.cutSlopeMaxVel.fill(2050.0);
    par.cutSlopeMinVel.zeros(1024);
    par.cutSlopeMinVel.fill(1450.0);
}
void ReadCRMD3dParList(struct CRMD3d_ParList& par, \
    const char *name, const char *value, bool outlog=false);
void ReadCRMD3dParList(struct CRMD3d_ParList& par, \
    const char *name, const char *value, bool outlog)
{
    if(outlog){cout<<name<<"="<<value<<endl;}

    if(strcmp(name,"fileinVel")==0)
        {par.fileinVel=value;}
    else if (strcmp(name,"fileinLayerDepth")==0)
        {par.fileinLayerDepth=value;}
    else if (strcmp(name,"fileinDataCS")==0)
        {par.fileinDataCS=value;}
    else if (strcmp(name,"fileoutMultiplePrediction")==0) 
        {par.fileoutMultiplePrediction=value;}
    else if (strcmp(name,"fileoutDeMultipleData")==0) 
        {par.fileoutDeMultipleData=value;}
    else if (strcmp(name,"fileoutMatchedMultiple")==0) 
        {par.fileoutMatchedMultiple=value;}
    else if (strcmp(name,"fileDataSwap")==0) 
        {par.fileDataSwap=value;}
    \
    else if (strcmp(name,"keySx")==0) 
        {par.keySx=value;}
    else if (strcmp(name,"keySy")==0) 
        {par.keySy=value;}
    else if (strcmp(name,"keyGx")==0) 
        {par.keyGx=value;}
    else if (strcmp(name,"keyGy")==0) 
        {par.keyGy=value;}
    else if (strcmp(name,"keyWaterDepth")==0) 
        {par.keyWaterDepth=value;}
    else if (strcmp(name,"keyNodeDepth")==0) 
        {par.keyNodeDepth=value;}
    \
    else if (strcmp(name,"isInputSuFile")==0) 
        {par.isInputSuFile=atoi(value);}
    else if (strcmp(name,"use2dLayerPrimaryRayTrace")==0) 
        {par.use2dLayerPrimaryRayTrace=atoi(value);}
    else if (strcmp(name,"useHeadWaterDepthOnly")==0) 
        {par.useHeadWaterDepthOnly=atoi(value);}
    else if (strcmp(name,"predictIndexLayerOnly")==0) 
        {par.predictIndexLayerOnly=atoi(value);}
    else if (strcmp(name,"doDataGridSizeModify")==0) 
        {par.doDataGridSizeModify=atoi(value);}
    else if (strcmp(name,"doSufaceMultiplePrediction")==0) 
        {par.doSufaceMultiplePrediction=atoi(value);}
    else if (strcmp(name,"doInterbedMultiplePrediction")==0) 
        {par.doInterbedMultiplePrediction=atoi(value);}
    else if (strcmp(name,"doAdaptiveSubtraction")==0) 
        {par.doAdaptiveSubtraction=atoi(value);}
    else if (strcmp(name,"dataGroupBegIndex")==0) 
        {par.dataGroupBegIndex=atoi(value);}
    else if (strcmp(name,"dataGroupGap")==0) 
        {par.dataGroupGap=atoi(value);}
    else if (strcmp(name,"dataGroupProcNum")==0) 
        {par.dataGroupProcNum=atoi(value);}
    \
    else if (strcmp(name,"timeUnitTrans")==0) 
        {par.timeUnitTrans=atof(value);}
    else if (strcmp(name,"spaceUnitTrans")==0) 
        {par.spaceUnitTrans=atof(value);}
    else if (strcmp(name,"interTimesByRow")==0) 
        {par.interTimesByRow=atoi(value);}
    else if (strcmp(name,"interTimesByCol")==0) 
        {par.interTimesByCol=atoi(value);}
    else if (strcmp(name,"nearOffsetExpand")==0) 
        {par.nearOffsetExpand=atof(value);}
    else if (strcmp(name,"imageOffsetAperture")==0) 
        {par.imageOffsetAperture=atof(value);}
    else if (strcmp(name,"VrmsGradient")==0) 
        {par.VrmsGradient=atof(value);}
    else if (strcmp(name,"cutTimeWinWide")==0) 
        {par.cutTimeWinWide=atof(value);}
    else if (strcmp(name,"xLeftWinWide")==0) 
        {par.xLeftWinWide=atof(value);}
    else if (strcmp(name,"xRightWinWide")==0) 
        {par.xRightWinWide=atof(value);}
    else if (strcmp(name,"yUpWinWide")==0) 
        {par.yUpWinWide=atof(value);}
    else if (strcmp(name,"yDownWinWide")==0) 
        {par.yDownWinWide=atof(value);}
    else if (strcmp(name,"nx")==0) 
        {par.nx=atoi(value);}
    else if (strcmp(name,"ny")==0) 
        {par.ny=atoi(value);}
    else if (strcmp(name,"nz")==0) 
        {par.nz=atoi(value);}
    else if (strcmp(name,"nt")==0) 
        {par.nt=atoi(value);}
    else if (strcmp(name,"dx")==0) 
        {par.dx=atof(value);}
    else if (strcmp(name,"dy")==0) 
        {par.dy=atof(value);}
    else if (strcmp(name,"dz")==0) 
        {par.dz=atof(value);}
    else if (strcmp(name,"dt")==0) 
        {par.dt=atof(value);}
    else if (strcmp(name,"maxOneBatchNumTrace")==0)
        {par.maxOneBatchNumTrace=atof(value);}
    else if (strcmp(name,"batchNum")==0)
        {par.batchNum=atof(value);}
    \
    else if (strcmp(name,"nthread")==0) 
        { par.nthread=atoi(value);}
    else if (strcmp(name,"fmin")==0) 
        { par.fmin=atof(value);}
    else if (strcmp(name,"fmax")==0) 
        { par.fmax=atof(value);}
    else if (strcmp(name,"systemDelayTime")==0) 
        { par.systemDelayTime=atof(value);}
    else if (strcmp(name,"waterVelocity")==0) 
        { par.waterVelocity=atof(value);}
    else if (strcmp(name,"nlayer")==0) 
        { par.nlayer=atoi(value);}
    else if (strcmp(name,"ilayerDeepRef")==0) 
        { par.ilayerDeepRef=atoi(value);}
    else if (strcmp(name,"ilayerShallowRef")==0) 
        { par.ilayerShallowRef=atoi(value);}
    \
    else if (strcmp(name,"maxAperture")==0) 
        { par.maxAperture=atof(value);}
    else if (strcmp(name,"minAperture")==0) 
        { par.minAperture=atof(value);}
    else if (strcmp(name,"weightMax")==0) 
        { par.weightMax=atof(value);}
    else if (strcmp(name,"eccentricity")==0) 
        { par.eccentricity=atof(value);}
    else if (strcmp(name,"focusEnhance")==0) 
        { par.focusEnhance=atof(value);}
    else if (strcmp(name,"offsetEnhance")==0) 
        { par.offsetEnhance=atof(value);}
    else if (strcmp(name,"weightPow")==0) 
        { par.weightPow=atof(value);}
    else if (strcmp(name,"aModify")==0) 
        { par.aModify=atof(value);}
    else if (strcmp(name,"bModify")==0) 
        { par.bModify=atof(value);}
    \
    else if (strcmp(name,"matchLoopNum")==0) 
        { par.matchLoopNum=atoi(value);}
    else if (strcmp(name,"matchLevelNum")==0) 
        { par.matchLevelNum=atoi(value);}
    else if (strcmp(name,"wienerFilterLength")==0) 
        { par.wienerFilterLength=atoi(value);}
    else if (strcmp(name,"wienerTimeSlideGap")==0) 
        { par.wienerTimeSlideGap=atoi(value);}
    else if (strcmp(name,"wienerDataTimeLength")==0) 
        { par.wienerDataTimeLength=atoi(value);}
    else if (strcmp(name,"wienerMultiTraceNum")==0) 
        { par.wienerMultiTraceNum=atoi(value);}
    else if (strcmp(name,"wienerMulPhaseShiftNum")==0) 
        { par.wienerMulPhaseShiftNum=atoi(value);}
    else if (strcmp(name,"wienerMulTimeShiftNum")==0) 
        { par.wienerMulTimeShiftNum=atoi(value);}
    else if (strcmp(name,"wienerMulTimeShiftGap")==0) 
        { par.wienerMulTimeShiftGap=atoi(value);}
    else if (strcmp(name,"wienerTikhonovFactor")==0) 
        { par.wienerTikhonovFactor=atof(value);}
    \
    else if (strcmp(name,"vel1D")==0){
        int n0,n1,n2,kVel;
        char vel[1024],inp[1024];
        string line=value;
        n0=line.find_first_of('{');
        n1=line.find_first_of(',');
        n2=line.find_first_of('}');
        if(n1<1)n1=n2;
        if(n0<0)n0=-1;
        kVel=0;
        while(n2>1 && kVel<1024){
            if(n1>=1000)break;
            for(int k=(n0+1);k<n1;k++){
                vel[k-n0-1]=line.at(k);
            }
            vel[n1-n0-1]='\0';
            for(int k=(n1+1);k<=n2;k++){
                inp[k-n1-1]=line.at(k);
            }
            inp[n2-n1]='\0';
            line=inp;
            par.vel1D(kVel)=atof(vel);
            n0=line.find_first_of('{');
            n1=line.find_first_of(',');
            n2=line.find_first_of('}');
            if(n1<1)n1=n2;
            if(n0<0)n0=-1;
            kVel++;
        }
        //fvec velGet=par.vel1D(span(0,kVel-1));
        //velGet.print("vel1D: ");
    }
    else if (strcmp(name,"cutSlopeMaxVel")==0){
        int n0,n1,n2,kVel;
        char vel[1024],inp[1024];
        string line=value;
        n0=line.find_first_of('{');
        n1=line.find_first_of(',');
        n2=line.find_first_of('}');
        if(n1<1)n1=n2;
        if(n0<0)n0=-1;
        kVel=0;
        while(n2>1 && kVel<1024){
            if(n1>=1000)break;
            for(int k=(n0+1);k<n1;k++){
                vel[k-n0-1]=line.at(k);
            }
            vel[n1-n0-1]='\0';
            for(int k=(n1+1);k<=n2;k++){
                inp[k-n1-1]=line.at(k);
            }
            inp[n2-n1]='\0';
            line=inp;
            par.cutSlopeMaxVel(kVel)=atof(vel);
            n0=line.find_first_of('{');
            n1=line.find_first_of(',');
            n2=line.find_first_of('}');
            if(n1<1)n1=n2;
            if(n0<0)n0=-1;
            kVel++;
        }
    }
    else if (strcmp(name,"cutSlopeMinVel")==0){
        int n0,n1,n2,kVel;
        char vel[1024],inp[1024];
        string line=value;
        n0=line.find_first_of('{');
        n1=line.find_first_of(',');
        n2=line.find_first_of('}');
        if(n1<1)n1=n2;
        if(n0<0)n0=-1;
        kVel=0;
        while(n2>1 && kVel<1024){
            if(n1>=1000)break;
            for(int k=(n0+1);k<n1;k++){
                vel[k-n0-1]=line.at(k);
            }
            vel[n1-n0-1]='\0';
            for(int k=(n1+1);k<=n2;k++){
                inp[k-n1-1]=line.at(k);
            }
            inp[n2-n1]='\0';
            line=inp;
            par.cutSlopeMinVel(kVel)=atof(vel);
            n0=line.find_first_of('{');
            n1=line.find_first_of(',');
            n2=line.find_first_of('}');
            if(n1<1)n1=n2;
            if(n0<0)n0=-1;
            kVel++;
        }
    }
    else{std::cout<<"Warning: illegal parameter name: "<<name<<std::endl;}
}
CRMD3d_ParList ReadCRMD3dParList(const char *file, bool parlog=false);
CRMD3d_ParList ReadCRMD3dParList(const char *file, bool parlog)
{
    CRMD3d_ParList par;
    InitialCRMD3dParList(par);

    ifstream parin;
    char name[1024],value[1024];
    string line;
    parin.open(file);
    if(parin){
        while(getline(parin,line)){
            int n1,n2;
            n1=line.find_first_of('=');
            n2=line.find_first_of(';');
            if(n1<1){continue;}
            for(int k=0;k<n1;k++){
                name[k]=line.at(k);
            }
            name[n1]='\0';
            for(int k=n1+1;k<n2;k++){
                value[k-n1-1]=line.at(k);
            }
            value[n2-n1-1]='\0';
            if(strcmp(name,"exit")==0){break;}
            ReadCRMD3dParList(par,name,value,parlog);
        }
    }else{
        cout<<"Not find Par file!"<<endl;
    } 
    return par;
}

#endif
