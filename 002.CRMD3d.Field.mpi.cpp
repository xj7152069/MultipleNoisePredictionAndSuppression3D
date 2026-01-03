/***Characteristic Reflector Model-based Demultiple (CRMD3d)***/
//Updated on 2025/02/23: Version 3.1
//
/**************************************************************/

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
#include <mpi.h>
#include "./include/xjc.h"

using namespace arma;
using namespace std;

extern bool use2dLayerPrimaryRayTrace;
extern fmat* layerPrimaryRayTime;
extern fvec layerPrimaryRayTimeIsReady;
int main(int argc, char * argv[])
{
/*********************** Use MPI ***********************/
    clearFile("./log.swap");
    int mpiMyProcId(0), mpiNumProc(1), procId(0);
/**/
MPI_Init(&argc,&argv);
MPI_Comm_rank(MPI_COMM_WORLD,&mpiMyProcId);
MPI_Comm_size(MPI_COMM_WORLD,&mpiNumProc);
cout<<"MPI is running: mpiNumProc = "<<mpiNumProc<<endl;

/************* Read par and Define variables ************/
    CRMD3d_ParList par=ReadCRMD3dParList(argv[1]);
    if(par.use2dLayerPrimaryRayTrace>0){use2dLayerPrimaryRayTrace=true;}
    if(mpiNumProc>1){par.fileDataSwap="./don't_output_middle_file/";}
    bool sufile=true;
    if(par.isInputSuFile<0.5){sufile=false;}
    segyhead head;
    head.filename[0]='\0';
    strcat(head.filename,par.fileinDataCS.c_str());
    segyhead_open(head,sufile);
    bool doEndianSwap=false;
    if(head.endian=='b'){doEndianSwap=true;}
    head.infile.close();

std::cout<<"Step - <Create blank file> is running: "<<endl;
    if(mpiMyProcId==0){
        std::streampos filesize=getFileSize(par.fileinDataCS.c_str());
        creatBlankFile(par.fileoutMultiplePrediction.c_str(),filesize);
        creatBlankFile(par.fileoutMatchedMultiple.c_str(),filesize);
        creatBlankFile(par.fileoutDeMultipleData.c_str(),filesize);
        if(!sufile){
            WriteSegyHeadToExistFileAte(head,par.fileoutMultiplePrediction.c_str());
            WriteSegyHeadToExistFileAte(head,par.fileoutMatchedMultiple.c_str());
            WriteSegyHeadToExistFileAte(head,par.fileoutDeMultipleData.c_str());
        }
        filesize=1024;
        creatBlankFile("./log.swap",filesize);
    }else{
        std::streampos filesize;
        while(true){
            filesize=getFileSize("./log.swap");
            if(filesize>256){break;}
        }
    }
//MPI_Barrier(MPI_COMM_WORLD);

    ofstream outfMul,outfSwap;
    segyhead headswap;
    headswap.filename[0]='\0';
    segyhead headModel;
    headModel.filename[0]='\0';
    strcat(headswap.filename,par.fileinDataCS.c_str());
    strcat(headModel.filename,par.fileoutMultiplePrediction.c_str());
    std::streampos fileLocation;

///////////////////////////// Multiple Prediction /////////////////////////////
///////////////////////////////////////////////////////////////////////////////
if(par.doSufaceMultiplePrediction || par.doInterbedMultiplePrediction){
    fcube layerDepth3d,isDiffractionPoint3d;
    fcube vel3d(1,1,par.nz,fill::zeros);
    fmat velCoordxGlobal(1,1,fill::zeros);
    fmat velCoordyGlobal(1,1,fill::zeros);
    if(par.useHeadWaterDepthOnly<1){
        layerDepth3d.zeros(1,1,par.nlayer);
        layerPrimaryRayTimeIsReady.zeros(par.nlayer);
        layerPrimaryRayTime=new fmat[par.nlayer];
        ReadVelAndLayerModel(
            layerDepth3d, vel3d, \
            velCoordxGlobal, velCoordyGlobal,\
            par.fileinLayerDepth.c_str(),\
            par.fileinVel.c_str(),\
            par.keyGx.c_str(), par.keyGy.c_str(),\
            par.nz, par.nlayer, \
            par.spaceUnitTrans, \
            doEndianSwap, sufile);
        isDiffractionPoint3d.copy_size(layerDepth3d);
        isDiffractionPoint3d.fill(1.0);
        for(int i1=0;i1<layerDepth3d.n_rows;i1++){
        for(int i2=0;i2<layerDepth3d.n_cols;i2++){
        for(int i3=0;i3<layerDepth3d.n_slices;i3++){
            if(layerDepth3d(i1,i2,i3)>((vel3d.n_slices-8)*par.dz)){
                layerDepth3d(i1,i2,i3)=((vel3d.n_slices-8)*par.dz);
                isDiffractionPoint3d(i1,i2,i3)=0.0;
            }
        }}}
    }

    segyhead_open(headswap,sufile);
    segyhead_open(head,sufile);
    for(int i=0;i<(par.dataGroupBegIndex+mpiMyProcId);i++){
        getNtr(headswap,par.nt,par.keySx.c_str());
        if(ifstreamFloatEndOfFile(headswap.infile)){break;}
    }
    fileLocation=headswap.infile.tellg();
    head.infile.seekg(fileLocation,ios::beg);

/************** Data Group processing Loop **************/
    procId=mpiMyProcId;
    while(!head.infile.eof()){
        if(procId>=par.dataGroupProcNum){break;}
        if(ifstreamFloatEndOfFile(head.infile)){break;}
        if(ifstreamFloatEndOfFile(headswap.infile)){break;}
        fileLocation=head.infile.tellg();

        fcube data3dNtrIO;
        fmat waterDepthNtrIO,coordxNtr,coordyNtr;
        float sxCoord, syCoord;
        int ntr=getNtr(headswap,par.nt,par.keySx.c_str());
        segyhead2 *suHeadArray1d=nullptr;
        suHeadArray1d=new segyhead2[ntr];
        
cout<<"Step - <Read .su/SEGY-data> is running."<<endl;
        ReadOneShotSegyDataAndCoord(\
            ntr, par.nt, head, suHeadArray1d,\
            data3dNtrIO, waterDepthNtrIO,\
            coordxNtr, coordyNtr,\
            sxCoord, syCoord,\
            par.keySx.c_str(), par.keySy.c_str(),\
            par.keyGx.c_str(), par.keyGy.c_str(),\
            par.keyWaterDepth.c_str(), par.keyNodeDepth.c_str(),\
            par.timeUnitTrans, par.spaceUnitTrans,  doEndianSwap\
        );
        if(par.useHeadWaterDepthOnly>=1){
            vel3d.zeros(waterDepthNtrIO.n_rows,1,\
                5+ceil(waterDepthNtrIO.max()/par.dz));
            vel3d.fill(par.waterVelocity);
        }
        ofstream outfOneShot;
        if(!sufile)WriteSegyHeadToExistFileAte(head,par.fileDataSwap.c_str());
        outfOneShot.open(par.fileDataSwap.c_str(),ios::app);
        writeSudata3d(data3dNtrIO ,outfOneShot,\
            suHeadArray1d , par.nt,  doEndianSwap, head.isibm);
        outfOneShot.close();
            
cout<<"Step - <Kirchhoff Multiple Prediction> is running: "<<procId<<endl;
        float dtOrig=0.004;
        if(par.dt<dtOrig){
            datafftCompress(data3dNtrIO,(par.dt*data3dNtrIO.n_slices)/dtOrig,par.nthread);
        }else{
            dtOrig=par.dt;
        }
        int ntOrig=data3dNtrIO.n_slices;
        fcube data3dMul=PredictMultipleKirchhoff(\
            data3dNtrIO, par.fmin, par.fmax,\
            sxCoord, syCoord, coordxNtr, coordyNtr,\
            waterDepthNtrIO, par.waterVelocity, \
            par.VrmsGradient, par.vel1D, vel3d, \
            layerDepth3d, isDiffractionPoint3d, \
            velCoordxGlobal, velCoordyGlobal,\
            ntOrig, dtOrig, ntr, \
            par.nx, par.ny, par.dx, par.dy, par.dz,\
            par.interTimesByRow, par.interTimesByCol,\
            par.xLeftWinWide, par.xRightWinWide,\
            par.yUpWinWide, par.yDownWinWide,\
            par.nearOffsetExpand, par.imageOffsetAperture,\
            par.cutSlopeMinVel, par.cutSlopeMaxVel, \
            par.systemDelayTime, par.cutTimeWinWide,\
            par.minAperture, par.offsetEnhance,  par.nthread,\
            par.ilayerDeepRef, par.ilayerShallowRef,\
            par.doDataGridSizeModify,\
            par.useHeadWaterDepthOnly,\
            par.predictIndexLayerOnly,\
            par.doSufaceMultiplePrediction,\
            par.doInterbedMultiplePrediction,\
            par.fileDataSwap);
        if(data3dMul.n_slices!=par.nt){
            datafftCompress(data3dMul,par.nt,par.nthread);
        }
//ios::ate will open file at-end, and can change the file pointer location!
//ios::app can't change the file pointer location.
        outfMul.open(par.fileoutMultiplePrediction.c_str(),\
            ios::in|ios::out|ios::ate|ios::binary);
        outfMul.seekp(fileLocation,ios::beg);
        writeSudata3d(data3dMul ,outfMul,\
            suHeadArray1d , par.nt, doEndianSwap, head.isibm);
        outfMul.close();

        if(suHeadArray1d!=nullptr){
            delete [] suHeadArray1d;
            suHeadArray1d=nullptr;
        }
        procId++;
        
        for(int i=0;i<(mpiNumProc-1);i++){
            getNtr(headswap,par.nt,par.keySx.c_str());
            procId++;
            if(ifstreamFloatEndOfFile(headswap.infile)){break;}
        }
        fileLocation=headswap.infile.tellg();
        head.infile.seekg(fileLocation,ios::beg);
    }
    head.infile.close();
    headswap.infile.close();
}
MPI_Barrier(MPI_COMM_WORLD);

//////////////////// Adaptive subtraction of multiple ////////////////////
//////////////////////////////////////////////////////////////////////////
if(par.doAdaptiveSubtraction){
cout<<"Step - <Adaptive Subtraction> is running."<<endl;
    segyhead_open(headModel,sufile);
    segyhead_open(headswap,sufile);
    segyhead_open(head,sufile);
    for(int i=0;i<(par.dataGroupBegIndex+mpiMyProcId);i++){
        getNtr(headswap,par.nt,par.keySx.c_str());
        if(ifstreamFloatEndOfFile(headswap.infile)){break;}
    }
    fileLocation=headswap.infile.tellg();
    head.infile.seekg(fileLocation,ios::beg);
    headModel.infile.seekg(fileLocation,ios::beg);

/************** Data Group processing Loop **************/
    procId=mpiMyProcId;
    while(!head.infile.eof()){
        if(procId>=par.dataGroupProcNum){break;}
        if(ifstreamFloatEndOfFile(head.infile)){break;}
        if(ifstreamFloatEndOfFile(headModel.infile)){break;}
        if(ifstreamFloatEndOfFile(headswap.infile)){break;}
        fileLocation=head.infile.tellg();

        fcube data3dNtr,data3dMul,data3dErr,\
            data3dRecover,data3dSwap;
        fmat waterDepthNtr,coordxNtr,coordyNtr;
        float sxCoord, syCoord;
        int ntr=getNtr(headswap,par.nt,par.keySx.c_str());
        if(par.batchNum>ntr){cout<<"Batch Number is too large or dataread is error!"<<endl;}
        segyhead2 *suHeadArray1d=nullptr;
        suHeadArray1d=new segyhead2[ntr];
        readSuDataDirect(suHeadArray1d, data3dMul,\
            par.nt, ntr, headModel);
        ReadOneShotSegyDataAndCoord(\
            ntr, par.nt, head, suHeadArray1d,\
            data3dNtr, waterDepthNtr,\
            coordxNtr, coordyNtr,\
            sxCoord, syCoord,\
            par.keySx.c_str(), par.keySy.c_str(),\
            par.keyGx.c_str(), par.keyGy.c_str(),\
            par.keyWaterDepth.c_str(), par.keyNodeDepth.c_str(),\
            par.timeUnitTrans, par.spaceUnitTrans,  doEndianSwap\
        );
        waterDepthNtr.clear();

        data3dErr.copy_size(data3dNtr);
        data3dSwap.copy_size(data3dNtr);
        data3dSwap.fill(0.0);

        for(int ibatch=0;ibatch<par.batchNum;ibatch++){
            cout<<"Now is running batch: "<<ibatch<<endl;
            int itr1=round((float(ibatch)/float(par.batchNum))*ntr);
            int itr2=round((float(ibatch+1)/float(par.batchNum))*ntr);
            int ntrBatch=itr2-itr1;
            fmat coordx(ntrBatch,1),coordy(ntrBatch,1);
            coordx(span::all,span::all)=coordxNtr(span(itr1,itr2-1),span::all);
            coordy(span::all,span::all)=coordyNtr(span(itr1,itr2-1),span::all);
            fcube dataErr(ntrBatch,1,data3dNtr.n_slices,fill::zeros);
            fcube dataSwap(ntrBatch,1,data3dNtr.n_slices,fill::zeros);
            fcube dataRecover(ntrBatch,1,data3dNtr.n_slices,fill::zeros);
            fcube dataMul(ntrBatch,1,data3dNtr.n_slices,fill::zeros);
            dataRecover(span::all,span::all,span::all)\
                =data3dNtr(span(itr1,itr2-1),span::all,span::all);
            dataMul(span::all,span::all,span::all)\
                =data3dMul(span(itr1,itr2-1),span::all,span::all);
            segyhead2 *suHeadArray=nullptr;
            suHeadArray=new segyhead2[ntrBatch];
            for(int ihead=0;ihead<ntrBatch;ihead++){
                suHeadArray[ihead]=suHeadArray1d[itr1+ihead];
            }
            uvec offsetSortId;
            sortDataNtrByOffset(dataRecover, dataRecover, coordx, coordy);
            offsetSortId=sortDataNtrByOffset(dataMul, dataMul, coordx, coordy);
            for(int kloop=0;kloop<par.matchLoopNum;kloop++){
                cout<<"  Match Loop Num is running: "<<kloop;
                dataMatching(dataErr, dataRecover, dataMul, dataSwap,\
                    par.wienerDataTimeLength, par.wienerFilterLength, \
                    par.wienerMultiTraceNum,par.wienerTimeSlideGap, \
                    par.wienerTikhonovFactor, par.dt, par.nthread, \
                    par.wienerMulTimeShiftNum, par.wienerMulTimeShiftGap, -1);
                for(int klevel=0;klevel<par.matchLevelNum;klevel++){
                    cout<<"  Match Level Num is running: "<<klevel;
                    dataMatching(dataErr, dataErr, dataMul, dataSwap,\
                        par.wienerDataTimeLength, par.wienerFilterLength, \
                        par.wienerMultiTraceNum, par.wienerTimeSlideGap, \
                        par.wienerTikhonovFactor, par.dt, par.nthread,\
                        par.wienerMulTimeShiftNum, par.wienerMulTimeShiftGap, -1);
                }
                dataRecover-=dataErr;
            }
            fcube dataNtr(ntrBatch,1,data3dNtr.n_slices,fill::zeros);
            dataNtr(span::all,span::all,span::all)\
                =data3dNtr(span(itr1,itr2-1),span::all,span::all);
            sortDataNtrByOffset(dataNtr, dataNtr, coordx, coordy);
            dataErr=dataNtr-dataRecover;
            for(int i=0;i<ntrBatch;i++){
                dataSwap.row(offsetSortId(i))=dataErr.row(i);
                dataNtr.row(offsetSortId(i))=dataRecover.row(i);
            }
            dataErr=dataSwap;
            data3dNtr(span(itr1,itr2-1),span::all,span::all)\
                =dataNtr(span::all,span::all,span::all);
            data3dErr(span(itr1,itr2-1),span::all,span::all)
                =dataErr(span::all,span::all,span::all);
            delete [] suHeadArray;
            suHeadArray=nullptr;
        }

        outfMul.open(par.fileoutDeMultipleData.c_str(),\
            ios::in|ios::out|ios::ate|ios::binary);
        outfMul.seekp(fileLocation,ios::beg);
        writeSudata3d(data3dNtr ,outfMul,\
            suHeadArray1d , par.nt, doEndianSwap, head.isibm);
        outfMul.close();
        outfMul.open(par.fileoutMatchedMultiple.c_str(),\
            ios::in|ios::out|ios::ate|ios::binary);
        outfMul.seekp(fileLocation,ios::beg);
        writeSudata3d(data3dErr ,outfMul,\
            suHeadArray1d , par.nt, doEndianSwap, head.isibm);
        outfMul.close();
        if(suHeadArray1d!=nullptr){
            delete [] suHeadArray1d;
            suHeadArray1d=nullptr;
        }
        procId++;

        for(int i=0;i<(mpiNumProc-1);i++){
            ntr=getNtr(headswap,par.nt,par.keySx.c_str());
            procId++;
        }
        fileLocation=headswap.infile.tellg();
        head.infile.seekg(fileLocation,ios::beg);
        headModel.infile.seekg(fileLocation,ios::beg);
    }
    head.infile.close();
    headswap.infile.close();
    headModel.infile.close();
}
//////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////
MPI_Barrier(MPI_COMM_WORLD);
MPI_Finalize();

    return 0;
}



