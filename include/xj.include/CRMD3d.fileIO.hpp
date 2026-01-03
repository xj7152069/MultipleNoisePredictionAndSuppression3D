
#ifndef CRMD_fileIO_HPP
#define CRMD_fileIO_HPP

#include "../xjc.h"

void MakeGlobalCoordToLocalCoord(
    fmat& localCoordx, fmat& localCoordy, \
    fmat globalCoordx, fmat globalCoordy, \
    float originCoordx, float originCoordy, \
    float theta\
)
{
    rotateCoord2d(localCoordx, localCoordy,\
        globalCoordx, globalCoordy, theta);
    localCoordx=localCoordx-originCoordx;
    localCoordy=localCoordy-originCoordy;
}

bool ifstreamFloatEndOfFile(ifstream & infile)
{
    float readtest;
    bool endOfFile(false);
    infile.read((char *)(&readtest), sizeof(readtest));
    if(!infile.is_open()){endOfFile=true;cout<<"File has been closed!"<<endl;}
    else if(infile.eof()){endOfFile=true;}
    else{infile.seekg(-sizeof(readtest),ios::cur);}
    return endOfFile;
}
//////////////////////////////////////////////////////
int getNtr(segyhead &head, \
    int nt, const char *key)
{
    bool doEndianSwap(false);
    if(head.endian=='b'){doEndianSwap=true;}
    float num1,num2;
    segyhead_readonetrace_tofmat(head,head.data);
    num1=getSuHeadKey(head.head2,key,doEndianSwap);
    int ntr=1;
    while(1){
        head.infile.read((char *)(&head.head2), sizeof(head.head2));
        num2=getSuHeadKey(head.head2,key,doEndianSwap);
        if(abs(num2-num1)<0.001){
            ntr++;
            head.infile.seekg(nt*sizeof(float),ios::cur);    
            if(ifstreamFloatEndOfFile(head.infile))
            {break;}
        }
        else{
            head.infile.seekg(-240,ios::cur);
            break;
        }
    }
    return ntr;
}

void readSuDataDirect(segyhead2 *suHeadArray1d, fcube &data3dNtr,\
    int nt, int ntr, segyhead &headp)
{
    int i,j,k,nt0(nt);
    data3dNtr.zeros(ntr,1,nt);
    for(i=0;i<ntr;i++){
        segyhead_readonetrace_tofmat(headp,headp.data);
        suHeadArray1d[i]=headp.head2;
        for(k=0;k<min(nt,headp.nz);k++){
            data3dNtr(i,0,k)=headp.data(k,0);
        }
    }
}
void readSuDataDirect(fcube &data3dNtr,\
    fmat &coordxNtr, fmat &coordyNtr,\
    const char *keyGX, const char *keyGY,\
    float spaceScaleNum,bool doEndianSwap,\
    int nt, int ntr, segyhead &headp)
{
    int i,j,k;
    coordxNtr.zeros(ntr,1);
    coordyNtr.zeros(ntr,1);
    for(i=0;i<ntr;i++){
        segyhead_readonetrace_tofmat(headp,headp.data);
        for(k=0;k<min(nt,headp.nz);k++){
            data3dNtr(i,0,k)=headp.data(k,0);
        }
        coordxNtr(i,0)=getSuHeadKey(headp.head2,\
            keyGX,doEndianSwap)/spaceScaleNum;
        coordyNtr(i,0)=getSuHeadKey(headp.head2,\
            keyGY,doEndianSwap)/spaceScaleNum;
    }
}

void readSuDataDirect(segyhead2 *suHeadArray1d, fcube &data3dNtr,\
    fmat &coordxNtr, fmat &coordyNtr, fmat &depthNtr, \
    float &sxCoord, float &syCoord, const char *keySX, const char *keySY,\
    const char *keyGX, const char *keyGY, const char *keyDepth,\
    float dtUnitTrans, float spaceScaleNum, bool doEndianSwap,\
    int nt, int ntr, segyhead &headp)
{
    int i,j,k,nt0(nt);
    for(i=0;i<ntr;i++){
        segyhead_readonetrace_tofmat(headp,headp.data);
        suHeadArray1d[i]=headp.head2;
        for(k=0;k<min(nt,headp.nz);k++){
            data3dNtr(i,0,k)=headp.data(k,0);
        }
    }
    for(i=0;i<ntr;i++){
        coordxNtr(i,0)=getSuHeadKey(suHeadArray1d[i],\
            keyGX,doEndianSwap)/spaceScaleNum;
        coordyNtr(i,0)=getSuHeadKey(suHeadArray1d[i],\
            keyGY,doEndianSwap)/spaceScaleNum;
        depthNtr(i,0)=getSuHeadKey(suHeadArray1d[i],keyDepth,\
            doEndianSwap)/spaceScaleNum;
    }
    sxCoord=getSuHeadKey(suHeadArray1d[1],\
        keySX,doEndianSwap)/spaceScaleNum;
    syCoord=getSuHeadKey(suHeadArray1d[1],\
        keySY,doEndianSwap)/spaceScaleNum;
}
void readSwapDataDirect(segyhead2 *suHeadArray1d, fcube &data3dNtr,\
    int nt, int ntr, segyhead &headp)
{
    int k,i;
    float a;
    for(i=0;i<ntr;i++){
        headp.infile.read((char *)(&headp.head2), sizeof(headp.head2));
        suHeadArray1d[i]=headp.head2;
        for(k=0;k<nt;k++){
            headp.infile.read((char *)&a, 4); 
            data3dNtr(i,0,k)=a;
        }
    }
}
int getSwapFileNtr(segyhead &head, int nt)
{
    int ntr=0;
    while(1){
        head.infile.seekg(sizeof(head.head2),ios::cur);
        head.infile.seekg(nt*sizeof(float),ios::cur);    
        ntr++;
        if(ifstreamFloatEndOfFile(head.infile))
        {break;}
    }
    return ntr;
}

void catSudata(const char *outName, \
    const char *inName, int fileNum ,int idNum, \
    int fileGap, int fileBeg, int nt,\
    bool doEndianSwap=false, bool doIEEEtoIBM=false);
void catSudata(const char *outName, \
    const char *inName, int fileNum ,int idNum, \
    int fileGap, int fileBeg, int nt, \
    bool doEndianSwap, bool doIEEEtoIBM)
{
    segyhead head, headswap;
    ofstream outf;
    segyhead2 *suHeadArray1d;
    float *float_p;
    int *int_p;
    float IBMFloatBytes;
    float_p=(float *)(&IBMFloatBytes);
    int_p=(int *)(&IBMFloatBytes);
    suHeadArray1d=nullptr;
    fcube data3d;
    outf.open(outName,ios::app);
if(outf){
    for(int kfile=fileBeg;kfile<fileNum;kfile=kfile+1+fileGap){
        head.filename[0]='\0';
        strcat(head.filename,inName);
        strcat(head.filename,numtostr(kfile,idNum));
        headswap.filename[0]='\0';
        strcat(headswap.filename,head.filename);
        segyhead_open(head,true);
        segyhead_open(headswap,true);
        if(!head.infile || !headswap.infile){continue;}
        int ntr=getSwapFileNtr(headswap,nt);
        data3d.zeros(ntr,1,nt);
        suHeadArray1d=new segyhead2[ntr];
        readSwapDataDirect(suHeadArray1d, data3d,\
            nt, ntr, head);
        head.data.zeros(nt,1);
    cout<<"  Cat File Info: "<<head.filename\
        <<"; (ntr,nt) = ("<<ntr<<","<<nt<<")"<<endl;
        for(int i=0;i<data3d.n_rows;i++){
            outf.write((char *)(&suHeadArray1d[i]), sizeof(head.head2));
            for(int k=0;k<nt;k++){
                if(doIEEEtoIBM){
                    IBMFloatBytes=data3d(i,0,k);
                    float_to_ibm(int_p,int_p,1,1);
                    data3d(i,0,k)=*float_p;
                }
                if(doEndianSwap){
                    head.data(k,0)=getendianchange(float(data3d(i,0,k)));
                }
                else{head.data(k,0)=data3d(i,0,k);}
            }
            datawrite(head.data,nt,1,outf);
        }
        head.infile.close();
        headswap.infile.close();
        delete [] suHeadArray1d;
        suHeadArray1d=nullptr;
    }
    outf.close();
}
}
void writeSudata3d(fcube& data3d ,ofstream& outf, \
    segyhead2 *suHeadArray1d , int nt, \
    bool doEndianSwap, bool doIEEEtoIBM)
{
    fmat datahead(nt,1);
    segyhead head;
    float *float_p;
    int *int_p;
    float IBMFloatBytes;
    float_p=(float *)(&IBMFloatBytes);
    int_p=(int *)(&IBMFloatBytes);
    for(int i=0;i<data3d.n_rows;i++){
        outf.write((char *)(&suHeadArray1d[i]), sizeof(head.head2));
        for(int k=0;k<nt;k++){
            datahead(k,0)=data3d(i,0,k);
            if(doIEEEtoIBM){
                IBMFloatBytes=datahead(k,0);
                float_to_ibm(int_p,int_p,1,1);
                datahead(k,0)=*float_p;
            }
            if(doEndianSwap){
                datahead(k,0)=getendianchange(float(datahead(k,0)));
            }
            outf.write((char*)&datahead(k,0),sizeof(float));
        }
    }
}
void WriteSegyHeadToExistFileAte(segyhead& head, const char *filename)
{
    ofstream outf;
    outf.open(filename,ios::in|ios::out|ios::ate|ios::binary);
    if(outf.is_open()){
        outf.seekp(0,ios::beg);
        outf.write((char *)(&head.head0), sizeof(head.head0));
        outf.write((char *)(&head.head1), sizeof(head.head1));
        outf.close();
    }
}
void ReadOneShotSegyDataAndCoord(int ntr,int nt,\
    segyhead& head, segyhead2 *suHeadArray1d,\
    fcube& data3dNtr, fmat& depthNtr,\
    fmat& coordxNtr, fmat& coordyNtr,\
    float& sxCoord, float& syCoord,\
    const char *keyAntiSx, const char *keyAntiSy,\
    const char *keyAntiGx, const char *keyAntiGy, \
    const char *keyWaterDepth, const char *keyNodeDepth,\
    float dtUnitTrans, float spaceScaleNum,  bool doEndianSwap\
)
{
    data3dNtr.zeros(ntr,1,nt);
    depthNtr.zeros(ntr,1);
    coordxNtr.zeros(ntr,1);
    coordyNtr.zeros(ntr,1);
    readSuDataDirect(suHeadArray1d, data3dNtr,\
        coordxNtr, coordyNtr, depthNtr, \
        sxCoord, syCoord, keyAntiSx, keyAntiSy,\
        keyAntiGx, keyAntiGy, keyWaterDepth,\
        dtUnitTrans, spaceScaleNum,  doEndianSwap,\
        nt, ntr, head);
}

void ReadVelAndLayerModel(\
    fcube &layerAll3d, fcube &velAll3d, \
    fmat &velCoordxAll, fmat &velCoordyAll,\
    const char *fileinLayerDepth,\
    const char *fileinVel,\
    const char *keyGx,\
    const char *keyGy,\
    int nzVel, int nlayer, \
    float spaceUnitTrans, \
    bool doEndianSwap, bool sufile\
)
{
// Input Vel&Layer model:
    segyhead headLayerSwap;
    headLayerSwap.filename[0]='\0';
    strcat(headLayerSwap.filename,fileinVel);
    segyhead_open(headLayerSwap,sufile);
    if(headLayerSwap.infile.is_open()){
        int ntrVel=getNtr(headLayerSwap,nzVel,"ns");
        headLayerSwap.infile.close();
        layerAll3d.zeros(ntrVel,1,max(nlayer,1));
        velAll3d.zeros(ntrVel,1,max(nzVel,1));
        velCoordxAll.zeros(ntrVel,1);
        velCoordyAll.zeros(ntrVel,1);

        segyhead headVel;
        segyhead headLayer;
        headLayer.filename[0]='\0';
        headVel.filename[0]='\0';
        strcat(headLayer.filename,fileinLayerDepth);
        strcat(headVel.filename,fileinVel);

        segyhead_open(headVel,sufile);
        readSuDataDirect(velAll3d, velCoordxAll, velCoordyAll,\
            keyGx, keyGy, spaceUnitTrans,\
            doEndianSwap, nzVel, ntrVel, headVel);
        headVel.infile.close();
    
        segyhead_open(headLayer,sufile);
        readSuDataDirect(layerAll3d, velCoordxAll, velCoordyAll,\
            keyGx, keyGy, spaceUnitTrans,\
            doEndianSwap, nlayer, ntrVel, headLayer);
        headLayer.infile.close();
    }else{
        layerAll3d.zeros(1,1,max(nlayer,1));
        velAll3d.zeros(1,1,max(nzVel,1));
        velCoordxAll.zeros(1,1);
        velCoordyAll.zeros(1,1);
        cout<<"  Error: Cannot open Vel&Layer file: "<<fileinVel<<endl;
    }
}

#endif
