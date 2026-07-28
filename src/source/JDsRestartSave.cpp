//HEAD_DSPH
/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
 as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
 
 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

 You should have received a copy of the GNU Lesser General Public License along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JDsRestartSave.cpp \brief Implements the class \ref JDsRestartSave.

#include "JDsRestartSave.h"
#include "JBinaryData.h"
#include "JLog2.h"
#include "Functions.h"
#include "JRangeFilter.h"
#include "DSphMoorDynPlus.h"
#include "JChronoObjects.h"
#include "JDsMooredFloatings.h"

#include <algorithm>

using namespace std;

//##############################################################################
//# JDsRestartSave
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsRestartSave::JDsRestartSave(std::string appname,std::string dirrestart
  ,unsigned casenbound,unsigned casenfixed,unsigned casenmoving
  ,unsigned casenfloat,JLog2* log)
  :AppName(appname),DirRestart(fun::GetDirWithSlash(dirrestart))
  ,CaseNbound(casenbound),CaseNfixed(casenfixed),CaseNmoving(casenmoving)
  ,CaseNfloat(casenfloat),Log(log)
{
  ClassName="JDsRestartSave";
  FilterParts=NULL;
  InitDat=NULL;
  Data=NULL;
  Reset();
  if(!fun::DirExists(DirRestart))fun::MkdirPath(DirRestart);
}

//==============================================================================
/// Destructor.
//==============================================================================
JDsRestartSave::~JDsRestartSave(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsRestartSave::Reset(){
  SvParts=0;
  delete FilterParts; FilterParts=NULL;
  delete InitDat; InitDat=NULL;
  VarNorBegin=VarNorSize=0;
  FtCount=0;
  FpFtCount=0;
  Cpart=0;
  delete Data; Data=NULL;
}

//==============================================================================
/// Returns the filename with initial data.
//==============================================================================
std::string JDsRestartSave::GetFileNameInit(){
  return("InitExtra.bi4");
}

//==============================================================================
/// Returns the filename PART according to the specified parameters.
//==============================================================================
std::string JDsRestartSave::GetFileNamePart(int cpart){
  return(fun::PrintStr("PartExtra_%04u.bi4",cpart));
}

//==============================================================================
/// Finds range of valid normals (boundary particles sorted by idp).
//==============================================================================
void JDsRestartSave::NormalsValidRange0(unsigned idini,unsigned idend
  ,const tfloat3* boundnor,unsigned& idbeg, unsigned& idsize)const
{
  const tfloat3 f3zero=TFloat3(0);
  unsigned idmax=0;
  unsigned idmin=idend+1;
  for(unsigned id=idini;id<idend;id++){ //-Boundary particles are sorted by Idp.
    if(id<idmin && boundnor[id]!=f3zero)idmin=id;
    if(id>idmax && boundnor[id]!=f3zero)idmax=id;
  }
  idbeg=idsize=0;
  if(idmin<=idmax){
    idbeg=idmin;
    idsize=idmax+1-idmin;
  }
}

//==============================================================================
/// Finds range of valid normals.
//==============================================================================
void JDsRestartSave::NormalsValidRange(unsigned idini,unsigned idend
  ,unsigned np,const unsigned* idp,const tfloat3* boundnor,unsigned& idbeg
  ,unsigned& idsize)const
{
  const tfloat3 f3zero=TFloat3(0);
  unsigned idmax=0;
  unsigned idmin=idend+1;
  for(unsigned p=0;p<np;p++){
    const unsigned id=idp[p];
    if(idini<=id && id<idend){
      if(id<idmin && boundnor[p]!=f3zero)idmin=id;
      if(id>idmax && boundnor[p]!=f3zero)idmax=id;
    }
  }
  idbeg=idsize=0;
  if(idmin<=idmax){
    idbeg=idmin;
    idsize=idmax+1-idmin;
  }
}

//==============================================================================
/// Defines configuration.
//==============================================================================
void JDsRestartSave::ConfigInit(std::string svparts
  ,unsigned np,const unsigned* idp,const tfloat3* boundnor
  ,unsigned ftcount,const StFloatingData* ftobjs)
{
  Reset();
  if(CaseNbound!=CaseNfixed+CaseNmoving+CaseNfloat)Run_Exceptioon(
    "Number of boundary particles does not match.");
  if(fun::StrOnlyChars(svparts,"0123456789"))SvParts=fun::StrToInt(svparts);
  else{
    FilterParts=new JRangeFilter(svparts);
    SvParts=1;
  }
  
  //-Saves initial data.
  InitDat=new JBinaryData("JDsRestartDataBi4");
  InitDat->SetvText("AppName",AppName);
  InitDat->SetvUint("FormatVer",FormatVerDef);
  InitDat->SetvUint("CaseNbound",CaseNbound);
  InitDat->SetvUint("CaseNfixed",CaseNfixed);
  InitDat->SetvUint("CaseNmoving",CaseNmoving);
  InitDat->SetvUint("CaseNfloat",CaseNfloat);

  //-Compute range of normal data to save (only fixed boundary).
  {
    unsigned fixednorbegin=0;
    unsigned fixednorsize=0;
    if(boundnor)NormalsValidRange(0,CaseNfixed,np,idp,boundnor,fixednorbegin,fixednorsize);
    InitDat->SetvUint("FixedNorBegin",fixednorbegin);
    InitDat->SetvUint("FixedNorSize" ,fixednorsize);
    if(fixednorsize){
      tfloat3* vnor=InitDat->CreateArrayFloat3("FixedNormals",fixednorsize,true);
      const unsigned idini=fixednorbegin;
      const unsigned idend=fixednorbegin+fixednorsize;
      for(unsigned p=0;p<np;p++){
        const unsigned id=idp[p];
        if(idini<=id && id<idend)vnor[id-idini]=boundnor[p];
      }
    }  
  }

  //-Compute range of normal data to save (only moving and floating boundary).
  {
    VarNorBegin=VarNorSize=0;
    if(boundnor)NormalsValidRange(CaseNfixed,CaseNbound,np,idp,boundnor
      ,VarNorBegin,VarNorSize);
    InitDat->SetvUint("VarNorBegin",VarNorBegin);
    InitDat->SetvUint("VarNorSize" ,VarNorSize);
    //if(VarNorSize){
    //  tfloat3* vnor=InitDat->CreateArrayFloat3("VarNormals",VarNorSize,true);
    //  memcpy(vnor,boundnor+VarNorBegin,sizeof(tfloat3)*VarNorSize);
    //}  
  }

  //-Saves initial floating data.
  FtCount=ftcount;
  InitDat->SetvUint("FtCount",FtCount);
  if(FtCount){
    float* ftradius=InitDat->CreateArrayFloat("FtRadius",FtCount,true);
    byte*  ftchrono=InitDat->CreateArrayByte ("FtChrono",FtCount,true);
    for(unsigned cf=0;cf<FtCount;cf++){
      const StFloatingData* fobj=ftobjs+cf;
      ftradius[cf]=fobj->radius;
      ftchrono[cf]=fobj->usechrono;
    }
  }
}

//==============================================================================
/// Check PART number to save.
//==============================================================================
bool JDsRestartSave::CheckSave(int cpart)const{
  return(cpart>0 && SvParts && cpart%SvParts==0 
    && (FilterParts==NULL || FilterParts->CheckValue(unsigned(cpart))));
}

//==============================================================================
/// Initialise PART data to save.
//==============================================================================
void JDsRestartSave::ConfigPartData(int cpart,double timestep,int nstep){
  Cpart=cpart;
  delete Data;
  Data=new JBinaryData("JDsRestartDataBi4");
  Data->SetvText("AppName",AppName);
  Data->SetvUint("FormatVer",FormatVerDef);
  Data->SetvUint("CaseNbound",CaseNbound);
  Data->SetvUint("CaseNfixed",CaseNfixed);
  Data->SetvUint("CaseNmoving",CaseNmoving);
  Data->SetvUint("CaseNfloat",CaseNfloat);
  Data->SetvUint("VarNorBegin",VarNorBegin);
  Data->SetvUint("VarNorSize",VarNorSize);
  Data->SetvUint("FtCount",FtCount);
  Data->SetvInt("Cpart",cpart);
  Data->SetvUint("Step",nstep);
  Data->SetvDouble("TimeStep",timestep);
}

//==============================================================================
/// Add normals data (only moving and floating particles).
//==============================================================================
void JDsRestartSave::AddNormals(unsigned nsave,const unsigned* idp
  ,const tfloat3* boundnor)
{
  if(VarNorSize){
    const unsigned nsize=VarNorSize;
    tfloat3* vnor=Data->CreateArrayFloat3("VarNormals",nsize,true);
    const unsigned idini=VarNorBegin;
    const unsigned idend=VarNorBegin+VarNorSize;
    for(unsigned p=0;p<nsave;p++){
      const unsigned id=idp[p];
      if(idini<=id && id<idend)vnor[id-idini]=boundnor[p];
    }
  }
}

//==============================================================================
/// Add floating data.
//==============================================================================
void JDsRestartSave::AddFtData(unsigned ftcount,const StFloatingData* ftobjs){
  if(FtCount){
    tdouble3* center =Data->CreateArrayDouble3("FtCenter",FtCount,true);
    tfloat3*  angles =Data->CreateArrayFloat3 ("FtAngles",FtCount,true);
    tfloat3*  fvel   =Data->CreateArrayFloat3 ("FtVel"   ,FtCount,true);
    tfloat3*  fomega =Data->CreateArrayFloat3 ("FtOmega" ,FtCount,true);
    tfloat3*  facelin=Data->CreateArrayFloat3 ("FtAceLin",FtCount,true);
    tfloat3*  faceang=Data->CreateArrayFloat3 ("FtAceAng",FtCount,true);
    for(unsigned cf=0;cf<FtCount;cf++){
      const StFloatingData* fobj=ftobjs+cf;
      center [cf]=fobj->center;
      angles [cf]=fobj->angles;
      fvel   [cf]=fobj->fvel;
      fomega [cf]=fobj->fomega;
      facelin[cf]=fobj->facelin;
      faceang[cf]=fobj->faceang;
    }
  }
}

//==============================================================================
/// Add MoorDynPlus restart data.
//==============================================================================
void JDsRestartSave::AddMoorDynPlusData(const JDsMooredFloatings* moorings){
  if(!Data)Run_Exceptioon("Restart PART data is not configured.");
  if(moorings)moorings->SaveRestartState(Data);
}

//==============================================================================
/// Add Chrono restart data.
//==============================================================================
void JDsRestartSave::AddChronoData(const JChronoObjects* chrono){
  if(!Data)Run_Exceptioon("Restart PART data is not configured.");
  if(chrono)chrono->SaveRestartState(Data);
}

//==============================================================================
/// Saves file with initial extra data.
//==============================================================================
void JDsRestartSave::SaveInitData(){
  if(InitDat){
    const string file=DirRestart+GetFileNameInit();
    InitDat->SaveFile(file,false,true);
    delete InitDat; InitDat=NULL;
  }
}

//==============================================================================
/// Saves file with extra PART data.
//==============================================================================
void JDsRestartSave::SavePartData(){
  if(InitDat)SaveInitData();
  const string file=DirRestart+GetFileNamePart(Cpart);
  Data->SaveFile(file,false,true);
  //-Clear data.
  Cpart=0;
  delete Data; Data=NULL;
}

