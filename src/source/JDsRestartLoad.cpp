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

/// \file JDsRestartLoad.cpp \brief Implements the class \ref JDsRestartLoad.

#include "JDsRestartLoad.h"
#include "JBinaryData.h"
#include "JSphMk.h"
#include "JLog2.h"
#include "Functions.h"

#include <algorithm>

using namespace std;

//##############################################################################
//# JDsRestartLoad
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsRestartLoad::JDsRestartLoad(unsigned casenbound,unsigned casenfixed
  ,unsigned casenmoving,unsigned casenfloat,JLog2* log):CaseNbound(casenbound)
  ,CaseNfixed(casenfixed),CaseNmoving(casenmoving),CaseNfloat(casenfloat)
  ,Log(log)
{
  ClassName="JDsRestartLoad";
  FixedNormals=NULL;
  VarNormals=NULL;
  //-Floating data.
  FtRadius=NULL;
  FtChrono=NULL;
  FtCenter=NULL;
  FtAngles=NULL;
  FtVel=NULL;
  FtOmega=NULL;
  FtChrono=NULL;
  FtAceLin=NULL;
  FtAceAng=NULL;
  //-MkInfo from PartBegin data.
  MkInfoBegin=NULL;
  //-PART data for external libraries.
  PartData=NULL;
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JDsRestartLoad::~JDsRestartLoad(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsRestartLoad::Reset(){
  DirRestart="";
  Cpart=0;
  FileData="";
  ResetNormals();
  ResetFtData();
  LoadBeginVars(0,0,0,0);
  LoadMkInfoBegin(NULL);
  //-PART data for external libraries.
  if(PartData)delete PartData;
  PartData=NULL;
}

//==============================================================================
/// Initialisation of variables for normals.
//==============================================================================
void JDsRestartLoad::ResetNormals(){
  FixedNorBegin=FixedNorSize=0;
  delete[] FixedNormals; FixedNormals=NULL;
  VarNorBegin=VarNorSize=0;
  delete[] VarNormals; VarNormals=NULL;
}

//==============================================================================
/// Initialisation of variables for floatings.
//==============================================================================
void JDsRestartLoad::ResetFtData(){
  FtCount=0;
  delete[] FtRadius; FtRadius=NULL;
  delete[] FtChrono; FtChrono=NULL;
  delete[] FtCenter; FtCenter=NULL;
  delete[] FtAngles; FtAngles=NULL;
  delete[] FtVel;    FtVel=NULL;
  delete[] FtOmega;  FtOmega=NULL;
  delete[] FtChrono; FtChrono=NULL;
  delete[] FtAceLin; FtAceLin=NULL;
  delete[] FtAceAng; FtAceAng=NULL;
}

//==============================================================================
/// Allocates memory for floating data.
//==============================================================================
void JDsRestartLoad::AllocateFtData(unsigned ftcount){
  ResetFtData();
  FtCount=ftcount;
  if(FtCount){
    try{
      FtRadius=new float   [FtCount];
      FtChrono=new byte    [FtCount];
      FtCenter=new tdouble3[FtCount];
      FtAngles=new tfloat3 [FtCount];
      FtVel   =new tfloat3 [FtCount];
      FtOmega =new tfloat3 [FtCount];
      FtAceLin=new tfloat3 [FtCount];
      FtAceAng=new tfloat3 [FtCount];
    }
    catch(const std::bad_alloc){
      Run_Exceptioon("Cannot allocate the requested memory.");
    }
  }
}

//==============================================================================
/// Returns the filename with initial data.
//==============================================================================
std::string JDsRestartLoad::GetFileNameInit(){
  return("InitExtra.bi4");
}

//==============================================================================
/// Returns the filename PART according to the specified parameters.
//==============================================================================
std::string JDsRestartLoad::GetFileNamePart(int cpart){
  return(fun::PrintStr("PartExtra_%04u.bi4",cpart));
}

//==============================================================================
/// Loads file and checks basic data (file, format and particle number).
//==============================================================================
void JDsRestartLoad::LoadFileData(const std::string& file,JBinaryData* data){
  if(!fun::FileExists(file)){
    Log->Printf("*** Check which PARTs are valid for restarting in the restart data directory: %s"
      ,fun::GetDirParent(file).c_str());
    Run_ExceptioonFile("File with required data for restart option is missing.",file);
  }
  //-Loads initial data.
  data->LoadFile(file);
  //-Checks format file.
  if(data->GetvUint("FormatVer")!=FormatVerDef)
    Run_ExceptioonFile("File format version does not match.",file);
  //-Checks number of boundary particles according type.
  if(data->GetvUint("CaseNbound" )!=CaseNbound
    || data->GetvUint("CaseNfixed" )!=CaseNfixed
    || data->GetvUint("CaseNmoving")!=CaseNmoving
    || data->GetvUint("CaseNfloat" )!=CaseNfloat)
    Run_ExceptioonFile("Number of boundary particles does not match.",file);
}

//==============================================================================
/// Loads files with initial extra data.
//==============================================================================
void JDsRestartLoad::LoadInitData(){
  const string file=DirRestart+GetFileNameInit();
  JBinaryData* data=new JBinaryData("JDsRestartDataBi4");
  LoadFileData(file,data);
  //-Normal data of fixed particles.
  FixedNorBegin=data->GetvUint("FixedNorBegin");
  FixedNorSize=data->GetvUint("FixedNorSize");
  try{
    if(FixedNorSize){
      FixedNormals=new tfloat3[FixedNorSize];
      JBinaryDataArray* ar=data->GetArray("FixedNormals");
      if(ar->GetDataCopy(FixedNorSize,FixedNormals)!=FixedNorSize)
        Run_ExceptioonFile("Size of normal vector data does not match.",file);
    }
  }
  catch(const std::bad_alloc){
    Run_ExceptioonFile("Cannot allocate the requested memory.",file);
  }
  //-Normal numbers of moving and floating particles.
  VarNorBegin=data->GetvUint("VarNorBegin");
  VarNorSize=data->GetvUint("VarNorSize");
  //-Loads initial floating data.
  FtCount=data->GetvUint("FtCount");
  if(FtCount)LoadFtInitData(data);
  //-Free data.
  delete data; data=NULL;
}

//==============================================================================
/// Loads moving and floating normals from extra PART data.
//==============================================================================
void JDsRestartLoad::LoadVarNormals(JBinaryData* data){
  //-Checks initial numbers.
  if(VarNorBegin!=data->GetvUint("VarNorBegin") 
    || VarNorSize!=data->GetvUint("VarNorSize"))
    Run_ExceptioonFile("Numbers of moving and floating normals does not match.",FileData);
  //-Normal data of moving and floating particles.
  try{
    if(VarNorSize){
      VarNormals=new tfloat3[VarNorSize];
      JBinaryDataArray* ar=data->GetArray("VarNormals");
      if(ar->GetDataCopy(VarNorSize,VarNormals)!=VarNorSize)
        Run_ExceptioonFile("Size of normal vector data does not match.",FileData);
    }
  }
  catch(const std::bad_alloc){
    Run_ExceptioonFile("Cannot allocate the requested memory.",FileData);
  }
}

//==============================================================================
/// Loads floating data from initial extra data.
//==============================================================================
void JDsRestartLoad::LoadFtInitData(JBinaryData* data){
  AllocateFtData(FtCount);
  data->CopyArrayData("FtRadius",FtCount,FtRadius);
  data->CopyArrayData("FtChrono",FtCount,FtChrono);
}

//==============================================================================
/// Loads floating data from PART extra data.
//==============================================================================
void JDsRestartLoad::LoadFtPartData(JBinaryData* data){
  if(FtCount!=data->GetvUint("FtCount"))
    Run_ExceptioonFile("Number of floating bodies does not match.",FileData);
  if(FtCount){
    data->CopyArrayData("FtCenter",FtCount,FtCenter);
    data->CopyArrayData("FtAngles",FtCount,FtAngles);
    data->CopyArrayData("FtVel"   ,FtCount,FtVel);
    data->CopyArrayData("FtOmega" ,FtCount,FtOmega);
    data->CopyArrayData("FtAceLin",FtCount,FtAceLin);
    data->CopyArrayData("FtAceAng",FtCount,FtAceAng);
  }
}

//==============================================================================
/// Loads files with initial and PART extra data.
//==============================================================================
void JDsRestartLoad::LoadPartData(std::string dirrestart,int cpart){
  Reset();
  DirRestart=dirrestart;
  //-Loads initial constant data.
  LoadInitData();
  //-Loads PART data.
  Cpart=cpart;
  FileData=DirRestart+GetFileNamePart(Cpart);
  JBinaryData* data=new JBinaryData("JDsRestartDataBi4");
  LoadFileData(FileData,data);
  LoadVarNormals(data);
  LoadFtPartData(data);
  //-Keeps coupling restart data when available.
  const bool mdprestart=data->GetvBool("MdpRestart",true,false);
  const bool chrestart=data->GetvBool("ChRestart",true,false);
  if(mdprestart || chrestart) PartData=data;
  else{ delete data; data=NULL; }
}

//==============================================================================
/// Loads some PartBegin vars.
//==============================================================================
void JDsRestartLoad::LoadBeginVars(double timestep,ullong totalnp
  ,double symdtpre,double demdtpre)
{
  PartBeginTimeStep=timestep;
  PartBeginTotalNp=totalnp;
  SymplecticDtPre=symdtpre;
  DemDtForce=demdtpre;
}

//==============================================================================
/// Loads MkInfo with MK domain limits computed from PartBegin data.
//==============================================================================
void JDsRestartLoad::LoadMkInfoBegin(const JSphMk* mkinfobegin){
  delete MkInfoBegin; MkInfoBegin=NULL;
  if(mkinfobegin)MkInfoBegin=new JSphMk(mkinfobegin);
}

//==============================================================================
/// Loads array with normal vector of boundary particles
//==============================================================================
void JDsRestartLoad::GetNormals(unsigned nbound,tfloat3* boundnor)const{
  if(CaseNbound!=nbound)
    Run_ExceptioonFile("Number of boundary particles does not match.",FileData);
  memset(boundnor,0,sizeof(tfloat3)*nbound);
  //-Loads fixed normals.
  if(FixedNorSize)
    memcpy(boundnor+FixedNorBegin,FixedNormals,sizeof(tfloat3)*FixedNorSize);
  //-Loads moving and floating normals.
  if(VarNorSize)
    memcpy(boundnor+VarNorBegin,VarNormals,sizeof(tfloat3)*VarNorSize);
}


//==============================================================================
/// Loads floating data from initial and PART extra data.
//==============================================================================
void JDsRestartLoad::GetFtData(unsigned ftcount,StFloatingData* ftobjs)const{
  if(FtCount!=ftcount)
    Run_ExceptioonFile("Number of floating bodies does not match.",FileData);
  for(unsigned cf=0;cf<FtCount;cf++){
    StFloatingData* fobj=ftobjs+cf;
    if(fobj->usechrono && !FtChrono[cf])
      Run_Exceptioon("Use of Chrono does not match.");
    fobj->radius =FtRadius[cf];
    fobj->center =FtCenter[cf];
    fobj->angles =FtAngles[cf];
    fobj->fvel   =FtVel   [cf];
    fobj->fomega =FtOmega [cf];
    fobj->facelin=FtAceLin[cf];
    fobj->faceang=FtAceAng[cf];
  }
}

