//HEAD_DSTOOLS
/* 
 <DualSPHysics codes>  Copyright (c) 2025 by Dr Jose M. Dominguez
 All rights reserved.

 DualSPHysics is an international collaboration between:
 - EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 - School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 Redistribution and use in source and binary forms, with or without modification, are permitted provided that 
 the following conditions are met:
 * Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
 * Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer
   in the documentation and/or other materials provided with the distribution.
 * Neither the name of the DualSPHysics nor the names of its contributors may be used to endorse or promote products derived 
   from this software without specific prior written permission.
 
 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, 
 BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT 
 SHALL THE COPYRIGHT OWNER BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES 
 (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
 HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) 
 ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

/// \file JDsMooredFloatings.cpp \brief Implements the class \ref JDsMooredFloatings.

#include "JDsMooredFloatings.h"
#include "JDsFtForcePoints.h"
#include "JXml.h"
#include "JLog2.h"
#include "Functions.h"
#include "FunGeo3d.h"
#include "JSaveCsv2.h"
#include "JAppInfo.h"
#include "JSpVtkShape.h"
#include "JSpVtkData.h"
#include "FunSphKernel.h"
#include "JCellSearch_inline.h"
#include "DSphMoorDynPlus.h"
#include "JDataArrays.h"
#ifdef _WITHGPU
#include "FunctionsCuda.h"
#include "FunctionsBasic_iker.h"
#include "JArraysGpu.h"
#include "JSphGpu_ker.h"
#include <cuda_runtime_api.h>
#endif // _WITHGPU

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <climits>
#include <cfloat>

using namespace std;

//##############################################################################
//# JDsMooredFloating
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsMooredFloating::JDsMooredFloating(word mkbound)
  :Log(AppInfo.LogPtr()),FloatingMkBound(mkbound)
{
  ClassName="JDsMooredFloating";
  Reset();
}

//==============================================================================
/// Destructor
//==============================================================================
JDsMooredFloating::~JDsMooredFloating(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsMooredFloating::Reset(){
  FtIdx=FtId=UINT_MAX;
  Fairleads.clear();
}

//==============================================================================
/// Configura mooring con datos de floating asociado.
//==============================================================================
void JDsMooredFloating::ConfigIds(unsigned ftidx,unsigned ftid){
  if(FtIdx!=UINT_MAX || FtId!=UINT_MAX)Run_Exceptioon("Floating has already configured.");
  FtIdx=ftidx;
  FtId=ftid;
}

//==============================================================================
/// Adds new link point.
//==============================================================================
void JDsMooredFloating::AddFairlead(unsigned fairnum,const tdouble3& linkpos
  ,word ptid)
{
  Fairleads.push_back(StrLinkData(FtId,fairnum,linkpos,ptid));
}

//==============================================================================
/// Shows mooring configuration.
//==============================================================================
void JDsMooredFloating::VisuConfig()const{
  Log->Printf("  Floating_%u (MkBound:%u)",FtId,FloatingMkBound);
  for(unsigned c=0;c<FairCount();c++){
    const tdouble3 pos=Fairleads[c].linkpos;
    Log->Printf("    Link_%u:  LinkPos:(%g,%g,%g)  Point_%u",Fairleads[c].fairnum,pos.x,pos.y,pos.z,Fairleads[c].ptid);
  }
}

//==============================================================================
/// Returns the requested fairlead data.
//==============================================================================
JDsMooredFloating::StLinkData JDsMooredFloating::GetFairlead(unsigned fairnum)const{
  if(fairnum>=FairCount())Run_Exceptioon("The requested fairlead is invalid.");
  return(Fairleads[fairnum]);
}

//##############################################################################
//# JDsMooredFloatings
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsMooredFloatings::JDsMooredFloatings(std::string dircase,std::string casename
  ,tfloat3 gravity,double timemax,double dtout)
  :Log(AppInfo.LogPtr()),DirCase(dircase),CaseName(casename),Gravity(gravity)
  ,TimeMax(timemax),DtOut(dtout)
{
  ClassName="JDsMooredFloatings";
  MoorDynPlusReady=RestoreFairs=false;
  FairArrays=NodeArrays=false;
  FairNftm=LineCount=NodeCount=0;
  FairFtmNum=NULL;
  FairleadPos=NULL;
  FairleadVel=NULL;
  FairleadForce=NULL;
  NodePos=NULL;
  NodeVel=NULL;
  NodeIdB=NULL;
  Reset();
  MoorDynPlus_LogInit(Log);
}

//==============================================================================
/// Destructor
//==============================================================================
JDsMooredFloatings::~JDsMooredFloatings(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsMooredFloatings::Reset(){
  FileLines="";
  MdpDir="";
  DomPosMin=DomPosMax=TDouble3(0);
  StartTime=StartRamp=StartEnd=0;
  SvVtkLines=SvVtkMoorings=SvVtkNodes=SvCsvPoints=SvVtkPoints=SphFluidVel=false;
  MinKerSum=0;
  for(unsigned c=0;c<FtCount();c++)delete Floatings[c];
  Floatings.clear();
  if(MoorDynPlusReady){
    if(MoorDynPlus_LinesClose())Run_Exceptioon("Error releasing moorings in MoorDynPlus library.");
  }
  MoorDynPlusReady=false;
  FreeFairMemory();  //-Frees link data arrays.
  FreeNodeMemory();  //-Frees node data arrays.
  //SaveDataTime=NextTime=0;
  //LastTimeOk=-1;
}

//==============================================================================
/// Returns idx of floating with requested mkbound.
//==============================================================================
unsigned JDsMooredFloatings::GetFloatingByMkbound(word mkbound)const{
  unsigned c=0;
  for(c=0;c<FtCount() && Floatings[c]->FloatingMkBound!=mkbound;c++);
  return(c>=FtCount()? UINT_MAX: c);
}

//==============================================================================
/// Reads list of mooredfloatings in the XML node.
//==============================================================================
void JDsMooredFloatings::ReadXml(const JXml* sxml,TiXmlElement* lis){
  sxml->CheckElementNames(lis,true,"moordynplus moordyn start savevtk_lines savevtk_moorings savecsv_points savevtk_points savevtk_nodes reset_moorings sphfluidvel mooredfloatings");
  //-Loads configuration file for MoorDynPlus solver.
  if(sxml->CheckElementActive(lis,"moordyn")) Run_Exceptioon(fun::PrintStr("Option <moordyn> is deprecated, use <moordynplus> instead."));
  if(sxml->CheckElementActive(lis,"moordynplus")){
    FileLines=sxml->ReadElementStr(lis,"moordynplus","file",true);
    if(FileLines.empty()){
      FileLines=fun::StrReplace(FileLines,"[CaseName]",CaseName);
      MdpDir=AppInfo.GetDirOut()+"moordynplus_data";
      fun::Mkdir(MdpDir);
      MdpDir=MdpDir+"/";
      //IME//if(fun::CpyFile(DirData+FileLines,MdpDir+"lines.txt"))Run_ExceptioonFile("Error: File could not be created.",MdpDir+"lines.txt");
    }
  }
  //-Loads initial configuration.
  StartTime=sxml->ReadElementDouble(lis,"start","value",true,0);
  StartRamp=sxml->ReadElementDouble(lis,"start","ramptime",true,0);
  StartEnd=(StartRamp>0? StartTime+StartRamp: StartTime);
  //-Loads configuration to save VTK and CSV files.
  SvVtkLines=sxml->ReadElementBool(lis,"savevtk_lines","value",true,true);
  SvVtkMoorings=sxml->ReadElementBool(lis,"savevtk_moorings","value",true,true);
  SvVtkNodes=sxml->ReadElementBool(lis,"savevtk_nodes","value",true,true);
  SvCsvPoints=sxml->ReadElementBool(lis,"savecsv_points","value",true,true);
  SvVtkPoints=sxml->ReadElementBool(lis,"savevtk_points","value",true,false);
  RestoreFairs=sxml->ReadElementBool(lis,"reset_moorings","value",true,false);
  SphFluidVel=sxml->ReadElementBool(lis,"sphfluidvel","value",true,false);
  if(SphFluidVel && sxml->ExistsElement(lis,"sphfluidvel")){
    TiXmlElement* ele=lis->FirstChildElement("sphfluidvel");
    MinKerSum=sxml->GetAttributeFloat(ele,"minkersum",true,0);
    if(MinKerSum<0 || MinKerSum>1){
      Log->PrintfWarning("Attribute \'minkernelsum\' should be set between 0 and 1. Value \'minkernelsum=0\' will be used.");
      MinKerSum=0;
    }
  }
  //-Loads floatings with moorings.
  TiXmlElement* mlis=lis->FirstChildElement("mooredfloatings");
  if(mlis){
    TiXmlElement* ele=mlis->FirstChildElement("floating"); 
    while(ele){
      if(sxml->CheckElementActive(ele)){
        const word floatingmkbound=sxml->GetAttributeWord(ele,"mkbound");
        if(GetFloatingByMkbound(floatingmkbound)!=UINT_MAX)Run_Exceptioon(fun::PrintStr("Floating mkbound=%d is already configured.",floatingmkbound));
        JDsMooredFloating* mo=new JDsMooredFloating(floatingmkbound);
        Floatings.push_back(mo);
      }
      ele=ele->NextSiblingElement("floating");
    }
  }
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void JDsMooredFloatings::LoadXml(const JXml* sxml,const std::string& place){
  Reset();
  TiXmlNode* node=sxml->GetNodeSimple(place);
  if(!node)Run_Exceptioon(string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node))ReadXml(sxml,node->ToElement());
}

//==============================================================================
/// Asocia moorings con floatings y los reordena.
//==============================================================================
void JDsMooredFloatings::ConfigFloatings(unsigned ftcount
  ,const StFloatingData* ftdata)
{
  //-Ordena floatings amarrados segun MkBound de floating.
  const unsigned nftm=FtCount();
  for(unsigned c=0;c<nftm-1;c++)for(unsigned c2=c+1;c2<nftm;c2++)if(Floatings[c]->FloatingMkBound>Floatings[c2]->FloatingMkBound){
    JDsMooredFloating* mo=Floatings[c]; Floatings[c]=Floatings[c2]; Floatings[c2]=mo;
  }
  //-Asigna id general de floating y numero de floating amarrado.
  for(unsigned cfm=0;cfm<nftm;cfm++){
    JDsMooredFloating* mo=Floatings[cfm];
    unsigned cf;
    for(cf=0;cf<ftcount && ftdata[cf].mkbound!=mo->FloatingMkBound;cf++);
    if(cf>=ftcount)Run_Exceptioon("Floating body used in mooring not found.");
    mo->ConfigIds(cfm,cf);
  }
}

//==============================================================================
/// Common pre-configuration for MoorDynPlus.
//==============================================================================
void JDsMooredFloatings::PreInit(unsigned ftcount,const StFloatingData* ftdata
  ,tdouble3 domposmin,tdouble3 domposmax,StMdpConfig& cfg)
{
  DomPosMin=domposmin;
  DomPosMax=domposmax;

  //-Asocia moorings con floatings y los reordena.
  ConfigFloatings(ftcount,ftdata);

  cfg.nftm=FtCount();

  //-Checks errors.
  if(cfg.nftm<1)Run_Exceptioon("There are not moored floatings.");

  //-Prepares data to initialize moorings.
  cfg.ftmkb   =new unsigned[cfg.nftm];
  cfg.ftvellin=new tdouble3[cfg.nftm];
  cfg.ftvelang=new tdouble3[cfg.nftm];
  cfg.ftcenter=new tdouble3[cfg.nftm];
  cfg.ftangles=new tfloat3 [cfg.nftm];

  for(unsigned cfm=0;cfm<cfg.nftm;cfm++){
    const unsigned ftid=Floatings[cfm]->GetFtId();

    cfg.ftmkb   [cfm]=Floatings[cfm]->FloatingMkBound;
    cfg.ftvellin[cfm]=ToTDouble3(ftdata[ftid].fvel);
    cfg.ftvelang[cfm]=ToTDouble3(ftdata[ftid].fomega);

    if(ftdata[ftid].usefea){
      cfg.ftcenter[cfm]=TDouble3(0);
      cfg.ftangles[cfm]=TFloat3(0);
    }
    else{
      cfg.ftcenter[cfm]=ftdata[ftid].center;
      cfg.ftangles[cfm]=ftdata[ftid].angles;
    }
  }

  //-XML configuration.
  cfg.filexml=FileLines;
  cfg.nodexml="moordynplus";

  if(cfg.filexml.empty()){
    cfg.filexml=DirCase+CaseName+".xml";
    cfg.nodexml="case.execution.special.moorings.moordynplus";
  }

  //-Gravity checks.
  if(Gravity.z==0)Run_Exceptioon("Gravity.z equal to zero is not allowed.");

  if(Gravity.x || Gravity.y)
    Log->PrintfWarning("Gravity.x or Gravity.y are not zero but only gravity.z=%f is used for MoorDynPlus.",fabs(Gravity.z));
}

//==============================================================================
/// Common post-configuration for MoorDynPlus. Stores data from moorings.
//==============================================================================
void JDsMooredFloatings::PostInit(JDsFtForcePoints* forcepoints,StMdpConfig& cfg)
{
  //-Stores the setup.
  LineCount=MoorDynPlus_LinesCount();
  NodeCount=MoorDynPlus_SegsCount()+LineCount;
  MoorDynPlusReady=true;

  //-Free memory.
  cfg.Free();

  //-Adds link positions for each floating.
  for(unsigned cfm=0;cfm<cfg.nftm;cfm++){
    const unsigned ftid=Floatings[cfm]->GetFtId();
    const word     ftmkb=Floatings[cfm]->FloatingMkBound;
    const unsigned nfairleads=MoorDynPlus_FairsCount(cfm);

    for(unsigned ck=0;ck<nfairleads;ck++){
      const tdouble3 pos=MoorDynPlus_GetNodePosLink(cfm,ck);
      const word ptid=forcepoints->AddPoint(ftid,ftmkb,pos);
      Floatings[cfm]->AddFairlead(ck,pos,ptid);
    }
  }

  //-Configures savedata in JDsFtForcePoints object.
  forcepoints->SetSaveData(SvCsvPoints,SvVtkPoints);
}

//==============================================================================
/// Configures object.
//==============================================================================
void JDsMooredFloatings::Init(unsigned ftcount,const StFloatingData* ftdata
  ,JDsFtForcePoints* forcepoints,tdouble3 domposmin,tdouble3 domposmax)
{
  //-Pre-configuration for MoorDynPlus.
  StMdpConfig cfg;
  PreInit(ftcount,ftdata,domposmin,domposmax,cfg);

  //-Initializes moorings in MoorDynPlus library.
  if(MoorDynPlus_LinesInit(cfg.filexml,cfg.nodexml,MdpDir,cfg.nftm,cfg.ftmkb
    ,cfg.ftvellin,cfg.ftvelang,Gravity,TimeMax,DtOut,cfg.ftcenter,cfg.ftangles)){
    cfg.Free();
    Run_Exceptioon("Error initializing moorings in MoorDynPlus library.");
  }

  //-Common post-configuration for MoorDynPlus.
  PostInit(forcepoints,cfg);
}


//=============================================================================
/// Configures object with restart data.
//=============================================================================
void JDsMooredFloatings::LoadRestartState(unsigned ftcount,const StFloatingData* ftdata
  ,JDsFtForcePoints* forcepoints,tdouble3 domposmin,tdouble3 domposmax
  ,JBinaryData* restartdata)
{
  //-Pre-configuration for MoorDynPlus.
  StMdpConfig cfg;
  PreInit(ftcount,ftdata,domposmin,domposmax,cfg);
  
  //-Initializes moorings in MoorDynPlus library with restart data.
  if(MoorDynPlus_LinesInitRestart(cfg.filexml,cfg.nodexml,MdpDir,cfg.nftm
                                  ,cfg.ftmkb,Gravity,TimeMax,DtOut,restartdata)){
    cfg.Free();
    Run_Exceptioon("Error initializing moorings in MoorDynPlus library.");
  }
  //-Common post-configuration for MoorDynPlus.
  PostInit(forcepoints,cfg);
}

//==============================================================================
/// Saves MoorDynPlus state for restart.
//==============================================================================
void JDsMooredFloatings::SaveRestartState(JBinaryData* data)const{
  if(MoorDynPlus_SaveRestartState(data))
    Run_Exceptioon("Error saving MoorDynPlus restart state.");
}

//==============================================================================
/// Loads fairlead position and velocity arrays from ForcePoints.
//==============================================================================
void JDsMooredFloatings::LoadFairleadData(JDsFtForcePoints* forcepoints){
  for(unsigned cf=0;cf<FairNftm;cf++){
    const JDsMooredFloating* mo=Floatings[cf];
    const unsigned nfairs=FairFtmNum[cf];
    for(unsigned cfa=0;cfa<nfairs;cfa++){
      JDsMooredFloating::StLinkData fairlead=mo->GetFairlead(cfa);
      const word     ptid=fairlead.ptid;
      const word     ptidx=forcepoints->GetIdx(ptid);
      const tdouble3 pos=forcepoints->GetPos(ptidx);
      const tfloat3  vel=forcepoints->GetVel(ptidx);
      FairleadPos[cf][cfa][0]=pos.x;  FairleadPos[cf][cfa][1]=pos.y;  FairleadPos[cf][cfa][2]=pos.z;
      FairleadVel[cf][cfa][0]=vel.x;  FairleadVel[cf][cfa][1]=vel.y;  FairleadVel[cf][cfa][2]=vel.z;
    }
  }
}

//==============================================================================
/// Initializes MoorDynPlus fairleads with the final ForcePoints positions.
//==============================================================================
void JDsMooredFloatings::InitFairleadPos(JDsFtForcePoints* forcepoints){
  if(!RestoreFairs || !MoorDynPlusReady || !forcepoints)return;
  if(!FairArrays)AllocFairMemory();
  LoadFairleadData(forcepoints);
  if(MoorDynPlus_FairleadsInit(FairNftm,FairleadPos,FairleadVel))
    Run_Exceptioon("Error initializing fairlead positions in MoorDynPlus library.");
}

//==============================================================================
/// Shows moorings configuration.
//==============================================================================
void JDsMooredFloatings::VisuConfig(std::string txhead,std::string txfoot)const{
  if(!txhead.empty())Log->Print(txhead);
  Log->Printf("  Start...........: %g [s]  (ramp time: %g [s])",StartTime,StartRamp);
  Log->Printf("  Fluid-mooring...: %s",SphFluidVel?"Yes":"No");
  if (SphFluidVel)Log->Printf("    Min kernel....: %g", MinKerSum);
  Log->Printf("  Output directory: %s",MdpDir.c_str());
  for(unsigned cfm=0;cfm<FtCount();cfm++)Floatings[cfm]->VisuConfig();
  if(!txfoot.empty())Log->Print(txfoot);
}

//==============================================================================
/// Saves VTK with moorings full or only lines.
//==============================================================================
void JDsMooredFloatings::SaveVtkMoorings(unsigned numfile,bool svlines)const{
  JSpVtkShape ss;
  unsigned vpossize=0;
  tfloat3* vpos=NULL;
  const unsigned nlines=MoorDynPlus_LinesCount();
  for(unsigned cl=0;cl<nlines;cl++){
    const unsigned nodes=MoorDynPlus_SegsCount(cl)+1;
    if(nodes>vpossize){
      vpossize=nodes;
      vpos=fun::ResizeAlloc(vpos,0,vpossize);
    }
    for(unsigned cn=0;cn<nodes;cn++)vpos[cn]=ToTFloat3(MoorDynPlus_GetNodePos(cl,cn));
    for(unsigned cn=0;cn<nodes;){
      const unsigned pini=cn;
      while(cn+1<nodes && !MoorDynPlus_IsSegmentBroken(cl,cn))cn++;
      const unsigned count=cn-pini+1;
      if(count>=2)ss.AddLines(count,vpos+pini,word(cl));
      if(cn+1<nodes && MoorDynPlus_IsSegmentBroken(cl,cn))cn++;
      else break;
    }
    if(svlines)ss.AddPoints(nodes,vpos,word(cl));
    const float dist=(nodes>=2? fgeo::PointsDist(vpos[0],vpos[1])/10: 1);
    if(!svlines)for(unsigned cn=0;cn<nodes;cn++)ss.AddSphere(vpos[cn],dist,word(cl));
  }
  delete[] vpos; vpos=NULL;
  //-Genera fichero VTK.
  if(svlines){
    Log->AddFileInfo(AppInfo.GetDirOut()+"MooringsVtk/MooringsLines_????.vtk","Saves VTK file with moorings.");
    const string file=AppInfo.GetDirOut()+fun::FileNameSec("MooringsVtk/MooringsLines.vtk",numfile);
    ss.SaveVtk(file,"Line");
  }
  else{
    Log->AddFileInfo(AppInfo.GetDirOut()+"MooringsVtk/Moorings_????.vtk","Saves VTK file with moorings.");
    const string file=AppInfo.GetDirOut()+fun::FileNameSec("MooringsVtk/Moorings.vtk",numfile);
    ss.SaveVtk(file,"Line");
  }
}

//==============================================================================
/// Saves VTK with moorings with node data.
//==============================================================================
void JDsMooredFloatings::SaveVtkNodes(unsigned numfile)const{
  JSpVtkData ss;

  const unsigned nlines=MoorDynPlus_LinesCount();
  std::vector<unsigned> nodesline;
  unsigned nodestot=0;
  for(unsigned cl=0;cl<nlines;cl++){
    const unsigned nnodes=MoorDynPlus_SegsCount(cl)+1;
    for(unsigned cn=0;cn<nnodes;){
      const unsigned pini=cn;
      while(cn+1<nnodes && !MoorDynPlus_IsSegmentBroken(cl,cn))cn++;
      nodesline.push_back(cn-pini+1);
      if(cn+1<nnodes && MoorDynPlus_IsSegmentBroken(cl,cn))cn++;
      else break;
    }
    nodestot+=nnodes;
  }

  JDataArrays anodes;
  tfloat3*  pos =anodes.CreateArrayPtrFloat3("Pos",nodestot);
  int*      line=anodes.CreateArrayPtrInt   ("Line",nodestot);
  unsigned* node=anodes.CreateArrayPtrUint  ("Node",nodestot);
  tfloat3*  vel =anodes.CreateArrayPtrFloat3("Velocity",nodestot);
  double*   ten =anodes.CreateArrayPtrDouble("Tension",nodestot);
  double*   str =anodes.CreateArrayPtrDouble("StrainRate",nodestot);
  tfloat3*  fnet=anodes.CreateArrayPtrFloat3("Force",nodestot);
  tfloat3*  fvel=anodes.CreateArrayPtrFloat3("FluidVel",nodestot);
  tfloat3*  fbend=anodes.CreateArrayPtrFloat3("BendingForce",nodestot);

  //-Almacena datos de cada nodo
  unsigned cnode=0;
  for(unsigned cl=0;cl<nlines;cl++){
    const unsigned nodes=MoorDynPlus_SegsCount(cl)+1;
    for(unsigned cn=0;cn<nodes;cn++){
      pos [cnode]=ToTFloat3(MoorDynPlus_GetNodePos(cl,cn));      
      line[cnode]=cl;
      node[cnode]=cn;
      vel [cnode]=ToTFloat3(MoorDynPlus_GetNodeVel(cl,cn));
      ten [cnode]=MoorDynPlus_GetNodeTen(cl,cn);
      str [cnode]=MoorDynPlus_GetNodeStrain(cl,cn);
      fnet[cnode]=ToTFloat3(MoorDynPlus_GetNodeForce(cl,cn));
      fvel[cnode]=ToTFloat3(MoorDynPlus_GetNodeFluidVel(cl,cn));
      fbend[cnode]=ToTFloat3(MoorDynPlus_GetNodeBendingForce(cl,cn));
      cnode++;
    }
  }
  
  //-Genera fichero VTK.
  Log->AddFileInfo(AppInfo.GetDirOut()+"MooringsVtk/MooringsNodes_????.vtk","Saves VTK file with mooring nodes.");
  const string files=AppInfo.GetDirOut()+"MooringsVtk/MooringsNodes.vtk";
  ss.SaveVtkLines(fun::FileNameSec(files,numfile),anodes,"Pos",&nodesline,NULL);
}

//==============================================================================
/// Saves data of moorings.
//==============================================================================
void JDsMooredFloatings::SaveData(unsigned numfile)const{
  if(SvVtkLines)   SaveVtkMoorings(numfile,true); 
  if(SvVtkMoorings)SaveVtkMoorings(numfile,false);
  if(SvVtkNodes)   SaveVtkNodes   (numfile);
}

//==============================================================================
/// Allocates memory for fairlead link data.
//==============================================================================
void JDsMooredFloatings::AllocFairMemory(){
  if(FairArrays)FreeFairMemory();
  FairNftm=FtCount();
  if(FairNftm){
    FairFtmNum   =new unsigned[FairNftm];
    FairleadPos  =new double**[FairNftm];
    FairleadVel  =new double**[FairNftm];
    FairleadForce=new double**[FairNftm];
    for(unsigned cf=0;cf<FairNftm;cf++){
      const JDsMooredFloating* mo=Floatings[cf];
      const unsigned nfairs=mo->FairCount();
      FairFtmNum   [cf]=nfairs;
      if(nfairs){
        FairleadPos  [cf]=new double*[nfairs];
        FairleadVel  [cf]=new double*[nfairs];
        FairleadForce[cf]=new double*[nfairs];
        for(unsigned cfa=0;cfa<nfairs;cfa++){
          FairleadPos  [cf][cfa]=new double[3];
          FairleadVel  [cf][cfa]=new double[3];
          FairleadForce[cf][cfa]=new double[3];
        }
      }
    }
  }
  FairArrays=true;
}
//==============================================================================
/// Allocates memory for node data.
//==============================================================================
void JDsMooredFloatings::AllocNodeMemory(){
  if(NodeArrays)FreeNodeMemory();
  //-Prepare data
  if(LineCount && NodeCount){
    try{
        //-Allocates memory for moving and floating particles.
        NodePos=new tdouble3[NodeCount];
        NodeVel=new tfloat3 [NodeCount];
        NodeIdB=new unsigned[LineCount];
        memset(NodePos,0,NodeCount*sizeof(tdouble3));
        memset(NodeVel,0,NodeCount*sizeof(tfloat3 ));
        memset(NodeIdB,0,LineCount*sizeof(unsigned));
    }catch(const std::bad_alloc){
      Run_Exceptioon("Could not allocate the requested memory.");
    }
    NodeArrays=true;
  }
}

//==============================================================================
/// Frees memory for fairlead link data.
//==============================================================================
void JDsMooredFloatings::FreeFairMemory(){
  for(unsigned cf=0;cf<FairNftm;cf++){
    const unsigned nfairs=FairFtmNum[cf];
    for(unsigned cfa=0;cfa<nfairs;cfa++){
      delete[] FairleadPos  [cf][cfa];  FairleadPos  [cf][cfa]=NULL;
      delete[] FairleadVel  [cf][cfa];  FairleadVel  [cf][cfa]=NULL;
      delete[] FairleadForce[cf][cfa];  FairleadForce[cf][cfa]=NULL;
    }
    delete[] FairleadPos  [cf];  FairleadPos  [cf]=NULL;
    delete[] FairleadVel  [cf];  FairleadVel  [cf]=NULL;
    delete[] FairleadForce[cf];  FairleadForce[cf]=NULL;
  }
  delete[] FairFtmNum;     FairFtmNum   =NULL;
  delete[] FairleadPos;    FairleadPos  =NULL;
  delete[] FairleadVel;    FairleadVel  =NULL;
  delete[] FairleadForce;  FairleadForce=NULL;
  FairArrays=false;
  FairNftm=0;
}

//==============================================================================
/// Frees memory for node data.
//==============================================================================
void JDsMooredFloatings::FreeNodeMemory(){
  delete[] NodePos; NodePos=NULL;
  delete[] NodeVel; NodeVel=NULL;
  delete[] NodeIdB; NodeIdB=NULL;
  NodeArrays=false;
}

//==============================================================================
/// Prepares the arrays to store node data.
//==============================================================================
void JDsMooredFloatings::PrepareData()
{  
  //-Stores the positions and node ids in the arrays
  unsigned nodestot=0,ncount=0;
  for(unsigned cl=0;cl<LineCount;cl++){
    std::vector<tdouble3> vpos=MoorDynPlus_GetNodePos(cl);
    std::copy(vpos.begin(),vpos.end(),NodePos+ncount);
    NodeIdB[cl]=ncount;
    ncount+=MoorDynPlus_SegsCount(cl)+1;
  }
}

//==============================================================================
/// Transfers fluid velocity to MoorDynPlus.
//==============================================================================
void JDsMooredFloatings::TransferData()
{
  //-Transfers data to MoorDynPlus
  unsigned nini,nend;
  for(unsigned cl=0;cl<LineCount;cl++){
    std::vector<tdouble3> vvel;
    nini=NodeIdB[cl];
    nend=nini+MoorDynPlus_SegsCount(cl)+1;
    for(unsigned cn=nini;cn<nend;cn++)vvel.push_back(ToTDouble3(NodeVel[cn]));
    MoorDynPlus_SetFluidVel(cl,vvel);
  }
}

//==============================================================================
/// Calcula acelaracion y momento angular para aplicar al floating.
//==============================================================================
void JDsMooredFloatings::ComputeForces(unsigned nstep,double timestep,double dt
  ,JDsFtForcePoints* forcepoints)
{
  //Log->Printf("Moorings> timestep:%f",timestep);
  //-Allocates memory for fairlead link data.
  if(!FairArrays)AllocFairMemory();
  //-Loads position and velocity data for MoorDynPlus calculation.
  LoadFairleadData(forcepoints);

  //-Computes forces on lines.
  if(MoorDynPlus_FairleadsCalc(FairNftm,FairleadPos,FairleadVel,FairleadForce,timestep,dt))
    Run_Exceptioon("Error calculating forces by MoorDynPlus.");
  
  //-Computes ramp factor according start configuration.
  double framp=1.;
  if(timestep<StartEnd){
    framp=(timestep<StartTime || StartRamp==0? 0.: 1.-(StartEnd-timestep)/StartRamp);
    framp=framp*framp;
  }

  //-Updates forces in JDsFtForcePoints object.
  for(unsigned cf=0;cf<FairNftm;cf++){
    const JDsMooredFloating* mo=Floatings[cf];
    const unsigned nfairs=FairFtmNum[cf];
    for(unsigned cfa=0;cfa<nfairs;cfa++){
      const word ptid=mo->GetFairlead(cfa).ptid;
      const word ptidx=forcepoints->GetIdx(ptid);
      tfloat3 force=ToTFloat3(TDouble3(FairleadForce[cf][cfa][0],FairleadForce[cf][cfa][1],FairleadForce[cf][cfa][2]));
      if(timestep<StartEnd)force=force*float(framp);
      forcepoints->SetForce(ptidx,force);
    }
  }
}

//==============================================================================
/// Calcula acelaracion y momento angular para aplicar al floating (on CPU).
//==============================================================================
void JDsMooredFloatings::ComputeForcesCpu(unsigned nstep,double timestep,double dt
  ,const tdouble3* pos,const typecode* code,const tfloat4* velrho,const StCteSph& csp
  ,const StDivDataCpu& dvd,JDsFtForcePoints* forcepoints)
{
  if(SphFluidVel){
    //-Prepare data
    if(!NodeArrays)AllocNodeMemory();
    PrepareData();
    //-Computes SPH interaction
    switch(csp.tkernel){
      case KERNEL_Cubic:    //Kernel Wendland is used since Cubic is not available.
      case KERNEL_Wendland: ComputeVelCpu<KERNEL_Wendland>(pos,code,velrho,csp,dvd,NodeCount,NodePos,NodeVel);break;
      default: Run_Exceptioon("Kernel unknown.");
    }
    //-Visualisation for debug
    //for(unsigned cn=0;cn<nnodes;cn++)printf(" [%d]->pos:%s vel:%s\n",cn,fun::Double3gStr(npos[cn]).c_str(),fun::Float3gStr(nvel[cn]).c_str());
    TransferData();
  }
  //-Computes forces
  ComputeForces(nstep,timestep,dt,forcepoints);
}

//==============================================================================
/// Calcula acelaracion y momento angular para aplicar al floating (on CPU).
//==============================================================================
void JDsMooredFloatings::ComputeForcesCpu(unsigned nstep,double timestep
  ,double dt,JDsFtForcePoints* forcepoints)
{
  if(SphFluidVel)Run_Exceptioon("Error: SphFluidVel option is enabled.");
  //-Computes forces.
  ComputeForces(nstep,timestep,dt,forcepoints);
}

//==============================================================================
/// Calculates velocity at indicated points (on CPU).
//==============================================================================
template<TpKernel tker> void JDsMooredFloatings::ComputeVelCpu(const tdouble3* pos
  ,const typecode* code,const tfloat4* velrho,const StCteSph& csp,const StDivDataCpu& dvd
  ,unsigned ncount,const tdouble3* npos,tfloat3* nvel)
{
  for(unsigned cn=0;cn<ncount;cn++){
    //-Start measure.
    const tdouble3 ptpos=npos[cn];
    //-Check if the point is in the domain
    const bool ptout=(ptpos.x!=ptpos.x || ptpos.y!=ptpos.y || ptpos.z!=ptpos.z || 
                      ptpos.x<DomPosMin.x  || ptpos.y<DomPosMin.y  || ptpos.z<DomPosMin.z || 
                      ptpos.x>=DomPosMax.x || ptpos.y>=DomPosMax.y || ptpos.z>=DomPosMax.z);
    if(!ptout){
      //-Auxiliary variables.
      double sumwab=0;
      tdouble3 sumvel=TDouble3(0);
      //-Search for fluid neighbours in adjacent cells.
      const StNgSearch ngs=nsearch::Init(ptpos,false,dvd);
      for(int z=ngs.zini;z<ngs.zfin;z++)for(int y=ngs.yini;y<ngs.yfin;y++){
        const tuint2 pif=nsearch::ParticleRange(y,z,ngs,dvd);
        for(unsigned p2=pif.x;p2<pif.y;p2++){
          const float rr2=nsearch::Distance2(ptpos,pos[p2]);
          //-Interaction with real neighbouring particles.
          if(rr2<=csp.kernelsize2 && rr2>=ALMOSTZERO && CODE_IsFluid(code[p2])){
            float wab=fsph::GetKernel_Wab<tker>(csp,rr2);
            const tfloat4 velrho2=velrho[p2];
            wab*=csp.massfluid/velrho2.w;
            sumwab+=wab;
            sumvel.x+=wab*velrho2.x;
            sumvel.y+=wab*velrho2.y;
            sumvel.z+=wab*velrho2.z;
          }
        }
      }
      //-Applies velocity correction.
      if(sumwab<double(MinKerSum))sumvel=TDouble3(0);

      //-Stores result. | Guarda resultado.
      nvel[cn]=ToTFloat3(sumvel);
    }
  }
}

#ifdef _WITHGPU
//==============================================================================
/// Calcula acelaracion y momento angular para aplicar al floating (on GPU).
//==============================================================================
void JDsMooredFloatings::ComputeForcesGpu(unsigned nstep,double timestep,double dt
  ,const double2* posxy,const double* posz,const typecode* code,const float4* velrho
  ,const StCteSph& csp,const StDivDataGpu& dvd,JDsFtForcePoints* forcepoints)
{
  if(SphFluidVel){
    //-Prepare data
    if(!NodeArrays)AllocNodeMemory();
    PrepareData();
    //-Computes SPH interaction
    switch(csp.tkernel){
      case KERNEL_Cubic:    //Kernel Wendland is used since Cubic is not available.
      case KERNEL_Wendland: ComputeVelGpu<KERNEL_Wendland>(posxy,posz,code,velrho,csp,dvd,NodeCount,NodePos,NodeVel);break;
      default: Run_Exceptioon("Kernel unknown.");
    }
    //-Visualisation for debug
    //for(unsigned cn=0;cn<nnodes;cn++)printf(" [%d]->pos:%s vel:%s\n",cn,fun::Double3gStr(npos[cn]).c_str(),fun::Float3gStr(nvel[cn]).c_str());
    TransferData();
  }
  //-Computes forces
  ComputeForces(nstep,timestep,dt,forcepoints);
}

//==============================================================================
/// Calculates velocity at indicated points (on GPU).
//==============================================================================
template<TpKernel tker> void JDsMooredFloatings::ComputeVelGpu(const double2* posxy
  ,const double* posz,const typecode* code,const float4* velrho,const StCteSph& csp
  ,const StDivDataGpu& dvd,unsigned ncount,const tdouble3* npos,tfloat3* nvel)
{
  //-Prepare data
  double3* nposg; ///<Array with node positions
  float3* nvelg;  ///<Array to store node velocities
  const size_t spos=fcuda::Malloc(&nposg,ncount);
  const size_t svel=fcuda::Malloc(&nvelg,ncount);
  cudaMemcpy(nposg,npos,spos,cudaMemcpyHostToDevice);
  cudaMemcpy(nvelg,nvel,svel,cudaMemcpyHostToDevice);
 
  //-Computes the interaction
  cusph::Interaction_PointVel(csp,dvd,Double3(DomPosMin),Double3(DomPosMax),MinKerSum
                             ,posxy,posz,code,velrho,ncount,nposg,nvelg);
  //Check_CudaErroor("Failed in velocity calculation.");
  cudaMemcpy(nvel,nvelg,svel,cudaMemcpyDeviceToHost);

  //-Frees memory
  cudaFree(nposg);
  cudaFree(nvelg);
}
#endif // _WITHGPU
