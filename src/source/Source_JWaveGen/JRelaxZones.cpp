/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 
 
 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

#include "JRelaxZones.h"
#include "JRelaxZone.h"
#include "JRelaxZoneExternal.h"
#include "JRelaxZoneUniform.h"
#include "JRelaxZoneMeshdata.h"
#include "JRelaxZoneDrift.h"
#include "JWaveRegular.h"
#include "JLog2.h"
#include "JXml.h"
#include "Functions.h"
#include "FunctionsMath.h"
#include "JTimer.h"
#include "JAppInfo.h"
#include "JSpVtkShape.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <fstream>


using namespace std;

//##############################################################################
//# JRelaxZones
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZones::JRelaxZones(bool useomp,bool usegpu,JLog2 *log,std::string appname
  ,std::string dirdata,bool withfloatings,unsigned fluidbeginidp,tdouble3 gravity3)
  :UseOmp(useomp),UseGpu(usegpu),Log(log),AppName(appname),DirData(dirdata)
  ,WithFloatings(withfloatings),FluidBeginIdp(fluidbeginidp)
  ,Gravity(fabs(fabs(gravity3.z)-9.81)<0.000001? 9.81: fabs(gravity3.z)) //-Maintains compatibility with previous fixed value 9.81 (until v4.4.057).
{
  ClassName="JRelaxZones";
  //if(gravity.x || gravity.y || fabs(JWaveRegular::Gravity+gravity.z)>0.0001)Run_Exceptioon("Grvity value is invalid, it must be (0,0,-9.81).");
  if(gravity3.x || gravity3.y)log->PrintfWarning("Gravity.x or Gravity.y are not zero but only gravity.z=%f is used for RZ wave generation.",Gravity);
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JRelaxZones::~JRelaxZones(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZones::Reset(){
  for(unsigned c=0;c<unsigned(List.size());c++)delete List[c];
  List.clear();
  for(unsigned c=0;c<unsigned(ListExternal.size());c++)delete ListExternal[c];
  ListExternal.clear();
  for(unsigned c=0;c<unsigned(ListUniform.size());c++)delete ListUniform[c];
  ListUniform.clear();
  for(unsigned c=0;c<unsigned(ListMeshdata.size());c++)delete ListMeshdata[c];
  ListMeshdata.clear();
  UseMeshdata=false;
}

//==============================================================================
/// Reads parameters in the XML node for <rzwaves_regular> or <rzwaves_spectrum>.
//==============================================================================
void JRelaxZones::ReadXml_RelaxZone(bool wavereg,const JXml *sxml,TiXmlElement* ele){
  TpWaves wavetype=(wavereg? WAVE_Regular: WAVE_Spectrum);
  //-Parametros de generales.
  word waveorder=(word)sxml->ReadElementUnsigned(ele,"waveorder","value",true,1);
  bool wave2ndorder=false;
  if(waveorder==1)wave2ndorder=false;
  else if(waveorder==2)wave2ndorder=true;
  else Run_Exceptioon("Wave order value is invalid.");
  if(!wavereg && waveorder!=1)Run_Exceptioon(
    "Only 1st order wave generation is not supported by RZ for irregular waves (<rzwaves_spectrum>).");
  //-More details on 2nd order in JRelaxZoneSpectrum::InitBasic(...).
  double start=sxml->ReadElementDouble(ele,"start","value",true,0);
  double duration=sxml->ReadElementDouble(ele,"duration","value",true,0);
  double depth=sxml->ReadElementDouble(ele,"depth","value");
  double swl=sxml->ReadElementDouble(ele,"swl","value");
  tdouble3 center=sxml->ReadElementDouble3(ele,"center");
  float width=sxml->ReadElementFloat(ele,"width","value");
  tdouble3 motiondir=TDouble3(1,0,0); //sxml->ReadElementDouble3(ele,"motiondir"); //-Todavia no se aplica.
  tfloat3 coefdir=(sxml->ExistsElement(ele,"coefdir")? sxml->ReadElementFloat3(ele,"coefdir"): TFloat3(1,0,0));
  float coefdt=sxml->ReadElementFloat(ele,"coefdt","value",true,1000);
  bool subdrift=sxml->ReadElementBool(ele,"subdrift","value",true,false);
  //-Check and read function coefficients.
  const float funa=sxml->ReadElementFloat(ele,"function","psi",true,0);
  const float funb=sxml->ReadElementFloat(ele,"function","beta",true,0);
  if((funa==0 && funb!=0) || (funa!=0 && funb==0))Run_ExceptioonFile("Error reading xml - Attribute \'psi\' or \'beta\' is missing.",sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"function",false)));
  const float funalpha=sxml->ReadElementFloat(ele,"function","psi",true,0.9f);
  const float funbeta=sxml->ReadElementFloat(ele,"function","beta",true,1.f);
  //-Read drift configuration.
  const float driftcorrection=sxml->ReadElementFloat(ele,"driftcorrection","value",true,0);
  //-Creating regular waves.
  if(wavetype==WAVE_Regular){
    sxml->CheckElementNames(ele,true,"waveorder start duration depth swl center width coefdir coefdt function driftcorrection waveheight waveperiod phase ramp savemotion");
    double waveheight=sxml->ReadElementDouble(ele,"waveheight","value");
    double waveperiod=sxml->ReadElementDouble(ele,"waveperiod","value");
    double phase=sxml->ReadElementDouble(ele,"phase","value",true,0)*PI;
    double ramp=sxml->ReadElementDouble(ele,"ramp","value",true,0)*waveperiod;
    StWvSaveMotion svmotion;
    svmotion.ttime=waveperiod*2+ramp;
    svmotion.dt=waveperiod/20;
    svmotion.xpos=0;
    if(sxml->ExistsElement(ele,"savemotion")){
      svmotion.ttime=waveperiod*sxml->ReadElementUnsigned(ele,"savemotion","periods");
      unsigned periodsteps=sxml->ReadElementUnsigned(ele,"savemotion","periodsteps");
      if(!periodsteps)periodsteps=1;
      svmotion.dt=waveperiod/periodsteps;
      svmotion.xpos=sxml->ReadElementDouble(ele,"savemotion","xpos",true,0);
      svmotion.zpos=sxml->ReadElementDouble(ele,"savemotion","zpos",true,DBL_MAX);
    }
    const word id=word(GetCount());
    JRelaxZoneDrift *driftobj=(driftcorrection>0? new JRelaxZoneDrift(Log,id,JRelaxZoneDrift::DRIFT_Regular,Gravity,depth,driftcorrection,0): NULL);
    JRelaxZone *wf=new JRelaxZoneRegular(UseGpu,Log,id,FluidBeginIdp,wavetype,wave2ndorder
      ,Gravity,depth,swl,ramp,start,duration
      ,center,width,motiondir,driftobj,coefdir,coefdt
      ,funalpha,funbeta,waveheight,waveperiod,phase,svmotion);
    List.push_back(wf);
    SaveDomainVtk(fun::PrintStr("CfgRZ_RegDomain%d.vtk",id),center,width,swl,depth);
  }
  //-Creating irregular waves.
  if(wavetype==WAVE_Spectrum){
    sxml->CheckElementNames(ele,true,"waveorder start duration depth swl center width coefdir coefdt function driftcorrection spectrum discretization waveheight waveperiod peakcoef waves randomseed serieini ramptime savemotion saveserie saveseriewaves calcserielength");
    string spec=sxml->ReadElementStr(ele,"spectrum","value");
    if(spec!="jonswap" && spec!="pierson-moskowitz")sxml->ErrReadElement(ele,"spectrum",false);
    bool jonswap=(spec=="jonswap");
    string disc=sxml->ReadElementStr(ele,"discretization","value",true,"stretched");
    TpDiscret discret;
    if(disc=="regular")discret=DISCRET_Regular;
    else if(disc=="random")discret=DISCRET_Random;
    else if(disc=="stretched")discret=DISCRET_Stretched;
    else if(disc=="cosstretched")discret=DISCRET_CosStretched;
    else sxml->ErrReadElement(ele,"discretization",false);
    double waveheights=sxml->ReadElementDouble(ele,"waveheight","value");
    double waveperiodp=sxml->ReadElementDouble(ele,"waveperiod","value");
    double peakcoef=sxml->ReadElementDouble(ele,"peakcoef","value",true,3.3);
    unsigned wavescount=sxml->ReadElementUnsigned(ele,"waves","value",true,50);
    unsigned randomseed=sxml->ReadElementUnsigned(ele,"randomseed","value");
    double serieini=sxml->ReadElementDouble(ele,"serieini","value",true,0);
    double ramp=sxml->ReadElementDouble(ele,"ramptime","value",true,0);
    StWvSaveMotion svmotion;
    svmotion.ttime=waveperiodp*4+ramp;
    svmotion.dt=waveperiodp/20;
    svmotion.ttime=0;
    svmotion.dt=0;
    svmotion.xpos=0;
    if(sxml->ExistsElement(ele,"savemotion")){
      svmotion.ttime=sxml->ReadElementDouble(ele,"savemotion","time");
      svmotion.dt=sxml->ReadElementDouble(ele,"savemotion","timedt");
      svmotion.xpos=sxml->ReadElementDouble(ele,"savemotion","xpos",true,0);
      svmotion.zpos=sxml->ReadElementDouble(ele,"savemotion","zpos",true,DBL_MAX);
    }
    StWvSaveSerie svserie;
    svserie.tmin=0;
    svserie.tmax=0;
    svserie.dt=0;
    svserie.xpos=0;
    if(sxml->ExistsElement(ele,"saveserie")){
      svserie.tmin=sxml->ReadElementDouble(ele,"saveserie","timemin");
      svserie.tmax=sxml->ReadElementDouble(ele,"saveserie","timemax");
      svserie.dt=sxml->ReadElementDouble(ele,"saveserie","timedt");
      svserie.xpos=sxml->ReadElementDouble(ele,"saveserie","xpos",true,0);
    }
    StWvSaveSerieWaves svseriewaves;
    svseriewaves.tmin=0;
    svseriewaves.tmax=0;
    svseriewaves.xpos=0;
    if(sxml->ExistsElement(ele,"saveseriewaves")){
      svseriewaves.tmin=sxml->ReadElementDouble(ele,"saveseriewaves","timemin");
      svseriewaves.tmax=sxml->ReadElementDouble(ele,"saveseriewaves","timemax");
      svseriewaves.xpos=sxml->ReadElementDouble(ele,"saveseriewaves","xpos",true,0);
    }
    double calcserielength=sxml->ReadElementDouble(ele,"calcserielength","timemax",true,0);
    const word id=word(GetCount());
    JRelaxZoneDrift *driftobj=(driftcorrection>0? new JRelaxZoneDrift(Log,id,JRelaxZoneDrift::DRIFT_Irregular,Gravity,depth,driftcorrection,0): NULL);
    JRelaxZone *wf=new JRelaxZoneSpectrum(UseOmp,UseGpu,Log,id,FluidBeginIdp,wavetype,wave2ndorder
      ,Gravity,depth,swl,ramp,start,duration
      ,center,width,motiondir
      ,driftobj
      ,coefdir,coefdt
      ,funalpha,funbeta
      ,jonswap,peakcoef,discret,waveheights,waveperiodp
      ,wavescount,randomseed,serieini
      ,svmotion,svserie,svseriewaves,calcserielength);
    List.push_back(wf);
    SaveDomainVtk(fun::PrintStr("CfgRZ_IrregDomain%d.vtk",id),center,width,swl,depth);
  }
}

//==============================================================================
/// Reads parameters in the XML node for <rzwaves_external_1d>.
//==============================================================================
void JRelaxZones::ReadXml_RelaxZoneExternal(bool onedim,const JXml *sxml,TiXmlElement* ele){
  //-Comprueba parametros en XML.
  sxml->CheckElementNames(ele,true,"start duration depth swl filesvel filesvelx filesvely usevelz movedata dpz smooth center width coefdir coefdt function driftcorrection driftinitialramp");
  //-Parametros de generales.
  double start=sxml->ReadElementDouble(ele,"start","value",true,0);
  double duration=sxml->ReadElementDouble(ele,"duration","value",true,0);
  tdouble3 motiondir=TDouble3(1,0,0); //sxml->ReadElementDouble3(ele,"motiondir"); //-Todavia no se aplica.
  bool subdrift=sxml->ReadElementBool(ele,"subdrift","value",true,false);
  tdouble3 center=sxml->ReadElementDouble3(ele,"center");
  float width=sxml->ReadElementFloat(ele,"width","value");
  tfloat3 coefdir=(sxml->ExistsElement(ele,"coefdir")? sxml->ReadElementFloat3(ele,"coefdir"): TFloat3(1,0,0));
  float coefdt=sxml->ReadElementFloat(ele,"coefdt","value",true,1000);
  string filesvel=sxml->ReadElementStr(ele,"filesvel","value");
  unsigned inix=sxml->ReadElementUnsigned(ele,"filesvelx","initial");
  unsigned nx=sxml->ReadElementUnsigned(ele,"filesvelx","count");
  unsigned iniy=sxml->ReadElementUnsigned(ele,"filesvely","initial",true,0);
  unsigned ny=sxml->ReadElementUnsigned(ele,"filesvely","count",true,1);
  if(ny>1 && onedim)Run_Exceptioon("Number of files in Y is invalid for simulation 1D.");
  bool usevelz=sxml->ReadElementBool(ele,"usevelz","value",true,false);
  tdouble3 movedata=sxml->ReadElementDouble3(ele,"movedata");
  double xmldpz=sxml->ReadElementDouble(ele,"dpz","valuedp",true,2);
  unsigned smooth=sxml->ReadElementUnsigned(ele,"smooth","value",true);
  //-Check and read function coefficients.
  const float funa=sxml->ReadElementFloat(ele,"function","psi",true,0);
  const float funb=sxml->ReadElementFloat(ele,"function","beta",true,0);
  if((funa==0 && funb!=0) || (funa!=0 && funb==0))Run_ExceptioonFile("Error reading xml - Attribute \'psi\' or \'beta\' is missing.",sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"function",false)));
  const float funalpha=sxml->ReadElementFloat(ele,"function","psi",true,0.9f);
  const float funbeta=sxml->ReadElementFloat(ele,"function","beta",true,1.f);
  //-Read drift configuration.
  const word id=word(GetCountExternal());
  const float driftcorrection=sxml->ReadElementFloat(ele,"driftcorrection","value",true,0);
  const float driftiniramp=sxml->ReadElementFloat(ele,"driftinitialramp","value",true,0);
  double depth=(driftcorrection>0? sxml->ReadElementDouble(ele,"depth","value"): 0);
  double swl=(driftcorrection>0? sxml->ReadElementDouble(ele,"swl","value"): 0);
  JRelaxZoneDrift *driftobj=(driftcorrection>0? new JRelaxZoneDrift(Log,id,JRelaxZoneDrift::DRIFT_IrregularExternal,Gravity,depth,driftcorrection,driftiniramp): NULL);
  //-Creating waves from external velocity data (SWASH).
  JRelaxZoneExternal *wf=new JRelaxZoneExternal(UseGpu,Log,id,FluidBeginIdp,start,duration,depth,swl,center,width,motiondir,driftobj,coefdir,coefdt,funalpha,funbeta,filesvel,inix,nx,iniy,ny,usevelz,movedata,xmldpz,smooth);
  ListExternal.push_back(wf);
  SaveDomainVtk(fun::PrintStr("CfgRZ_ExtDomain%d.vtk",id),center,width,swl,depth);
}

//==============================================================================
/// Reads parameters in the XML node for <rz_uniform> or <rzwaves_uniform>.
//==============================================================================
void JRelaxZones::ReadXml_RelaxZoneUniform(const JXml *sxml,TiXmlElement* ele){
  //-Comprueba parametros en XML.
  sxml->CheckElementNames(ele,true,"start duration domainbox velocity velocitytimes coefdt function");
  //-Parametros de generales.
  double start=sxml->ReadElementDouble(ele,"start","value",true,0);
  double duration=sxml->ReadElementDouble(ele,"duration","value",true,0);
  float coefdt=sxml->ReadElementFloat(ele,"coefdt","value",true,1000);
  //-Check and read function coefficients.
  const float funa=sxml->ReadElementFloat(ele,"function","psi",true,0);
  const float funb=sxml->ReadElementFloat(ele,"function","beta",true,0);
  if((funa==0 && funb!=0) || (funa!=0 && funb==0))Run_ExceptioonFile("Error reading xml - Attribute \'psi\' or \'beta\' is missing.",sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"function",false)));
  const float funalpha=sxml->ReadElementFloat(ele,"function","psi",true,0.9f);
  const float funbeta=sxml->ReadElementFloat(ele,"function","beta",true,1.f);
  //-Creating uniform velocity application.
  const word id=word(GetCountUniform());
  JRelaxZoneUniform *wf=new JRelaxZoneUniform(UseGpu,Log,id,FluidBeginIdp,start,duration,coefdt,funalpha,funbeta,sxml,ele);
  ListUniform.push_back(wf);
//  wf->SaveDomainVtk(fun::PrintStr("CfgRZ_UniformDomain%d.vtk",id));
}

//==============================================================================
/// Reads parameters in the XML node for <rz_meshdata>.
//==============================================================================
void JRelaxZones::ReadXml_RelaxZoneMeshdata(const JXml *sxml,TiXmlElement* ele){
  //-Comprueba parametros en XML.
  sxml->CheckElementNames(ele,true,"start duration domainbox meshdata coefdt function");
  //-Parametros de generales.
  double start=sxml->ReadElementDouble(ele,"start","value",true,0);
  double duration=sxml->ReadElementDouble(ele,"duration","value",true,0);
  float coefdt=sxml->ReadElementFloat(ele,"coefdt","value",true,1000);
  //-Check and read function coefficients.
  const float funa=sxml->ReadElementFloat(ele,"function","psi",true,0);
  const float funb=sxml->ReadElementFloat(ele,"function","beta",true,0);
  if((funa==0 && funb!=0) || (funa!=0 && funb==0))
    Run_ExceptioonFile("Error reading xml - Attribute \'psi\' or \'beta\' is missing.",sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"function",false)));
  const float funalpha=sxml->ReadElementFloat(ele,"function","psi",true,0.9f);
  const float funbeta=sxml->ReadElementFloat(ele,"function","beta",true,1.f);
  //-Creating uniform velocity application.
  const word id=word(GetCountMeshdata());
  JRelaxZoneMeshdata *wf=new JRelaxZoneMeshdata(UseGpu,Log,DirData,id,FluidBeginIdp
    ,start,duration,coefdt,funalpha,funbeta,sxml,ele);
  ListMeshdata.push_back(wf);
  //wf->SaveDomainVtk(fun::PrintStr("CfgRZ_MeshdataDomain%d.vtk",id));
}

//==============================================================================
/// Creates VTK file with application domain.
//==============================================================================
void JRelaxZones::SaveDomainVtk(std::string fname,tdouble3 center,float width,double swl,double depth){
  const float px=float(center.x);
  const float py=float(center.y);
  const float px1=float(center.x-width/2);
  const float px2=float(center.x+width/2);
  const float pz1=(depth? float(swl-depth): float(center.z));
  const float pz2=(depth? float(swl): float(width/4));
  JSpVtkShape ss;
  ss.AddQuad(TFloat3(px1,py,pz1),TFloat3(px2,py,pz1),TFloat3(px2,py,pz2),TFloat3(px1,py,pz2));
  ss.AddLine(TFloat3(px,py,pz1),TFloat3(px,py,pz2));
  const string file=AppInfo.GetDirOut()+fname;
  Log->AddFileInfo(file,"Saves VTK file with application domain for Relaxation Zone (RZ).");
  ss.SaveVtk(file);
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void JRelaxZones::ReadXml(const JXml *sxml,TiXmlElement* lis){
  //-Loads list of RZ configurations.
  TiXmlElement* ele=lis->FirstChildElement(); 
  while(ele){
    string cmd=ele->Value();
    if(cmd.length() && cmd[0]!='_' && sxml->CheckElementActive(ele)){
      if(cmd!="rzwaves_regular" && cmd!="rzwaves_spectrum" && cmd!="rzwaves_external_1d"
        && cmd!="rzwaves_uniform" && cmd!="rz_uniform" && cmd!="rz_meshdata")
        sxml->ErrReadElement(ele,cmd,false);
      if(cmd=="rzwaves_regular" || cmd=="rzwaves_spectrum")ReadXml_RelaxZone(cmd=="rzwaves_regular",sxml,ele);
      else if(cmd=="rz_uniform" || cmd=="rzwaves_uniform")ReadXml_RelaxZoneUniform(sxml,ele);
      else if(cmd=="rz_meshdata")ReadXml_RelaxZoneMeshdata(sxml,ele);
      else ReadXml_RelaxZoneExternal(cmd=="rzwaves_external_1d",sxml,ele);
    }
    ele=ele->NextSiblingElement();
  }
  UseMeshdata=(GetCountMeshdata()>0);
  if(GetCountMeshdata()>255)Run_Exceptioon(
    "Number of RZ-Meshdata zotes is higher than 255.");
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void JRelaxZones::LoadXml(const JXml *sxml,const std::string &place){
  Reset();
  TiXmlNode* node=sxml->GetNodeSimple(place);
  if(!node)Run_Exceptioon(std::string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node))ReadXml(sxml,node->ToElement());
}

//==============================================================================
// Load data from file XML.
//==============================================================================
void JRelaxZones::LoadFileXml(const std::string &filexml,const std::string &place){
  if(!fun::FileExists(filexml))Run_ExceptioonFile("Case configuration was not found.",filexml);
  JXml xml; xml.LoadFile(filexml);
  LoadXml(&xml,place);
}

//==============================================================================
// Prepara uso de Relaxation Zones (SG).
//==============================================================================
void JRelaxZones::Init(std::string dircase,double timemax,double dp){
  //-Revisa configuraciones cargadas.
  for(unsigned c=0;c<GetCount()     ;c++)List[c]->CheckConfig();
  for(unsigned c=0;c<GetCountExternal();c++)ListExternal[c]->CheckConfig();
  //-Inicializa cada configuracion de generacion.
  for(unsigned c=0;c<GetCount()     ;c++)List[c]->Init(timemax);
  for(unsigned c=0;c<GetCountExternal();c++)ListExternal[c]->Init(dircase,timemax,dp);
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void JRelaxZones::VisuConfig(std::string txhead,std::string txfoot){
  if(!txhead.empty())Log->Print(txhead);
  for(unsigned c=0;c<GetCount();c++){
    const JRelaxZone* pa=(JRelaxZone*)List[c];
    Log->Printf("RZ-Waves_%u",pa->GetId());
    std::vector<std::string> lines;
    pa->GetConfig(lines,true);
    for(unsigned i=0;i<unsigned(lines.size());i++)Log->Print(string("  ")+lines[i]);
  }
  for(unsigned c=0;c<GetCountExternal();c++){
    const JRelaxZoneExternal* pa=(JRelaxZoneExternal*)ListExternal[c];
    Log->Printf("RZ-WavesExternal_%u",pa->GetId());
    std::vector<std::string> lines;
    pa->GetConfig(lines,true);
    for(unsigned i=0;i<unsigned(lines.size());i++)Log->Print(string("  ")+lines[i]);
  }
  for(unsigned c=0;c<GetCountUniform();c++){
    const JRelaxZoneUniform* pa=(JRelaxZoneUniform*)ListUniform[c];
    Log->Printf("RZ-Uniform_%u",pa->GetId());
    std::vector<std::string> lines;
    pa->GetConfig(lines,true);
    for(unsigned i=0;i<unsigned(lines.size());i++)Log->Print(string("  ")+lines[i]);
  }
  for(unsigned c=0;c<GetCountMeshdata();c++){
    const JRelaxZoneMeshdata* pa=(JRelaxZoneMeshdata*)ListMeshdata[c];
    Log->Printf("RZ-Meshdata_%u",pa->GetId());
    std::vector<std::string> lines;
    pa->GetConfig(lines,true);
    for(unsigned i=0;i<unsigned(lines.size());i++)Log->Print(string("  ")+lines[i]);
  }
  if(!txfoot.empty())Log->Print(txfoot);
}

//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void JRelaxZones::SetFluidVel(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble3* pos,const unsigned* idp,tfloat4* velrhop
  ,byte* rzid,float* rzfactor)const
{
  if(!WithFloatings)idp=NULL;
  if(UseOmp){
    for(unsigned c=0;c<GetCount();c++)List[c]->SetFluidVelOmp(timestep,dt,n,pini,pos,idp,velrhop);
    for(unsigned c=0;c<GetCountExternal();c++)ListExternal[c]->SetFluidVelOmp(timestep,dt,n,pini,pos,idp,velrhop);
    for(unsigned c=0;c<GetCountUniform() ;c++)ListUniform [c]->SetFluidVelOmp(timestep,dt,n,pini,pos,idp,velrhop);
    if(UseMeshdata){
      bool intime=false;
      for(unsigned c=0;c<GetCountMeshdata();c++)if(ListMeshdata[c]->InTime(timestep))intime=true;
      if(intime){
        //-Find fluid in RZ-Meshdata zones and compute rzfactor.
        for(unsigned c=0;c<GetCountMeshdata();c++)ListMeshdata[c]->FindFluidVelOmp(timestep,dt,n,pini,pos,idp,rzid,rzfactor);
        //-Sets velocity of selected particles.
        for(unsigned c=0;c<GetCountMeshdata();c++)ListMeshdata[c]->SetFluidVelOmp(timestep,n,pini,rzid,rzfactor,pos,velrhop);
      }
    }
  }
  else Run_Exceptioon("Only code OMP is available.");
}

//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void JRelaxZones::SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble2* posxy,const double* posz,const unsigned* idp,tfloat4* velrhop
  ,byte* rzid,float* rzfactor)const
{
  if(!WithFloatings)idp=NULL;
  for(unsigned c=0;c<GetCount();c++)List[c]->SetFluidVelGpu(timestep,dt,n,pini,posxy,posz,idp,velrhop);
  for(unsigned c=0;c<GetCountExternal();c++)ListExternal[c]->SetFluidVelGpu(timestep,dt,n,pini,posxy,posz,idp,velrhop);
  for(unsigned c=0;c<GetCountUniform() ;c++)ListUniform [c]->SetFluidVelGpu(timestep,dt,n,pini,posxy,posz,idp,velrhop);
  if(UseMeshdata){
    bool intime=false;
    for(unsigned c=0;c<GetCountMeshdata();c++)if(ListMeshdata[c]->InTime(timestep))intime=true;
    if(intime){
      //-Find fluid in RZ-Meshdata zones and compute rzfactor.
      for(unsigned c=0;c<GetCountMeshdata();c++)ListMeshdata[c]->FindFluidVelGpu(timestep,dt,n,pini,posxy,posz,idp,rzid,rzfactor);
      //-Sets velocity of selected particles.
      for(unsigned c=0;c<GetCountMeshdata();c++)ListMeshdata[c]->SetFluidVelGpu(timestep,n,pini,rzid,rzfactor,posxy,posz,velrhop);
    }
  }
}


