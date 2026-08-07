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

/// \file JDsSaveDt.cpp \brief Implements the class \ref JDsSaveDt.

#include "JDsSaveDt.h"
#include "JLog2.h"
#include "JXml.h"
#include "JAppInfo.h"
#include "Functions.h"
#include "JSaveCsv2.h"
#include <cfloat>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace std;


//##############################################################################
//# JDsSaveDtVar
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsSaveDtVar::JDsSaveDtVar(){
  ClassName="JDsSaveDtVar";
  Values=new StValue[SizeValues];
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JDsSaveDtVar::~JDsSaveDtVar(){
  DestructorActive=true;
  Reset();
  delete[] Values; Values=NULL;
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsSaveDtVar::Reset(){
  memset(&ValueNull,0,sizeof(StValue));
  Count=0;
  LastValue=ValueNull;
}

//==============================================================================
/// Saves indicated info for dt. If it matches with timestep.
/// Guarda info del dt inicado. Si coincide timestep lo sobre.
//==============================================================================
void JDsSaveDtVar::AddValueData(const double& timestep,const double& v){
  if(!LastValue.num){
    LastValue.tini=timestep;
    LastValue.vmean=LastValue.vmin=LastValue.vmax=v;
    LastValue.num=1;
  }
  else{
    if(LastValue.vmin>v)LastValue.vmin=v;
    if(LastValue.vmax<v)LastValue.vmax=v;
    LastValue.vmean=(LastValue.vmean*LastValue.num+v)/(LastValue.num+1);
    LastValue.num++;
  }
}

//==============================================================================
/// Saves buffer info.
/// Guarda info en buffer.
//==============================================================================
void JDsSaveDtVar::AddLastValue(){
  Values[Count]=LastValue;
  LastValue=ValueNull;
  Count++;
}



//##############################################################################
//# JDsSaveDt
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsSaveDt::JDsSaveDt():Log(AppInfo.LogPtr()){
  ClassName="JDsSaveDt";
  //-Values to save.
  DtFinal=NULL;
  Dt_Ace=NULL;
  Dt_Vel=NULL;
  AceMax=NULL;
  VelMax=NULL;
  ViscDtMax=NULL;
  Dt_Dclean=NULL;
  Dt_Flexst=NULL;
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JDsSaveDt::~JDsSaveDt(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsSaveDt::Reset(){
  TimeStart=TimeFinish=TimeInterval=0;
  FullInfo=false;
  AllDt=false;

  delete DtFinal;   DtFinal=NULL;
  delete Dt_Ace;    Dt_Ace=NULL;
  delete Dt_Vel;    Dt_Vel=NULL;
  delete AceMax;    AceMax=NULL;
  delete VelMax;    VelMax=NULL;
  delete ViscDtMax; ViscDtMax=NULL;
  delete Dt_Dclean; Dt_Dclean=NULL;
  delete Dt_Flexst; Dt_Flexst=NULL;
  Values.clear();

  SizeValuesSave=0;
  LastInterval=0;
  CountAllDts=0;
}

//==============================================================================
/// Configures object.
//==============================================================================
void JDsSaveDt::Config(const JXml* sxml,const std::string& place,double timemax
  ,double timeout)
{
  Reset();
  LoadXml(sxml,place);
  if(TimeFinish<=0)TimeFinish=DBL_MAX;
  if(TimeInterval<0)TimeInterval=timeout;
  SizeValuesSave=max(1u,min(JDsSaveDtVar::SizeValues,unsigned(timeout/TimeInterval)));
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void JDsSaveDt::LoadXml(const JXml* sxml,const std::string& place){
  TiXmlNode* node=sxml->GetNodeSimple(place);
  if(!node)Run_Exceptioon(string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node))ReadXml(sxml,node->ToElement());
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void JDsSaveDt::ReadXml(const JXml* sxml,TiXmlElement* ele){
  TimeStart=sxml->ReadElementDouble(ele,"start","value",true);
  TimeFinish=sxml->ReadElementDouble(ele,"finish","value",true,-1);
  TimeInterval=sxml->ReadElementDouble(ele,"interval","value",true,-1);
  AllDt=sxml->ReadElementBool(ele,"alldt","value",true,false);
  FullInfo=sxml->ReadElementBool(ele,"fullinfo","value",true,false);
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void JDsSaveDt::VisuConfig(std::string txhead,std::string txfoot){
  if(!txhead.empty())Log->Print(txhead);
  if(TimeFinish==DBL_MAX)Log->Printf("  Time    : (%f - END)",TimeStart);
  else Log->Printf("  Time    : (%f - %f)",TimeStart,TimeFinish);
  Log->Printf("  Interval: %f (group:%u)",TimeInterval,SizeValuesSave);
  if(!txfoot.empty())Log->Print(txfoot);
}

//==============================================================================
/// Stores file buffer values.
/// Graba valores de buffer en fichero.
//==============================================================================
void JDsSaveDt::SaveFileValues(){ 
  const bool firstsv=FileDtInfo.empty();
  if(firstsv){
    FileDtInfo=AppInfo.GetDirOut()+"DtInfo.csv";
    Log->AddFileInfo(FileDtInfo,"Saves statistical information about DT values.");
  }
  jcsv::JSaveCsv2 scsv(FileDtInfo,!firstsv,AppInfo.GetCsvSepComa());
  //-Saves head.
  if(firstsv){
    scsv.SetHead();
    scsv << "Time [s];Values";
    scsv << "Dt_mean [s];Dt_min [s];Dt_max [s]";
    scsv << "DtAce_mean [s];DtAce_min [s];DtAce_max [s]";
    scsv << "DtVel_mean [s];DtVel_min [s];DtVel_max [s]";
    if(Dt_Dclean)scsv << "DtDclean_mean [s];DtDclean_min [s];DtDclean_max [s]";
    if(Dt_Flexst)scsv << "DtFlexst_mean [s];DtFlexst_min [s];DtFlexst_max [s]";
    if(FullInfo){
      scsv << "AceMax_mean [m/s^2];AceMax_min [m/s^2];AceMax_max [m/s^2]";
      scsv << "VelMax_mean [m/s];VelMax_min [m/s];VelMax_max [m/s]";
      scsv << "ViscDtMax_mean;ViscDtMax_min;ViscDtMax_max";
    }
    scsv << jcsv::Endl();
  }
  //-Saves data.
  scsv.SetData();
  scsv << jcsv::Fmt(jcsv::TpDouble1,"%20.12E");
  const unsigned count=(DtFinal? DtFinal->GetCount(): 0);
  for(unsigned c=0;c<count;c++){
    JDsSaveDtVar::StValue v;
    v=DtFinal->GetValues()[c];  scsv << v.tini << v.num << v.vmean << v.vmin << v.vmax;
    v=Dt_Ace ->GetValues()[c];  scsv << v.vmean << v.vmin << v.vmax;
    v=Dt_Vel ->GetValues()[c];  scsv << v.vmean << v.vmin << v.vmax;
    if(Dt_Dclean){
      v=Dt_Dclean->GetValues()[c];  scsv << v.vmean << v.vmin << v.vmax;
    }
    if(Dt_Flexst){
      v=Dt_Flexst->GetValues()[c];  scsv << v.vmean << v.vmin << v.vmax;
    }
    if(FullInfo){
      v=AceMax   ->GetValues()[c];  scsv << v.vmean << v.vmin << v.vmax;
      v=VelMax   ->GetValues()[c];  scsv << v.vmean << v.vmin << v.vmax;
      v=ViscDtMax->GetValues()[c];  scsv << v.vmean << v.vmin << v.vmax;
    }
    scsv << jcsv::Endl();
  }
  scsv.SaveData();
  const unsigned nv=unsigned(Values.size());
  for(unsigned c=0;c<nv;c++)Values[c]->ResetCount();
}

//==============================================================================
/// Stores buffer values.
/// Graba valores de buffer.
//==============================================================================
void JDsSaveDt::SaveFileValuesEnd(){
  if(DtFinal && DtFinal->GetLastValue().num)AddLastValues();
  if(DtFinal && DtFinal->GetCount())SaveFileValues();
}

//==============================================================================
/// Stores file buffer values.
/// Graba valores de buffer en fichero.
//==============================================================================
void JDsSaveDt::SaveFileAllDts(){
  const bool firstsv=FileDtAllInfo.empty();
  if(firstsv){
    FileDtAllInfo=AppInfo.GetDirOut()+"DtAllInfo.csv";
    Log->AddFileInfo(FileDtAllInfo,"Saves DT values for each simulation step.");
  }
  jcsv::JSaveCsv2 scsv(FileDtAllInfo,!firstsv,AppInfo.GetCsvSepComa());
  //-Saves head.
  if(firstsv){
    scsv.SetHead();
    scsv << "Time [s];Dt [s]" << jcsv::Endl();
  }
  //-Saves data.
  scsv.SetData();
  scsv << jcsv::Fmt(jcsv::TpDouble1,"%20.12E");
  for(unsigned c=0;c<CountAllDts;c++)scsv << AllDts[c].x << AllDts[c].y << jcsv::Endl();
  CountAllDts=0;
}

//==============================================================================
/// Saves buffer info.
/// Guarda info en buffer.
//==============================================================================
void JDsSaveDt::AddLastValues(){
  if(DtFinal->GetCount()>=JDsSaveDtVar::SizeValues)SaveFileValues();
  const unsigned nv=unsigned(Values.size());
  for(unsigned c=0;c<nv;c++)Values[c]->AddLastValue();
}

//==============================================================================
/// Saves indicated info for dt. If it matches with timestep.
/// Guarda info del dt inicado. Si coincide timestep lo sobre
//==============================================================================
void JDsSaveDt::AddValues(double timestep,double dtfinal,const StVars& vars)
{
  if(TimeStart<=timestep && timestep<=TimeFinish){
    //-Creates objects for values (only first time).
    if(Values.empty()){
      Values.push_back(DtFinal=new JDsSaveDtVar());
      Values.push_back(Dt_Ace =new JDsSaveDtVar());
      Values.push_back(Dt_Vel =new JDsSaveDtVar());
      if(FullInfo){
        Values.push_back(AceMax=new JDsSaveDtVar());
        Values.push_back(VelMax=new JDsSaveDtVar());
        Values.push_back(ViscDtMax=new JDsSaveDtVar());
      }
      if(vars.dt_dclean>=0)Values.push_back(Dt_Dclean=new JDsSaveDtVar()); //<vs_divclean>
      if(vars.dt_flexst>=0)Values.push_back(Dt_Flexst=new JDsSaveDtVar()); //<vs_flexstrucc>
    }
    //-Stores new values.
    const unsigned interval=unsigned((timestep-TimeStart)/TimeInterval);
    if(LastInterval!=interval && DtFinal->GetLastValue().num){
      AddLastValues();
      if(DtFinal->GetCount()>=SizeValuesSave)SaveFileValues();
    }
    LastInterval=interval;
    DtFinal->AddValueData(timestep,dtfinal);
    Dt_Ace ->AddValueData(timestep,vars.dt_ace);
    Dt_Vel ->AddValueData(timestep,vars.dt_vel);
    if(FullInfo){
      AceMax   ->AddValueData(timestep,vars.acemax);
      VelMax   ->AddValueData(timestep,vars.velmax);
      ViscDtMax->AddValueData(timestep,vars.viscdtmax);
    }
    if(Dt_Dclean)Dt_Dclean->AddValueData(timestep,vars.dt_dclean); //<vs_divclean>
    if(Dt_Flexst)Dt_Flexst->AddValueData(timestep,vars.dt_flexst); //<vs_flexstrucc>
    //-Management of AllDt.
    if(AllDt){
      if(CountAllDts>=SizeAllDts)SaveFileAllDts();
      AllDts[CountAllDts]=TDouble2(timestep,dtfinal);
      CountAllDts++;
    }
  }
  else if(timestep>TimeFinish && DtFinal && DtFinal->GetCount())SaveFileValuesEnd();
}

//==============================================================================
/// Saves current data in output files.
//==============================================================================
void JDsSaveDt::SaveData(){
  SaveFileValuesEnd();
  if(AllDt)SaveFileAllDts();
}


