/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by Ivan Martinez Estevez

Ivan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)
Matt Hall (github.com/mattEhall)

This file is part of MoorDynPlus. MoorDynPlus is free software: you can
redistribute it and/or modify it under the terms of the GNU General Public
License as published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

Linking the MoorDynPlus library statically or dynamically with other modules is
making a combined work based on this library. Thus, the terms and conditions
of the GNU General Public License cover the whole combination. As a special
exception, the copyright holders of MoorDynPlus give you permission to dynamically
link this library with the program DualSPHysics to produce a combined model
featuring the capabilities of both DualSPHysics and MoorDynPlus. This exception
is strictly limited to linking between the compiled MoorDynPlus library and
DualSPHysics. It does not extend to other programs or the use of the MoorDynPlus
source code beyond the stipulations of the GPL. When the exception is used,
this paragraph must be included in the copyright notice.

MoorDynPlus is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.

You should have received a copy of the GNU General Public License along with
MoorDynPlus. If not, see <http://www.gnu.org/licenses/>.
===================================================================================*/

/// \file IOutput.cpp \brief Implements the class \ref IOutput.

#include "IOutput.h"
#include "FunMoorDynPlus.h"

//-Tools from DualSPHysics
#include "Functions.h"
#include "JSaveCsv2.h"
#ifdef DISABLE_DSPH
#include "JDataArrays.h"
#include "JSpVtkData.h"
#include "JSpVtkShape.h"
#endif // DISABLE_DSPH

//-Standard libraries
#include <algorithm>
#include <cmath>

namespace {

//==============================================================================
/// Returns a clear output label for each line node.
//==============================================================================
std::string GetOutputNodeLabel(const ILine* line,unsigned node) {
  if(node==0){
    const IConnection* con=line->GetStartNode();
    return(fun::PrintStr("%s%u",con? con->GetTypeStr().c_str(): "Node",node));
  }
  if(node==line->GetN()){
    const IConnection* con=line->GetEndNode();
    return(fun::PrintStr("%s%u",con? con->GetTypeStr().c_str(): "Node",node));
  }
  return(fun::PrintStr("Node%u",node));
}

//==============================================================================
/// Writes scalar CSV header for a line node.
//==============================================================================
void WriteNodeScalarHead(jcsv::JSaveCsv2& scsv,const ILine* line,unsigned node,const std::string& units) {
  const std::string label=GetOutputNodeLabel(line,node);
  scsv << fun::PrintStr("%s_L%u %s",label.c_str(),line->GetId(),units.c_str());
}

//==============================================================================
/// Writes vector CSV header for a line node.
//==============================================================================
void WriteNodeVectorHead(jcsv::JSaveCsv2& scsv,const ILine* line,unsigned node,const std::string& units) {
  const std::string label=GetOutputNodeLabel(line,node);
  scsv << fun::PrintStr("%s.x_L%u %s",label.c_str(),line->GetId(),units.c_str())
       << fun::PrintStr("%s.y_L%u %s",label.c_str(),line->GetId(),units.c_str())
       << fun::PrintStr("%s.z_L%u %s",label.c_str(),line->GetId(),units.c_str());
}

}

//==============================================================================
/// Constructor.
//==============================================================================
IOutputBase::IOutputBase() {
  ClassName="IOutputBase";
}

//==============================================================================
/// Destructor.
//==============================================================================
IOutputBase::~IOutputBase() {
}

//==============================================================================
/// Constructor.
//==============================================================================
IOutput::IOutput() {
  ClassName="IOutput";
}

//==============================================================================
/// Destructor.
//==============================================================================
IOutput::~IOutput() {
}

//==============================================================================
/// Constructor.
//==============================================================================
IOutputLine::IOutputLine() {
  ClassName="IOutputLine";
}

//==============================================================================
/// Constructor.
//==============================================================================
IOutputNode::IOutputNode() {
  ClassName="IOutputNode";
}

//==============================================================================
/// Constructor.
//==============================================================================
IOutProperties::IOutProperties() {
  Reset();
  ClassName="IOutProperties";
}

//==============================================================================
/// Destructor.
//==============================================================================
IOutProperties::~IOutProperties() {
  Reset();
  Lines.clear();
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void IOutProperties::Reset() {
  LineCount=0;
  Units="";
}

//==============================================================================
/// Constructor.
//==============================================================================
IOutputManager::IOutputManager(double timemax,double dtout) {
  Reset();
  ClassName="IOutputManager";
  TimeMax=timemax;
  DtOut=dtout;
  IsFirst=true;
}

//==============================================================================
/// Destructor.
//==============================================================================
IOutputManager::~IOutputManager() {
  fmdp::FreeVector(OutProps);
  Reset();
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void IOutputManager::Reset() {
  LineCount=0;
  TypeCount=0;
  TimeStart=0;
  TimeMax=0;
  NextTime=0;
  FileName="";
  Lines.clear();
  IsFirst=false;
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void IOutputManager::LoadXml(JXml* sxml,const std::string& place,std::vector<ILine*> lines) {
  std::string function="LoadXml";

  TiXmlNode* node=sxml->GetNode(place,false);
  if(!node)Run_Exceptioon("Cannot find the element \'"+place+"\'.");
  ReadXml(sxml,node->ToElement(),lines);
}

//==============================================================================
/// Returns XML format options handled by IOutputManager.
//==============================================================================
std::string IOutputManager::GetXmlFormat(){
  std::string fmt=R"xml(
<!-- --------------------------------------------------------------------------- -->
<!-- *** Line output section in <moordynplus>.<savedata>.                    *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <savedata comment="Saves CSV with connection properties. <output> is also accepted for compatibility with old versions.">
        <time starTime="0" endTime="4" dtOut="0.01" comment="dtOut=0 saves all steps. Defaults: starTime=0; endTime=TimeMax; dtOut=TimeOut." units_comment="s"/>
        <tension value="true" comment="Stores tensions at the connections. (default=true when element exists)"/>
        <force value="true" comment="Stores forces at the connections. (default=true when element exists)"/>
        <velocity value="true" comment="Stores velocities at the connections. (default=true when element exists)"/>
        <position value="true" comment="Stores positions at the connections. (default=true when element exists)"/>
        <bending value="true" comment="Stores bending forces at the connections. (default=true when element exists)"/>
    </savedata>
</moordynplus>
)xml";
  return fmt;
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void IOutputManager::ReadXml(JXml* sxml,TiXmlElement* ele,std::vector<ILine*> lines) {
  LineCount=(unsigned)lines.size();
  Lines=lines;

  TiXmlElement* eleOut;
  if     (sxml->ExistsElement(ele,"savedata"))eleOut=ele->FirstChildElement("savedata");
  else if(sxml->ExistsElement(ele,"output")  )eleOut=ele->FirstChildElement("output");//-For compatibility with old versions

  if(eleOut) {
    TiXmlElement* eleTime=eleOut->FirstChildElement("time");
    if(eleTime) {
      TimeStart=sxml->GetAttributeDouble(eleTime,"starTime",true,0);
      TimeMax=sxml->GetAttributeDouble(eleTime,"endTime",true,TimeMax);
      DtOut=sxml->GetAttributeDouble(eleTime,"dtOut",true,DtOut);
      if(!TimeMax)TimeMax=DBL_MAX;
      NextTime=TimeStart;
    }
    TypeCount=0;
    //-Tensions
    if(sxml->ExistsElement(eleOut,"tension")) {
      TiXmlElement* elet=eleOut->FirstChildElement("tension");
      if(sxml->GetAttributeBool(elet,"value",true,true)){
        OutProps.push_back(new IOutProperties());
        OutProps[TypeCount]->SetMagnitude(TpMagnitude::tension);
        SetLinesSelected(OutProps[TypeCount],lines);
        OutProps[TypeCount]->SetUnits("[N]");
        TypeCount++;
      }
    }
    //-Forces
    if(sxml->ExistsElement(eleOut,"force")) {
      TiXmlElement* elef=eleOut->FirstChildElement("force");
      if(sxml->GetAttributeBool(elef,"value",true,true)){
        OutProps.push_back(new IOutProperties());
        OutProps[TypeCount]->SetMagnitude(TpMagnitude::force);
        SetLinesSelected(OutProps[TypeCount],lines);
        OutProps[TypeCount]->SetUnits("[N]");
        TypeCount++;
      }
    }
    //-Velocities
    if(sxml->ExistsElement(eleOut,"velocity")) {
      TiXmlElement* elev=eleOut->FirstChildElement("velocity");
      if(sxml->GetAttributeBool(elev,"value",true,true)){
        OutProps.push_back(new IOutProperties());
        OutProps[TypeCount]->SetMagnitude(TpMagnitude::velocity);
        SetLinesSelected(OutProps[TypeCount],lines);
        OutProps[TypeCount]->SetUnits("[m/s]");
        TypeCount++;
      }
    }
    //-Positions
    if(sxml->ExistsElement(eleOut,"position")) {
      TiXmlElement* elep=eleOut->FirstChildElement("position");
      if(sxml->GetAttributeBool(elep,"value",true,true)){
        OutProps.push_back(new IOutProperties());
        OutProps[TypeCount]->SetMagnitude(TpMagnitude::position);
        SetLinesSelected(OutProps[TypeCount],lines);
        OutProps[TypeCount]->SetUnits("[m]");
        TypeCount++;
      }
    }
    //-Bending forces
    if(sxml->ExistsElement(eleOut,"bending")) {
      TiXmlElement* eleb=eleOut->FirstChildElement("bending");
      if(sxml->GetAttributeBool(eleb,"value",true,true)){
        OutProps.push_back(new IOutProperties());
        OutProps[TypeCount]->SetMagnitude(TpMagnitude::bending);
        SetLinesSelected(OutProps[TypeCount],lines);
        OutProps[TypeCount]->SetUnits("[N]");
        TypeCount++;
      }
    }
    TypeCount=(unsigned)OutProps.size();
    eleOut=eleOut->NextSiblingElement();
  }
}

//==============================================================================
/// Initializes output file
//==============================================================================
void IOutputManager::Setup(std::string dir){
  std::string function="Setup";
  DataDir=dir;
}

//==============================================================================
/// Checks the string passed and store in IOutProperties the lines selected
//==============================================================================
void IOutputManager::SetLinesSelected(IOutProperties* oProps,std::vector<ILine*> lines) {
  for(unsigned nl=0;nl<LineCount;nl++) lines[nl]->SetDtOut(DtOut);
  oProps->SetNLines(LineCount);
  oProps->SetLines(lines);
}

//==============================================================================
/// Write the outputs for each line
//==============================================================================
void IOutputManager::SaveCsv(double timestep,double dt,bool icgen) {
  const double start=TimeStart;  //-Start time. | Tiempo de inicio.
  const double finish=TimeMax;   //-End time. | Tiempo de finalizacion.
  const double dtout=DtOut;      //-Save frequency. | Frecuencia de guardado.
  bool savedata=false;

  //if(start<=timestep && timestep<=finish) savedata=!(timestep<(floor((timestep-dt)/dtout)+1.0)*dtout);
  if(start<=timestep && timestep<=finish) savedata=NextTime<=timestep;

  if(savedata){
    const std::string path=DataDir+"/";
    if(!fun::DirExists(path))fun::MkdirPath(path);

    //-Writes global line output files (of tensions, forces, velocities and positions).
    for(unsigned lf=0; lf<TypeCount; lf++){
      const IOutProperties* out_p=OutProps[lf];
      const TpMagnitude mag=out_p->GetMagnitude();
      const bool append=!IsFirst;
      switch (mag){
        case TpMagnitude::tension: OutputLine.SaveCsvTen(path,out_p,append,timestep,dt);break; //-Tensions
        case TpMagnitude::force:   OutputLine.SaveCsvFor(path,out_p,append,timestep,dt);break; //-Forces
        case TpMagnitude::velocity:OutputLine.SaveCsvVel(path,out_p,append,timestep,dt);break; //-Velocities
        case TpMagnitude::position:OutputLine.SaveCsvPos(path,out_p,append,timestep,dt);break; //-Position
        case TpMagnitude::bending: OutputLine.SaveCsvBending(path,out_p,append,timestep,dt);break; //-Bending forces
        default: break;
      }
    }
    //-Writes individual line output files (of Nodes).
    for(unsigned l=0; l<LineCount; l++) {
      ILine* line=Lines[l];
      if(line && line->GetUseOutputNode())OutputNode.SaveCsv(line,timestep,dt,TimeStart,TimeMax,NextTime,icgen);
    }
    //-Disable the first save.
    if(IsFirst)IsFirst=false;
    //-Calculates the next time to save data
    NextTime=NextTime+dtout;
  }
}

//==============================================================================
/// Write the tensions for each line
//==============================================================================
void IOutputLine::SaveCsvTen(const std::string path,const IOutProperties* out_p,bool append,double timestep,double dt){
  const unsigned nlines=out_p->GetNLines();
  std::vector<ILine*> lines=out_p->GetLines();
  const std::string file=path+fun::PrintStr("MoorDynPlus_tension.csv");
  jcsv::JSaveCsv2 scsv(file,append,0);
  if(!scsv.GetAppendMode()){
    //-Saves head.
    //-Guarda cabecera.
    scsv.SetHead();
    scsv << "time [s];dt [s]";
    for(unsigned l=0; l<nlines; l++) {
      const ILine* line=lines[l];
      WriteNodeScalarHead(scsv,line,0,out_p->GetUnits());
      WriteNodeScalarHead(scsv,line,line->GetN(),out_p->GetUnits());
    }
    scsv << jcsv::Endl();
  }
  //-Saves data.
  //-Guarda datos.
  scsv.SetData();
  scsv << timestep << dt;
  for(unsigned l=0; l<nlines; l++) {
    const ILine* line=lines[l];
    scsv << line->GetTensionOutput(0);
    scsv << line->GetTensionOutput(line->GetN());
  }
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write the forces for each line
//==============================================================================
void IOutputLine::SaveCsvFor(const std::string path,const IOutProperties* out_p,bool append,double timestep,double dt){
  const unsigned nlines=out_p->GetNLines();
  std::vector<ILine*> lines=out_p->GetLines();
  const std::string file=path+fun::PrintStr("MoorDynPlus_force.csv");
  jcsv::JSaveCsv2 scsv(file,append,0);
  if(!scsv.GetAppendMode()){
    //-Saves head.
    //-Guarda cabecera.
    scsv.SetHead();
    scsv << "time [s];dt [s]";
    for(unsigned l=0; l<nlines; l++) {
      const ILine* line=lines[l];
      WriteNodeVectorHead(scsv,line,0,out_p->GetUnits());
      WriteNodeVectorHead(scsv,line,line->GetN(),out_p->GetUnits());
    }
    scsv << jcsv::Endl();
  }
  //-Saves data.
  //-Guarda datos.
  scsv.SetData();
  scsv << timestep << dt;
  for(unsigned l=0; l<nlines; l++) {
    const ILine* line=lines[l];
    const tdouble3 out_val_start=line->GetForceOutput(0);
    const tdouble3 out_val_end=line->GetForceOutput(line->GetN());
    scsv << out_val_start.x << out_val_start.y << out_val_start.z;
    scsv << out_val_end.x << out_val_end.y << out_val_end.z;
  }
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write the velocities for each line
//==============================================================================
void IOutputLine::SaveCsvVel(const std::string path,const IOutProperties* out_p,bool append,double timestep,double dt){
  const unsigned nlines=out_p->GetNLines();
  std::vector<ILine*> lines=out_p->GetLines();
  const std::string file=path+fun::PrintStr("MoorDynPlus_velocity.csv");
  jcsv::JSaveCsv2 scsv(file,append,0);
  if(!scsv.GetAppendMode()){
    //-Saves head.
    //-Guarda cabecera.
    scsv.SetHead();
    scsv << "time [s];dt [s]";
    for(unsigned l=0; l<nlines; l++) {
      const ILine* line=lines[l];
      WriteNodeVectorHead(scsv,line,0,out_p->GetUnits());
      WriteNodeVectorHead(scsv,line,line->GetN(),out_p->GetUnits());
    }
    scsv << jcsv::Endl();
  }
  //-Saves data.
  //-Guarda datos.
  scsv.SetData();
  scsv << timestep << dt;
  for(unsigned l=0; l<nlines; l++) {
    const ILine* line=lines[l];
    const tdouble3 out_val_start=line->GetVelocityOutput(0);
    const tdouble3 out_val_end=line->GetVelocityOutput(line->GetN());
    scsv << out_val_start.x << out_val_start.y << out_val_start.z;
    scsv << out_val_end.x << out_val_end.y << out_val_end.z;
  }
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write the positions for each line
//==============================================================================
void IOutputLine::SaveCsvPos(const std::string path,const IOutProperties* out_p,bool append,double timestep,double dt){
  const unsigned nlines=out_p->GetNLines();
  std::vector<ILine*> lines=out_p->GetLines();
  const std::string file=path+fun::PrintStr("MoorDynPlus_position.csv");
  jcsv::JSaveCsv2 scsv(file,append,0);
  if(!scsv.GetAppendMode()){
    //-Saves head.
    //-Guarda cabecera.
    scsv.SetHead();
    scsv << "time [s];dt [s]";
    for(unsigned l=0; l<nlines; l++) {
      const ILine* line=lines[l];
      WriteNodeVectorHead(scsv,line,0,out_p->GetUnits());
      WriteNodeVectorHead(scsv,line,line->GetN(),out_p->GetUnits());
    }
    scsv << jcsv::Endl();
  }
  //-Saves data.
  //-Guarda datos.
  scsv.SetData();
  scsv << timestep << dt;
  for(unsigned l=0; l<nlines; l++) {
    const ILine* line=lines[l];
    const tdouble3 out_val_start=line->GetPositionOutput(0);
    const tdouble3 out_val_end=line->GetPositionOutput(line->GetN());
    scsv << out_val_start.x << out_val_start.y << out_val_start.z;
    scsv << out_val_end.x << out_val_end.y << out_val_end.z;
  }
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write the bending forces for each line
//==============================================================================
void IOutputLine::SaveCsvBending(const std::string path,const IOutProperties* out_p,bool append,double timestep,double dt){
  const unsigned nlines=out_p->GetNLines();
  std::vector<ILine*> lines=out_p->GetLines();
  const std::string file=path+fun::PrintStr("MoorDynPlus_bending.csv");
  jcsv::JSaveCsv2 scsv(file,append,0);
  if(!scsv.GetAppendMode()){
    //-Saves head.
    //-Guarda cabecera.
    scsv.SetHead();
    scsv << "time [s];dt [s]";
    for(unsigned l=0; l<nlines; l++) {
      const ILine* line=lines[l];
      WriteNodeVectorHead(scsv,line,0,out_p->GetUnits());
      WriteNodeVectorHead(scsv,line,line->GetN(),out_p->GetUnits());
    }
    scsv << jcsv::Endl();
  }
  //-Saves data.
  //-Guarda datos.
  scsv.SetData();
  scsv << timestep << dt;
  for(unsigned l=0; l<nlines; l++) {
    const ILine* line=lines[l];
    const tdouble3 out_val_start=line->GetNodeBendingForce(0);
    const tdouble3 out_val_end=line->GetNodeBendingForce(line->GetN());
    scsv << out_val_start.x << out_val_start.y << out_val_start.z;
    scsv << out_val_end.x << out_val_end.y << out_val_end.z;
  }
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write individual line-node output files.
//==============================================================================
void IOutputNode::SaveCsv(ILine* line,double timestep,double dt,double start,double finish,double next,bool icgen) {
  std::string function="SaveCsv";
  if(!line)return;
  bool savedata=false;
  if(start<=timestep && timestep<=finish) savedata=next<=timestep;

  //Clear Hydrodynamics from waves comming from IC's generation
  if(icgen){
    std::fill(line->U.begin() ,line->U.end() ,TDouble3(0));
    std::fill(line->Ud.begin(),line->Ud.end(),TDouble3(0));
  }

  if(savedata) {
    std::string chaninp=line->Channels;
    if((chaninp.length()>=1) && chaninp[0]!='-') {
      for(unsigned c=0; c<(unsigned)chaninp.length(); c++) {
        switch(chaninp[c]){
          case 'p': SaveCsvPos(line,timestep);          break;
          case 'v': SaveCsvVel(line,timestep);          break;
          case 'U': SaveCsvWaveVel(line,timestep);      break;
          case 'D': SaveCsvHydroFor(line,timestep);     break;
          case 'c': SaveCsvDamping(line,timestep);      break;
          case 't': SaveCsvTen(line,timestep);          break;
          case 's': SaveCsvStrain(line,timestep);       break;
          case 'd': SaveCsvStrainRate(line,timestep);   break;
          case 'b': SaveCsvBottomContact(line,timestep);break;
          case 'f': SaveCsvFluidVel(line,timestep);     break;
          case 'm': SaveCsvBending(line,timestep);      break;
          default: break;
        }
      }
    }
  }
}

//==============================================================================
/// Write node positions for one line.
//==============================================================================
void IOutputNode::SaveCsvPos(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& r=line->R;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_pos.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_pos.csv", "Saves position of the nodes.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<=n; i++) scsv << fun::PrintStr("pos_%d.x [m];pos_%d.y [m];pos_%d.z [m]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<=n; i++) scsv << r[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write node velocities for one line.
//==============================================================================
void IOutputNode::SaveCsvVel(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& rd=line->Rd;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_vel.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_vel.csv", "Saves velocities of the nodes.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<=n; i++) scsv << fun::PrintStr("vel_%d.x [m/s];vel_%d.y [m/s];vel_%d.z [m/s]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<=n; i++) scsv << rd[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write wave velocities for one line.
//==============================================================================
void IOutputNode::SaveCsvWaveVel(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& u=line->U;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_wavevel.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_wavevel.csv", "Saves wave velocities of the nodes.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<=n; i++) scsv << fun::PrintStr("wvel_%d.x [m/s];wvel_%d.y [m/s];wvel_%d.z [m/s]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<=n; i++) scsv << u[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write hydrodynamic forces for one line.
//==============================================================================
void IOutputNode::SaveCsvHydroFor(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& dp=line->Dp;
  const std::vector<tdouble3>& dq=line->Dq;
  const std::vector<tdouble3>& ap=line->Ap;
  const std::vector<tdouble3>& aq=line->Aq;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_hydroforce.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_hydroforce.csv", "Saves hydro forces of the nodes.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<=n; i++) scsv << fun::PrintStr("hforce_%d.x [N];hforce_%d.y [N];hforce_%d.z [N]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<=n; i++) scsv << dp[i]+dq[i]+ap[i]+aq[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write segment damping forces for one line.
//==============================================================================
void IOutputNode::SaveCsvDamping(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& td=line->Td;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_damping.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_damping.csv", "Saves internal damping of the segments.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<n; i++) scsv << fun::PrintStr("c_%d.x [N];c_%d.y [N];c_%d.z [N]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<n; i++) scsv << td[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write segment tensions for one line.
//==============================================================================
void IOutputNode::SaveCsvTen(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& t=line->T;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_tension.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_tension.csv", "Saves tension of the segments.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<n; i++) scsv << fun::PrintStr("tension_%d [N]",i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<n; i++){
    const tdouble3 Tmag_squared=t[i]*t[i];
    scsv << sqrt(Tmag_squared.x+Tmag_squared.y+Tmag_squared.z);
  }
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write segment strains for one line.
//==============================================================================
void IOutputNode::SaveCsvStrain(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<double>& lstr=line->Lstr;
  const std::vector<double>& l=line->L;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_strain.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_strain.csv", "Saves strain of the segments.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<n; i++) scsv << fun::PrintStr("St_%d [-]",i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<n; i++) scsv << lstr[i]/l[i]-1.0;
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write segment strain rates for one line.
//==============================================================================
void IOutputNode::SaveCsvStrainRate(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<double>& ldstr=line->Ldstr;
  const std::vector<double>& l=line->L;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_strainrate.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_strainrate.csv", "Saves strain rates of the segments.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<n; i++) scsv << fun::PrintStr("dSt_%d [-/s]",i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<n; i++) scsv << ldstr[i]/l[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write bottom contact forces for one line.
//==============================================================================
void IOutputNode::SaveCsvBottomContact(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& b=line->B;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_bottomcontact.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_bottomcontact.csv", "Saves bottom contact force of the nodes.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<=n; i++) scsv << fun::PrintStr("B_%d.x [N];B_%d.y [N];B_%d.z [N]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<=n; i++) scsv << b[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write fluid velocity input for one line.
//==============================================================================
void IOutputNode::SaveCsvFluidVel(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& fvel=line->Fvel;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_fluidvel.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_fluidvel.csv", "Saves fluid velocity applied on the nodes.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<=n; i++) scsv << fun::PrintStr("Fvel_%d.x [m/s];Fvel_%d.y [m/s];Fvel_%d.z [m/s]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<=n; i++) scsv << fvel[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Write bending forces for one line.
//==============================================================================
void IOutputNode::SaveCsvBending(ILine* line,double timestep){
  //-Data from friend class ILine.
  const std::string& dirout=line->DirOut;
  const unsigned idl=line->Idl;
  const unsigned n=line->N;
  const std::vector<tdouble3>& bm=line->Bm;
  JLog2* const log=line->Log;

  const std::string file=dirout+fun::PrintStr("Line_%u_bending.csv",idl);
  jcsv::JSaveCsv2 scsv(file,true,false);
  if(!scsv.GetAppendMode()){
    log->AddFileInfo("Line_XX_bending.csv", "Saves bending forces of the nodes.");
    scsv.SetHead();
    scsv << "time [s]";
    for(unsigned i=0; i<=n; i++) scsv << fun::PrintStr("Bend_%d.x [N];Bend_%d.y [N];Bend_%d.z [N]",i,i,i);
    scsv << jcsv::Endl();
  }
  scsv.SetData();
  scsv << timestep;
  for(unsigned i=0; i<=n; i++) scsv << bm[i];
  scsv << jcsv::Endl();
  scsv.SaveData();
}

//==============================================================================
/// Writes VTK files with mooring geometry and node data.
//==============================================================================
void IOutputNode::SaveVtk(const std::string dirout,const std::vector<ILine*>& lines,unsigned numfile)const {
#ifdef DISABLE_DSPH
  SaveVtkMoorings(dirout,lines,numfile);
  SaveVtkNodes(dirout,lines,numfile);
#else
  (void)dirout; (void)lines; (void)numfile;
#endif // DISABLE_DSPH
}

//==============================================================================
/// Writes VTK file with moorings geometry.
//==============================================================================
void IOutputNode::SaveVtkMoorings(const std::string dirout,const std::vector<ILine*>& lines,unsigned numfile)const {
#ifdef DISABLE_DSPH
  if(lines.empty())return;
  const std::string path=dirout+"MooringsVtk/";
  if(!fun::DirExists(path))fun::MkdirPath(path);

  JSpVtkShape ss;
  unsigned vpossize=0;
  tdouble3* vpos=NULL;
  const unsigned nlines=unsigned(lines.size());
  for(unsigned cl=0;cl<nlines;cl++){
    const ILine* line=lines[cl];
    if(!line)continue;
    const unsigned nodes=line->N+1;
    if(nodes>vpossize){
      vpossize=nodes;
      vpos=fun::ResizeAlloc(vpos,0,vpossize);
    }
    for(unsigned cn=0;cn<nodes;cn++)vpos[cn]=line->GetNodePos(cn);
    for(unsigned cn=0;cn<nodes;){
      const unsigned pini=cn;
      while(cn+1<nodes && !line->IsSegmentBroken(cn))cn++;
      const unsigned count=cn-pini+1;
      if(count>=2)ss.AddLines(count,vpos+pini,word(cl));
      if(cn+1<nodes && line->IsSegmentBroken(cn))cn++;
      else break;
    }
    ss.AddPoints(nodes,vpos,word(cl));
  }
  delete[] vpos; vpos=NULL;

  JLog2* log=NULL;
  for(unsigned cl=0;cl<nlines && !log;cl++)if(lines[cl])log=lines[cl]->Log;
  if(log)log->AddFileInfo(dirout+"MooringsVtk/Moorings_????.vtk","Saves VTK file with moorings.");
  const std::string file=dirout+fun::FileNameSec("MooringsVtk/Moorings.vtk",numfile);
  ss.SaveVtk(file,"Line");
#else
  (void)dirout; (void)lines; (void)numfile;
#endif // DISABLE_DSPH
}

//==============================================================================
/// Writes VTK file with mooring node data.
//==============================================================================
void IOutputNode::SaveVtkNodes(const std::string dirout,const std::vector<ILine*>& lines,unsigned numfile)const {
#ifdef DISABLE_DSPH
  if(lines.empty())return;
  const std::string path=dirout+"MooringsVtk/";
  if(!fun::DirExists(path))fun::MkdirPath(path);

  JSpVtkData ss;
  const unsigned nlines=unsigned(lines.size());
  std::vector<unsigned> nodesline;
  unsigned nodestot=0;
  for(unsigned cl=0;cl<nlines;cl++){
    const ILine* line=lines[cl];
    if(!line)continue;
    const unsigned nnodes=line->N+1;
    for(unsigned cn=0;cn<nnodes;){
      const unsigned pini=cn;
      while(cn+1<nnodes && !line->IsSegmentBroken(cn))cn++;
      nodesline.push_back(cn-pini+1);
      if(cn+1<nnodes && line->IsSegmentBroken(cn))cn++;
      else break;
    }
    nodestot+=nnodes;
  }
  if(!nodestot)return;

  JDataArrays anodes;
  tfloat3*  pos  =anodes.CreateArrayPtrFloat3("Pos",nodestot);
  int*      line =anodes.CreateArrayPtrInt   ("Line",nodestot);
  unsigned* node =anodes.CreateArrayPtrUint  ("Node",nodestot);
  tfloat3*  vel  =anodes.CreateArrayPtrFloat3("Velocity",nodestot);
  double*   ten  =anodes.CreateArrayPtrDouble("Tension",nodestot);
  double*   str  =anodes.CreateArrayPtrDouble("StrainRate",nodestot);
  tfloat3*  fnet =anodes.CreateArrayPtrFloat3("Force",nodestot);
  tfloat3*  fvel =anodes.CreateArrayPtrFloat3("FluidVel",nodestot);
  tfloat3*  fbend=anodes.CreateArrayPtrFloat3("BendingForce",nodestot);

  unsigned cnode=0;
  for(unsigned cl=0;cl<nlines;cl++){
    const ILine* iline=lines[cl];
    if(!iline)continue;
    const unsigned nodes=iline->N+1;
    for(unsigned cn=0;cn<nodes;cn++){
      pos  [cnode]=ToTFloat3(iline->GetNodePos(cn));
      line [cnode]=int(cl);
      node [cnode]=cn;
      vel  [cnode]=ToTFloat3(iline->GetNodeVel(cn));
      ten  [cnode]=iline->GetNodeTen(cn);
      str  [cnode]=iline->GetNodeStrain(cn);
      fnet [cnode]=ToTFloat3(iline->GetNodeForce(cn));
      fvel [cnode]=ToTFloat3(iline->GetNodeFluidVel(cn));
      fbend[cnode]=ToTFloat3(iline->GetNodeBendingForce(cn));
      cnode++;
    }
  }

  JLog2* log=NULL;
  for(unsigned cl=0;cl<nlines && !log;cl++)if(lines[cl])log=lines[cl]->Log;
  if(log)log->AddFileInfo(dirout+"MooringsVtk/MooringsNodes_????.vtk","Saves VTK file with mooring nodes.");
  const std::string file=dirout+"MooringsVtk/MooringsNodes.vtk";
  ss.SaveVtkLines(fun::FileNameSec(file,numfile),anodes,"Pos",&nodesline,NULL);
#else
  (void)dirout; (void)lines; (void)numfile;
#endif // DISABLE_DSPH
}
