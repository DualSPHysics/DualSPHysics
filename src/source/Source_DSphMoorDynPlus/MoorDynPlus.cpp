/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by I. Martinez-Estevez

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

/// \file MoorDynPlus.cpp \brief Implements the class \ref MoorDynPlus.

#include "MoorDynPlus.h"
#include "FunMoorDynPlus.h"
#include "IApi.h"

//-Tools from DualSPHysics
#include "FunGeo3d.h"
#include "JBinaryData.h"
#include "JLog2.h"

//-Standard libraries
#include <string>
#include <time.h>
#include <algorithm>
#include <cmath>
#include <vector>

//==============================================================================
/// Constructor.
//==============================================================================
MoorDynPlus::MoorDynPlus() {
  FairArrays=false; ItArrays=false;
  FileIN="moordynplus.xml";
  RootNodeXml="moordynplus";
  Waves=NULL;   Env=NULL; OutManager=NULL;
  LineDef=NULL; Log=NULL;
  Coupled=true; DsphLog=false; UseSphFluidVel=false;
  Part=0;
  Dirout="MoorDynPlus_out"; ///<Default output directory (Is replaced when an external software calls to LinesInit() )
  Reset();
  ClassName="MoorDynPlus";
}

//==============================================================================
/// Destructor.
//==============================================================================
MoorDynPlus::~MoorDynPlus() {
  fmdp::FreeVector(Lines);
  fmdp::FreeVector(Connections);
  fmdp::FreeVector(Bodies);
  Reset();
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void MoorDynPlus::Reset() {
  delete Env;     Env=NULL;
  delete Waves;   Waves=NULL;
  delete OutManager;    OutManager=NULL;
  delete LineDef; LineDef=NULL;
  if(!DsphLog) delete Log;
  if(FairArrays) {
    if(FairleadPos) fmdp::FreeArray3D(FairleadPos,FairleadCounts);
    if(FairleadVel) fmdp::FreeArray3D(FairleadVel,FairleadCounts);
    if(FairleadFor) fmdp::FreeArray3D(FairleadFor,FairleadCounts);
  }
  Log=NULL;         FairleadPos=NULL;
  FairleadVel=NULL; FairleadFor=NULL;

  FairleadCounts.clear(); References.clear(); OutLines.clear();
  XmlReaded=FairArrays=HeaderProg=UseWaves=UseSphFluidVel=false;
  BodyCount=LineCount=ConnectionCount=0;
  FairCount=AnchCount=ConnCount=0;
  TimeMax=DtOut=0;
  if(ItArrays){
    delete[] X0;    X0=NULL;
    delete[] F0;    F0=NULL;
    delete[] F1;    F1=NULL;
    //delete[] F2;  F2=NULL;
    //delete[] F3;  F3=NULL;
    delete[] Xt;    Xt=NULL;
  }
  ItArrays=false;
  Debug=false;
  NX=0;
  TransMat=TMatrix3d(0);
  #ifdef DISABLE_DSPH
  delete Log;  Log=NULL;
  #endif //DISABLE_DSPH
}

//==============================================================================
/// Creates the output directory for store LineX_BodyX.txt files.
//==============================================================================
void MoorDynPlus::CreateOutDirectory() {
  Dirout=fun::GetCanonicalPath(fun::GetCurrentDir(),Dirout);
  fun::MkdirPath(Dirout);

#ifdef WIN32
  Dirout=Dirout+"\\";
#else
  Dirout=Dirout+"/";
#endif
}

//==============================================================================
/// Creates a JLog2 system if DualSPHysics doesn't send its JLog2 object
//==============================================================================
void MoorDynPlus::CreateLog(){
  Log=new JLog2;
  Log->Init(Dirout+"Run_MoorDynPlus.out");
  Log->AddFileInfo(Dirout+"Run_MoorDynPlus.out","Log file of the MoorDynPlus simulation.");
}

//==============================================================================
/// Returns the complete XML format file for MoorDynPlus.
//==============================================================================
std::string MoorDynPlus::GetXmlFormat(){
  std::string fmt=R"xml(<?xml version="1.0" encoding="UTF-8" ?>
<!-- --------------------------------------------------------------------------- -->
<!-- *** XML format for DualSPHysics-MoorDynPlus coupling.                   *** -->
<!-- --------------------------------------------------------------------------- -->
<special>
    <moorings active="true">
        <start value="4" ramptime="0" comment="Start time of the application of mooring forces with configurable ramp time. (default value=0, ramptime=0)" units_comment="s"/>
        <savevtk_lines value="true" comment="Saves VTK with mooring lines. (default=true)"/>
        <savevtk_moorings value="true" comment="Saves VTK with moorings. (default=true)"/>
        <savecsv_points value="true" comment="Saves CSV with link points. (default=true)"/>
        <savevtk_points value="false" comment="Saves VTK with link points. (default=false)"/>
        <savevtk_nodes value="true" comment="Saves VTK with node data. (default=true)"/>
        <reset_moorings value="false" comment="Restores fairlead positions in MoorDynPlus after creating force points. (default=false)"/>
        <sphfluidvel value="true" minkersum="0.1" comment="Applies the SPH velocity on nodes. minkersum must be between 0 and 1. (default=false, minkersum=0)"/>
        <mooredfloatings>
            <floating active="true" mkbound="45" comment="Mkbound of the floating body the mooring is linked to"/>
            <floating active="true" mkbound="50" comment="Mkbound of the floating body the mooring is linked to"/>
        </mooredfloatings>
        <moordynplus active="true" file="moordynplus.xml" comment="MoorDynPlus configuration file"/>
    </moorings>
</special>

<!-- --------------------------------------------------------------------------- -->
<!-- *** Complete structure in <moordynplus>.                                *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <solver/> %Global solver options (or <solverOptions/>)
    <waves/> %Regular waves
    <bodies/> %Fluid-driven objects
    <connects/> %Virtual connections
    <lines/> %Mooring lines
    <savedata/> %CSV output data
</moordynplus>
)xml";
  fmt+=IEnvironment::GetXmlFormat();
  fmt+=IWaves::GetXmlFormat();
  fmt+=IBody::GetXmlFormat();
  fmt+=IConnection::GetXmlFormatConnect();
  fmt+=ILine::GetXmlFormat();
  fmt+=IOutputManager::GetXmlFormat();
  return fmt;
}

//==============================================================================
/// Saves the complete XML format file for MoorDynPlus.
//==============================================================================
void MoorDynPlus::SaveXmlFormat(const std::string& file)const{
  const std::string fname=file.empty()? "_FmtXML_MoorDynPlus.xml": file;
  std::string error;
  IApi::SaveXmlFormat(fname,MoorDynPlus::GetXmlFormat(),error);
}

//==============================================================================
/// Allocates memory for arrays of integration
//==============================================================================
void MoorDynPlus::AllocateMemoryIntegration(const unsigned size) {
  std::string function="AllocateMemoryIntegration";

  if(size) {
    try {
      X0=new double[size];
      F0=new double[size];
      F1=new double[size];
      //F2=new double[size];
      //F3=new double[size];
      Xt=new double[size];
    }
    catch(std::bad_alloc const&) {
      Run_Exceptioon("Could not allocate the requested memory.");
    }
    ItArrays=true;
    std::memset(X0,0,sizeof(double)*size);
    std::memset(F0,0,sizeof(double)*size);
    std::memset(F1,0,sizeof(double)*size);
    //std::memset(F2,0,sizeof(double)*size);
    //std::memset(F3,0,sizeof(double)*size);
    std::memset(Xt,0,sizeof(double)*size);
  }
}

//==============================================================================
///Receives the log to store (in run.out) and print messages
//==============================================================================
void MoorDynPlus::LogInit(JLog2* log) {
  DsphLog=true;
  if(log)Log=log;
  else Run_Exceptioon("JLog2 object is not initialised.");
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void MoorDynPlus::LoadXml() {
  std::string function="LoadXml";
  XmlReaded=true;
  if(!fun::FileExists(FileIN))Run_ExceptioonFile("MoorDynPlus configuration was not found.",FileIN);
  JXml xml; xml.LoadFile(FileIN);
  const TiXmlNode* node=xml.GetNode(RootNodeXml,false);
  if(!node)Run_Exceptioon("Cannot find the element \'"+RootNodeXml+"\'.");
  ReadXml(&xml);
  SaveXmlFormat(Dirout+"_FmtXML_MoorDynPlus.xml");
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void MoorDynPlus::ReadXml(JXml* sxml) {
  std::string function = "ReadXml";
  std::string place = RootNodeXml;
  TiXmlNode* root;
  if (sxml->GetNode(place, false)) root = (sxml->GetNode(RootNodeXml, false));
  else Run_Exceptioon("Cannot find the element \'" + RootNodeXml + "\'.");

  //TiXmlElement* rootele=(root->ToElement())->FirstChildElement(fun::PrintStr("%s",RootNodeXml).c_str());
  const TiXmlElement* rootele = root->ToElement();
  sxml->CheckElementNames(rootele, true, "solverOptions solver waves bodies connects lines motions savedata output");

  //-Get mode
  Debug=sxml->GetAttributeBool(rootele, "debug", true, false);

  //-Configuration of IEnvironment
  place=RootNodeXml+".solver";
  if (sxml->GetNode(place,false)) {
    Env=new IEnvironment(Log);
    Env->LoadXml(sxml,RootNodeXml);
  } else {
    place=RootNodeXml+".solverOptions";
    if (sxml->GetNode(place,false)) {
      Env=new IEnvironment(Log);
      Env->LoadXml(sxml,RootNodeXml);
    }  else Run_Exceptioon("Section <solver> or <solverOptions> is missing.");
  }

  //-Configuration of IWaves
  place=RootNodeXml+".waves";
  if(sxml->GetNode(place,false)) {
    UseWaves=true;
    Waves=new IWaves(Log);
    Waves->LoadXml(sxml,RootNodeXml);
  }

  //-Configuration of Bodies
  place=RootNodeXml+".bodies";
  if(sxml->GetNode(place,false)) {
    const unsigned nBodiesTag=sxml->CountElements(root,"bodies");
    if(nBodiesTag>1)Run_Exceptioon("Error: There are more \"bodies\" section than one");
    TiXmlElement* eleBodies=(sxml->GetNode(place,false))->ToElement();
    BodyCount=sxml->CountElements(sxml->GetNode(place,false),"body");
    //-Each body
    TiXmlElement* eleBody=eleBodies->FirstChildElement("body");
    for(unsigned b=0; b<BodyCount; b++){
      IBody* body=new IBody(Log);
      body->LoadXml(sxml,place,eleBody,unsigned(Bodies.size()));
      References.push_back(body->GetId());
      CheckReferences(body->GetRef()); //check if exist someone reference equals than this
      CheckDepth(Env,body); //Checks if the user inserts a depth for a body (if not, stores a IEnvironment detph)
      Bodies.push_back(body); //stores the IBody
      if(b+1<BodyCount)eleBody=sxml->GetNextElement(eleBody,"body");
    }
    ConfigBodies();
  }

  //-Configuration of connects
  place=RootNodeXml+".connects";
  std::vector<IConnection*> connects;
  if(sxml->GetNode(place,false)) {
    //-Count "connects" blocks
    const unsigned nConnectsTag=sxml->CountElements(root,"connects");
    if(nConnectsTag>1){Run_Exceptioon("Error: There are more \"connects\" section than one");}
    //-Count connect tags
    TiXmlElement* eleConnects=(sxml->GetNode(place,false))->ToElement();
    const unsigned ConnectionCount=sxml->CountElements(sxml->GetNode(place,false),"connect");
    TiXmlElement* eleConn=eleConnects->FirstChildElement("connect");
    for(unsigned c=0; c<ConnectionCount; c++){
      IConnection* conn=new IConnect(Log);
      conn->LoadXml(sxml,place,eleConn,unsigned(connects.size()));
      CheckConnReferences(conn->GetRef(),connects); //check if exist someone reference equals than this
      connects.push_back(conn); //stores the connect
      if(c+1<ConnectionCount)eleConn=sxml->GetNextElement(eleConn,"connect");
    }
  }

  //-Configuration of lines
  place=RootNodeXml+".lines";
  if(!sxml->GetNode(place,false)) {Run_Exceptioon("Cannot find the element \'"+place+"\'.");  }
  else{
    const unsigned nLinesTag=sxml->CountElements(root,"lines");
    if(nLinesTag>1){Run_Exceptioon("Error: There are more \"lines\" section than one");}
    TiXmlElement* eleLines=(sxml->GetNode(place,false))->ToElement();
    //-Configuration of ILineBase
    std::string placeLinDef=place+".linedefault";
    LineDef=NULL;
    if(sxml->GetNode(placeLinDef,false)) {
      unsigned nLinesDefTag=sxml->CountElements(sxml->GetNode(place,false),"linedefault");
      if(nLinesDefTag>1){Run_Exceptioon("Error: There are more \"linedefault\" section than one");}
      LineDef=new ILineBase();
      LineDef->LoadXml(sxml,place);
    }

    //-Configuration of ILine
    std::string placeLine=place+".line";
    unsigned lcount=sxml->CountElements(sxml->GetNode(place,false),"line");
    TiXmlElement* eleLine=eleLines->FirstChildElement("line");
    for(unsigned l=0; l<lcount; l++){
      ILine* line=new ILine(Log);
      line->LoadXml(sxml,placeLine,eleLine,(unsigned)Lines.size(),connects,LineDef);
      Lines.push_back(line);
      if(line->GetUseOutputLine()){OutLines.push_back(line);} //Stores the lines which will store the data in csv file
      Connections.push_back(line->GetStartNode());
      Connections.push_back(line->GetEndNode());
      if(l+1<lcount)eleLine=sxml->GetNextElement(eleLine,"line");
    }
    LineCount=(unsigned)Lines.size();
  }
  ConfigConnections(connects);
  CheckBodyRefs();
  //-Configuration of IOutput
  place=RootNodeXml+".savedata";
  std::string place2=RootNodeXml+".output"; //-For compatibility with old versions
  if(sxml->GetNode(place,false)||sxml->GetNode(place2,false)) {
    OutManager=new IOutputManager(TimeMax,DtOut);
    OutManager->LoadXml(sxml,RootNodeXml,OutLines);
  }else OutManager=NULL;

}

//==================================================================================
// Checks if there are Fair connections with IBody reference which doesn't exist
//==================================================================================
void MoorDynPlus::CheckBodyRefs(){
  std::string function="CheckBodyRefs";
  std::vector<IConnection*> fairs=GetConnections(TpConnection::vessel);
  for(unsigned c=0; c<fairs.size(); c++){
    const unsigned bRef=fairs[c]->GetRef(); //Gets the body reference for each fairlead
    if(!GetBody(bRef)){ Run_Exceptioon("Error: Cannot find someone IBody with id "+fmdp::ToString<unsigned>(bRef)+"."); }
  }
}

//==================================================================================
/// Checks if all ids of floatings are matching with ids of Bodies
//==================================================================================
void MoorDynPlus::CheckFtIds(const unsigned ids[],const unsigned numFt)const {
  std::string function="CheckFtIds";
  for(unsigned i=0; i<numFt; i++) {
    const IBody* body=GetBody(ids[i]);
    if(!body) Run_Exceptioon("Error: Cannot find someone IBody with id "+fmdp::ToString<unsigned>(ids[i])+".");
  }
}

//==============================================================================
/// Searches if Bodies arrays contains some NULL
/// ( When user doesn't write lines for any IBody )
/// If founds some NULL deletes it and updates number of Bodies
//==============================================================================
void MoorDynPlus::ConfigBodies() {
  //-Searches Null and deletes it
  unsigned numBodies=(unsigned)Bodies.size();
  for(unsigned m=0; m<numBodies; m++) {
    if(Bodies[m]==NULL) {
      for(unsigned mn=m; mn<numBodies-1; mn++) {Bodies[mn]=Bodies[mn+1];}
      BodyCount--;
    }
  }
  //-Sort by id
  numBodies=(unsigned)Bodies.size(); //Updates if was modify
  for(unsigned c=0;c<numBodies-1;c++) {
    for(unsigned c2=c+1;c2<numBodies;c2++) {
      if(Bodies[c]->GetRef()>Bodies[c2]->GetRef()) { //Sort by ftid and changes Number
        IBody* mo=Bodies[c];
        Bodies[c]=Bodies[c2];
        Bodies[c]->SetId(c2);
        Bodies[c2]=mo;
        Bodies[c2]->SetId(c);
      }
    }
  }
  BodyCount=(unsigned)Bodies.size();
}

//==============================================================================
/// Configures the Connections
//==============================================================================
void MoorDynPlus::ConfigConnections(std::vector<IConnection*> connects){
  std::string function="ConfigConnections";
  //-Configures connect Connections
  std::vector<IConnection*> conns_temp;
  for(unsigned c=0; c<connects.size(); c++){
    IConnection* conn=connects[c]; //Gets the current connect
    const unsigned ref=conn->GetRef();
    for(unsigned l=0; l<LineCount; l++){
      const ILine* line=Lines[l]; //Gets the current line
      if(line->GetUseConnect()){
        std::vector<IConnection*> connsLine=line->GetConnections(TpConnection::connect); //Gets connects
        for(unsigned c=0; c<line->GetNConns(); c++){
          if(connsLine[c]->GetRef()==ref){
            if(std::find(conns_temp.begin(),conns_temp.end(),connsLine[c])==conns_temp.end()) {
              conns_temp.push_back(conn); //-Attached does not contain line
              break; // Goes out of the loop
            }
          }
        }
      }
    }
  }

  //-Checks if all connects are used
  if(connects.size()!=conns_temp.size())Log->PrintfWarning("There are \"connects\" not used by the lines.");
  for(unsigned c=0;c<connects.size();c++){
    if(std::find(conns_temp.begin(),conns_temp.end(),connects[c])==conns_temp.end())delete connects[c];
  }
  //-Stores the number of connects used
  ConnCount=(unsigned)conns_temp.size();
  //-Configures anch and fair Connections
  std::vector<IConnection*> connections_temp;
  for(unsigned l=0; l<LineCount; l++){
    const ILine* line=Lines[l]; //gets the current line
    std::vector<IConnection*> connections=line->GetConnections(); //Gets all connections
    for(unsigned c=0; c<line->GetNConnections(); c++){
      IConnection* connection=connections[c]; //Gets the current connect
      if(connection->GetType()!=TpConnection::connect)connections_temp.push_back(connection);//If the connection isn not a connect
    }
  }
  //-Stores the number of all connections
  ConnectionCount=(unsigned)connections_temp.size()+ConnCount;
  Connections.clear();
  //-Orders the connections
  //Stores connect Connections
  for(unsigned c=0; c<ConnCount; c++){
    Connections.push_back(conns_temp[c]);
    Connections[c]->SetId(c);
  }
  //Stores anch and fair Connections
  for(unsigned c=ConnCount; c<ConnectionCount; c++){
    Connections.push_back(connections_temp[c-ConnCount]);
    Connections[c]->SetId(c);
    if(Connections[c]->IsFixed()){AnchCount++;}
    else if(Connections[c]->IsVessel()){FairCount++;}
  }
  ConnectionCount=(unsigned)Connections.size();
}

//==============================================================================
/// Checks if exists equals references
//==============================================================================
void MoorDynPlus::CheckReferences(const unsigned ref) {
  std::string function="CheckReferences";
  for(unsigned m=0; m<Bodies.size(); m++){
    if(Bodies[m] && Bodies[m]->GetRef()==ref) Run_Exceptioon(fun::PrintStr("Body ref=%s is duplicated.",fmdp::ToString(ref).c_str()));
  }
}

//==============================================================================
/// Checks if exists equals references
//==============================================================================
void MoorDynPlus::CheckConnReferences(const unsigned ref,std::vector<IConnection*> conns) {
  std::string function="CheckConnReferences";
  for(unsigned m=0; m<(unsigned)conns.size(); m++){
    if(conns[m] && conns[m]->GetRef()==ref) Run_Exceptioon(fun::PrintStr("Connect ref=%s is duplicated.",fmdp::ToString(ref).c_str()));
  }
}

//==============================================================================
/// Checks depth value of body and changes it if doesn't initialized
//==============================================================================
void MoorDynPlus::CheckDepth(IEnvironment* env,IBody* body) {
  if(body->GetDepth()==DBL_MAX) {
    if(env->GetDepth()!=DBL_MAX){
      body->SetDepth(env->GetDepth());
    }
  }
}

//==============================================================================
/// Return a pointer to array of IBody
//==============================================================================
IBody* MoorDynPlus::GetBody(const unsigned ref)const {
  IBody* body=NULL;
  for(unsigned m=0; m<BodyCount && !body; m++) if(Bodies[m]->GetRef()==ref) body=Bodies[m];
  return body;
}

//==============================================================================
/// Returns a pointer to IBody that belongs to the line sent
//==============================================================================
IBody* MoorDynPlus::GetBody(ILine* line)const {
  IBody* body=NULL;
  std::vector<IConnection*> fairs=line->GetConnections(TpConnection::vessel); //Gets Fairs
  for(unsigned c=0; c<fairs.size() && !body; c++){ //For each fair
    const unsigned ref=fairs[c]->GetRef(); //Gets ref of the current fairlead
    for(unsigned m=0; m<BodyCount; m++) if(Bodies[m]->GetRef()==ref) body=Bodies[m];
  }
  return body;
}

//==============================================================================
/// Return a pointer to array of lines of IBody
//==============================================================================
std::vector<ILine*> MoorDynPlus::GetLines(IBody* body_in)const {
  std::vector<ILine*> lines;
  const unsigned nL=body_in->GetNLines(); // num lines

  const IBody* body=body_in; //Current body
  for(unsigned l=0; l<nL; l++) lines.push_back(body->GetLines()[l]);

  return lines;
}

//==============================================================================
/// Return a pointer to array of lines of IBody by id
//==============================================================================
std::vector<ILine*> MoorDynPlus::GetLines(const unsigned ref)const {
  std::vector<ILine*> lines;
  for(unsigned l=0; l<Lines.size(); l++) {
    ILine* line=Lines[l];
    if(line->GetUseFair()){
      std::vector<IConnection*> connsF=line->GetConnections(TpConnection::vessel);
      for(unsigned c=0; c<connsF.size(); c++){
        if(connsF[c]->GetRef()==ref){lines.push_back(line);break;}
      }
    }
  }
  return lines;
}

//==============================================================================
/// Return a pointer to array of lines without body
//==============================================================================
std::vector<ILine*> MoorDynPlus::GetLinesNoBody()const {
  std::vector<ILine*> lines;
  for(unsigned l=0; l<Lines.size(); l++) {
    ILine* line=Lines[l];
    if(!line->GetUseFair())lines.push_back(line);
  }
  return lines;
}

//==============================================================================
/// Return a pointer to array of connections of a Type
//==============================================================================
std::vector<IConnection*> MoorDynPlus::GetConnections(const TpConnection type)const {
  std::vector<IConnection*> connections;//Stores the connections by type
  for(unsigned c=0; c<ConnectionCount; c++) {
    IConnection* conn=Connections[c];
    if(conn->GetType()==type){connections.push_back(conn);}
  }
  return connections;
}

//==============================================================================
/// Searches the connected lines with a connect IConnection
//==============================================================================
void MoorDynPlus::AddAttachedLines(){
  std::vector<IConnection*> conns=GetConnections(TpConnection::connect); //-Catches the connects connections
  for(unsigned cc=0; cc<ConnCount; cc++){
    IConnection* conn=conns[cc]; //For each connect connection
    const unsigned ref=conn->GetRef();
    for(unsigned l=0; l<LineCount; l++){ // Searches the connected lines to this connection
      ILine* line=Lines[l];
      //-If there are connects connections with the same reference,add the line to this connect
      if(line->GetNConns(ref)>0)conn->AddLineToConnect(line);
    }
  }
}

//==============================================================================
/// Calls to setups of all objects.
//==============================================================================
void MoorDynPlus::Setup() {
  std::string function="Setup";
  double* ucurr=fmdp::GetArray(3);

  //-Setup of Connections
  for(unsigned c=0;c<ConnectionCount;c++)if(Connections[c])Connections[c]->Setup(Env);

  //-Setup of Waves
  if(UseWaves && Waves)Waves->Setup(Env->GetGMagnitude());

  //-Setup of Sea Floor Geometry
  Env->SaveFloorGeoVtk(Dirout);

  //-Setup of lines
  for(unsigned l=0; l<LineCount; l++) {
    ILine* line=Lines[l]; //current line
    IBody* body=NULL;
    if(line->GetUseFair())body=GetBody(line); //-Gets its body
    line->Setup(Dirout,Env,UseWaves?Waves:NULL,body);
    line->SetupWaves(ucurr,0.0);
    for(unsigned c=0; c<line->GetNConnections(); c++) {
      IConnection* conn=line->GetConnections()[c]; //current IConnection
      if((conn->GetType()<TpConnection::fixed)||(conn->GetType()>TpConnection::connect)){
        Run_Exceptioon("Error: Wrong IConnection type found: "+ fmdp::ToString(conn->GetType())+" in ILine: "+fmdp::ToString(line->GetId())+ ".");
      }
      conn->AddLineToConnect(line);
    }
  }
  //- Check if dtm was adjusted
  if(Env->GetDtMmod()) Log->PrintfWarning("Adjusted dtM to %g for fairlead calculations.",Env->GetDtM0());

  //-Setup of Bodies
  for(unsigned m=0; m<BodyCount; m++) {
    IBody* body=Bodies[m]; //current body
    std::vector<ILine*> lines=GetLines(body->GetRef());
    body->Setup(Dirout,Env,lines);
  }

  //-Setup of Outputs
  if(OutManager){OutManager->Setup(Dirout);}

  //-Attaches the lines with connects
  AddAttachedLines();

  //Free array
  delete[] ucurr;
}

//==================================================================================
/// Prepares the States
//==================================================================================
void MoorDynPlus::PrepareState() {
  unsigned n=ConnCount*NStateVars;
  for(unsigned l=0; l<LineCount; l++) {
    ILine* line=Lines[l];
    line->SetIndex(n); // assign start index of each line
    n+=(line->GetN()-1)*NStateVars;  // add 6 state variables for each internal node
  }
  // make state vector
  NX=n;  // size of state vector array

  AllocateMemoryIntegration(NX);  //reserves memory for integration arrays arrays with size NX
}

//==================================================================================
/// Initialize system,including trying catenary IC gen of Lines
//==================================================================================
void MoorDynPlus::InitSystem(double X[],double XD[],const unsigned ftmkbound[]
  ,const unsigned numFts,const tdouble3 ftcenter[],const tfloat3 ftangles[])
{
  double* x=X;
  // double* xd=XD;

  std::vector<IConnection*> connAnch=GetConnections (TpConnection::fixed);
  std::vector<IConnection*> connConns=GetConnections(TpConnection::connect);

  //-Set positions of fairleads based on the initial position of each body.
  for(unsigned b=0;b<BodyCount;b++){
    const IBody* body=Bodies[b];
    tdouble3 center=TDouble3(x[0],x[1],x[2]);
    tfloat3 angles=TFloat3(float(x[3]),float(x[4]),float(x[5]));
    if(ftmkbound && ftcenter && ftangles){
      unsigned cf=0;
      for(;cf<numFts && ftmkbound[cf]!=body->GetRef();cf++);
      if(cf<numFts){
        center=ftcenter[cf];
        angles=ftangles[cf];
      }
    }
    misc::RotMat(angles.x,angles.y,angles.z,TransMat);
    const std::vector<IConnection*> connFair=body->GetFairs();
    for(unsigned f=0; f<connFair.size(); f++)connFair[f]->InitFairlead(center,TransMat);
  }

  //-For connect types,write the coordinates to the state vector
  for(unsigned c=0; c<ConnCount; c++)  connConns[c]->InitConnect(X0+6*c); //Connects. 6 for each connect
  //-Go through lines and Initialize internal node positions using quasi-static model
  for(unsigned l=0; l<LineCount; l++) {
    ILine* line=Lines[l];
    line->Initialize(X0+line->GetIndex());   // lines
  }
}

//==================================================================================
/// Finalizing ICs using dynamic relaxation
//==================================================================================
void MoorDynPlus::DoDynamicRelaxIC() {
  Log->Printf("\nFinalizing ICs using dynamic relaxation( %.2f X normal drag ).",Env->GetICDfac());

  for(unsigned l=0; l<LineCount; l++) Lines[l]->ScaleDrag(Env->GetICDfac()); // boost drag coefficient

  if(Env->GetICTmax()>0 && Env->GetICdt()<=0) Run_Exceptioon("dtIC must be greater than zero for IC generation.");
  const int niic=int(Env->GetICdt()>0? ceil(Env->GetICTmax()/Env->GetICdt()): 0);  // max Number of IC gen time steps
  tdouble3 ffair; // array to temporarily store fairlead force components
  double* fairTens=fmdp::GetArray(FairCount); // pointer to double for store tensions for analyzing convergence
  double* fairTensLast=fmdp::GetArray(FairCount); // pointer to double for store tensions for analyzing convergence
  double* fairTensLast2=fmdp::GetArray(FairCount); // pointer to double for store tensions for analyzing convergence

  unsigned lf=0; // Fairlead index
  unsigned progress; // Used to store the current progress of the simulation
  double t=0.0; // Convergence current time
  bool converged=false; // Indicates if IC tensions are converged
  double dtM=Env->GetDtM0();  // last mooring model time step size (s)
  int iic; //Main loop iterator
  std::vector< std::vector<double>> fairTension; //Store [time,FairTension] for each step
  if(niic>0) {
    const double dtmic=GetDynamicDtM(0.0,Env->GetDtM0(),true);
    const double substeps=ceil(Env->GetICdt()/dtmic);
    Log->Printf("  IC dtM estimate: %g s (~%.0f substeps per dtIC=%g s).",dtmic,substeps,Env->GetICdt());
    if(substeps>1000000.0)
      Run_Exceptioon(fun::PrintStr("IC generation would require %.0f MoorDynPlus substeps per dtIC. Reduce bending/contact stiffness, reduce line segments, or disable automatic dtM only after checking stability.",substeps));
  }
  // loop through IC generation time analysis time steps
  for(iic=0; iic<niic; iic++) {
    progress=iic*100/niic;  // Get current generation progress
    IApi::ShowIcProgressBar(progress);    // Show progress by console
    const double ttarget=(iic+1)*Env->GetICdt();
    dtM=IntegrateTo(&t,ttarget-t,true);

    // store previous fairlead tensions for comparison
    for(lf=0; lf<FairCount; lf++) {
      fairTensLast2[lf]=fairTensLast[lf];
      fairTensLast[lf]=fairTens[lf];
    }

    std::vector<IConnection*> conFair=GetConnections(TpConnection::vessel); //Returns Fairlead Connections
    // go through connections to get fairlead forces
    for(lf=0; lf<FairCount; lf++) {
      ffair=conFair[lf]->GetFnet();
      fairTens[lf]=sqrt(fgeo::ProductScalar(ffair,ffair));
    }
    //Store fairlead tensions for print by console
    if(FairCount){
      int size=static_cast<int>(fairTension.size());
      fairTension.resize(size+1,std::vector<double>(2,0.0));
      fairTension[size][0]=t;
      fairTension[size][1]=fairTens[0];
    }

     // check for convergence (compare current tension at each fairlead with previous two values)
    if(iic>2) {
      for(lf=0; lf<FairCount; lf++){
        const double den1=std::max(std::abs(fairTensLast [lf]),1e-12);
        const double den2=std::max(std::abs(fairTensLast2[lf]),1e-12);
        if((std::abs(fairTens[lf]-fairTensLast [lf])/den1>Env->GetICthresh()) ||
           (std::abs(fairTens[lf]-fairTensLast2[lf])/den2>Env->GetICthresh()))break;
      }
      if(lf==FairCount) {  // if we made it with all cases satisfying the threshold
        converged=true;
        break; // break out of the time stepping loop
      }
    }
  }
  IApi::ShowIcProgressBar();
  if(converged) Log->Printf("\nFairlead tensions converged to %.4g %% after %.6g seconds.",Env->GetICthresh()*100.0,t);
  else if(niic) Log->PrintfWarning("Fairlead tensions did not converge after %.6g seconds.",t);
  for(unsigned l=0; l<LineCount; l++) {
    Lines[l]->ScaleDrag(1.0/Env->GetICDfac()); // restore drag coefficients
    Lines[l]->SetTime(0.0);    // reset time to zero so first output line doesn't start at>0 s
  }
  //for(int i=0; i<static_cast<int>(fairTension.size()); i++)  to start of line
  int size=static_cast<int>(fairTension.size());
  if(size>0)Log->Printf("  t=%.f s,tension at first fairlead is %.4f N.",fairTension[size-1][0],fairTension[size-1][1]);   // write status update and send cursor back

  // @mth: new approach to be implemented
  //  // ------------------------- calculate wave time series if needed -------------------
  //  if(env.WaveKin==2)
  //  {
  //    for(unsigned l=0; l<LineCount; l++)
  //      LineList[l].makeWaveKinematics( 0.0 );
  //  }

  AllOutput(0,dtM,true);   // writes outputs for t=0

  //Free and clear vectors
  fairTension.clear();
  delete[] fairTens;
  delete[] fairTensLast;  delete[] fairTensLast2;
}

//==============================================================================
/// Runge-Kutta 2 integration routine (integrates X0 and time)
//==============================================================================
double MoorDynPlus::GetDynamicDtM(double time,double dtmax,bool icgen)const{
  double dtm=dtmax;
  if(Env->GetDtMauto()){
    const double proptime=(icgen? 0.0: time);
    for(unsigned l=0;l<LineCount;l++){
      ILine* line=Lines[l];
      if(line && !line->GetDisabled())dtm=std::min(dtm,line->EstimateDtM(proptime));
    }
  }
  if(!std::isfinite(dtm) || dtm<=0)Run_Exceptioon(fun::PrintStr("Invalid MoorDynPlus time step %g at t=%g.",dtm,time));
  return dtm;
}

//==============================================================================
/// Integrates the model using variable MoorDynPlus substeps up to the target time.
//==============================================================================
double MoorDynPlus::IntegrateTo(double* t0,double dt,bool icgen){
  const double tini=*t0;
  const double tend=tini+dt;
  double dtlast=std::min(std::abs(dt),Env->GetDtM0());
  while(*t0<tend){
    double dtm=GetDynamicDtM(*t0,Env->GetDtM0(),icgen);
    dtm=std::min(dtm,tend-*t0);
    if(dtm<=0 || !std::isfinite(dtm))Run_Exceptioon(fun::PrintStr("Invalid MoorDynPlus substep %g at t=%g.",dtm,*t0));
    Rk2(t0,dtm,icgen);
    dtlast=dtm;
  }
  return dtlast;
}

//==============================================================================
/// Runge-Kutta 2 integration routine (integrates X0 and time)
//==============================================================================
void MoorDynPlus::Rk2(double* t0,double dt,bool icgen){
  std::string function="Rk2";
  std::string textExc="NaN value detected in MoorDynPlus state at dynamic relaxation time";
  unsigned step;
  //-Gets derivatives at t0. F0=f( t0,x0 );
  step=1;RHSmaster(X0,F0,*t0,dt,icgen);
  //-Check for Not-A-Number
  if(fmdp::CheckForNan(X0,NX)) Run_Exceptioon(fun::PrintStr("%d %s %g s.",step,textExc.c_str(),*t0));
  //-Integrates to t0 +dt/2. x1=x0+dt*F0/2.0;
  for(unsigned i=0; i<NX; i++) Xt[i]=X0[i]+0.5*dt*F0[i];
  //-Gets derivatives at t0 +dt/2.  F1=f( t1,x1 );
  step=2;RHSmaster(Xt,F1,*t0+0.5*dt,dt,icgen);
  //-Integrates X0 to t0+dt
  for(unsigned i=0; i<NX; i++) X0[i]=X0[i]+dt*F1[i];
  //-Check for Not-A-Number
  if(fmdp::CheckForNan(X0,NX)) Run_Exceptioon(fun::PrintStr("%d %s %g s.",step,textExc.c_str(),*t0));
  //-Update time
  *t0=*t0+dt;
}

//==============================================================================
/// Master function to handle time stepping (updated in v1.0.1 to follow MoorDynPlus F)
//==============================================================================
void MoorDynPlus::RHSmaster(const double X[],double Xd[],double t,double dt,bool icgen){
  std::fill(Xd,Xd+NX,0.0);
  //std::vector<IConnection*> connAnch=GetConnections(TpConnection::fixed  ); ///<Anchors connections //This kind of connection doesn't used here
  std::vector<IConnection*> connFairs=GetConnections (TpConnection::vessel ); ///<Fairs connections
  std::vector<IConnection*> connConns=GetConnections (TpConnection::connect); ///<Connects connections
  std::vector<IConnection*> connections=GetConnections(); ///<All connections
  // extrapolate instaneous fairlead positions
  for(unsigned l=0; l<FairCount; l++) { connFairs[l]->UpdateFairlead(t); }
  // calculate forces on all connection objects
  for(unsigned l=0; l<ConnectionCount; l++) { connections[l]->GetNetForceAndMass(); }
  // calculate connect dynamics(including contributions from latest line dynamics,above,as well as hydrodynamic forces)
  for(unsigned l=0; l<ConnCount; l++) { connConns[l]->DoRHS((X+6*l),(Xd+6*l),t); }
  // calculate line dynamics
  for(unsigned l=0; l<LineCount; l++) {
    ILine* line=Lines[l];
    if(!line->GetDisabled())line->DoRHS((X+line->GetIndex()),(Xd+line->GetIndex()),t,dt,icgen);
  }
}

//==============================================================================
/// Refreshes output quantities at the integrated state without calculating derivatives.
//==============================================================================
void MoorDynPlus::UpdateOutputState(double t,double dt){
  std::vector<IConnection*> connFairs=GetConnections(TpConnection::vessel);
  for(unsigned l=0; l<FairCount; l++)connFairs[l]->UpdateFairlead(t);

  std::vector<IConnection*> connConns=GetConnections(TpConnection::connect);
  for(unsigned l=0; l<ConnCount; l++){
    const double* x=X0+NStateVars*l;
    connConns[l]->SetState(TDouble3(x[3],x[4],x[5]),TDouble3(x[0],x[1],x[2]),t);
  }

  for(unsigned l=0; l<LineCount; l++){
    ILine* line=Lines[l];
    if(!line->GetDisabled())
      line->DoRHS(X0+line->GetIndex(),F1+line->GetIndex(),t,dt,false,false,false);
  }

  for(unsigned l=0; l<ConnectionCount; l++)Connections[l]->GetNetForceAndMass();
}

//==================================================================================
///Function to Configure the initial boundary conditions.
/// Used by external software coupling
//==================================================================================
int MoorDynPlus::LinesInit(double X[],double XD[],const std::string filexml
  ,const std::string nodexml,const char* dir,const tfloat3 gravity,const double tmax
  ,const double dtout,const bool usesphfluidvel,const unsigned ftmkbound[]
  ,const unsigned numFts,const tdouble3 ftcenter[],const tfloat3 ftangles[]) {
  std::string function="LinesInit";
  std::string dir_in=dir;
  if((numFts==0) || (!ftmkbound)) Run_Exceptioon("The number of driven-object floatings cannot be 0.");
  if(dir_in!="") Dirout=dir;
  else CreateOutDirectory();
  Log->Print(IApi::GetLicense());
  FileIN=filexml;
  RootNodeXml=nodexml;
  TimeMax=tmax;
  DtOut=dtout;
  UseSphFluidVel=usesphfluidvel;
  if(!XmlReaded) LoadXml();  //Check if Xml was read before
  Env->SetG(gravity);
  Env->SetTimeMax(tmax);
  Setup();
  CheckFtIds(ftmkbound,numFts);
  PrepareState();
  InitSystem(X,XD,ftmkbound,numFts,ftcenter,ftangles);
  VisuConfig();
  DoDynamicRelaxIC();
  VisuIniTen();
  return 0;
}

//==================================================================================
/// Initializes MoorDynPlus from a saved restart state.
//==================================================================================
int MoorDynPlus::LinesInitRestart(const std::string filexml
  ,const std::string nodexml,const char* dir,const tfloat3 gravity
  ,const double tmax,const double dtout,const unsigned ftmkbound[]
  ,const unsigned numFts,JBinaryData* data)
{
  std::string function="LinesInitRestart";
  std::string dir_in=dir;
  if((numFts==0) || (!ftmkbound)) Run_Exceptioon("The number of driven-object floatings cannot be 0.");
  if(!data)Run_Exceptioon("MoorDynPlus restart data is not available.");
  if(dir_in!="") Dirout=dir;
  else CreateOutDirectory();
  if(!Log)CreateLog();
  Log->Print(IApi::GetLicense());
  FileIN=filexml;
  RootNodeXml=nodexml;
  TimeMax=tmax;
  DtOut=dtout;
  if(!XmlReaded) LoadXml();
  Env->SetG(gravity);
  Env->SetTimeMax(tmax);
  Setup();
  CheckFtIds(ftmkbound,numFts);
  PrepareState();
  LoadRestartState(data);
  VisuConfig();
  Log->Printf("MoorDynPlus restart state loaded at t=%g s.",data->GetvDouble("MdpTimeStep"));
  return 0;
}

//==================================================================================
/// Saves MoorDynPlus dynamic state for restart.
//==================================================================================
void MoorDynPlus::SaveRestartState(JBinaryData* data)const{
  if(!data)Run_Exceptioon("JBinaryData object is not available.");
  data->SetvBool("MdpRestart",true);
  data->SetvUint("MdpBodyCount",BodyCount);
  data->SetvUint("MdpLineCount",LineCount);
  data->SetvUint("MdpConnectionCount",ConnectionCount);
  data->SetvUint("MdpFairCount",FairCount);
  data->SetvUint("MdpConnCount",ConnCount);
  data->SetvUint("MdpNX",NX);
  data->SetvUint("MdpPart",Part);
  data->SetvDouble("MdpNextTime",NextTime);
  data->SetvDouble("MdpDtOut",DtOut);
  const double timestep=data->GetvDouble("TimeStep",true,0);
  data->SetvDouble("MdpTimeStep",timestep);

  if(NX){
    double* vx=data->CreateArrayDouble("MdpX0",NX,false);
    std::copy(X0,X0+NX,vx);
  }

  data->SetvBool("MdpUseSphFluidVel",UseSphFluidVel);
  if(UseSphFluidVel){
    unsigned fvelcount=0;
    for(unsigned cl=0;cl<LineCount;cl++)fvelcount+=Lines[cl]->GetN()+1;
    data->SetvUint("MdpFvelCount",fvelcount);
    if(fvelcount){
      tdouble3* fvel=data->CreateArrayDouble3("MdpFvel",fvelcount,false);
      unsigned cfvel=0;
      for(unsigned cl=0;cl<LineCount;cl++){
        const std::vector<tdouble3> linefvel=Lines[cl]->GetNodeFluidVel();
        std::copy(linefvel.begin(),linefvel.end(),fvel+cfvel);
        cfvel+=unsigned(linefvel.size());
      }
    }
  }

  if(LineCount){
    byte* disabled=data->CreateArrayByte("MdpLineDisabled",LineCount,false);
    byte* broken  =data->CreateArrayByte("MdpLineBroken"  ,LineCount,false);
    unsigned* bnode=data->CreateArrayUint("MdpLineBrokenNode",LineCount,false);
    unsigned* bseg =data->CreateArrayUint("MdpLineBrokenSeg" ,LineCount,false);
    for(unsigned cl=0;cl<LineCount;cl++){
      const ILine* line=Lines[cl];
      disabled[cl]=(line->GetDisabled()? 1: 0);
      broken  [cl]=(line->GetBroken  ()? 1: 0);
      bnode[cl]=line->GetBrokenNode();
      bseg [cl]=line->GetBrokenSeg();
    }
  }

  if(ConnectionCount){
    byte* disabled=data->CreateArrayByte("MdpConnDisabled",ConnectionCount,false);
    tdouble3* pos =data->CreateArrayDouble3("MdpConnPos" ,ConnectionCount,false);
    tdouble3* vel =data->CreateArrayDouble3("MdpConnVel" ,ConnectionCount,false);
    tdouble3* fnet=data->CreateArrayDouble3("MdpConnFnet",ConnectionCount,false);
    tdouble3* rhs =data->CreateArrayDouble3("MdpConnRhs" ,ConnectionCount,false);
    tdouble3* rves=data->CreateArrayDouble3("MdpConnRves",ConnectionCount,false);
    tdouble3* rdves=data->CreateArrayDouble3("MdpConnRdves",ConnectionCount,false);
    double* t0=data->CreateArrayDouble("MdpConnT0",ConnectionCount,false);
    double* ctime=data->CreateArrayDouble("MdpConnTime",ConnectionCount,false);
    for(unsigned cc=0;cc<ConnectionCount;cc++){
      const IConnection* conn=Connections[cc];
      disabled[cc]=(conn->GetDisabled()? 1: 0);
      pos [cc]=conn->GetPositions();
      vel [cc]=conn->GetVelocity();
      fnet[cc]=conn->GetFnet();
      rhs [cc]=conn->GetRhs();
      rves[cc]=conn->GetVesselPosition();
      rdves[cc]=conn->GetVesselVelocity();
      t0[cc]=conn->GetT0();
      ctime[cc]=conn->GetTime();
    }
  }
}

//==================================================================================
/// Loads MoorDynPlus dynamic state for restart.
//==================================================================================
void MoorDynPlus::LoadRestartState(JBinaryData* data){
  if(!data || !data->GetvBool("MdpRestart",true,false))
    Run_Exceptioon("MoorDynPlus restart data is missing.");
  if(data->GetvUint("MdpBodyCount")!=BodyCount
    || data->GetvUint("MdpLineCount")!=LineCount
    || data->GetvUint("MdpConnectionCount")!=ConnectionCount
    || data->GetvUint("MdpFairCount")!=FairCount
    || data->GetvUint("MdpConnCount")!=ConnCount
    || data->GetvUint("MdpNX")!=NX)
    Run_Exceptioon("MoorDynPlus restart data does not match the XML configuration.");

  Part=data->GetvUint("MdpPart",true,0);
  NextTime=data->GetvDouble("MdpNextTime",true,0);
  DtOut=data->GetvDouble("MdpDtOut",true,DtOut);
  const double timestep=data->GetvDouble("MdpTimeStep");

  if(NX)data->CopyArrayData("MdpX0",NX,X0);

  UseSphFluidVel=data->GetvBool("MdpUseSphFluidVel",true,data->GetArray("MdpFvel")!=NULL);
  if(UseSphFluidVel){
    unsigned fvelcount=0;
    for(unsigned cl=0;cl<LineCount;cl++)fvelcount+=Lines[cl]->GetN()+1;
    if(fvelcount && !data->GetArray("MdpFvel"))
      Run_Exceptioon("MoorDynPlus restart fluid-velocity data is missing.");
    if(data->GetvUint("MdpFvelCount",true,fvelcount)!=fvelcount)
      Run_Exceptioon("MoorDynPlus restart fluid-velocity data does not match the XML configuration.");
    std::vector<tdouble3> fvel(fvelcount);
    if(fvelcount)data->CopyArrayData("MdpFvel",fvelcount,fvel.data());
    unsigned cfvel=0;
    for(unsigned cl=0;cl<LineCount;cl++){
      const unsigned linecount=Lines[cl]->GetN()+1;
      Lines[cl]->SetNodeFluidVel(std::vector<tdouble3>(fvel.begin()+cfvel,fvel.begin()+cfvel+linecount));
      cfvel+=linecount;
    }
  }
  else{
    for(unsigned cl=0;cl<LineCount;cl++)
      Lines[cl]->SetNodeFluidVel(std::vector<tdouble3>(Lines[cl]->GetN()+1,TDouble3(0)));
  }

  if(LineCount){
    std::vector<byte> disabled(LineCount);
    std::vector<byte> broken(LineCount);
    std::vector<unsigned> bnode(LineCount);
    std::vector<unsigned> bseg(LineCount);
    data->CopyArrayData("MdpLineDisabled",LineCount,disabled.data());
    data->CopyArrayData("MdpLineBroken"  ,LineCount,broken.data());
    data->CopyArrayData("MdpLineBrokenNode",LineCount,bnode.data());
    data->CopyArrayData("MdpLineBrokenSeg" ,LineCount,bseg.data());
    for(unsigned cl=0;cl<LineCount;cl++)
      Lines[cl]->SetRestartState(disabled[cl]!=0,broken[cl]!=0,bnode[cl],bseg[cl],timestep);
  }

  if(ConnectionCount){
    std::vector<byte> disabled(ConnectionCount);
    std::vector<tdouble3> pos(ConnectionCount),vel(ConnectionCount),fnet(ConnectionCount);
    std::vector<tdouble3> rhs(ConnectionCount),rves(ConnectionCount),rdves(ConnectionCount);
    std::vector<double> t0(ConnectionCount),ctime(ConnectionCount);
    data->CopyArrayData("MdpConnDisabled",ConnectionCount,disabled.data());
    data->CopyArrayData("MdpConnPos" ,ConnectionCount,pos.data());
    data->CopyArrayData("MdpConnVel" ,ConnectionCount,vel.data());
    data->CopyArrayData("MdpConnFnet",ConnectionCount,fnet.data());
    data->CopyArrayData("MdpConnRhs" ,ConnectionCount,rhs.data());
    data->CopyArrayData("MdpConnRves",ConnectionCount,rves.data());
    data->CopyArrayData("MdpConnRdves",ConnectionCount,rdves.data());
    data->CopyArrayData("MdpConnT0",ConnectionCount,t0.data());
    data->CopyArrayData("MdpConnTime",ConnectionCount,ctime.data());
    for(unsigned cc=0;cc<ConnectionCount;cc++)
      Connections[cc]->SetRestartState(disabled[cc]!=0,pos[cc],vel[cc],fnet[cc]
        ,rhs[cc],rves[cc],rdves[cc],t0[cc],ctime[cc]);
  }

  if(NX){
    RHSmaster(X0,F0,timestep,Env->GetDtM0(),false);
    for(unsigned cc=0;cc<ConnectionCount;cc++)Connections[cc]->GetNetForceAndMass();
  }
}

//==================================================================================
/// This function now handles the assignment of fairlead boundary conditions, time stepping, and collection of resulting forces at fairleads
/// It can also be called externally for fairlead-centric coupling.
//==================================================================================
int MoorDynPlus::FairleadsCalc(const unsigned numFts,double*** rFairIn,double*** rdFairIn,double*** fFairIn,double* t_in,double* dt_in) {
  std::string function="FairleadsCalc";

  double t=*t_in;    // this is the current time
  const double dtC=*dt_in;  // this is the coupling time step
  double dtMout=dtC;

  if(dtC>0) { // if DT>0, do simulation, otherwise leave passed fFairs unadjusted.
    // send latest fairlead kinematics to fairlead objects
    for(unsigned b=0; b<numFts; b++){
      CheckBody(b);
      const IBody* body=Bodies[b];
      std::vector<IConnection*> connFairs=body->GetFairs(); //Get Fair connections of IBody passed
      const unsigned nFairs_m=body->GetNFairs(); //Get num of Fairs connections of this body
      for(unsigned l=0; l<nFairs_m; l++) {
        const tdouble3 rfairin=TDouble3(rFairIn[b][l][0],rFairIn[b][l][1],rFairIn[b][l][2]);
        const tdouble3 rdfairin=TDouble3(rdFairIn[b][l][0],rdFairIn[b][l][1],rdFairIn[b][l][2]);
        if(!connFairs[l]->GetDisabled()) connFairs[l]->InitiateStep(rfairin,rdfairin,t);
      }
    }
    // loop through line integration time steps (integrate solution forward by dtC)
    dtMout=IntegrateTo(&t,dtC,false); // call RK2 time integrator with variable substeps
    UpdateOutputState(t,dtMout);
    for(unsigned b=0; b<numFts; b++){
      // go through connections to get fairlead forces
      CheckBody(b);
      const IBody* body=Bodies[b];
      std::vector<IConnection*> connFairs=body->GetFairs(); //Get Fair connections of IBody passed
      const unsigned nFairs_m=body->GetNFairs(); //Get num of Fairs connections of this body
      for(unsigned l=0; l<nFairs_m; l++) {
        if(!connFairs[l]->GetDisabled()){
          tdouble3 ffairin=connFairs[l]->GetFnet();
          fFairIn[b][l][0]=ffairin.x;
          fFairIn[b][l][1]=ffairin.y;
          fFairIn[b][l][2]=ffairin.z;
        }
      }
    }
    AllOutput(t,dtMout);   // write outputs
  }
  *t_in=t;
  *dt_in=dtMout;
  return 0;
}

//==================================================================================
/// Sets fairlead boundary conditions and rebuilds the initial line profile without advancing time.
//==================================================================================
int MoorDynPlus::FairleadsInit(const unsigned numFts,double*** rFairIn,double*** rdFairIn) {
  std::string function="FairleadsInit";
  for(unsigned b=0; b<numFts; b++){
    CheckBody(b);
    const IBody* body=Bodies[b];
    std::vector<IConnection*> connFairs=body->GetFairs();
    const unsigned nFairs_m=body->GetNFairs();
    for(unsigned l=0; l<nFairs_m; l++) {
      const tdouble3 rfairin=TDouble3(rFairIn[b][l][0],rFairIn[b][l][1],rFairIn[b][l][2]);
      const tdouble3 rdfairin=TDouble3(rdFairIn[b][l][0],rdFairIn[b][l][1],rdFairIn[b][l][2]);
      if(!connFairs[l]->GetDisabled()){
        connFairs[l]->InitiateStep(rfairin,rdfairin,0.0);
        connFairs[l]->UpdateFairlead(0.0);
      }
    }
  }
  for(unsigned l=0; l<LineCount; l++) Lines[l]->Initialize(X0+Lines[l]->GetIndex());
  RHSmaster(X0,F0,0.0,Env->GetDtM0(),false);
  return 0;
}

//==================================================================================
/// Checks if floating id and body exists. Launches exception in error case
//==================================================================================
void MoorDynPlus::CheckBody(const unsigned ftid)const {
  std::string function="CheckBody";
  if(ftid>=BodyCount) Run_Exceptioon(fun::PrintStr("Body id=%u is out of range. Expected [0,%u].",ftid,BodyCount? BodyCount-1:0));
  //-If the body does not exist
  if(!Bodies[ftid]) Run_Exceptioon(fun::PrintStr("Body id=%u does not exist.",ftid));;
}

//==================================================================================
/// Checks if floating and local line id exists. Launches exception in error case
//==================================================================================
void MoorDynPlus::CheckBodyLine(const unsigned ftid,const unsigned lineid)const {
  std::string function="CheckBodyLine";
  CheckBody(ftid);
  const IBody* body=Bodies[ftid];
  const unsigned nlines=body->GetNLines();
  if(lineid>=nlines) Run_Exceptioon(fun::PrintStr("Line id=%d is out of range for body id=%d. Expected [0,%d].",lineid,ftid,nlines? nlines-1:0));
  const std::vector<ILine*> lines=body->GetLines();
  if(!lines[lineid]) Run_Exceptioon(fun::PrintStr("Line id=%d does not exist in body id=%d.",lineid,ftid));
}

//==================================================================================
/// Checks if floating id and body exists. Returns true in error case
//==================================================================================
void MoorDynPlus::CheckLine(const unsigned lineid)const {
  std::string function="CheckLine";
  if(lineid>=LineCount) Run_Exceptioon(fun::PrintStr("Line id=%u is out of range. Expected [0,%u].",lineid,LineCount? LineCount-1:0));
  const ILine* line=Lines[lineid];
  //-If the line doesn't exist
  if(!line) Run_Exceptioon(fun::PrintStr("Line id=%u does not exist.",lineid));
}

//==================================================================================
///Returns the number of fairleads (Vessel connections) of a Mooring created
//==================================================================================
unsigned MoorDynPlus::GetNFairs(const unsigned ftid)const {
  std::string function="GetNFairs";
  CheckBody(ftid);
  unsigned numF=0;
  const IBody* body=Bodies[ftid];
  numF=body->GetNFairs();

  return numF;
}

//==================================================================================
/// Returns the Number of segments of the line of floating selected
//==================================================================================
unsigned MoorDynPlus::GetSegsCount(const unsigned lineid)const {
  std::string function="GetSegsCount";
  CheckLine(lineid);
  unsigned numSeg=0;
  const ILine* line=Lines[lineid];
  numSeg=line->GetN();
  return numSeg;
}

//==================================================================================
/// Returns the Number of segments of the line of floating selected
//==================================================================================
unsigned MoorDynPlus::GetSegsCount(const unsigned ftid,const unsigned lineid)const {
  std::string function="GetSegsCount";
  CheckBodyLine(ftid,lineid);
  unsigned numSeg=0;
  const IBody* body=Bodies[ftid];
  const ILine* line=body->GetLines()[lineid];
  numSeg=line->GetN();
  return numSeg;
}

//==================================================================================
/// Returns the Number of segments
//==================================================================================
unsigned MoorDynPlus::GetSegsCount()const {
  std::string function="GetSegsCount";
  unsigned numSeg=0;
  for(unsigned cl=0;cl<LineCount;cl++){
    const ILine* line=Lines[cl];
    numSeg+=line->GetN();
  }
  return numSeg;
}

//==================================================================================
/// Returns true when the segment is broken.
//==================================================================================
bool MoorDynPlus::IsSegmentBroken(const unsigned lineid,const unsigned segid)const {
  std::string function="IsSegmentBroken";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  if(segid>=line->GetN()) Run_Exceptioon(fun::PrintStr("Segment id=%d is out of range for line id=%d.",segid,lineid));
  return line->IsSegmentBroken(segid);
}

//==================================================================================
/// Returns the Tension of the Fair Selected
//==================================================================================
double MoorDynPlus::GetFairTen(const unsigned lineid)const {
  std::string function="GetFairTen";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  const int nNodes=line->GetN();
  const double fairTen=line->GetNodeTen(nNodes);
  return fairTen;
}

//==================================================================================
/// Writes the position of Node selected in pos
//==================================================================================
int MoorDynPlus::GetNodePos(const unsigned lineid,const int nodeid,double pos[3]) {
  std::string function="GetNodePos";
  CheckLine(lineid);
  const tdouble3 nodepos=GetNodePos(lineid,nodeid);
  pos[0]=nodepos.x;
  pos[1]=nodepos.y;
  pos[2]=nodepos.z;
  return 0;
}

//==================================================================================
/// Returns the position of the floating connection selected by body and local line.
//==================================================================================
tdouble3 MoorDynPlus::GetNodePos(const unsigned lineid,const int nodeid)const {
  std::string function="GetNodePos";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodePos(nodeid);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the position of the floating connection selected by body and local line.
//==================================================================================
std::vector<tdouble3> MoorDynPlus::GetNodePos(const unsigned lineid)const {
  std::string function="GetNodePos";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodePos();  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the position of Node selected
//==================================================================================
int MoorDynPlus::GetNodePosLink(const unsigned ftid,const unsigned lineid,double pos[3]) {
  std::string function="GetNodePosLink";
  const tdouble3 fairpos=GetNodePosLink(ftid,lineid);
  pos[0]=fairpos.x;
  pos[1]=fairpos.y;
  pos[2]=fairpos.z;
  return 0;
}

//==================================================================================
/// Returns the position of Node selected
//==================================================================================
tdouble3 MoorDynPlus::GetNodePosLink(const unsigned ftid,const unsigned lineid)const {
  std::string function="GetNodePosLink";
  CheckBodyLine(ftid,lineid);
  const IBody* body=Bodies[ftid];
  ILine* line=body->GetLines()[lineid];
  std::vector<IConnection*> fairs=line->GetFairs(body->GetRef()); //Gets the fairleads connected to this body
  if(fairs.empty()) Run_Exceptioon(fun::PrintStr("No floating connection found for body %u in line %u.",ftid,lineid));
  return fairs[0]->GetPositions();
}

//=================================================================================
///Returns the body reference of the ftid passed
//=================================================================================
unsigned MoorDynPlus::GetBodyReference(const unsigned ftid)const {
  std::string function="GetBodyReference";
  CheckBody(ftid);
  const IBody* body=Bodies[ftid];
  const unsigned ref=body?body->GetRef():UINT_MAX;
  return ref;
}

//==================================================================================
/// Returns the velocity of Node selected
//==================================================================================
tdouble3 MoorDynPlus::GetNodeVel(const unsigned lineid,const int nodeid)const {
  std::string function="GetNodeVel";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeVel(nodeid);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the velocity of Node selected
//==================================================================================
std::vector<tdouble3> MoorDynPlus::GetNodeVel(const unsigned lineid)const {
  std::string function="GetNodeVel";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeVel();  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the force of Node selected
//==================================================================================
tdouble3 MoorDynPlus::GetNodeForce(const unsigned lineid,const int nodeid)const {
  std::string function="GetNodeForce";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeForce(nodeid);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the force of Node selected
//==================================================================================
std::vector<tdouble3> MoorDynPlus::GetNodeForce(const unsigned lineid)const {
  std::string function="GetNodeVel";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeForce();  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the bending force of Node selected
//==================================================================================
tdouble3 MoorDynPlus::GetNodeBendingForce(const unsigned lineid,const int nodeid)const {
  std::string function="GetNodeBendingForce";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeBendingForce(nodeid);
}

//==================================================================================
/// Returns the bending forces of Nodes selected
//==================================================================================
std::vector<tdouble3> MoorDynPlus::GetNodeBendingForce(const unsigned lineid)const {
  std::string function="GetNodeBendingForce";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeBendingForce();
}

//==================================================================================
/// Returns the tension of Node selected
//==================================================================================
double MoorDynPlus::GetNodeTen(const unsigned lineid,const int nodeid)const {
  std::string function="GetNodeTen";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeTen(nodeid);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the strain of Node selected
//==================================================================================
double MoorDynPlus::GetNodeStrain(const unsigned lineid,const int nodeid)const {
  std::string function="GetNodeStrain";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeStrain(nodeid);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the fluid vel of Node selected
//==================================================================================
tdouble3 MoorDynPlus::GetNodeFluidVel(const unsigned lineid,const int nodeid)const {
  std::string function="GetNodeFluidVel";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeFluidVel(nodeid);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Returns the fluid vel of Node selected
//==================================================================================
std::vector<tdouble3> MoorDynPlus::GetNodeFluidVel(const unsigned lineid)const {
  std::string function="GetNodeFluidVel";
  CheckLine(lineid);
  const ILine* line=Lines[lineid];
  return line->GetNodeFluidVel();  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Sets velocity from fluid of Node selected
//==================================================================================
void MoorDynPlus::SetFluidVel(const unsigned lineid,const unsigned nodeid,tdouble3 vel){
  std::string function="SetFluidVel";
  CheckLine(lineid);
  ILine* line=Lines[lineid];
  line->SetNodeFluidVel(nodeid,vel);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Sets velocity from fluid
//==================================================================================
void MoorDynPlus::SetFluidVel(const unsigned lineid,std::vector<tdouble3> vvel){
  std::string function="SetFluidVel";
  CheckLine(lineid);
  ILine* line=Lines[lineid];
  line->SetNodeFluidVel(vvel);  // call line member function to fill in coordinates of the node of interest
}

//==================================================================================
/// Calls to writer function of the IBody passed
//==================================================================================
void MoorDynPlus::AllOutput(double t,double dtC,bool icgen) {
  //-Writes IConnection output of lines
  if(OutManager) OutManager->SaveCsv(t,dtC,icgen);
  if(!Coupled) SaveVtk(t,dtC);
}

//==============================================================================
/// Write the vtk for each mooring line.
//==============================================================================
void MoorDynPlus::SaveVtk(double timestep,double dt) {
#ifdef DISABLE_DSPH
  const double start=0.;  //-Start time. | Tiempo de inicio.
  const double finish=TimeMax;   //-End time. | Tiempo de finalizacion.
  bool savedata=false;
  if(start<=timestep && timestep<=finish) savedata=NextTime<=timestep;
  if(savedata){
    IOutputNode output;
    output.SaveVtk(Dirout,Lines,Part);
    Part++;
  }
#endif //DISABLE_DSPH
}

//==================================================================================
/// Show the initial tensions in the nodes
//==================================================================================
void MoorDynPlus::VisuIniTen()const{
  Log->Print("");
  Log->Printf("Initial node tensions:");
  for(unsigned l=0;l<LineCount;l++)Lines[l]->VisuIniTen();
  Log->Print("");
}

//==================================================================================
/// Show the set up of the lines
//==================================================================================
void MoorDynPlus::VisuConfig()const{
  //-System
  Log->Printf("Creating mooring system:");
  Log->Printf("  Bodies......: %d",BodyCount);
  Log->Printf("  Lines.......: %d",LineCount);
  Log->Printf("  Connections.: %d",ConnectionCount);
  Log->Printf("    Fairleads.: %d",FairCount);
  Log->Printf("    Anchors...: %d",AnchCount);
  Log->Printf("    Connects..: %d",ConnCount);
  //-IEnvironment
  Env->VisuConfig();
  //-IWaves
  if(UseWaves && Waves)Waves->VisuConfig();
  //-Lines
  Log->Printf("Line properties:");
  for(unsigned l=0;l<LineCount;l++)Lines[l]->VisuConfig();
}

//==================================================================================
/// Function for finish the program and free the memory
//==================================================================================
int MoorDynPlus::LinesClose() {
  //PRINT
  Log->Print("MoorDynPlus execution finished.");
  return 0;
}

//==================================================================================
/// Runs a standalone MoorDynPlus case from an XML file.
//==================================================================================
void MoorDynPlus::Run(const std::string filexml,const std::string nodexml
  ,const std::string dirout,bool staticmode,const std::string restartfile
  ,const std::string saverestartfile)
{
  FileIN=filexml;
  RootNodeXml=nodexml;
  if(!dirout.empty())Dirout=dirout;
  //Only calls CreateOutDirectory() function if executes this library how module.
  //When is coupling with DSPH,use the DSPH output directory
  Coupled=false;
  CreateOutDirectory();
  if(!Log)CreateLog();
  Log->Print(IApi::GetLicense());
  if(!XmlReaded) LoadXml();
  Setup();
  PrepareState();
  JBinaryData restartdata("JDsRestartDataBi4");
  const bool restart=!restartfile.empty();
  //****** For init the lines ******
  double* X=new double[6]; //Positions
  double* XD=new double[6]; //Velocities
  std::memset(X,0,sizeof(double)*6);
  std::memset(XD,0,sizeof(double)*6);
  //******************************** INIT AND IC ***********************************
  if(restart){
    restartdata.LoadFile(restartfile);
    LoadRestartState(&restartdata);
    VisuConfig();
    Log->Printf("MoorDynPlus standalone restart loaded from %s at t=%g s."
      ,restartfile.c_str(),restartdata.GetvDouble("MdpTimeStep"));
  }
  else{
    InitSystem(X,XD);
    VisuConfig();
    DoDynamicRelaxIC();
    VisuIniTen();
  }
  if(staticmode) {
    if(!saverestartfile.empty()){
      JBinaryData savedata("JDsRestartDataBi4");
      savedata.SetvDouble("TimeStep",restart? restartdata.GetvDouble("MdpTimeStep"): 0.0);
      SaveRestartState(&savedata);
      savedata.SaveFile(saverestartfile,false,true);
      Log->Printf("MoorDynPlus restart state saved: %s",saverestartfile.c_str());
    }
    delete[] X; delete[] XD;
    LinesClose();
    Log->Print("\nStatic MoorDynPlus calculation completed successfully.");
    return;
  }
  //*********************************
  AllocateArrays();
  std::vector<std::vector<tdouble3>> fairpos(BodyCount);
  for(unsigned c=0;c<BodyCount;c++) {
    const IBody* b=Bodies[c];
    const unsigned nFairs=b->GetNFairs();
    std::vector<IConnection*> fairs=b->GetFairs();
    fairpos[c].resize(nFairs,TDouble3(0));
    for(unsigned cp=0;cp<nFairs;cp++)fairpos[c][cp]=fairs[cp]->GetPositions();
  }
  //*********************************** FAIRLEADS CALC ***********************************
  double t=(restart? restartdata.GetvDouble("MdpTimeStep"): 0.0); ///<Initial time
  if(!restart)NextTime=0;
  TimeMax=(OutManager && Env->GetTimeMax()>1e9? OutManager->GetEndTime(): Env->GetTimeMax()); ///<Initial time
  Env->SetTimeMax(TimeMax);
  IApi::SetProgressTimeMax(TimeMax);
  DtOut=(OutManager? OutManager->GetDtOut(): Env->GetDtM0()); ///<Out time step
  double dtm=Env->GetDtM0(); ///<Time step
  double statetime=t; ///<Time represented by the current state vector.
  
  //-Loop
  while(t<Env->GetTimeMax()+dtm) {
    UpdateFairPos(fairpos);
    LoadFairData(fairpos,t);
    FairleadsCalc(BodyCount,FairleadPos,FairleadVel,FairleadFor,&t,&dtm);
    statetime=t;
    if((NextTime<=t) || (t>=Env->GetTimeMax())) {
      Log->Print(IApi::PrintProgress(t));  // if output should print to console
      NextTime+=DtOut;
    }
  }
  if(!saverestartfile.empty()){
    JBinaryData savedata("JDsRestartDataBi4");
    savedata.SetvDouble("TimeStep",statetime);
    SaveRestartState(&savedata);
    savedata.SaveFile(saverestartfile,false,true);
    Log->Printf("MoorDynPlus restart state saved: %s",saverestartfile.c_str());
  }
  delete[] X; delete[] XD;

  LinesClose();
  Log->Print("\n Execution completed successfully.");
  return;
}

//==================================================================================
/// Reserves memory for the arrays of positions, velocities and forces.
//==================================================================================
void MoorDynPlus::AllocateArrays(){
  FairArrays=true;
  FairleadCounts.clear();
  FairleadCounts.resize(BodyCount,0);
  try{
    FairleadPos=new double**[BodyCount];
    FairleadVel=new double**[BodyCount];
    FairleadFor=new double**[BodyCount];
    for(unsigned c=0;c<BodyCount;c++) {
      IBody* b=Bodies[c];
      unsigned nFairs=b->GetNFairs();
      FairleadCounts[c]=nFairs;
      FairleadPos[c]=new double*[nFairs];
      FairleadVel[c]=new double*[nFairs];
      FairleadFor[c]=new double*[nFairs];
      for(unsigned cp=0;cp<nFairs;cp++) {
        FairleadPos[c][cp]=new double[3];
        FairleadVel[c][cp]=new double[3];
        FairleadFor[c][cp]=new double[3];
        std::fill(FairleadPos[c][cp],FairleadPos[c][cp]+3,0.0);
        std::fill(FairleadVel[c][cp],FairleadVel[c][cp]+3,0.0);
        std::fill(FairleadFor[c][cp],FairleadFor[c][cp]+3,0.0);
      }
    }
  }catch(std::bad_alloc const&) {
      Run_Exceptioon("Could not allocate the requested memory.");
    }
}

//==================================================================================
/// Updates the positions of the fairleads in the input vector from the current state of the model.
//==================================================================================
void MoorDynPlus::UpdateFairPos(std::vector<std::vector<tdouble3>>& fairpos)const{
  for(unsigned c=0;c<BodyCount;c++) {
    const IBody* b=Bodies[c];
    const unsigned nFairs=b->GetNFairs();
    std::vector<IConnection*> fairs=b->GetFairs();
    for(unsigned cp=0;cp<nFairs;cp++)
      fairpos[c][cp]=fairs[cp]->GetPositions();
  }
}

//==================================================================================
/// Function for simulated the driven-object floating
//==================================================================================
void MoorDynPlus::UpdateFairPos(const double boost) {
  for(unsigned c=0;c<BodyCount;c++) {
    const IBody* b=Bodies[c];
    const unsigned nFairs=b->GetNFairs();
    for(unsigned cp=0;cp<nFairs;cp++) {
      IConnection* fairlead=b->GetFairs()[cp];
      const tdouble3 currentPos=fairlead->GetPositions();
      fairlead->SetPositions(TDouble3(currentPos.x,currentPos.y,(currentPos.z+boost)));
    }
  }
}

//==================================================================================
/// Loads fairlead positions and velocities prescribed in standalone XML mode.
//==================================================================================
void MoorDynPlus::LoadFairData(const std::vector<std::vector<tdouble3>>& pos,double time){
  for(unsigned c=0;c<BodyCount;c++) {
    const IBody* b=Bodies[c];
    const tdouble3 disp=TDouble3(0.00001,0,0.00001);
    const unsigned nFairs=b->GetNFairs();
    for(unsigned cp=0;cp<nFairs;cp++) {
      const tdouble3 npos=pos[c][cp]+disp;
      FairleadPos[c][cp][0]=npos.x;  FairleadPos[c][cp][1]=npos.y;  FairleadPos[c][cp][2]=npos.z;
      FairleadVel[c][cp][0]=0.0; FairleadVel[c][cp][1]=0.0; FairleadVel[c][cp][2]=0.0;
    }
  }
}
