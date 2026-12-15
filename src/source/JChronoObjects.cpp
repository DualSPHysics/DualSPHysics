/*
 <DUALSPHYSICS>  Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cpc.2022.108581). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JChronoObjects.cpp \brief Implements the class \ref JChronoObjects.

#include "JChronoObjects.h"
#include "DSPHChronoLib.h"
#include "JChronoData.h"
#include "JBinaryData.h"
#include "Functions.h"
#include "FunGeo3d.h"
#include "JLog2.h"
#include "JXml.h"
#include "JAppInfo.h"
#include "JCaseParts.h"
#include "JSaveCsv2.h"
#include "JSpVtkShape.h"
#include "JRangeFilter.h"
#include "JSphMk.h"
#include "JLinearValue.h"
#include "JChronoGeoObj.h"

#include <cstring>
#include <cfloat>
#include <climits>
#include <algorithm>

using namespace std;

#ifndef DISABLE_CHRONO

//##############################################################################
//# JChronoObjects
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JChronoObjects::JChronoObjects(const std::string &dirdata,const std::string &casename
 ,const JXml* sxml,const std::string &place,double dp,word mkboundfirst,tfloat3 g
 ,const bool simulate2d,const double ftpause)
 :Log(AppInfo.LogPtr()),DirData(dirdata),CaseName(casename),Dp(dp)
 ,MkBoundFirst(mkboundfirst),Gravity(g),Simulate2D(simulate2d)
 ,FtPause(ftpause)
{
  ClassName="JChronoObjects";
  ChronoDataXml=NULL;
  ChronoLib=NULL;
  Reset();
  LoadXml(sxml,place);
}

//==============================================================================
/// Destructor.
//==============================================================================
JChronoObjects::~JChronoObjects(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JChronoObjects::Reset(){
  OmpThreads=1;
  UseDvi=true;
  UseCollision=false;
  WithMotion=false;
  //<vs_chronofea_ini>
  FeaCollision=0;
  FeaCollisionOverlap=0;
  //<vs_chronofea_end>
  delete ChronoDataXml; ChronoDataXml=NULL;
  delete ChronoLib; ChronoLib=NULL;
  CollisionDp=0;
  SchemeScale=1;
  CollisionShapes=0;
  SaveDataTime=NextTime=0;
  LastTimeOk=-1;
  UseVarLinkCoeff=UseVarScaleForce=false;
  for(unsigned c=0;c<StiffnessV.size();c++)if(StiffnessV[c])delete StiffnessV[c];
  StiffnessV.clear();
  for(unsigned c=0;c<DampingV.size();c++)if(DampingV[c])delete DampingV[c];
  DampingV.clear();
  for(unsigned c=0;c<ScaleForceV.size();c++)if(ScaleForceV[c])delete ScaleForceV[c];
  ScaleForceV.clear();
}

//==============================================================================
/// Returns TRUE when a chrono object with geometry is defined for indicated mkbound.
//==============================================================================
bool JChronoObjects::UseDataDVI(word mkbound)const{
  const unsigned ipos=ChronoDataXml->BodyIndexByMkBound(mkbound);
  return(ipos<ChronoDataXml->GetBodyCount() && !ChronoDataXml->GetBody(ipos)->GetModelFile().empty());
}

//==============================================================================
/// Configures body with data from floating body. 
/// Returns TRUE when it is a floating with Chrono.
//==============================================================================
bool JChronoObjects::ConfigBodyFloating(word mkbound,double mass
  ,const tdouble3 &center,const tmatrix3d &inertia
  ,const tint3 &translationfree,const tint3 &rotationfree
  ,const tfloat3 &linvelini,const tfloat3 &angvelini)
{
  JChBodyFloating* body=(JChBodyFloating*)ChronoDataXml->GetBodyFloating(mkbound);
  if(body)body->SetFloatingData(mass,center,inertia,translationfree,rotationfree,linvelini,angvelini);
  return(body!=NULL);
}

//==============================================================================
/// Configures Floating body data for collisions. 
//==============================================================================
void JChronoObjects::ConfigDataBodyFloating(word mkbound,float kfric,float sfric,float restitu,float young,float poisson){
  JChBodyFloating* body=(JChBodyFloating*)ChronoDataXml->GetBodyFloating(mkbound);
  if(body)body->SetCollisionData(kfric,sfric,restitu,young,poisson);
}

//==============================================================================
/// Configures Moving body data for collisions. 
//==============================================================================
void JChronoObjects::ConfigDataBodyMoving(word mkbound,float kfric,float sfric,float restitu,float young,float poisson){
  JChBodyMoving* body=(JChBodyMoving*)ChronoDataXml->GetBodyMoving(mkbound);
  if(body)body->SetCollisionData(kfric,sfric,restitu,young,poisson);
}

//==============================================================================
/// Configures Fixed body data for collisions. 
//==============================================================================
void JChronoObjects::ConfigDataBodyFixed(word mkbound,float kfric,float sfric,float restitu,float young,float poisson){
  JChBodyFixed* body=(JChBodyFixed*)ChronoDataXml->GetBodyFixed(mkbound);
  if(body)body->SetCollisionData(kfric,sfric,restitu,young,poisson);
}

//==============================================================================
/// Loads data from XML file.
//==============================================================================
void JChronoObjects::LoadXml(const JXml* sxml,const std::string &place){
  TiXmlNode* node=sxml->GetNodeSimple(place);
  if(!node)Run_Exceptioon(std::string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node))ReadXml(sxml,node->ToElement());
}

//==============================================================================
/// Reads list of bodies and links in the XML node.
//==============================================================================
JChBody::TpModelNormal ReadXmlModelNormal(const JXml* sxml,TiXmlElement* ele){
  string mnormal=sxml->GetAttributeStr(ele,"modelnormal",true,"original");
  JChBody::TpModelNormal tnormal;
  if(fun::StrLower(mnormal)=="original")tnormal=JChBody::NorOriginal;
  else if(fun::StrLower(mnormal)=="invert")tnormal=JChBody::NorInvert;
  else if(fun::StrLower(mnormal)=="twoface")tnormal=JChBody::NorTwoFace;
  else sxml->ErrReadAtrib(ele,"modelnormal",false,"The value is invalid");
  return(tnormal);
}

//==============================================================================
/// Reads list of bodies and links in the XML node.
//==============================================================================
std::string JChronoObjects::ReadXmlModelFile(const JXml* sxml,TiXmlElement* ele)const{
  string mfile=sxml->GetAttributeStr(ele,"modelfile",true);
  if(!mfile.empty()){
    mfile=fun::StrReplace(mfile,"[CaseName]",CaseName);
    mfile=fun::StrReplace(mfile,"[casename]",CaseName);
  }
  return(mfile);
}

//==============================================================================
/// Returns the user-defined value or Chrono default
//==============================================================================
std::string JChronoObjects::FormatChronoFloat(float v)const{
  return(v==FLT_MAX? "Chrono default": fun::PrintStr("%g",v));
}


//==============================================================================
/// Creates and return obj file with body geometry.
//==============================================================================
unsigned JChronoObjects::CreateObjFiles(std::string idname,const std::vector<unsigned> &mkbounds
  ,std::string datadir,std::string mfile,byte normalmode,std::string diroutobj,std::string xmlrow)
{
  unsigned nfaces=0;
  const unsigned nmkbounds=unsigned(mkbounds.size());
  byte tnormalx=0;
  switch((JChBody::TpModelNormal)normalmode){
    case JChBody::NorOriginal: tnormalx=1; break;
    case JChBody::NorInvert:   tnormalx=2;   break;
    case JChBody::NorTwoFace:  tnormalx=3;  break;
    default: Run_ExceptioonFile("Normal mode is unknown.",xmlrow);
  }
  const string mfext=fun::StrLower(fun::GetExtension(mfile));
  const bool auto_actual=fun::StrUpper(mfile)=="AUTOACTUAL";
  const bool auto_dp=fun::StrUpper(mfile)=="AUTODP";
  if(mfext=="obj"){
    if(nmkbounds>1)Run_ExceptioonFile("Model file OBJ is invalid for several MK values.",xmlrow);
    if(tnormalx!=1)Run_ExceptioonFile("Only ModelNormal=Original is valid for Model file OBJ.",xmlrow);
    const string filein=datadir+mfile;
    const string fileout=diroutobj+idname+fun::PrintStr("_mkb%04u.obj",word(mkbounds[0]));
    //Log->Printf("-----> filein:[%s] -> fout[%s]",filein.c_str(),fileout.c_str());
    if(!fun::FileExists(filein))Run_ExceptioonFile("Error: File was not found.",filein);
    if(fun::CpyFile(filein,fileout))Run_ExceptioonFile("Error: File could not be created.",fileout);
  }
  else if(mfext=="vtk" || auto_actual || auto_dp){
    nfaces=JChronoGeoObj::CreateOBJsByMk(DirData+CaseName,mfile,diroutobj+idname,mkbounds,tnormalx);
  }
  else Run_ExceptioonFile("Model file format is invalid.",xmlrow);
  return(nfaces);
}

//==============================================================================
/// Reads list of bodies and links in the XML node.
//==============================================================================
void JChronoObjects::ReadXml(const JXml* sxml,TiXmlElement* lis){
  Reset();
  //-Checks XML elements.
  sxml->CheckElementNames(lis,true,"configfea savedata schemescale gravity timestepper scaleforce ompthreads collision nodes *bodyfixed *bodyfloating *bodymoving *feafloating *link_free *link_hinge *link_spheric *link_pointline *link_linearspring *link_coulombdamping *link_pulley *link_pointframe *link_feahinge");

  ChronoDataXml=new JChronoData;
  ChronoDataXml->SetDp(Dp);
  ChronoDataXml->SetFtPause(FtPause);

  //-Create dir for OBJ files with geometry.
  const string diroutobj=AppInfo.GetDirOut()+"chrono_objs/";
  fun::MkdirPath(diroutobj);
  Log->AddFileInfo(diroutobj+"XXXX_mkXXXX.obj","Geometry files used for Chrono interaction.");
  ChronoDataXml->SetDataDir(diroutobj);
  //-Loads configuration to save CSV file for debug.
  SaveDataTime=sxml->ReadElementFloat(lis,"savedata","value",true,-1.f);
  //-Loads scale value to create initial scheme of configuration.
  SchemeScale=sxml->ReadElementFloat(lis,"schemescale","value",true,1);
   
  //-Loads solver and time stepper. Defaults preserve the previous behaviour.
  ChronoDataXml->SetSolverAuto();
  ChronoDataXml->SetTimeStepper(JChronoData::TpTStepperType::EULER_IL);

  if(sxml->ExistsElement(lis,"timestepper")){
    TiXmlElement* timestepper=lis->FirstChildElement("timestepper");
    sxml->CheckElementNames(timestepper,true,"substepping");
    ChronoDataXml->SetTimeStepper(JChronoData::TpTStepperType::EULER_IL);

    if(sxml->ExistsElement(timestepper,"substepping")){
      TiXmlElement* sub=timestepper->FirstChildElement("substepping");
      sxml->CheckElementNames(sub,true,"mode maxdt maxsteps maxdispdp maxrot");
      JChronoData::StSubstep cfg=ChronoDataXml->GetSubstep();
      const string smode=fun::StrLower(sxml->ReadElementOrAttributeStr(sub,"mode","value",true,"auto"));
      cfg.Enabled=(smode!="off" && smode!="false" && smode!="0");
      cfg.Adaptive=(smode!="fixed");
      cfg.MaxDt=sxml->ReadElementOrAttributeDouble(sub,"maxdt","value",true,cfg.MaxDt);
      cfg.MaxSteps=sxml->ReadElementOrAttributeInt(sub,"maxsteps","value",true,cfg.MaxSteps);
      cfg.MaxDispDp=sxml->ReadElementOrAttributeDouble(sub,"maxdispdp","value",true,cfg.MaxDispDp);
      cfg.MaxRot=sxml->ReadElementOrAttributeDouble(sub,"maxrot","value",true,cfg.MaxRot);
      if(cfg.MaxSteps<1)Run_ExceptioonFile("Chrono substepping maxsteps must be >= 1.",sxml->ErrGetFileRow(sub));
      ChronoDataXml->SetSubstep(cfg);
    }
  }

  //-Read the number of threads
  OmpThreads=sxml->ReadElementInt(lis,"ompthreads","value",true,1); //-Default=Single-core
  ConfigOmp();
  ChronoDataXml->SetOmpThreads(OmpThreads);

  //-Configures the collision for chrono.
  if(sxml->ExistsElement(lis,"collision")){
    TiXmlElement* collision=lis->FirstChildElement("collision");
    UseCollision=sxml->GetAttributeBool(collision,"activate",false);
    ChronoDataXml->SetUseCollision(UseCollision);
    if(UseCollision){
      sxml->CheckElementNames(collision,true,"distancedp contactmethod nsc smc feacollision");
      //-Loads allowed collision overlap according Dp.
      CollisionDp=sxml->ReadElementFloat(collision,"distancedp","value",true,0.5f);
      ChronoDataXml->SetCollisionDp(CollisionDp);
      if(sxml->ExistsElement(collision,"feacollision")){
        TiXmlElement* feac=collision->FirstChildElement("feacollision");
        sxml->CheckElementNames(feac,true,"mode overlap");
        std::string mode=fun::StrLower(sxml->ReadElementOrAttributeStr(feac,"mode","value",true,"mesh-rigidbody"));
        std::replace(mode.begin(),mode.end(),'_','-');
        if(sxml->ExistsAttribute(feac,"value")){
          const unsigned mv=sxml->GetAttributeInt(feac,"value",true,0);
          if(mv>1)Run_ExceptioonFile(fun::PrintStr("The value \'%u\' is not allowed for feacollision. Use 0=mesh-rigidbody or 1=mesh-mesh.",mv),sxml->ErrGetFileRow(feac));
          mode=(mv==0? "mesh-rigidbody": "mesh-mesh");
        }
        if(mode=="mesh-rigidbody" || mode=="rigidbody" || mode=="nodecloud" || mode=="node-cloud")FeaCollision=0;
        else if(mode=="mesh-mesh" || mode=="mesh")FeaCollision=1;
        else Run_ExceptioonFile(fun::PrintStr("The Chrono FEA collision mode \'%s\' is not allowed.",mode.c_str()),sxml->ErrGetFileRow(feac));
        FeaCollisionOverlap=sxml->ReadElementOrAttributeDouble(feac,"overlap","value",true,FeaCollisionOverlap);
        if(FeaCollisionOverlap<0)Run_ExceptioonFile("Chrono FEA collision overlap must be >= 0.",sxml->ErrGetFileRow(feac));
      }
      //-Loads the contact method. Options can be defined either with <nsc>/<smc>
      //-or directly as children of <contactmethod value="0|1">.
      const bool hasnsc=sxml->ExistsElement(collision,"nsc");
      const bool hassmc=sxml->ExistsElement(collision,"smc");
      if(hasnsc && hassmc)Run_ExceptioonFile("Chrono collision cannot define both <nsc> and <smc> contact options.",sxml->ErrGetFileRow(collision));
      JChronoData::TpContactMethod contactmethod=JChronoData::NSC;
      bool contactdefined=false;
      bool contacthasparams=false;
      TiXmlElement* contact=NULL;
      if(sxml->ExistsElement(collision,"contactmethod")){
        contact=collision->FirstChildElement("contactmethod");
        const unsigned contact_m=sxml->GetAttributeInt(contact,"value",true,0);
        if(contact_m>1)Run_ExceptioonFile(fun::PrintStr("The value \'%d\' is not allowed for contactmethod attribute. Only 0 or 1.",contact_m),sxml->ErrGetFileRow(contact));
        contactmethod=(contact_m==0? JChronoData::NSC: JChronoData::SMC);
        contactdefined=true;
        contacthasparams=sxml->HasChildElements(contact);
      }
      if(hasnsc || hassmc){
        const JChronoData::TpContactMethod inferred=(hassmc? JChronoData::SMC: JChronoData::NSC);
        if(contactdefined && contactmethod!=inferred)
          Run_ExceptioonFile("Chrono <contactmethod> conflicts with the selected <nsc> or <smc> contact options.",sxml->ErrGetFileRow(collision));
        if(contacthasparams)
          Run_ExceptioonFile("Chrono contact parameters must be defined either inside <contactmethod> or inside <nsc>/<smc>, not both.",sxml->ErrGetFileRow(contact));
        contactmethod=inferred;
      }
      ChronoDataXml->SetContactMethod(contactmethod);
      //-Loads method-specific contact parameters. Material coefficients come from body material properties.
      UseDvi=(ChronoDataXml->GetContactMethod()==JChronoData::NSC);
      ChronoDataXml->SetUseChronoNsc(UseDvi);
      if(contacthasparams){
        if(contactmethod==JChronoData::NSC)ReadChronoNscParams(sxml,contact,false);
        else                               ReadChronoSmcParams(sxml,contact,false);
      }
      if(sxml->ExistsElement(collision,"nsc")){
        TiXmlElement* nsc=collision->FirstChildElement("nsc");
        ReadChronoNscParams(sxml,nsc,true);
      }
      if(sxml->ExistsElement(collision,"smc")){
        TiXmlElement* smc=collision->FirstChildElement("smc");
        ReadChronoSmcParams(sxml,smc,true);
      }
    }
  }

  //<vs_chronofea_ini>
  //-Read nodes
  if(sxml->ExistsElement(lis,"nodes")) ReadNodes(sxml,lis);
  //-Get the gravity value. | Coge el valor de gravedad.
  if(sxml->ReadElementBool(lis,"gravity","value",true,true))ChronoDataXml->SetGravity(Gravity);
  //<vs_chronofea_end>
  //-Loads body elements.
  CollisionShapes=0;
  unsigned nextidbody=0;
  TiXmlElement* ele=lis->FirstChildElement(); 
  while(ele){
    const std::string elename=ele->Value();
    if(elename.length()>4 && (elename.substr(0,4)=="body" || elename.substr(0,3)=="fea") && sxml->CheckElementActive(ele)){
      const string xmlrow=sxml->ErrGetFileRow(ele);
      string idnamebase=sxml->GetAttributeStr(ele,"id");
      //word mkbound=sxml->GetAttributeWord(ele,"mkbound");
      std::vector<unsigned> mkbounds;
      JRangeFilter rg(sxml->GetAttributeStr(ele,"mkbound"));
      //Log->Printf("-----> mkbounds:[%s]",rg.ToString().c_str());
      rg.GetValues(mkbounds);
      const unsigned nmkbounds=unsigned(mkbounds.size());

      //-Creates obj files with geometry if collisions are activated.
      std::string mfilebase="";
      JChBody::TpModelNormal tnormal=JChBody::NorOriginal;
      bool imposefric=false;
      if(UseCollision){
        mfilebase=ReadXmlModelFile(sxml,ele);
        tnormal=ReadXmlModelNormal(sxml,ele);
        if(!mfilebase.empty())CollisionShapes+=CreateObjFiles(idnamebase,mkbounds,DirData,mfilebase,byte(tnormal),diroutobj,xmlrow);
        imposefric=sxml->GetAttributeBool(ele,"imposefric",true,false);
      }
      //-Creates a body object for each MK value in mkbounds[].
      for(unsigned cmk=0;cmk<nmkbounds;cmk++){
        const word mkbound=word(mkbounds[cmk]);
        //-Creates body object.
        unsigned idb=nextidbody; nextidbody++;
        const string idname=(nmkbounds>1? idnamebase+fun::UintStr(mkbound): idnamebase);
        const string mfile=(!mfilebase.empty()? idnamebase+fun::PrintStr("_mkb%04u.obj",mkbound): "");
        if(elename=="bodyfloating"){
          JChBodyFloating* body=ChronoDataXml->AddBodyFloating(idb,idname,mkbound,xmlrow);
          if(UseCollision){
            body->SetModel(mfile,tnormal);
            body->SetImposeFric(imposefric);
          }
          ReadXmlValues(sxml,ele->FirstChildElement("values"),body->GetValuesPtr());
        }
        else if(elename=="bodymoving"){
          //Run_Exceptioon("The use of predefined moving objects (<bodymoving>) is disabled since it does not work properly.");
          //Log->Printf("----> AddBodyMoving>> \'%s\' mkb:%u mf:[%s]",idname.c_str(),mkbound,mfile.c_str());
          const double mass=sxml->GetAttributeDouble(ele,"massbody");
          JChBodyMoving* body=ChronoDataXml->AddBodyMoving(idb,idname,mkbound,mass,xmlrow);
          if(UseCollision){
            body->SetModel(mfile,tnormal);
            body->SetImposeFric(imposefric);
          }
          ReadXmlValues(sxml,ele->FirstChildElement("values"),body->GetValuesPtr());
          if(!mfile.empty())WithMotion=true;
        }
        else if(elename=="bodyfixed"){
          //Log->Printf("----> AddBodyFixed>> \'%s\' mkb:%u mf:[%s]",idname.c_str(),mkbound,mfile.c_str());
          JChBodyFixed* body=ChronoDataXml->AddBodyFixed(idb,idname,mkbound,xmlrow);
          if(UseCollision){
            body->SetModel(mfile,tnormal);
            body->SetImposeFric(imposefric);
          }
          ReadXmlValues(sxml,ele->FirstChildElement("values"),body->GetValuesPtr());
        }
        //<vs_chronofea_ini>
        else if(elename=="feafloating"){
          if(UseCollision && UseDvi) Run_Exceptioon("SMC contacts should be used when collisions are enabled with FEA objects \'<contactmethod value=\"1\" />\'");
          JChBodyFloating* body=ReadBodyFea(sxml,ele,idb,idname,mkbound);		//-For Finite Element
          if(UseCollision){
            body->SetModel(mfile,tnormal);
            body->SetImposeFric(imposefric);
          }
          ReadXmlValues(sxml,ele->FirstChildElement("values"),body->GetValuesPtr());
        }
        //<vs_chronofea_end>
        else sxml->ErrReadElement(ele,elename,false);
      }
    }
    ele=ele->NextSiblingElement();
  }

  //-Reads the vectors to scale forces for each object.
  if(sxml->ExistsElement(lis,"scaleforce"))ReadScaleForces(sxml,lis);

  //-Loads link elements.
  ele=lis->FirstChildElement(); 
  while(ele){
    const std::string elename=ele->Value();
    if(elename.length()>5 && elename.substr(0,5)=="link_" && sxml->CheckElementActive(ele)){
      const string xmlrow=sxml->ErrGetFileRow(ele);
      //-Identify body1.
      const string idnamebody1=sxml->GetAttributeStr(ele,"idbody1");
      unsigned idx1=ChronoDataXml->BodyIndexByName(idnamebody1);
      if(idx1==UINT_MAX)Run_ExceptioonFile(fun::PrintStr("idbody1 \'%s\' is not found.",idnamebody1.c_str()),xmlrow);
      const unsigned idbody1=ChronoDataXml->GetBody(idx1)->Idb;
      //-Identify body2.
      const string idnamebody2=sxml->GetAttributeStr(ele,"idbody2",true,"NULL");
      unsigned idbody2=UINT_MAX;
      if(idnamebody2!="NULL"){
        unsigned idx2=ChronoDataXml->BodyIndexByName(idnamebody2);
        if(idx2==UINT_MAX)Run_ExceptioonFile(fun::PrintStr("idbody2 \'%s\' is not found.",idnamebody2.c_str()),xmlrow);
        idbody2=ChronoDataXml->GetBody(idx2)->Idb;
      }
      //<vs_chronofea_ini> 
      //-Identify FEA node.
      const bool usesnoderef=(elename=="link_pointframe" || elename=="link_feahinge");
      const unsigned noderef=sxml->GetAttributeUnsigned(ele,"noderef",!usesnoderef,UINT_MAX);
      if(usesnoderef && noderef==UINT_MAX)Run_ExceptioonFile(fun::PrintStr("noderef is required for <%s>.",elename.c_str()),xmlrow);
      if(noderef!=UINT_MAX){
        unsigned idxnode=ChronoDataXml->NodeIndexByRef(noderef);
        if(idxnode==UINT_MAX)Run_ExceptioonFile(fun::PrintStr("noderef \'%d\' is not found.",noderef),xmlrow);
      }
      //<vs_chronofea_end> 

      //-Defines link name.
      string name=sxml->GetAttributeStr(ele,"name",true);
      if(name.empty()){
        if(idbody2!=UINT_MAX)name=fun::PrintStr("Link_%s_%s",idnamebody1.c_str(),idnamebody2.c_str());
        //<vs_chronofea_ini> 
        else if(noderef!=UINT_MAX)name=fun::PrintStr("Link_%s_node%04u",idnamebody1.c_str(),noderef);
        //<vs_chronofea_end> 
        else name=fun::PrintStr("Link_%s",idnamebody1.c_str());
        if(ChronoDataXml->LinkIndexByName(name)!=UINT_MAX){//-Adds number to name when the name already exists.
          int num=2;
          string name2=name+"_"+fun::IntStr(num);
          while(ChronoDataXml->LinkIndexByName(name2)!=UINT_MAX){
            num++;
            name2=name+"_"+fun::IntStr(num);
          }
          name=name2;
        }
      }
      //-Creates link object.
      if(elename=="link_hinge"){
        JChLinkHinge* link=ChronoDataXml->AddLinkHinge(name,idbody1,idbody2,xmlrow);
        link->SetRotPoint (sxml->ReadElementDouble3(ele,"rotpoint" ));
        link->SetRotVector(sxml->ReadElementDouble3(ele,"rotvector"));
        ReadLinkCoeffs(link,sxml,ele,true);//-Read Stiffness and Damping
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
      }
      else if(elename=="link_free"){
        JChLinkFree* link=ChronoDataXml->AddLinkFree(name,idbody1,idbody2,xmlrow);
        link->SetRotPoint (sxml->ReadElementDouble3(ele,"rotpoint" ));
        ReadLinkCoeffs(link,sxml,ele,true);//-Read Stiffness and Damping
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
      }
      else if(elename=="link_spheric"){
        JChLinkSpheric* link=ChronoDataXml->AddLinkSpheric(name,idbody1,idbody2,xmlrow);
        link->SetRotPoint (sxml->ReadElementDouble3(ele,"rotpoint"));
        ReadLinkCoeffs(link,sxml,ele,true);//-Read Stiffness and Damping
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
      }
      else if(elename=="link_pointline"){
        JChLinkPointLine* link=ChronoDataXml->AddLinkPointLine(name,idbody1,idbody2,xmlrow);
        link->SetSlidingVector(sxml->ReadElementDouble3(ele,"slidingvector"));
        link->SetRotPoint (sxml->ReadElementDouble3(ele,"rotpoint"));
        link->SetRotVector(sxml->ExistsElement(ele,"rotvector")? sxml->ReadElementDouble3(ele,"rotvector"): TDouble3(0));
        link->SetRotVector2(sxml->ExistsElement(ele,"rotvector") && sxml->ExistsElement(ele,"rotvector2")? sxml->ReadElementDouble3(ele,"rotvector2"): TDouble3(0));
        ReadLinkCoeffs(link,sxml,ele,true);//-Read Stiffness and Damping
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
      }
      else if(elename=="link_linearspring"){
        JChLinkLinearSpring* link=ChronoDataXml->AddLinkLinearSpring(name,idbody1,idbody2,xmlrow);
        link->SetPointfb0  (sxml->ReadElementDouble3(ele,"point_fb1"));
        link->SetPointfb1  (sxml->ReadElementDouble3(ele,"point_fb2"));
        ReadLinkCoeffs(link,sxml,ele,false);//-Read Stiffness and Damping
        link->SetRestLength(sxml->ReadElementDouble (ele,"rest_length","value"));
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
        TiXmlElement* ele2=ele->FirstChildElement("savevtk");
        if(ele2){//-Configuration to save vtk spring.
          JChLink::StSaveSpring cfg;
          cfg.radius=sxml->ReadElementFloat(ele2,"radius","value",true,cfg.radius);
          cfg.length=sxml->ReadElementFloat(ele2,"length","value",true,cfg.length);
          cfg.nside =sxml->ReadElementInt  (ele2,"nside" ,"value",true,cfg.nside );
          link->SetSvSpring(cfg);
        }
      }
      else if(elename=="link_coulombdamping"){
        JChLinkCoulombDamping* link=ChronoDataXml->AddLinkCoulombDamping(name,idbody1,idbody2,xmlrow);
        link->SetPointfb0  (sxml->ReadElementDouble3(ele,"point_fb1"));
        link->SetPointfb1  (sxml->ReadElementDouble3(ele,"point_fb2"));
        link->SetRestLength(sxml->ReadElementDouble (ele,"rest_length","value"));
        link->SetCoulombDamping(sxml->ReadElementDouble(ele,"damping","value",false));
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
        TiXmlElement* ele2=ele->FirstChildElement("savevtk");
        if(ele2){//-Configuration to save vtk spring.
          JChLink::StSaveSpring cfg;
          cfg.radius=sxml->ReadElementFloat(ele2,"radius","value",true,cfg.radius);
          cfg.length=sxml->ReadElementFloat(ele2,"length","value",true,cfg.length);
          cfg.nside =sxml->ReadElementInt  (ele2,"nside" ,"value",true,cfg.nside );
          link->SetSvSpring(cfg);
        }
      }
      else if(elename=="link_pulley"){
        if(idnamebody1=="NULL"&&idnamebody2=="NULL")Run_ExceptioonFile("Link-Pulley uses two bodies.",xmlrow);
        if(!ChronoDataXml->BodyBelongsLink(idbody1,JChLink::LK_Hinge))Log->PrintfWarning("The body \"%s\" also should belong to a link_hinge.",idnamebody1.c_str());
        JChLinkPulley *link=ChronoDataXml->AddLinkPulley(name,idbody1,idbody2,xmlrow);
        link->SetRotPoint (sxml->ReadElementDouble3(ele,"rotpoint" ));
        link->SetRotVector(sxml->ReadElementDouble3(ele,"rotvector"));
        link->SetRadius(sxml->ReadElementFloat(ele,"radius","value"));
        link->SetRadius2(sxml->ReadElementFloat(ele,"radius2","value"));
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
      }
      //<vs_chronofea_ini> 
      //-Creates link object.
      else if(elename=="link_pointframe"){
        if(idnamebody1=="NULL")Run_ExceptioonFile("link_pointframe uses a rigid body and a FEA node.",xmlrow);
        JChLinkPointFrame* link=ChronoDataXml->AddLinkPointFrame(name,idbody1,noderef,xmlrow);
        link->SetRotPoint (sxml->ReadElementDouble3(ele,"rotpoint",true,TDouble3(DBL_MAX)));
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
      }
      else if(elename=="link_feahinge"){
        if(idnamebody1=="NULL")Run_ExceptioonFile("link_feahinge uses a FEA body and a FEA node.",xmlrow);
        JChLinkFeaHinge* link=ChronoDataXml->AddLinkFeaHinge(name,idbody1,noderef,xmlrow);
        link->SetRotPoint (sxml->ReadElementDouble3(ele,"rotpoint",true,TDouble3(DBL_MAX)));
        link->SetRotVector(sxml->ReadElementDouble3(ele,"rotvector"));
        ReadLinkCoeffs(link,sxml,ele,true);//-Read rotational stiffness and damping
        ReadXmlValues(sxml,ele->FirstChildElement("values"),link->GetValuesPtr());
      }
      //<vs_chronofea_end> 
      else sxml->ErrReadElement(ele,elename,false);
    }
    ele=ele->NextSiblingElement();
  }
 
  //-Defines the use of variable scaling force for bodies
  if (ScaleForceV.size())UseVarScaleForce=true;
  //-Defines the use of variable coefficients for links
  if(StiffnessV.size() || DampingV.size())UseVarLinkCoeff=true;

  //-Prepares object ChronoDataXml.
  ChronoDataXml->SetUseVarLinkCoeff(UseVarLinkCoeff);
  ChronoDataXml->Prepare();
  NextTime=(SaveDataTime>=0? 0: DBL_MAX);
  LastTimeOk=-1;
}

//==============================================================================
/// Reads the coefficients of stiffness and damping from xml file. 
/// Checks the use of static or variable coefficient values.
//==============================================================================
void JChronoObjects::ReadLinkCoeffs(JChLink* link,const JXml* sxml,TiXmlElement* ele,bool islinklock){
  const bool hasrk=sxml->ExistsElement(ele,"rotstiffness");
  const bool hasrc=sxml->ExistsElement(ele,"rotdamping");
  const bool haslk=sxml->ExistsElement(ele,"linstiffness");
  const bool haslc=sxml->ExistsElement(ele,"lindamping");

  double k=sxml->ReadElementDouble(ele,"stiffness","value",true,DBL_MAX);
  double c=sxml->ReadElementDouble(ele,"damping","value",true,DBL_MAX);

  //<vs_chronodev_ini>
  if(islinklock){
    JChLinkLock* linktype=(JChLinkLock*)link;
    const bool allowvar=(link->Type==JChLink::LK_Free || link->Type==JChLink::LK_Hinge
      || link->Type==JChLink::LK_Spheric || link->Type==JChLink::LK_PointLine);

    //-Linear stiffness/damping.
    double lk=sxml->ReadElementDouble(ele,"linstiffness","value",true,DBL_MAX);
    double lc=sxml->ReadElementDouble(ele,"lindamping","value",true,DBL_MAX);

    const bool uselinc=haslk || haslc;
    linktype->SetUseLinConst(uselinc);

    if(uselinc){
      if(lk==DBL_MAX)lk=0.0;
      if(lc==DBL_MAX)lc=0.0;
      linktype->SetLinStiffness(lk);
      linktype->SetLinDamping(lc);
    }

    //-Rotational stiffness/damping.
    //-rotstiffness/rotdamping have priority.
    //-When they are not defined, stiffness/damping are accepted for compatibility.
    double rk=sxml->ReadElementDouble(ele,"rotstiffness","value",true,k);
    double rc=sxml->ReadElementDouble(ele,"rotdamping","value",true,c);
    const std::string rkname=(hasrk? "rotstiffness": "stiffness");
    const std::string rcname=(hasrc? "rotdamping": "damping");
    const bool hasvarrk=sxml->ExistsElement(ele,rkname) && rk==DBL_MAX;
    const bool hasvarrc=sxml->ExistsElement(ele,rcname) && rc==DBL_MAX;

    if((hasvarrk || hasvarrc) && !allowvar)
      Run_ExceptioonFile(fun::PrintStr("Variable rotational stiffness or damping is not supported for link type \'%s\'.",JChLink::TypeToStr(link->Type).c_str()),sxml->ErrGetFileRow(ele));

    const bool userotc=hasrk || hasrc || k!=DBL_MAX || c!=DBL_MAX || hasvarrk || hasvarrc;
    linktype->SetUseRotConst(userotc);

    if(userotc){
      if(rk==DBL_MAX)rk=0.0;
      if(rc==DBL_MAX)rc=0.0;
      linktype->SetStiffness(rk);
      linktype->SetDamping(rc);
    }
    const unsigned nl=ChronoDataXml->GetLinkCount();
    const unsigned pl=ChronoDataXml->GetPosLink(link);
    if(hasvarrk){
      StiffnessV.resize(nl,NULL);
      JLinearValue* stiffness=new JLinearValue(1,false);
      stiffness->ReadXmlValues(sxml,ele,rkname,"k","time:value");
      if(!stiffness->GetFile().empty())stiffness->LoadFile(DirData+stiffness->GetFile());
      StiffnessV[pl]=stiffness;
      link->SetVariableK(true);
    }
    if(hasvarrc){
      DampingV.resize(nl,NULL);
      JLinearValue* damping=new JLinearValue(1,false);
      damping->ReadXmlValues(sxml,ele,rcname,"c","time:value");
      if(!damping->GetFile().empty())damping->LoadFile(DirData+damping->GetFile());
      DampingV[pl]=damping;
      link->SetVariableC(true);
    }
  }
  //<vs_chronodev_end>

  const unsigned nl=ChronoDataXml->GetLinkCount();
  const unsigned pl=ChronoDataXml->GetPosLink(link);

  //-For link-locks, stiffness/damping have already been handled above
  //-as rotational coefficients. Do not overwrite them with DBL_MAX here.
  if(!islinklock){
    //-Check the use of variable stiffness.
    if(k==DBL_MAX){
      StiffnessV.resize(nl,NULL);
      JLinearValue* stiffness=new JLinearValue(1,false);
      stiffness->ReadXmlValues(sxml,ele,"stiffness","k","time:value");
      if(!stiffness->GetFile().empty())stiffness->LoadFile(DirData+stiffness->GetFile());
      StiffnessV[pl]=stiffness;
      link->SetVariableK(true);
    }
    else link->SetStiffness(k);

    //-Check the use of variable damping.
    if(c==DBL_MAX){
      DampingV.resize(nl,NULL);
      JLinearValue* damping=new JLinearValue(1,false);
      damping->ReadXmlValues(sxml,ele,"damping","c","time:value");
      if(!damping->GetFile().empty())damping->LoadFile(DirData+damping->GetFile());
      DampingV[pl]=damping;
      link->SetVariableC(true);
    }
    else link->SetDamping(c);
  }
}

//==============================================================================
/// Reads the vectors to scale forces for each object.
//==============================================================================
void JChronoObjects::ReadScaleForces(const JXml* sxml,TiXmlElement* lis){
  if(!Simulate2D)Log->PrintfWarning("The option \'scaleforce\' should be used only for 2D simulations.");  
  const unsigned nb=ChronoDataXml->GetBodyCount();   //-Number of bodies.
  TiXmlElement* eles=lis->FirstChildElement("scaleforce");
  sxml->CheckElementNames(eles,true,"*body");
  TiXmlElement* ele=eles->FirstChildElement();
  while(ele){
    std::string cmd=ele->Value();
    if(cmd.length()&&cmd[0]!='_' && sxml->CheckElementActive(ele)){
      if(cmd=="body"){
        const tfloat3 scaleforce=sxml->GetAttributeFloat3Def0(ele,"x","y","z",true,TFloat3(FLT_MAX)); //-Get the vector to scale force. | Coge el vector para escalar fuerzas.
        //-Read the mkbound values.
        //-Lee los valores de mkbound.
        std::vector<unsigned> mkbounds;
        JRangeFilter rg(sxml->GetAttributeStr(ele,"mkbound"));  //-Get the mkbound value. | Coge el valor de mkbound
        rg.GetValues(mkbounds);
        const unsigned nmkbounds=unsigned(mkbounds.size());
        for(unsigned cmk=0;cmk<nmkbounds;cmk++){
          const word mkbound=word(mkbounds[cmk]);
          JChBody* body=(JChBody*)ChronoDataXml->GetBodyByMk(mkbound);
          const unsigned pb=ChronoDataXml->GetPosBody(body); //-Position of body.
          //-Check the use of variable scale force
          if (scaleforce==TFloat3(FLT_MAX)) {
              ScaleForceV.resize(nb,NULL);
              JLinearValue* sflinval=new JLinearValue(3,false);
              sflinval->ReadXmlValues(sxml,eles,"body","scale","time:x:y:z");
              if (!sflinval->GetFile().empty())sflinval->LoadFile(DirData+sflinval->GetFile());
              ScaleForceV[pb]=sflinval;
              body->SetUseVarScaleForce(true);
          }
          else body->SetScaleForce(scaleforce);
        }
      }
    }
    ele=ele->NextSiblingElement();
  }
}

//<vs_chronofea_ini>
//==============================================================================
/// Reads the Finit Elements from the XML file
//==============================================================================
JChBodyFloating* JChronoObjects::ReadBodyFea(const JXml* sxml,TiXmlElement* ele
  ,unsigned idb,const std::string idname,const word mkbound) {
  const string xmlrow=sxml->ErrGetFileRow(ele);
  JChBodyFea* body_ret=NULL; //-Body to return
  TiXmlElement fea=*ele; 
  if(sxml->ExistsElement(&fea, "beamEuler")) {
    JChBeamEuler* body=ChronoDataXml->AddBeamEulerFloating(idb,idname,mkbound,xmlrow);
    ChronoDataXml->SetUseFea(true); body->SetUseFea(true);//This configures the rigth solver for Finite Elements
    ReadXmlValues(sxml,ele->FirstChildElement("values"),body->GetValuesPtr());
    //-Beam element
    TiXmlElement* beam=fea.FirstChildElement("beamEuler");
    if(!beam) Run_ExceptioonFile(fun::PrintStr("The tag <beamEuler> is missing."),sxml->ErrGetFileRow(beam));
    sxml->CheckElementNames(beam,true,"pointA pointB section");
    //-Beam properties
    tdouble3 pa=TDouble3(0);
    tdouble3 pb=TDouble3(0);
   if(sxml->ExistsElement(beam,"pointA") && sxml->ExistsElement(beam,"pointB")){
      JChNodeFea nodeA;
      JChNodeFea nodeB;
      const unsigned refA=(sxml->ReadElementUnsigned(beam,"pointA","noderef",true,UINT_MAX));
      if(refA!=UINT_MAX) nodeA=JChNodeFea(*ChronoDataXml->GetNodeFeaByRef(refA));
      else nodeA=(*ReadSingleNode(sxml,beam->FirstChildElement("pointA"),xmlrow));
      const unsigned refB=(sxml->ReadElementUnsigned(beam,"pointB","noderef",true,UINT_MAX));
      if(refB!=UINT_MAX) nodeB=JChNodeFea(*ChronoDataXml->GetNodeFeaByRef(refB));
      else nodeB=(*ReadSingleNode(sxml,beam->FirstChildElement("pointB"),xmlrow));
      //-Assign nodes
      body->SetNodeA(nodeA);
      body->SetNodeB(nodeB);
      pa=nodeA.GetPos();
      pb=nodeB.GetPos();
    }else Run_ExceptioonFile(fun::PrintStr("<pointA> and <pointB> should be defined for each <feafloating>."),sxml->ErrGetFileRow(beam));

    const unsigned segments=sxml->GetAttributeUnsigned(beam,"segments",true,1);
    body->SetSegmentCount(segments);
      
    if(segments)body->SetBuild(JChBodyFea::TpBuild::Auto  ); //-Auto
    else        body->SetBuild(JChBodyFea::TpBuild::Manual); //-Manual

    body->CalculateNodes(Dp); //Call this after segment and order assign

    //-Material Beam properties
    TiXmlElement* elesec=beam->FirstChildElement("section");
    if(!elesec) Run_ExceptioonFile(fun::PrintStr("The tag <section> is missing."),sxml->ErrGetFileRow(elesec));
    
    if (sxml->ExistsElement(elesec, "size"))
      Run_ExceptioonFile(fun::PrintStr("The option \'size\' is deprecated. For rectangular shapes you should use the options \'width\' and \'thickness\'.\nExample:  <width value=\"1\"/>; <thickness value=\"0.02\"/>."),sxml->ErrGetFileRow(elesec));

    sxml->CheckElementNames(elesec,true,"axrigmul radius width thickness density poisson youngmodulus rgdamping stiffness");
    
    const unsigned shape=sxml->GetAttributeInt(elesec,"shape",false);
    if(shape<0||shape>1)Run_ExceptioonFile(fun::PrintStr("Shape value should be 0 or 1."),sxml->ErrGetFileRow(elesec));
    body->SetShape(shape==JChBodyFea::TpShape::Circular?JChBodyFea::TpShape::Circular:JChBodyFea::TpShape::Rectangular);
    JChBeamEuler::StSectionAdv section=JChBeamEuler::StSectionAdv();
    if(shape==JChBeamIGA::TpShape::Circular)section.Radius=sxml->ReadElementDouble(elesec,"radius","value");
    else{
      tdouble3 size=TDouble3(0);
      ConfigRectSection(sxml,elesec,pa,pb,mkbound,size);
      section.Size=size;
    }
    //section.Iyy=sxml->ReadElementDouble(elesec,"iyy","value",true,1);
    //section.Izz=sxml->ReadElementDouble(elesec,"izz","value",true,1);
    section.AxRigMul=sxml->ReadElementDouble(elesec,"axrigmul","value",true,1);
    section.Density=sxml->ReadElementDouble(elesec,"density","value",true,1000);
    section.Stiffness=sxml->ReadElementDouble(elesec,"stiffness","value",true,0.01e9);
    section.RaleyghDamping=sxml->ReadElementDouble(elesec,"rgdamping","value",true,0.0);
    section.Young=sxml->ReadElementDouble(elesec,"youngmodulus","value",true,0.0);
    section.Poisson=sxml->ReadElementDouble(elesec,"poisson","value",true,0.0);
    if(!section.Poisson)Run_ExceptioonFile(fun::PrintStr("Poisson Ratio cannot be 0."),sxml->ErrGetFileRow(ele));

    body->SetSection(section); //adds the section to the body
    body_ret=body; ///<Pointer to return
  }
  else Run_ExceptioonFile(fun::PrintStr("Finite Element type is not allowed."),sxml->ErrGetFileRow(ele)); 

  //-Set the collision mode if the collisions are enabled
  if(UseCollision){
    body_ret->SetCollisionMode(FeaCollision);
    body_ret->SetCollisionOverlap(FeaCollisionOverlap);
  }
  return(body_ret);
}

//==============================================================================
/// Configures the section of beams for rectangular shapes.
//==============================================================================
void JChronoObjects::ConfigRectSection(const JXml *sxml,const TiXmlElement *elesec,const tdouble3 pa,const tdouble3 pb,const unsigned mkbound,tdouble3 &size){
  //section->Size=sxml->ReadElementDouble3(elesec,"size");
  const float wy=sxml->ReadElementFloat(elesec,"width","value",true,1);
  const float wz=sxml->ReadElementFloat(elesec,"thickness","value",false);
  size=TDouble3(fgeo::PointsDist(pa,pb),wy,wz);
  if(Simulate2D && size.y!=1) Log->PrintfWarning("Size in Y-Direction should be the unit for FEA elements in 2D simulations (mkbound=%u).",mkbound);
  if(!size.x) Run_ExceptioonFile(fun::PrintStr("The size of the axial axis cannot be 0."),sxml->ErrGetFileRow(elesec));
  if(!size.y) Run_ExceptioonFile(fun::PrintStr("The width of the cross section cannot be 0."),sxml->ErrGetFileRow(elesec));
  if(!size.z) Run_ExceptioonFile(fun::PrintStr("The size of the cross section cannot be 0 in any direction."),sxml->ErrGetFileRow(elesec));
}

//==============================================================================
/// Reads list of nodes in the XML node.
//==============================================================================
void JChronoObjects::ReadNodes(const JXml* sxml,TiXmlElement* lis)const{
  TiXmlElement* ele=lis->FirstChildElement("nodes");
  const std::string xmlrow=sxml->ErrGetFileRow(ele);
  sxml->CheckElementNames(ele,true,"*node");
  ele=ele->FirstChildElement();
  while(ele){
    std::string cmd=ele->Value();
    if(cmd.length()&&cmd[0]!='_' && sxml->CheckElementActive(ele)){
      if(cmd=="node")ReadSingleNode(sxml,ele,xmlrow);
    }
    ele=ele->NextSiblingElement();
  }
}

//==============================================================================
/// Reads a single node in the XML node. Adds it to JChronoData and returns it.
//==============================================================================
JChNodeFea* JChronoObjects::ReadSingleNode(const JXml* sxml,TiXmlElement* lis,const std::string xmlrow)const{
  tdouble3 pos=sxml->GetAttributeDouble3(lis); //-Get the vector of position. | Coge el vector de posiciones.
  unsigned ref=sxml->GetAttributeUnsigned(lis,"ref",true,UINT_MAX);
  bool fixed=sxml->GetAttributeBool(lis,"fixed",true,false);
  double mass=sxml->GetAttributeDouble(lis,"mass",true,0.0);
  //-Initial conditions
  const std::string linivel=(sxml->ExistsElement(lis,"linearvelini")? "linearvelini": "velini");
  const std::string angivel=(sxml->ExistsElement(lis,"angularvelini")? "angularvelini":
    (sxml->ExistsElement(lis,"angularini")? "angularini": "omegaini"));
  tfloat3 linearVelini =sxml->ReadElementFloat3(lis,linivel,true);
  tfloat3 angularVelini=sxml->ReadElementFloat3(lis,angivel,true);
  
  return ChronoDataXml->AddNodeFea(xmlrow,ref,pos,mass,fixed,linearVelini,angularVelini);
}
//<vs_chronofea_end>

//==============================================================================
/// Reads list of values in the XML node.
//==============================================================================
void JChronoObjects::ReadXmlValues(const JXml* sxml,TiXmlElement* lis,JChValues* values){
  if(lis){
    //-Loads elements bodyfloating.
    TiXmlElement* ele=lis->FirstChildElement(); 
    while(ele){
      const string cmd=ele->Value();
      if(cmd.length()&&cmd[0]!='_'){
        const bool triple=(sxml->ExistsAttribute(ele,"x") && sxml->ExistsAttribute(ele,"y") && sxml->ExistsAttribute(ele,"z"));
        if(cmd=="vstr")values->AddValueStr(sxml->GetAttributeStr(ele,"name"),sxml->GetAttributeStr(ele,"v"));
        else if(cmd=="vint"){
          const string name=sxml->GetAttributeStr(ele,"name");
          if(triple)values->AddValueInt3(name,sxml->GetAttributeInt3(ele));
          else      values->AddValueInt (name,sxml->GetAttributeInt (ele,"v"));
        }
        else if(cmd=="vuint"){
          const string name=sxml->GetAttributeStr(ele,"name");
          if(triple)values->AddValueUint3(name,sxml->GetAttributeUint3(ele));
          else      values->AddValueUint (name,sxml->GetAttributeUint (ele,"v"));
        }
        else if(cmd=="vreal"){
          const string name=sxml->GetAttributeStr(ele,"name");
          if(triple)values->AddValueDouble3(name,sxml->GetAttributeDouble3(ele));
          else      values->AddValueDouble (name,sxml->GetAttributeDouble (ele,"v"));
        }
        else sxml->ErrReadElement(ele,cmd,false);
      }
      ele=ele->NextSiblingElement();
    }
  }
}

//==============================================================================
/// Creates VTK file with the scheme of Chrono objects.
//==============================================================================
void JChronoObjects::SaveVtkSchemeSpring(JSpVtkShape* ss,word mk,word mk1
  ,tdouble3 pt0,tdouble3 pt1,double restlength,double radius,double revlength
  ,int nside)const
{
  const double ds=Dp*SchemeScale;
  if(nside>1){
    ss->AddSpring(pt0,pt1,restlength,ds,radius,revlength,mk);
  }
  else ss->AddLine(pt0,pt1,mk);
  ss->AddBoxSize(pt0-TDouble3(ds),TDouble3(ds*2),mk);
  ss->AddBoxSize(pt1-TDouble3(ds),TDouble3(ds*2),mk1);
}

//==============================================================================
/// Creates VTK file with the scheme of Chrono objects.
//==============================================================================
void JChronoObjects::SaveVtkScheme()const{
  const double ds=Dp*SchemeScale;
  JSpVtkShape ss;
  //-Represents floating objects.
  for(unsigned c=0;c<ChronoDataXml->GetBodyCount();c++){
    const JChBody* body=ChronoDataXml->GetBody(c);
    if(body->Type==JChBody::BD_Floating){
      const word mk=body->MkBound+MkBoundFirst;
      const tdouble3 center=body->GetCenter();
      ss.AddCross(center,ds*2,mk);
    }
  }
  //-Represents links.
  for(unsigned c=0;c<ChronoDataXml->GetLinkCount();c++){
    const JChLink* link=ChronoDataXml->GetLink(c);
    if(link->GetBodyRefCount()<1)Run_Exceptioon("Link without body reference.");
    const word mk=link->GetBodyRef(0)->MkBound+MkBoundFirst;
    switch(link->Type){
      case JChLink::LK_Free:{
        const JChLinkFree* linktype=(const JChLinkFree*)link;
        ss.AddSphere(linktype->GetRotPoint(),ds*2,mk);
        const tdouble3 pt=linktype->GetRotPoint();
        const tdouble3 v=fgeo::VecUnitary(linktype->GetSlidingVector())*(ds*4);
        ss.AddCylinder(pt-(v*4.),pt+(v*4.),ds*1.5,mk);
      }break;
      case JChLink::LK_Hinge:{
        const JChLinkHinge* linktype=(const JChLinkHinge*)link;
        const tdouble3 pt=linktype->GetRotPoint();
        const tdouble3 v=fgeo::VecUnitary(linktype->GetRotVector())*(ds*2);
        ss.AddCylinder(pt-v,pt+v,ds*1.5,mk);
      }break;
      case JChLink::LK_Spheric:{
        const JChLinkSpheric* linktype=(const JChLinkSpheric*)link;
        ss.AddSphere(linktype->GetRotPoint(),ds*2,mk);
      }break;
      case JChLink::LK_PointLine:{
        const JChLinkPointLine* linktype=(const JChLinkPointLine*)link;
        const tdouble3 pt=linktype->GetRotPoint();
        const tdouble3 v=fgeo::VecUnitary(linktype->GetSlidingVector())*(ds*4);
        const tdouble3 vrot=fgeo::VecUnitary(linktype->GetRotVector())*(ds*4);
        const tdouble3 vrot2=fgeo::VecUnitary(linktype->GetRotVector2())*(ds*4);
        if(vrot==TDouble3(0))ss.AddSphere(linktype->GetRotPoint(),ds*2,mk);
        else{ 
          ss.AddCylinder(pt-vrot,pt+vrot,ds*1.5,mk);
          if(vrot2!=TDouble3(0))ss.AddCylinder(pt-vrot2,pt+vrot2,ds*1.5,mk);
        }
        ss.AddLine(pt-(v*4.),pt+(v*4.),mk);
      }break;
      case JChLink::LK_LinearSpring:{
        const JChLinkLinearSpring* linktype=(const JChLinkLinearSpring*)link;
        if(link->GetBodyRefCount()<2)Run_Exceptioon("Link without two bodies reference.");
        const word mk1=link->GetBodyRef(1)->MkBound+MkBoundFirst;
        const JChLink::StSaveSpring cfg=linktype->GetSvSpring();
        SaveVtkSchemeSpring(&ss,mk,mk1,linktype->GetPointfb0()
          ,linktype->GetPointfb1(),linktype->GetRestLength(),cfg.radius
          ,cfg.length,cfg.nside);
      }break;
      case JChLink::LK_CoulombDamping:{
        const JChLinkCoulombDamping* linktype=(const JChLinkCoulombDamping*)link;
        if(link->GetBodyRefCount()<2)Run_Exceptioon("Link without two bodies reference.");
        const word mk1=link->GetBodyRef(1)->MkBound+MkBoundFirst;
        const JChLink::StSaveSpring cfg=linktype->GetSvSpring();
        SaveVtkSchemeSpring(&ss,mk,mk1,linktype->GetPointfb0()
          ,linktype->GetPointfb1(),linktype->GetRestLength(),cfg.radius
          ,cfg.length,cfg.nside);
      }break;
      case JChLink::LK_Pulley:{
        const JChLinkPulley* linktype=(const JChLinkPulley*)link;
        const tdouble3 pt=linktype->GetRotPoint();
        const tdouble3 v=fgeo::VecUnitary(linktype->GetRotVector())*(ds*2);
        ss.AddCylinder(pt-v,pt+v,ds*1.5,mk);
      }break;
      //<vs_chronofea_ini>
      case JChLink::LK_PointFrame:{
        const JChLinkPointFrame* linktype=(const JChLinkPointFrame*)link;
        const tdouble3 pt=linktype->GetRotPoint();
        if(pt!=TDouble3(DBL_MAX))ss.AddCylinder(pt,pt,ds*1.5,mk);
      }break;//<vs_chronofea_end>
      case JChLink::LK_FeaHinge:{
        const JChLinkFeaHinge* linktype=(const JChLinkFeaHinge*)link;
        const tdouble3 pt=linktype->GetRotPoint();
        const tdouble3 v=fgeo::VecUnitary(linktype->GetRotVector())*(ds*2);
        if(pt!=TDouble3(DBL_MAX))ss.AddCylinder(pt-v,pt+v,ds*1.5,mk);
      }break;
      default: Run_Exceptioon("Type of link is not supported.");
    }
  }
  const string filevtk=AppInfo.GetDirOut()+"CfgChrono_Scheme.vtk";
  Log->AddFileInfo(filevtk,"Saves VTK file with scheme of Chrono objects and links between objects.");
  ss.SaveVtk(filevtk,"Mk");
}

//==============================================================================
/// Configures center of moving bodies starting from particles domains.
//==============================================================================
void JChronoObjects::ConfigMovingBodies(const JSphMk* mkinfo){
  for(unsigned c=0;c<ChronoDataXml->GetBodyCount();c++){
    const JChBody* body=ChronoDataXml->GetBody(c);
    if(body->Type==JChBody::BD_Moving){
      unsigned cb=mkinfo->GetMkBlockByMkBound(body->MkBound);
      if(cb>=mkinfo->Size())Run_Exceptioon(fun::PrintStr("Center of body \'%s\' (mkbound=%u) is not available.",body->IdName.c_str(),body->MkBound));
      const tdouble3 pcen=(mkinfo->Mkblock(cb)->GetPosMin()+mkinfo->Mkblock(cb)->GetPosMax())/2.;
      ((JChBodyMoving*)body)->SetInitialCenter(pcen);
    }
  }
}

//==============================================================================
/// Loads the execution configuration with OpenMP.
/// Carga la configuracion de ejecucion con OpenMP.
//==============================================================================
void JChronoObjects::ConfigOmp(){
#ifdef OMP_USE
  //-Determine number of threads for host with OpenMP. | Determina numero de threads por host con OpenMP.
  if (OmpThreads<=0)OmpThreads=max(omp_get_num_procs(),1);
  if (OmpThreads>OMP_MAXTHREADS)OmpThreads=OMP_MAXTHREADS;
  Log->Printf("Threads by host for parallel execution in Chrono: %d", OmpThreads);
#else
  OmpThreads=1;
#endif
}

//==============================================================================
/// Configures and reads floating data from XML file.
//==============================================================================
void JChronoObjects::Init(const JSphMk* mkinfo){
  //-Updates center of moving objects.
  ConfigMovingBodies(mkinfo);
  //-Checks data in ChronoData.
  ChronoDataXml->CheckData();
  //-Creates VTK file with the scheme of Chrono objects.
  SaveVtkScheme();
  //-Creates and configures object ChronoLib.
  ChronoLib=new DsChronoCpuSingle(*ChronoDataXml);
  const bool svforces=SaveDataTime>=0;
  ChronoLib->Config(AppInfo.GetDirOut(),svforces,Simulate2D);
  if(svforces){
    Log->AddFileInfo("ChronoBody_forces.csv","Saves forces for each body.");
    Log->AddFileInfo("ChronoLink_forces.csv","Saves forces for each link.");
  }
  delete ChronoDataXml; ChronoDataXml=NULL;
  ChronoLib->ConfigInertia();
}

//==============================================================================
/// Reads Chrono NSC contact parameters from XML.
//==============================================================================
void JChronoObjects::ReadChronoNscParams(const JXml* sxml,TiXmlElement* ele,const bool allowmat){
  sxml->CheckElementNames(ele,true,allowmat?
    "kfric sfric restitution rollingfriction spinningfriction dampingf compliance compliancet compliancerolling compliancespinning":
    "rollingfriction spinningfriction dampingf compliance compliancet compliancerolling compliancespinning");
  JChronoData::StMatCoef smat=ChronoDataXml->GetMatCoef();
  JChronoData::StNscParams nscp=ChronoDataXml->GetNscParams();
  if(allowmat){
    smat.Kfric=sxml->ReadElementOrAttributeFloat(ele,"kfric","value",true,smat.Kfric);
    smat.Sfric=sxml->ReadElementOrAttributeFloat(ele,"sfric","value",true,smat.Sfric);
    smat.Restitution=sxml->ReadElementOrAttributeFloat(ele,"restitution","value",true,smat.Restitution);
  }
  nscp.RollingFriction=sxml->ReadElementOrAttributeFloat(ele,"rollingfriction","value",true,nscp.RollingFriction);
  nscp.SpinningFriction=sxml->ReadElementOrAttributeFloat(ele,"spinningfriction","value",true,nscp.SpinningFriction);
  nscp.DampingF=sxml->ReadElementOrAttributeFloat(ele,"dampingf","value",true,nscp.DampingF);
  nscp.Compliance=sxml->ReadElementOrAttributeFloat(ele,"compliance","value",true,nscp.Compliance);
  nscp.ComplianceT=sxml->ReadElementOrAttributeFloat(ele,"compliancet","value",true,nscp.ComplianceT);
  nscp.ComplianceRolling=sxml->ReadElementOrAttributeFloat(ele,"compliancerolling","value",true,nscp.ComplianceRolling);
  nscp.ComplianceSpinning=sxml->ReadElementOrAttributeFloat(ele,"compliancespinning","value",true,nscp.ComplianceSpinning);
  ChronoDataXml->SetNscParams(nscp);
  ChronoDataXml->SetMatCoef(smat);
}

//==============================================================================
/// Reads Chrono SMC contact parameters from XML.
//==============================================================================
void JChronoObjects::ReadChronoSmcParams(const JXml* sxml,TiXmlElement* ele,const bool allowmat){
  sxml->CheckElementNames(ele,true,allowmat?
    "young poisson kfric sfric restitution kn gn adhesion":
    "kn gn adhesion");
  JChronoData::StMatCoef smat=ChronoDataXml->GetMatCoef();
  JChronoData::StSmcParams smcp=ChronoDataXml->GetSmcParams();
  if(allowmat){
    smat.Young=sxml->ReadElementOrAttributeFloat(ele,"young","value",true,smat.Young);
    smat.Poisson=sxml->ReadElementOrAttributeFloat(ele,"poisson","value",true,smat.Poisson);
    smat.Kfric=sxml->ReadElementOrAttributeFloat(ele,"kfric","value",true,smat.Kfric);
    smat.Sfric=sxml->ReadElementOrAttributeFloat(ele,"sfric","value",true,smat.Sfric);
    smat.Restitution=sxml->ReadElementOrAttributeFloat(ele,"restitution","value",true,smat.Restitution);
  }
  smcp.Kn=sxml->ReadElementOrAttributeFloat(ele,"kn","value",true,smcp.Kn);
  smcp.Gn=sxml->ReadElementOrAttributeFloat(ele,"gn","value",true,smcp.Gn);
  smcp.Adhesion=sxml->ReadElementOrAttributeFloat(ele,"adhesion","value",true,smcp.Adhesion);
  ChronoDataXml->SetSmcParams(smcp);
  ChronoDataXml->SetMatCoef(smat);
}


//==============================================================================
/// Check the parameters of the sent body to find missing values
//==============================================================================
void JChronoObjects::CheckParams(const JChBody* body)const{
  const string objdesc=fun::PrintStr("Object mkbound=%u",body->MkBound);
  if(body->GetKfric()  ==FLT_MAX)  Run_Exceptioon(objdesc+" - Value of Kfric is invalid.");
  if(body->GetSfric()  ==FLT_MAX)  Run_Exceptioon(objdesc+" - Value of Sfric is invalid.");
  if(body->GetRestitu()==FLT_MAX)  Run_Exceptioon(objdesc+" - Value of Restitution_Coefficient is invalid.");
  if(!UseDvi){
    if(body->GetYoung()  ==FLT_MAX)Run_Exceptioon(objdesc+" - Value of Young_Modulus is invalid.");
    if(body->GetPoisson()==FLT_MAX)Run_Exceptioon(objdesc+" - Value of PoissonRatio is invalid.");
  } 
}

//==============================================================================
/// Shows values configuration using Log.
//==============================================================================
void JChronoObjects::VisuValues(const JChValues* values)const{
  if(values->GetCount()){
    Log->Printf("    Values...: %u",values->GetCount());
    int lenmax=0;
    for(byte mode=0;mode<2;mode++){
      for(unsigned c=0;c<values->GetCount();c++){
        const JChValues::StValue* v=values->GetValue(c);
        string vtx;
        switch(v->type){
          case JChValues::TP_Text:     vtx=v->vtext;                      break;
          case JChValues::TP_Int:      vtx=fun::IntStr(v->vint);          break;
          case JChValues::TP_Uint:     vtx=fun::UintStr(v->vuint);        break;
          case JChValues::TP_Double:   vtx=fun::DoubleStr(v->vdouble);    break;
          case JChValues::TP_Int3:     vtx=fun::Int3Str(v->vint3);        break;
          case JChValues::TP_Uint3:    vtx=fun::Uint3Str(v->vuint3);      break;
          case JChValues::TP_Double3:  vtx=fun::Double3Str(v->vdouble3);  break;
          default: Run_Exceptioon("Type of value is invalid.");
        }
        if(mode==0){
          int len=(int)fun::PrintStr("      %s <%s>",v->name.c_str(),JChValues::TypeToStr(v->type).c_str()).size();
          lenmax=max(lenmax,len);
        }
        else{
          string tx=fun::PrintStr("      %s <%s>",v->name.c_str(),JChValues::TypeToStr(v->type).c_str());
          while(tx.size()<lenmax)tx=tx+".";
          Log->Printf("%s: %s",tx.c_str(),vtx.c_str());
        }
      }
    }
  }
}

//==============================================================================
/// Shows body configuration using Log.
//==============================================================================
void JChronoObjects::VisuBody(const JChBody* body)const{
  Log->Printf("  Body_%04u \"%s\" -  type: %s",body->Idb,body->IdName.c_str(),body->TypeToStr(body->Type).c_str());
  if(body->Type == JChBody::BD_Floating){
    Log->Printf("    MkBound......: %u",((const JChBodyFloating*)body)->MkBound);
    Log->Printf("    Mass.........: %g",body->GetMass());
    Log->Printf("    Center.......: (%s)",fun::Double3gStr(body->GetCenter()).c_str());
    const tmatrix3f inert=ToTMatrix3f(body->GetInertia());
    Log->Printf("    Inertia......: (%g,%g,%g) (xx,yy,zz)",inert.a11,inert.a22,inert.a33);
    Log->Printf("    Inertia......: (%g,%g,%g) (xy,xz,yz)",inert.a12,inert.a13, inert.a23);
    if(!body->GetMotionFree()){
      const tint3 m=body->GetTranslationFree();
      const tint3 r=body->GetRotationFree();
      Log->Printf("    MotionFree...: Translation:(%d,%d,%d) Rotation:(%d,%d,%d)",m.x,m.y,m.z,r.x,r.y,r.z);
    }
    if(body->GetLinearVelini()!=TFloat3(0) || body->GetAngularVelini()!=TFloat3(0)){
      const tfloat3 v=body->GetLinearVelini();
      const tfloat3 a=body->GetAngularVelini();
      if(v!=TFloat3(0))Log->Printf("    LinearVel0.: (%g,%g,%g) [m/s]",v.x,v.y,v.z);
      if(a!=TFloat3(0))Log->Printf("    AngularVel0: (%g,%g,%g) [rad/s]",a.x,a.y,a.z);
    }
  }
  if(body->Type==JChBody::BD_Moving){
    Log->Printf("    MkBound......: %u",((const JChBodyMoving*)body)->MkBound);
    Log->Printf("    Mass.........: %g",body->GetMass());
  }
  if(body->Type==JChBody::BD_Fixed){
    Log->Printf("    MkBound......: %u",((const JChBodyFixed*)body)->MkBound);
  }

  if(!body->GetModelFile().empty() && UseCollision){
    if(body->GetKfric()!=FLT_MAX)Log->Printf("    Kfric........: %g %s",body->GetKfric(),body->GetImposeFric()?"(Impose)":"");
    else                         Log->Printf("    Kfric........: Chrono default %s",body->GetImposeFric()?"(Impose)":"");
    if(body->GetSfric()!=FLT_MAX)Log->Printf("    Sfric........: %g %s",body->GetSfric(),body->GetImposeFric()?"(Impose)":"");
    else                         Log->Printf("    Sfric........: Chrono default %s",body->GetImposeFric()?"(Impose)":"");
    if(body->GetRestitu()!=FLT_MAX)Log->Printf("    Restitution..: %g",body->GetRestitu());
    else                           Log->Printf("    Restitution..: Chrono default");
    if(!UseDvi){
      if(body->GetYoung()!=FLT_MAX)  Log->Printf("    Young_Modulus: %g",body->GetYoung());
      else                           Log->Printf("    Young_Modulus: Chrono default");
      if(body->GetPoisson()!=FLT_MAX)Log->Printf("    Poisson Ratio: %g",body->GetPoisson());
      else                           Log->Printf("    Poisson Ratio: Chrono default");
    } 
    CheckParams(body); //Checks the above parameters in function of the contact method
    Log->Printf("    ModelFile....: %s",body->GetModelFile().c_str());
    Log->Printf("    ModelNormal..: %s",JChBody::NormalToStr(body->GetModelNormal()).c_str());
  }
  if(body->GetScaleForce()!=TFloat3(FLT_MAX))
    Log->Printf("    Scale Force..: (%s)",fun::Float3gStr(body->GetScaleForce()).c_str());
  if (body->GetUseVarScaleForce())
    Log->Printf("    Scale Force..: Yes (Variable)");
  if(body->GetUseFea())VisuBodyFea(body);  //<vs_chronofea>
  VisuValues(body->GetValuesPtr());
  if(body->GetLinkRefCount()){
    Log->Printf("    Links......: %u",body->GetLinkRefCount());
    for(unsigned c=0;c<body->GetLinkRefCount();c++){
      Log->Printf("      %s",body->GetLinkRef(c)->Name.c_str());
    }
  }
}
//<vs_chronofea_ini>
//==============================================================================
/// Shows Finite Element configuration using Log.
//==============================================================================
void JChronoObjects::VisuBodyFea(const JChBody* body)const{
  const JChBodyFea* bodyFea=(const JChBodyFea*)body;
	Log->Printf("    %s properties:",bodyFea->TypeFeaToStr().c_str());
	switch(bodyFea->GetTypeFea()){
    //-JChBeamEuler
    case JChBodyFea::TpBodyFea::BeamEuler:{
      const JChBeamEuler* beam=(const JChBeamEuler*)bodyFea;
      Log->Printf("      PointA ......: (%s)",fun::Double3gStr(beam->GetPointA()).c_str());
      Log->Printf("      PointB ......: (%s)",fun::Double3gStr(beam->GetPointB()).c_str());
      Log->Printf("      Segments ....: %u"  ,beam->GetSegmentCount());
      Log->Printf("      Order .......: %s"  ,beam->OrderToStr().c_str());
      Log->Printf("      Mode ........: %s"  ,beam->BuildToStr().c_str());
      Log->Printf("      Nodes .......: %u"  ,beam->GetNodeCount());
      Log->Printf("      Shape .......: %s"  ,beam->ShapeToStr().c_str());
      Log->Printf("      Gravity .....: %s"  ,beam->GetUseGravity()?"Yes":"No");
      Log->Printf("      Linear Loads.: %s"  ,beam->GetUseLinLoads()?"Yes":"No");
      if(beam->GetShape()==JChBodyFea::TpShape::Circular)
        Log->Printf("        Radius .........: %g ",beam->GetSection()->Radius);
      else
        Log->Printf("        Size ........: (%s) [m]",fun::Double3gStr(beam->GetSection()->Size).c_str());
      //Log->Printf("        Iyy ............: %g ",beam->GetSection()->Iyy);
      //Log->Printf("        Izz ............: %g ",beam->GetSection()->Izz);
      Log->Printf("        Young Modulus ..: %g ",beam->GetSection()->Young);
      Log->Printf("        Poisson ........: %g ",beam->GetSection()->Poisson);
      Log->Printf("        RaleyghDamping .: %g ",beam->GetSection()->RaleyghDamping);
      Log->Printf("        Density ........: %g ",beam->GetSection()->Density);
      //Log->Printf("        Stiffness ......: %g ",beam->GetSection()->Stiffness);
      Log->Printf("        AxRigMul........: %g ",beam->GetSection()->AxRigMul);
    }	break;
    default: Run_Exceptioon("Type of FEA is not supported.");	break;
  }
}
//<vs_chronofea_end>

//==============================================================================
/// Shows link configuration using Log.
//==============================================================================
void JChronoObjects::VisuLink(const JChLink* link)const{
  Log->Printf("  Link \"%s\" -  type: %s",link->Name.c_str(),link->TypeToStr(link->Type).c_str());
  switch(link->Type){
    case JChLink::LK_Free:{
      const JChLinkFree* linktype=(const JChLinkFree*)link;
      Log->Printf("    Rotation point......: (%s)",fun::Double3gStr(linktype->GetRotPoint()).c_str());
    }break;
    case JChLink::LK_Hinge:{
      const JChLinkHinge* linktype=(const JChLinkHinge*)link;
      Log->Printf("    Rotation point: (%s)",fun::Double3gStr(linktype->GetRotPoint()).c_str());
      Log->Printf("    Rotation axis.: (%s)",fun::Double3gStr(linktype->GetRotVector()).c_str());
    }break;
    case JChLink::LK_Spheric:{
      const JChLinkSpheric* linktype=(const JChLinkSpheric*)link;
      Log->Printf("    Rotation point: (%s)",fun::Double3gStr(linktype->GetRotPoint()).c_str());
    }break;
    case JChLink::LK_PointLine:{
      const JChLinkPointLine* linktype=(const JChLinkPointLine*)link;
      Log->Printf("    Sliding vector: (%s)",fun::Double3gStr(linktype->GetSlidingVector()).c_str());
      Log->Printf("    Rotation point: (%s)",fun::Double3gStr(linktype->GetRotPoint()).c_str());
      if(linktype->GetRotVector() !=TDouble3(0))Log->Printf("    Rotation axis.: (%s)",fun::Double3gStr(linktype->GetRotVector()).c_str());
      if(linktype->GetRotVector2()!=TDouble3(0))Log->Printf("    Rotation axis2: (%s)",fun::Double3gStr(linktype->GetRotVector2()).c_str());
    }break;
    case JChLink::LK_LinearSpring:{
      const JChLinkLinearSpring* linktype=(const JChLinkLinearSpring*)link;
      Log->Printf("    Point Body 1..: (%s)",fun::Double3gStr(linktype->GetPointfb0()).c_str());
      Log->Printf("    Point Body 2..: (%s)",fun::Double3gStr(linktype->GetPointfb1()).c_str());
      Log->Printf("    Rest length...: %g", linktype->GetRestLength());
    }break;
    case JChLink::LK_CoulombDamping:{
      const JChLinkCoulombDamping* linktype=(const JChLinkCoulombDamping*)link;
      Log->Printf("    Point Body 1..: (%s)",fun::Double3gStr(linktype->GetPointfb0()).c_str());
      Log->Printf("    Point Body 2..: (%s)",fun::Double3gStr(linktype->GetPointfb1()).c_str());
      Log->Printf("    Rest length...: %g", linktype->GetRestLength());
      Log->Printf("    CoulombDamping: %g", linktype->GetCoulombDamping());
    }break;
    case JChLink::LK_Pulley:{
      const JChLinkPulley* linktype=(const JChLinkPulley*)link;
      Log->Printf("    Rotation point: (%s)",fun::Double3gStr(linktype->GetRotPoint()).c_str());
      Log->Printf("    Rotation axis.: (%s)",fun::Double3gStr(linktype->GetRotVector()).c_str());
      Log->Printf("    Radius body1..: %g",linktype->GetRadius());
      Log->Printf("    Radius body2..: %g",linktype->GetRadius2());
    }break;
    //<vs_chronofea_ini>
    case JChLink::LK_PointFrame:{
      const JChLinkPointFrame* linktype=(const JChLinkPointFrame*)link;
      Log->Printf("    Rotation point: (%s)",fun::Double3gStr(linktype->GetRotPoint()).c_str());
    }break;//<vs_chronofea_end>
    case JChLink::LK_FeaHinge:{
      const JChLinkFeaHinge* linktype=(const JChLinkFeaHinge*)link;
      Log->Printf("    Node ref......: %u",linktype->GetNodeRef());
      Log->Printf("    Rotation point: (%s)",fun::Double3gStr(linktype->GetRotPoint()).c_str());
      Log->Printf("    Rotation axis.: (%s)",fun::Double3gStr(linktype->GetRotVector()).c_str());
    }break;
    default: Run_Exceptioon("Type of link is not supported.");
  }
  if(link->Type!=JChLink::LK_CoulombDamping && link->Type!=JChLink::LK_Pulley && link->Type!=JChLink::LK_PointFrame){
    Log->Printf("    Stiffness.....: %s",link->GetVariableK()?"Variable":fun::PrintStr("%g",link->GetStiffness()).c_str());
    Log->Printf("    Damping.......: %s",link->GetVariableC()?"Variable":fun::PrintStr("%g",link->GetDamping()).c_str());
  }
  if(link->GetUseLinConst() && (link->Type==JChLink::LK_Free || link->Type==JChLink::LK_PointLine)){
    const JChLinkLock* linktype=(const JChLinkLock*)link;
    Log->Printf("    Linear Stiffness....: %s",fun::PrintStr("%g",linktype->GetLinStiffness()).c_str());
    Log->Printf("    Linear Damping......: %s",fun::PrintStr("%g",linktype->GetLinDamping()).c_str());
  }
  VisuValues(link->GetValuesPtr());
  if(link->GetBodyRefCount()){
    Log->Printf("    Bodies........: %u",link->GetBodyRefCount());
    for(unsigned c=0;c<link->GetBodyRefCount();c++){
      Log->Printf("      Body_%04u \"%s\"",link->GetBodyRef(c)->Idb,link->GetBodyRef(c)->IdName.c_str());
    }
  }
  //if(link->Type==JChLink::LK_PointFrame)Log->Printf("      Node_%04u \"%s\"",((const JChLinkPointFrame*)link)->NodeRef); //<vs_chronofea>
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void JChronoObjects::VisuConfig(std::string txhead, std::string txfoot)const{
  if(!txhead.empty())Log->Print(txhead);
  const JChronoData* chdata=ChronoLib->GetChronoData();
  Log->Printf("%s",ChronoLib->GetLicense().c_str());
  Log->Printf("  Chrono version.......: %s",ChronoLib->ChronoVersion.c_str());
  Log->Printf("  DSPH coupled version.: %s",ChronoLib->DsphVersion.c_str());
  Log->Printf("  Data directory.......: [%s]",chdata->GetDataDir().c_str());
  Log->Printf("  Solver...............: %s",chdata->SolverToStr().c_str());
  if(chdata->GetSolverMaxIterations()>0)Log->Printf("    Max iterations..: %u",chdata->GetSolverMaxIterations());
  if(chdata->GetSolverTolerance()>0)    Log->Printf("    Tolerance.......: %g",chdata->GetSolverTolerance());
  Log->Printf("  Time Stepper.........: %s",chdata->TimeStepperToStr().c_str());
  const JChronoData::StSubstep subcfg=chdata->GetSubstep();
  Log->Printf("    Substepping.....: %s",(subcfg.Enabled? (subcfg.Adaptive? "True (Auto)": "True (Fixed)"): "False"));
  if(subcfg.Enabled){
    Log->Printf("      Max dt........: %g",subcfg.MaxDt);
    Log->Printf("      Max steps.....: %u",subcfg.MaxSteps);
    Log->Printf("      Max disp Dp...: %g",subcfg.MaxDispDp);
    Log->Printf("      Max rot.......: %g",subcfg.MaxRot);
  }
  Log->Printf("  Collisions...........: %s",(UseCollision? "True": "False"));
  if(UseCollision){
    Log->Printf("    Collision dp.....: %g",chdata->GetCollisionDp());
    Log->Printf("    Collision system.: %s",chdata->CollisionSystemToStr().c_str());
    if(chdata->GetMaxPenetrationRecoverySpeed()>=0)
      Log->Printf("    Max pen. rec. sp.: %g",chdata->GetMaxPenetrationRecoverySpeed());
    Log->Printf("    Contact method...: %s",chdata->ContactMethodToStr().c_str());  //<chrono_contacts>
    //const JChronoData::StMatCoef mat=chdata->GetMatCoef();
    //Log->Printf("      Material options:");
    //Log->Printf("        Kfric........: %s",FormatChronoFloat(mat.Kfric).c_str());
    //Log->Printf("        Sfric........: %s",FormatChronoFloat(mat.Sfric).c_str());
    //Log->Printf("        Restitution..: %s",FormatChronoFloat(mat.Restitution).c_str());
    //if(chdata->GetContactMethod()==JChronoData::SMC){
    //  Log->Printf("        Young modulus: %s",FormatChronoFloat(mat.Young).c_str());
    //  Log->Printf("        Poisson ratio: %s",FormatChronoFloat(mat.Poisson).c_str());
    //}
    if(chdata->GetContactMethod()==JChronoData::SMC){
      const JChronoData::StSmcParams smcp=chdata->GetSmcParams();
      Log->Printf("      SMC method options:");
      Log->Printf("        Kn...........: %s",FormatChronoFloat(smcp.Kn).c_str());
      Log->Printf("        Gn...........: %s",FormatChronoFloat(smcp.Gn).c_str());
      Log->Printf("        Adhesion.....: %s",FormatChronoFloat(smcp.Adhesion).c_str());
    }
    else if(chdata->GetContactMethod()==JChronoData::NSC){
      const JChronoData::StNscParams nscp=chdata->GetNscParams();
      Log->Printf("      NSC method options:");
      Log->Printf("        Rolling fric.: %s",FormatChronoFloat(nscp.RollingFriction).c_str());
      Log->Printf("        Spinning fric: %s",FormatChronoFloat(nscp.SpinningFriction).c_str());
      Log->Printf("        Dampingf.....: %s",FormatChronoFloat(nscp.DampingF).c_str());
      Log->Printf("        Compliance...: %s",FormatChronoFloat(nscp.Compliance).c_str());
      Log->Printf("        Compliance T.: %s",FormatChronoFloat(nscp.ComplianceT).c_str());
      Log->Printf("        Comp rolling.: %s",FormatChronoFloat(nscp.ComplianceRolling).c_str());
      Log->Printf("        Comp spinning: %s",FormatChronoFloat(nscp.ComplianceSpinning).c_str());
    }
    Log->Printf("    Collision shapes.: %u",CollisionShapes);
  }
  Log->Printf("  Execution mode....: %s",chdata->GetExecMode().c_str());
  Log->Printf("  OpenMP Threads....: %d",chdata->GetOmpThreads());
  Log->Printf("  Bodies............: %d",chdata->GetBodyCount());
  Log->Printf("  Links.............: %u",chdata->GetLinkCount());
  for(unsigned c=0;c<chdata->GetBodyCount();c++)VisuBody(chdata->GetBody(c));
  for(unsigned c=0;c<chdata->GetLinkCount();c++)VisuLink(chdata->GetLink(c));
  //-Checks bodies without geometry for collisions.
  if(UseCollision){
    string mkboundlist;
    for(unsigned c=0;c<chdata->GetBodyCount();c++)if(chdata->GetBody(c)->GetModelFile().empty()){
      if(mkboundlist.empty())mkboundlist=fun::UintStr(chdata->GetBody(c)->MkBound);
      else mkboundlist=mkboundlist+","+fun::UintStr(chdata->GetBody(c)->MkBound);
    }
    if(!mkboundlist.empty())Log->PrintfWarning("The collisions with Chrono is activated but some bodies (mkbound=[%s]) do not have model file defined.",mkboundlist.c_str());
  }
  if(!txfoot.empty())Log->Print(txfoot);
}

//==============================================================================
/// Loads floating data to calculate coupling with Chrono.
//==============================================================================
void JChronoObjects::SetFtData(word mkbound,const tfloat3 &face,const tfloat3 &fomegaace){
  if(!ChronoLib->SetFtData(mkbound,face,fomegaace))Run_Exceptioon("Error running Chrono library.");
}

//==============================================================================
/// Loads imposed velocity for floating to calculate coupling with Chrono.
//==============================================================================
void JChronoObjects::SetFtDataVel(word mkbound,const tfloat3 &vlin,const tfloat3 &vang){
  if(!ChronoLib->SetFtDataVel(mkbound,vlin,vang))Run_Exceptioon("Error running Chrono library.");
}

//==============================================================================
/// Obtains floating data from coupling with Chrono.
//==============================================================================
void JChronoObjects::GetFtData(word mkbound,tdouble3 &fcenter,tfloat3 &fvel,tfloat3 &fomega)const{
  if(!ChronoLib->GetFtData(mkbound,fcenter,fvel,fomega))Run_Exceptioon("Error running Chrono library.");
}

//==============================================================================
/// Loads motion data to calculate coupling with Chrono.
//==============================================================================
void JChronoObjects::SetMovingData(word mkbound,bool simple,const tdouble3 &msimple,const tmatrix4d &mmatrix,double stepdt){
  if(!ChronoLib->SetMovingData(mkbound,simple,msimple,mmatrix,stepdt))Run_Exceptioon("Error running Chrono library.");
}

//==============================================================================
/// Computes a single timestep with Chrono for the system
//==============================================================================
void JChronoObjects::RunChrono(unsigned nstep,double timestep,double dt,bool predictor){
  if(UseVarLinkCoeff)SetVarLinkCoeff(timestep);
  if(UseVarScaleForce)SetVarScaleForce(timestep);
  const double targetTime=timestep+dt;
  if(!ChronoLib->RunChrono(targetTime,dt,predictor))Run_Exceptioon("Error running Chrono library.");
  //-Saves floating body data in CSV files.
  if((LastTimeOk==timestep || NextTime<=timestep) && (SaveDataTime==0 || !predictor)){
    const JChronoData* chdata=ChronoLib->GetChronoData();
    for(unsigned cb=0;cb<chdata->GetBodyCount();cb++)if(chdata->GetBody(cb)->Type==JChBody::BD_Floating){
      const JChBodyFloating* body=(JChBodyFloating*)chdata->GetBody(cb);
      const string file=AppInfo.GetDirOut()+fun::PrintStr("ChronoExchange_mkbound_%u.csv",body->MkBound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("ChronoExchange_mkbound_XX.csv","Saves information of data exchange between DualSPHysics and Chrono library for each body.");
        //-Saves head.
        scsv.SetHead();
        scsv << "nstep;input_time [s];state_time [s];dt [s];chrono_dt [s];chrono_substeps;predictor;face.x [m/s^2];face.y [m/s^2];face.z [m/s^2]";
        scsv << "fomegaace.x [rad/s^2];fomegaace.y [rad/s^2];fomegaace.z [rad/s^2];fvel.x [m/s];fvel.y [m/s];fvel.z [m/s]";
        scsv << "fcenter.x [m];fcenter.y [m];fcenter.z [m];fomega.x [rad/s];fomega.y [rad/s];fomega.z [rad/s]" << jcsv::Endl();
      }
      //-Saves data.
      scsv.SetData();
      scsv << nstep << timestep << targetTime << dt << ChronoLib->GetLastChDt() << ChronoLib->GetLastChSubsteps() << (predictor? "True": "False");
      scsv << body->GetInputFace();
      scsv << body->GetInputFomegaAce();
      scsv << body->GetOutputVel();
      scsv << body->GetOutputCenter();
      scsv << body->GetOutputOmega();
      scsv << jcsv::Endl();
      scsv.SaveData();
      //-Recalculates NextTime.
      if(LastTimeOk!=timestep){
        if(SaveDataTime>0)while(NextTime<=timestep)NextTime+=SaveDataTime;
        LastTimeOk=timestep;
      }
    }
    //-Saves forces for each body and link (link_forces.csv, body_forces.csv).
    ChronoLib->SaveForces();
  }
}

//==============================================================================
/// Saves Chrono state to restart data.
//==============================================================================
void JChronoObjects::SaveRestartState(JBinaryData* data)const{
  if(!data)Run_Exceptioon("Restart PART data is not configured.");
  if(!ChronoLib)Run_Exceptioon("Chrono library is not configured.");
  const JChronoData* chdata=ChronoLib->GetChronoData();
  const unsigned nb=chdata->GetBodyCount();
  data->SetvBool("ChRestart",true);
  data->SetvUint("ChronoBodyCount",nb);
  data->SetvUint("ChronoLinkCount",chdata->GetLinkCount());
  double chtime=0;
  unsigned* types=data->CreateArrayUint("ChronoBodyType",nb,true);
  unsigned* mkbounds=data->CreateArrayUint("ChronoBodyMkBound",nb,true);
  tdouble3* pos=data->CreateArrayDouble3("ChronoBodyPos",nb,true);
  double* rot=data->CreateArrayDouble("ChronoBodyRot",nb*4,true);
  tdouble3* vel=data->CreateArrayDouble3("ChronoBodyVel",nb,true);
  tdouble3* omega=data->CreateArrayDouble3("ChronoBodyOmega",nb,true);
  ChronoLib->GetRestartState(chtime,nb,types,mkbounds,pos,rot,vel,omega);
  data->SetvDouble("ChronoTime",chtime);

  //<vs_chronofea_ini>
  //-Obtains the state of all Chrono FEA beam nodes, including generated internal nodes.
  //-Obtiene todos los nodos FEA de Chrono, incluyendo nodos internos generados.
  const unsigned nfea=ChronoLib->GetFeaNodeCount();
  if(nfea>0){
    data->SetvUint("ChronoFeaNodeCount",nfea);
    unsigned* fearefs=data->CreateArrayUint("ChronoFeaNodeRef",nfea,true);
    tdouble3* feapos=data->CreateArrayDouble3("ChronoFeaNodePos",nfea,true);
    double* fearot=data->CreateArrayDouble("ChronoFeaNodeRot",nfea*4,true);
    tdouble3* feavel=data->CreateArrayDouble3("ChronoFeaNodeVel",nfea,true);
    tdouble3* feaomega=data->CreateArrayDouble3("ChronoFeaNodeOmega",nfea,true);
    tdouble3* feaacc=data->CreateArrayDouble3("ChronoFeaNodeAcc",nfea,true);
    tdouble3* fearotacc=data->CreateArrayDouble3("ChronoFeaNodeRotAcc",nfea,true);
    ChronoLib->GetRestartStateFea(nfea,fearefs,feapos,fearot,feavel,feaomega,feaacc,fearotacc);
  }
  //<vs_chronofea_end>
}

//==============================================================================
/// Loads Chrono state from restart data.
//==============================================================================
void JChronoObjects::LoadRestartState(JBinaryData* data){
  if(!data || !data->GetvBool("ChRestart",true,false))
    Run_Exceptioon("Chrono restart data is missing.");
  if(!ChronoLib)Run_Exceptioon("Chrono library is not configured.");
  const JChronoData* chdata=ChronoLib->GetChronoData();
  const unsigned nb=data->GetvUint("ChronoBodyCount");
  if(nb!=chdata->GetBodyCount() || data->GetvUint("ChronoLinkCount")!=chdata->GetLinkCount())
    Run_Exceptioon("Chrono restart data does not match the XML configuration.");
  std::vector<unsigned> types(nb),mkbounds(nb);
  std::vector<tdouble3> pos(nb),vel(nb),omega(nb);
  std::vector<double> rot(nb*4);
  data->CopyArrayData("ChronoBodyType",nb,types.data());
  data->CopyArrayData("ChronoBodyMkBound",nb,mkbounds.data());
  data->CopyArrayData("ChronoBodyPos",nb,pos.data());
  data->CopyArrayData("ChronoBodyRot",nb*4,rot.data());
  data->CopyArrayData("ChronoBodyVel",nb,vel.data());
  data->CopyArrayData("ChronoBodyOmega",nb,omega.data());
  ChronoLib->SetRestartState(data->GetvDouble("ChronoTime"),nb,types.data()
    ,mkbounds.data(),pos.data(),rot.data(),vel.data(),omega.data());

  //<vs_chronofea_ini>
  //-Loads the state of all Chrono FEA beam nodes.
  //-Carga todos los nodos FEA de Chrono.
  const unsigned nfea=ChronoLib->GetFeaNodeCount();
  if(nfea>0){
    const unsigned saved_nfea=data->GetvUint("ChronoFeaNodeCount");
    if(saved_nfea!=nfea)Run_Exceptioon("Chrono FEA restart data does not match the XML configuration.");
    std::vector<unsigned> fearefs(nfea);
    std::vector<tdouble3> feapos(nfea),feavel(nfea),feaomega(nfea),feaacc(nfea),fearotacc(nfea);
    std::vector<double> fearot(nfea*4);
    data->CopyArrayData("ChronoFeaNodeRef",nfea,fearefs.data());
    data->CopyArrayData("ChronoFeaNodePos",nfea,feapos.data());
    data->CopyArrayData("ChronoFeaNodeRot",nfea*4,fearot.data());
    data->CopyArrayData("ChronoFeaNodeVel",nfea,feavel.data());
    data->CopyArrayData("ChronoFeaNodeOmega",nfea,feaomega.data());
    data->CopyArrayData("ChronoFeaNodeAcc",nfea,feaacc.data());
    data->CopyArrayData("ChronoFeaNodeRotAcc",nfea,fearotacc.data());
    ChronoLib->SetRestartStateFea(nfea,fearefs.data(),feapos.data(),fearot.data(),feavel.data(),feaomega.data(),feaacc.data(),fearotacc.data());
  }
  //<vs_chronofea_end>
  Log->Printf("Chrono restart state loaded at t=%g s.",data->GetvDouble("ChronoTime"));
}

//==============================================================================
/// Establishes the current value of the stiffness and damping when the use of 
/// variable coefficients is enabled
//==============================================================================
void JChronoObjects::SetVarLinkCoeff(const double timestep){
  const JChronoData* chdata=ChronoLib->GetChronoData();
  const unsigned nl=chdata->GetLinkCount();
  //-Stiffness
  for(unsigned c=0;c<StiffnessV.size() && c<nl;c++)if(StiffnessV[c]){
    JChLink* link=chdata->GetLink(c);
    if(link->GetVariableK())link->SetStiffness(StiffnessV[c]->GetValue(timestep));
  }
  //-Damping
  for(unsigned c=0;c<DampingV.size() && c<nl;c++)if(DampingV[c]){
    JChLink* link=chdata->GetLink(c);
    if(link->GetVariableC())link->SetDamping(DampingV[c]->GetValue(timestep));
  }
}

//==============================================================================
/// Establishes the current value of the scale force when the use of 
/// variable scaling is enabled
//==============================================================================
void JChronoObjects::SetVarScaleForce(const double timestep) {
  const JChronoData* chdata=ChronoLib->GetChronoData();
  const unsigned nb=chdata->GetBodyCount();
  //-Scale force
  for (unsigned c=0;c<ScaleForceV.size() && c<nb;c++)if(ScaleForceV[c]) {
    JChBody* body=chdata->GetBody(c);
    if (body->GetUseVarScaleForce())body->SetScaleForce(ScaleForceV[c]->GetValue3f(timestep));
  }
}

//==============================================================================
/// Saves special data for each PART.
//==============================================================================
void JChronoObjects::SavePart(int part){
  const double ds=Dp*SchemeScale;
  const JChronoData* chdata=ChronoLib->GetChronoData();
  //-Saves VTK of LinearSpring and CoulombDamping links.
  {
    bool save=false;
    JSpVtkShape ss;
    for(unsigned c=0;c<chdata->GetLinkCount();c++){
      if(chdata->GetLink(c)->Type==JChLink::LK_LinearSpring || chdata->GetLink(c)->Type==JChLink::LK_CoulombDamping){
        const JChLink* link=chdata->GetLink(c);
        if(link->GetBodyRefCount()<1)Run_Exceptioon("Link without body reference.");
        const word mk=link->GetBodyRef(0)->MkBound+MkBoundFirst;
        tdouble3 p1,p2;
        if(ChronoLib->GetSpringLinkPositions(link->Name,p1,p2))Run_Exceptioon("Error running GetSpringLinkPositions() of Chrono library.");
        //Log->Printf("---> SpringPos: (%f,%f,%f) (%f,%f,%f)\n",p1.x,p1.y,p1.z,p2.x,p2.y,p2.z);
        const JChLink::StSaveSpring cfg=(link->Type==JChLink::LK_LinearSpring? ((const JChLinkLinearSpring*)link)->GetSvSpring(): ((const JChLinkCoulombDamping*)link)->GetSvSpring());
        if(cfg.nside>1){
          const double radius=cfg.radius,revlength=cfg.length;
          const double restlen=ChronoLib->GetSpringLinkRestLength(link->Name); //-It is necessary when RestLength is variable.
          ss.AddSpring(p1,p2,restlen,ds,radius,revlength,mk);
          save=true;
        }
        else if(cfg.nside==1){
          ss.AddLine(p1,p2,mk);
          save=true;
        }
      }
    }
    if(save){
      Log->AddFileInfo("SpringVtk/Chrono_Springs_????.vtk","Saves VTK file with representation of Chrono springs.");
      const string filevtk=AppInfo.GetDirOut()+fun::FileNameSec("SpringVtk/Chrono_Springs.vtk",part);
      ss.SaveVtk(filevtk,"Mk");
    }
  }
}

#endif

