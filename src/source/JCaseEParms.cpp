//HEAD_DSCODES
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

/// \file JCaseEParms.cpp \brief Implements the class \ref JCaseEParms.

#include "JCaseEParms.h"
#include "Functions.h"
#include "JXml.h"
#include <algorithm>

using namespace std;

//##############################################################################
//# JCaseEParms
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JCaseEParms::JCaseEParms(){
  ClassName="JCaseEParms";
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JCaseEParms::~JCaseEParms(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JCaseEParms::Reset(){
  FileRow="";
  MainComment="";
  List.clear();
  Posminx=Posminy=Posminz=Posmaxx=Posmaxy=Posmaxz="default";
}

//==============================================================================
/// Adds element to the list.
//==============================================================================
void JCaseEParms::Add(const std::string& key,const std::string& value
  ,const std::string& active,const std::string& comment
  ,const std::string& unitscomment)
{
  JCaseEParmsItem* item=GetItemPointer(key);
  string comment2=comment;
  //-Checks deprecated parameters.
  {
    const string k=fun::StrLower(key);
    if(k=="incz" || k.substr(0,11)=="domainfixed" || k.substr(0,15)=="domainparticles"
      || k=="deltasph" || k=="posdouble" || k=="partsoutmax")
    {
      if(int(fun::StrUpper(comment2).find("**DEPRECATED**"))<0)
        comment2=string("**DEPRECATED** ")+comment2;
    }
  }
  if(item){ 
    item->value=value; 
    item->active=active; 
    item->comment=comment2; 
    item->unitscomment=unitscomment;
  }
  else{
    JCaseEParmsItem ite;
    ite.key=key;
    ite.value=value;
    ite.active=active; 
    ite.comment=comment2;
    ite.unitscomment=unitscomment;
    List.push_back(ite);
  }
}

//==============================================================================
/// Modifies the value of a pre-existing value.
//==============================================================================
void JCaseEParms::SetValue(const std::string& key,const std::string& value){
  JCaseEParmsItem* item=GetItemPointer(key);
  if(!item)Run_Exceptioon("The parameter to modify does not exist");
  item->value=value;
}

//==============================================================================
/// Modifies the comment of a pre-existing value.
//==============================================================================
void JCaseEParms::SetComment(const std::string& key,const std::string& comment){
  JCaseEParmsItem* item=GetItemPointer(key);
  if(!item)Run_Exceptioon("The parameter to modify does not exist");
  item->comment=comment;
}

//==============================================================================
/// Modifies values Posminx, Posminy and Posminz.
//==============================================================================
void JCaseEParms::SetPosmin(std::string x,std::string y,std::string z
  ,std::string filerow)
{
  const bool isposmin=true;
  JCaseEParmsPos ps;
  if(CheckPosValue(x,isposmin,ps))
    Run_ExceptioonFile(fun::PrintStr("The value posmin.x=\"%s\" is invalid.",x.c_str()),filerow);
  Posminx=ps.textmod;
  if(CheckPosValue(y,isposmin,ps))
    Run_ExceptioonFile(fun::PrintStr("The value posmin.y=\"%s\" is invalid.",y.c_str()),filerow);
  Posminy=ps.textmod;
  if(CheckPosValue(z,isposmin,ps))
    Run_ExceptioonFile(fun::PrintStr("The value posmin.z=\"%s\" is invalid.",z.c_str()),filerow);
  Posminz=ps.textmod;
}

//==============================================================================
/// Modifies values Posmaxx, Posmaxy and Posmaxz.
//==============================================================================
void JCaseEParms::SetPosmax(std::string x,std::string y,std::string z
  ,std::string filerow)
{
  const bool isposmin=false;
  JCaseEParmsPos ps;
  if(CheckPosValue(x,isposmin,ps))
    Run_ExceptioonFile(fun::PrintStr("The value posmax.x=\"%s\" is invalid.",x.c_str()),filerow);
  Posmaxx=ps.textmod;
  if(CheckPosValue(y,isposmin,ps))
    Run_ExceptioonFile(fun::PrintStr("The value posmax.y=\"%s\" is invalid.",y.c_str()),filerow);
  Posmaxy=ps.textmod;
  if(CheckPosValue(z,isposmin,ps))
    Run_ExceptioonFile(fun::PrintStr("The value posmax.z=\"%s\" is invalid.",z.c_str()),filerow);
  Posmaxz=ps.textmod;
}

//==============================================================================
/// Returns values of Posminx, Posminy or Posminz.
//==============================================================================
JCaseEParms::JCaseEParmsPos JCaseEParms::GetPosminValue(char key)const{
  const bool isposmin=true;
  JCaseEParmsPos ps;
  switch(key){
    case 'x':  if(CheckPosValue(Posminx,isposmin,ps))
      Run_Exceptioon(fun::PrintStr("The value posmin.x=\"%s\" is invalid.",Posminx.c_str()));
    break;
    case 'y':  if(CheckPosValue(Posminy,isposmin,ps))
      Run_Exceptioon(fun::PrintStr("The value posmin.y=\"%s\" is invalid.",Posminy.c_str()));
    break;
    case 'z':  if(CheckPosValue(Posminz,isposmin,ps))
      Run_Exceptioon(fun::PrintStr("The value posmin.z=\"%s\" is invalid.",Posminz.c_str()));
    break;
    default:   Run_Exceptioon(fun::PrintStr("Key value \'%c\' is invalid.",key));
  }
  return(ps);
}

//==============================================================================
/// Returns values of Posmaxx, Posmaxy or Posmaxz.
//==============================================================================
JCaseEParms::JCaseEParmsPos JCaseEParms::GetPosmaxValue(char key)const{
  const bool isposmin=false;
  JCaseEParmsPos ps;
  switch(key){
    case 'x':  if(CheckPosValue(Posmaxx,isposmin,ps))
      Run_Exceptioon(fun::PrintStr("The value posmax.x=\"%s\" is invalid.",Posminx.c_str()));
    break;
    case 'y':  if(CheckPosValue(Posmaxy,isposmin,ps))
      Run_Exceptioon(fun::PrintStr("The value posmax.y=\"%s\" is invalid.",Posminy.c_str()));
    break;
    case 'z':  if(CheckPosValue(Posmaxz,isposmin,ps))
      Run_Exceptioon(fun::PrintStr("The value posmax.z=\"%s\" is invalid.",Posminz.c_str()));
    break;
    default:   Run_Exceptioon(fun::PrintStr("Key value \'%c\' is invalid.",key));
  }
  return(ps);
}

//==============================================================================
/// Returns a given value associated to the requested key.
//==============================================================================
std::string JCaseEParms::GetValueNum(const std::string& key,int num){
  std::string value;
  JCaseEParmsItem* item=GetItemPointer(key);
  if(item){
    std::string ttx=item->value.c_str();
    for(int tc=0;ttx!=""&&tc<=num;tc++){
      int tpos=int(ttx.find(":"));
      std::string ttxopt=(tpos>0? ttx.substr(0,tpos): ttx);
      std::string ttxopt2;
      if(tpos>0)ttxopt2=ttx.substr(tpos+1);
      if(tc==num)value=ttxopt;
      ttx=ttxopt2;
    }   
  }
  return(value);
}

//==============================================================================
/// Returns a given value associated to the requested key.
//==============================================================================
std::string JCaseEParms::GetValue(const std::string& key){
  std::string value;
  JCaseEParmsItem* item=GetItemPointer(key);
  if(item)value=item->value.c_str();
  return(value);
}

//==============================================================================
/// Returns a given bool value associated to the requested key.
//==============================================================================
bool JCaseEParms::GetValueNumBool(const std::string& key,int num,bool optional
  ,bool valdef)
{
  bool ret=valdef;
  const std::string txval=fun::StrUpper(GetValueNum(key,num));
  if(!txval.empty()){
    if(txval=="1" || txval=="TRUE" || txval=="Y")ret=true;
    else if(txval=="0" || txval=="FALSE" || txval=="N")ret=false;
    else Run_Exceptioon(string("The requested value \'")+key+"\' is not valid (1/0 or true/false).");
  }
  else if(!optional)Run_Exceptioon(string("The requested value \'")+key+"\' does not exist.");
  return(ret);
}

//==============================================================================
/// Returns a given int value associated to the requested key.
//==============================================================================
int JCaseEParms::GetValueNumInt(const std::string& key,int num,bool optional
  ,int valdef)
{
  int ret=valdef;
  std::string txval=GetValueNum(key,num);
  if(!txval.empty()){
    if(!fun::StrIsIntegerNumber(txval))
      Run_Exceptioon(string("The requested value \'")+key+"\' is not a valid integer number.");
    ret=atoi(txval.c_str());
  }
  else if(!optional)Run_Exceptioon(string("The requested value \'")+key+"\' does not exist.");
  return(ret);
}

//==============================================================================
/// Returns a given double value associated to the requested key.
//==============================================================================
double JCaseEParms::GetValueNumDouble(const std::string& key,int num
  ,bool optional,double valdef)
{
  double ret=valdef;
  std::string txval=GetValueNum(key,num);
  if(!txval.empty()){
    if(!fun::StrIsRealNumber(txval))
      Run_Exceptioon(string("The requested value \'")+key+"\' is not a valid real number.");
    ret=atof(txval.c_str());
  }
  else if(!optional)Run_Exceptioon(string("The requested value \'")+key+"\' does not exist.");
  return(ret);
}

//==============================================================================
/// Returns a given float value associated to the requested key.
//==============================================================================
float JCaseEParms::GetValueNumFloat(const std::string& key,int num
  ,bool optional,float valdef)
{
  float ret=valdef;
  std::string txval=GetValueNum(key,num);
  if(!txval.empty()){
    if(!fun::StrIsRealNumber(txval))
      Run_Exceptioon(string("The requested value \'")+key+"\' is not a valid real number.");
    ret=float(atof(txval.c_str()));
  }
  else if(!optional)Run_Exceptioon(string("The requested value \'")+key+"\' does not exist.");
  return(ret);
}

//==============================================================================
/// Returns a given string value associated to the requested key.
//==============================================================================
std::string JCaseEParms::GetValueNumStr(const std::string& key,int num
  ,bool optional,std::string valdef)
{
  std::string ret=valdef;
  std::string txval=GetValueNum(key,num);
  if(!txval.empty())ret=txval;
  else if(!optional)Run_Exceptioon(string("The requested value \'")+key+"\' does not exist.");
  return(ret);
}

//==============================================================================
/// Returns the position of a requested element.
//==============================================================================
JCaseEParms::JCaseEParmsItem* JCaseEParms::GetItemPointer(const std::string& key){
  JCaseEParmsItem* item=NULL;
  for(VecListIt it=List.begin();it<List.end()&&!item;it++)if((*it).key==key)item=&(*it);
  return(item);
}
//==============================================================================
/// Returns a parameter in text format.
//==============================================================================
std::string JCaseEParms::GetValueStrUp(const std::string& key,bool optional
  ,std::string valdef)
{
  return(fun::StrUpper(GetValueStr(key,optional,valdef)));
}
//==============================================================================
/// Returns a parameter in text format.
//==============================================================================
std::string JCaseEParms::ToString(unsigned pos)const{
  if(pos>=Count())Run_Exceptioon("The resquested parameter does not exist.");
  JCaseEParmsItem ite=List[pos];
  std::string tx=ite.key+"="+ite.value;
  if(ite.comment!=""){
    while(tx.length()<30)tx=tx+" ";
    tx=tx+"#"+ite.comment;
  }
  if(!ite.unitscomment.empty())tx=tx+" #"+ite.unitscomment;
  return(tx);
}
//==============================================================================
/// Returns the requested information of each parameter.
//==============================================================================
JCaseEParms::JCaseEParmsItem JCaseEParms::GetParm(unsigned pos)const{
  if(pos>=Count())Run_Exceptioon("The requested parameter does not exist.");
  return(List[pos]);
}
//==============================================================================
/// Loads data of a file in XML format.
//==============================================================================
void JCaseEParms::LoadFileXml(const std::string& file,const std::string& path
  ,bool onlyactivated)
{
  JXml jxml;
  jxml.LoadFile(file);
  LoadXml(&jxml,path,onlyactivated);
}

//==============================================================================
/// Stores data in a file in XML format.
//==============================================================================
void JCaseEParms::SaveFileXml(const std::string& file,const std::string& path
  ,bool newfile)const
{
  JXml jxml;
  if(!newfile)jxml.LoadFile(file);
  SaveXml(&jxml,path);
  jxml.SaveFile(file);
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void JCaseEParms::LoadXml(const JXml* sxml,const std::string& place
  ,bool onlyactivated)
{
  Reset();
  TiXmlNode* node=sxml->GetNodeSimple(place);
  if(!node)Run_Exceptioon(string("Cannot find the element \'")+place+"\'.");
  ReadXml(sxml,node->ToElement(),onlyactivated);
}

//==============================================================================
/// Stores initial conditions of XML object.
//==============================================================================
void JCaseEParms::SaveXml(JXml* sxml,const std::string& place)const{
  WriteXml(sxml,sxml->GetNode(place,true)->ToElement());
}

//==============================================================================
/// Checks key names according the list with valid keys.
//==============================================================================
std::string JCaseEParms::CheckKeyParms(const std::string& keys
  ,std::string& fileerr)const
{
  string keyerr="";
  const string xkeys=string(" ")+fun::StrTrim(fun::StrLower(keys))+" ";
  const unsigned n=unsigned(List.size());
  for(unsigned c=0;c<n && keyerr.empty();c++){
    const JCaseEParmsItem& item=List[c];
    if(item.active=="true" || item.active.empty()){
      if(int(xkeys.find(string(" ")+fun::StrLower(item.key)+" "))<0)keyerr=item.key;
    }
  }
  if(!keyerr.empty())fileerr=FileRow;
  return(keyerr);
}

//==============================================================================
/// Checks format error and returns error and results.
//==============================================================================
int JCaseEParms::CheckPosValue(const std::string& value,bool isposmin
  ,JCaseEParmsPos& ps)const
{
  int error=0;
  ps.mode=DC_Default;
  ps.value=0;
  ps.textmod="";
  string v=fun::StrWithoutChar(value,' ');
  v=fun::StrWithoutChar(v,'\t');
  v=fun::StrLower(v);
  if(v=="default")ps.textmod=v;
  else{
    const int posdef=max(int(v.find("default+")),int(v.find("default-")));
    const int posprc=int(v.find("%"));
    if(posdef<0 && posprc>=0)error=2;                       //-The use of %
    if(!error && posdef>0)error=1;                          //-The use of default
    if(!error && posprc>=0 && posprc!=v.length()-1)error=2; //-The use of %
    if(!error && posdef==0 && v.length()<=string("default+").length())error=1; //-The use of default
    if(!error && posprc>=0 && posprc!=v.length()-1)error=2; //-The use of %
    if(!error){
      if(posdef==0){
        const char sign=v[7];
        const bool prc=(posprc>=0);
        if((isposmin && sign=='+') || (!isposmin && sign=='-'))error=4; //-The use of +/-
        ps.mode=(prc? DC_DefPrc: DC_DefValue);
        v=v.substr(8,v.length()-(prc? 9: 8));
        ps.value=atof(v.c_str());
        ps.textmod=fun::PrintStr("default %c %g",sign,ps.value);
        if(prc)ps.textmod=ps.textmod+"%";
      }
      else{
        ps.mode=DC_Fixed;
        ps.value=atof(v.c_str());
        ps.textmod=v;
      }
      if(!fun::StrIsRealNumber(v))error=3;  //-Invalid number.
    }
  }
  //printf("--------- [%s] --> [%s] --> [%s]\n",value.c_str(),v.c_str(),value2.c_str());
  return(error);
}

//==============================================================================
/// Checks format error and returns an improved string.
//==============================================================================
std::string JCaseEParms::ReadPosValue(const JXml* sxml,TiXmlElement* ele
  ,const std::string& name,const std::string& subname)const
{
  const string value=sxml->ReadElementStr(ele,name,subname,true,"default");
  const bool isposmin=(name=="posmin");
  JCaseEParmsPos ps;
  int error=CheckPosValue(value,isposmin,ps);
  if(error){
    const string errtext=fun::PrintStr("is invalid in %s=\"%s\"",(name+"."+subname).c_str(),value.c_str());
    const string errfile=sxml->ErrGetFileRow(ele);
    if(error==1)Run_ExceptioonFile(fun::PrintStr("The use of default %s",errtext.c_str()),errfile);
    else if(error==2)Run_ExceptioonFile(fun::PrintStr("The use of %% %s",errtext.c_str()),errfile);
    else if(error==3)Run_ExceptioonFile(fun::PrintStr("Number %s",errtext.c_str()),errfile);
    else if(error==4){
      if(isposmin)Run_ExceptioonFile(fun::PrintStr("The sign + %s to increase the domain.",errtext.c_str()),errfile);
      else        Run_ExceptioonFile(fun::PrintStr("The sign - %s to increase the domain.",errtext.c_str()),errfile);
    }
    else Run_ExceptioonFile(fun::PrintStr("Format error %s",errtext.c_str()),errfile);
  }
  return(ps.textmod);
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void JCaseEParms::ReadXml(const JXml* sxml,TiXmlElement* lis
  ,bool onlyactivated)
{
  FileRow=sxml->ErrGetFileRow(lis);
  sxml->CheckElementNames(lis,true,"*parameter simulationdomain");
  TiXmlElement* ele=lis->FirstChildElement("parameter"); 
  while(ele){
    const string key=sxml->GetAttributeStr(ele,"key");
    const string comment=sxml->GetAttributeStr(ele,"comment",true);
    const string units=sxml->GetAttributeStr(ele,"units_comment",true);
    string valuestr=sxml->GetAttributeStr(ele,"value");
    string activestr=sxml->GetAttributeStr(ele,"active",true);
    //-Reads numeric values from XML as double values.
    if(!valuestr.empty() && valuestr[0]=='#' && int(valuestr.find(':'))<0){//-Ignores multiple values (v0:v1:v2).
      const double v=sxml->GetAttributeDouble(ele,"value");
      valuestr=fun::DoubleStr(v);
    }
    //-Reads active value from XML as bool value.
    if(!activestr.empty()){
      const bool active=sxml->GetAttributeBool(ele,"active");
      activestr=(active? "true": "false");
    }
    if(activestr.empty() || activestr=="true" || !onlyactivated)
      Add(key,valuestr,activestr,comment,units);
    ele=ele->NextSiblingElement("parameter");
  }
  if(sxml->ExistsElement(lis,"simulationdomain")){
    TiXmlElement* elep=lis->FirstChildElement("simulationdomain"); 
    Posminx=ReadPosValue(sxml,elep,"posmin","x");
    Posminy=ReadPosValue(sxml,elep,"posmin","y");
    Posminz=ReadPosValue(sxml,elep,"posmin","z");
    Posmaxx=ReadPosValue(sxml,elep,"posmax","x");
    Posmaxy=ReadPosValue(sxml,elep,"posmax","y");
    Posmaxz=ReadPosValue(sxml,elep,"posmax","z");
  }
}

//==============================================================================
/// Writes list in the XML node.
//==============================================================================
void JCaseEParms::WriteXml(JXml* sxml,TiXmlElement* lis)const{
  if(!MainComment.empty())JXml::AddAttribute(lis,"comment",MainComment);
  for(unsigned c=0;c<List.size();c++){
    JCaseEParmsItem ite=List[c];
    TiXmlElement item("parameter");
    JXml::AddAttribute(&item,"key",ite.key);
    JXml::AddAttribute(&item,"value",ite.value);
    if(!ite.active.empty())JXml::AddAttribute(&item,"active",ite.active);
    if(!ite.comment.empty())JXml::AddAttribute(&item,"comment",ite.comment);
    if(!ite.unitscomment.empty())JXml::AddAttribute(&item,"units_comment",ite.unitscomment);
    lis->InsertEndChild(item);
  }
  //-Defines simulation domain.
  TiXmlElement* dom=sxml->AddElementAttrib(lis,"simulationdomain","comment","Defines domain of simulation (default=Uses minimum and maximum position of the generated particles)");
  TiXmlElement* pmin=sxml->AddElementAttrib(dom,"posmin","x",Posminx);
  sxml->AddAttribute(pmin,"y",Posminy);
  sxml->AddAttribute(pmin,"z",Posminz);
  sxml->AddAttribute(pmin,"comment","e.g.: x=0.5, y=default-1, z=default-10%");
  TiXmlElement* pmax=sxml->AddElementAttrib(dom,"posmax","x",Posmaxx);
  sxml->AddAttribute(pmax,"y",Posmaxy);
  sxml->AddAttribute(pmax,"z",Posmaxz);
}


