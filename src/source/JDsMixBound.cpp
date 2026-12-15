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

/// \file JDsMixBound.cpp \brief Implements the class \ref JDsMixBound.

#include "JDsMixBound.h"
#include "Functions.h"
#include "JXml.h"
#include "JRangeFilter.h"
#include <algorithm>
#include <climits>
#include <cfloat>

using namespace std;

//##############################################################################
//# JDsMixBoundItem
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsMixBoundItem::JDsMixBoundItem(unsigned mkbound,std::string mkboundlist
  ,TpBSlipType btype,bool nopen)
{
  ClassName="JDsMixBoundItem";
  Reset();
  MkBound=(mkboundlist.empty()? mkbound: UINT_MAX);
  MkBoundList=mkboundlist;
  BoundType=btype;
  NoPen=nopen;
  if(BoundType<BSLIP_TanVel0)NoPen=false;
  //printf("==> JDsMixBoundItem> btype:%d  mkb:%u  nopen:%d\n",BoundType,MkBound,NoPen?1:0);
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsMixBoundItem::Reset(){
  MkBound=UINT_MAX;
  MkBoundList="";
  BoundType=BSLIP_None;
  NoPen=false;
}

//==============================================================================
/// Returns true when mkbound matches.
//==============================================================================
bool JDsMixBoundItem::CheckMkbound(unsigned mkbound)const{
  bool ret=(MkBound==mkbound);
  if(!MkBoundList.empty()){
    JRangeFilter rg(MkBoundList);
    ret=rg.CheckValue(mkbound);
  }
  return(ret);
}


//##############################################################################
//# JDsMixBound
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsMixBound::JDsMixBound(){
  ClassName="JDsMixBound";
  DefaultCfg=NULL;
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JDsMixBound::~JDsMixBound(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsMixBound::Reset(){
  ErrFileRow="";
  Enabled=false;
  delete DefaultCfg; DefaultCfg=NULL;
  for(unsigned c=0;c<Items.size();c++)delete Items[c];
  Items.clear();
}

//==============================================================================
/// Loads configuration from XML object when it exists.
//==============================================================================
void JDsMixBound::LoadXmlConfig(const JXml* sxml,const std::string& place){
  Reset();
  TiXmlNode* node=sxml->GetNodeSimple(place);
  //if(!node)Run_Exceptioon(string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node)){
    ErrFileRow=sxml->ErrGetFileRow(node);
    ReadXml(sxml,node->ToElement());
    Enabled=true;
  }
}

//==============================================================================
/// Reads and returns bound type configuration.
//==============================================================================
TpBSlipType JDsMixBound::ReadXmlBoundType(const JXml* sxml
  ,const TiXmlElement* ele)const
{
  const string txbmode=fun::StrUpper(sxml->GetAttributeStr(ele,"boundtype",false));
  TpBSlipType ret=BSLIP_None;
  if(txbmode=="DBC")ret=BSLIP_DBCVel0;
  else if(txbmode=="MDBC-M22")ret=BSLIP_OldVel0;
  else if(txbmode=="MDBC-V0")ret=BSLIP_TanVel0;
  else if(txbmode=="MDBC-NS")ret=BSLIP_NoSlip;
  else if(txbmode=="MDBC-FS")ret=BSLIP_FreeSlip;
  else sxml->ErrReadAtrib(ele,"boundtype",false,"boundtype value is unknown.");
  return(ret);
}

//==============================================================================
/// Reads list of boundary configurations in the XML node.
//==============================================================================
void JDsMixBound::ReadXml(const JXml* sxml,TiXmlElement* lis){
  sxml->CheckElementNames(lis,true,"default *bcmk");
  //-Loads default configuration.
  if(sxml->CheckElementActive(lis,"default")){
    TiXmlElement* ele=sxml->GetFirstElement(lis,"default",false);
    sxml->CheckAttributeNames(ele,"boundtype nopenetration comment");
    const TpBSlipType btype=ReadXmlBoundType(sxml,ele);
    const bool nopen=sxml->GetAttributeBool(ele,"nopenetration",false);
    DefaultCfg=new JDsMixBoundItem(UINT_MAX,"",btype,nopen);
  }
  //-Loads configuration items.
  TiXmlElement* ele=lis->FirstChildElement("bcmk"); 
  while(ele){
    if(sxml->CheckElementActive(ele)){
      sxml->CheckAttributeNames(ele,"mkbound boundtype nopenetration comment");
      string mklist="";
      unsigned mkbound=UINT_MAX;
      const string textmk=sxml->GetAttributeStr(ele,"mkbound",false);
      if(int(textmk.find("-"))>0 || int(textmk.find(","))>0)mklist=textmk;
      else mkbound=sxml->GetAttributeWord(ele,"mkbound");
      const TpBSlipType btype=ReadXmlBoundType(sxml,ele);
      const bool nopen=sxml->GetAttributeBool(ele,"nopenetration",false);
      JDsMixBoundItem* item=new JDsMixBoundItem(mkbound,mklist,btype,nopen);
      Items.push_back(item);
    }
    ele=ele->NextSiblingElement("bcmk");
  }
}

//==============================================================================
/// Returns boundary configuration according to mkbound.
//==============================================================================
void JDsMixBound::GetConfigByMkBound(unsigned mkbound,TpBSlipType& btype
  ,bool& nopen)const
{
  bool ok=false;
  btype=BSLIP_None;
  nopen=false;
  if(DefaultCfg){
    btype=DefaultCfg->GetBoundType();
    nopen=DefaultCfg->GetNoPen();
    ok=true;
  }
  for(unsigned c=0;c<unsigned(Items.size());c++){
    if(Items[c]->CheckMkbound(mkbound)){
      btype=Items[c]->GetBoundType();
      nopen=Items[c]->GetNoPen();
      ok=true;
    }
  }
  if(!ok)Run_ExceptioonFile(fun::PrintStr(
    "No default or specific boundary condition configuration was found for MK=%u with the MixBC option enabled."
    ,mkbound),ErrFileRow);
}


//##############################################################################
//# JDsMixBoundInfo
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsMixBoundInfo::JDsMixBoundInfo(){
  ClassName="JDsMixBoundInfo";
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JDsMixBoundInfo::~JDsMixBoundInfo(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsMixBoundInfo::Reset(){
  for(unsigned c=0;c<ItemsFx.size();c++)delete ItemsFx[c];
  ItemsFx.clear();
  for(unsigned c=0;c<ItemsMv.size();c++)delete ItemsMv[c];
  ItemsMv.clear();
  for(unsigned c=0;c<ItemsFt.size();c++)delete ItemsFt[c];
  ItemsFt.clear();
}

//==============================================================================
/// Finds boundmode configuration.
//==============================================================================
JDsMixBoundItem* JDsMixBoundInfo::FindConfig(TpBSlipType btype
  ,bool nopen,const std::vector<JDsMixBoundItem*>& items)const
{
  JDsMixBoundItem* ret=NULL;
  for(unsigned c=0;c<unsigned(items.size()) && !ret;c++)
    if(items[c]->GetBoundType()==btype && items[c]->GetNoPen()==nopen)ret=items[c];
  return(ret);
}

//==============================================================================
/// Adds Mk configuration.
//==============================================================================
void JDsMixBoundInfo::AddMk(TpParticles ptype,unsigned mk,byte bmode){
  if(ptype==TpPartFixed || ptype==TpPartMoving || ptype==TpPartFloating){
    const TpBSlipType btype=BCM_GetBSlipType(bmode);
    const bool bnopen=BCM_IsNoPen(bmode);
    JDsMixBoundItem* item=NULL;
         if(ptype==TpPartFixed   )item=FindConfig(btype,bnopen,ItemsFx);
    else if(ptype==TpPartMoving  )item=FindConfig(btype,bnopen,ItemsMv);
    else if(ptype==TpPartFloating)item=FindConfig(btype,bnopen,ItemsFt);
    if(item){
      string mklist=item->GetMkBoundList()+","+fun::UintStr(mk);
      JRangeFilter rg(mklist);
      mklist=rg.ToString();
      item->SetMkBoundList(mklist);
    }
    else{
      item=new JDsMixBoundItem(0,fun::UintStr(mk),btype,bnopen);
           if(ptype==TpPartFixed   )ItemsFx.push_back(item);
      else if(ptype==TpPartMoving  )ItemsMv.push_back(item);
      else if(ptype==TpPartFloating)ItemsFt.push_back(item);
    }
  }
}

//==============================================================================
/// Returns boundary configuration by MK.
//==============================================================================
void JDsMixBoundInfo::GetMkConfig(std::vector<std::string>& lines)const{
  for(unsigned c=0;c<unsigned(ItemsFx.size());c++){
    const JDsMixBoundItem* ite=ItemsFx[c];
    string txbc=string("\"")+GetNameBSlip(ite->GetBoundType())+"\"";
    txbc=fun::StrFillEnd(txbc," ",16);
    const string txnp=fun::StrFillEnd(string(BOOLCHR(ite->GetNoPen()))," ",5);
    lines.push_back(fun::PrintStr("  FixedBC.:  BC=%s  noPen=%5s  Mk=[%s]"
      ,txbc.c_str(),txnp.c_str(),ite->GetMkBoundList().c_str()));
  }
  for(unsigned c=0;c<unsigned(ItemsMv.size());c++){
    const JDsMixBoundItem* ite=ItemsMv[c];
    string txbc=string("\"")+GetNameBSlip(ite->GetBoundType())+"\"";
    txbc=fun::StrFillEnd(txbc," ",16);
    const string txnp=fun::StrFillEnd(string(BOOLCHR(ite->GetNoPen()))," ",5);
    lines.push_back(fun::PrintStr("  MovingBC:  BC=%s  noPen=%5s  Mk=[%s]"
      ,txbc.c_str(),txnp.c_str(),ite->GetMkBoundList().c_str()));
  }
  for(unsigned c=0;c<unsigned(ItemsFt.size());c++){
    const JDsMixBoundItem* ite=ItemsFt[c];
    string txbc=string("\"")+GetNameBSlip(ite->GetBoundType())+"\"";
    txbc=fun::StrFillEnd(txbc," ",16);
    const string txnp=fun::StrFillEnd(string(BOOLCHR(ite->GetNoPen()))," ",5);
    lines.push_back(fun::PrintStr("  FloatBC.:  BC=%s  noPen=%5s  Mk=[%s]"
      ,txbc.c_str(),txnp.c_str(),ite->GetMkBoundList().c_str()));
  }
}

