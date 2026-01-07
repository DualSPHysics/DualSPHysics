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

//:#############################################################################
//:# Cambios:
//:# =========
//:# - Creacion de clase para gestionar configuracion de contorno segun MK. (31-21-2025)
//:#############################################################################

/// \file JDsMixBound.h \brief Declares the class \ref JDsMixBound.

#ifndef _JDsMixBound_
#define _JDsMixBound_

#include <string>
#include <vector>
#include "JObject.h"
#include "DualSphDef.h"

class JXml;
class TiXmlElement;

//##############################################################################
//# JDsMixBoundItem
//##############################################################################
/// \brief Manages the configuration for each MK(s) particles.
class JDsMixBoundItem : public JObject
{
private:
  unsigned MkBound;        ///<MkBound selection or UINT_MAX when MkBoundList is not empty. 
  std::string MkBoundList; ///<MkBound list for selection. 
  TpBSlipType BoundType;   ///<Boundary type: DBC, MDBC_V0, MDBC_T0, MDBC_NS, MDBC_FR.
  bool NoPen;              ///<Activate No-Penetration option for TanVel=0, No-slip or Free-slip mDBC.

public:
  JDsMixBoundItem(unsigned mkbound,std::string mkboundlist
    ,TpBSlipType btype,bool nopen);
  void Reset();

  unsigned GetMkBound()const{ return(MkBound); }
  TpBSlipType GetBoundType()const{ return(BoundType); }
  bool GetNoPen()const{ return(NoPen); }

  bool CheckMkbound(unsigned mkbound)const;

  std::string GetMkBoundList()const{ return(MkBoundList); }
  void SetMkBoundList(std::string mkboundlist){ MkBoundList=mkboundlist; }
};


//##############################################################################
//# JDsMixBound
//##############################################################################
/// \brief Manages the boundary mode configuration according Mk.

class JDsMixBound : protected JObject
{
private:
  std::string ErrFileRow; ///<Loaded XML file with row of node.

  bool Enabled;                  ///<Configured and ready to use.
  JDsMixBoundItem* DefaultCfg;   ///<Default configuration.
  std::vector<JDsMixBoundItem*> Items;

private:
  void ReadXml(const JXml* sxml,TiXmlElement* ele);
  TpBSlipType ReadXmlBoundType(const JXml* sxml,const TiXmlElement* ele)const;

public:
  JDsMixBound();
  ~JDsMixBound();
  void Reset();
  void LoadXmlConfig(const JXml* sxml,const std::string& place);

  bool IsEnabled()const{ return(Enabled); }
  bool IsEmpty()const{ return(Enabled && !DefaultCfg && Items.empty()); }

  bool OnlyDefault()const{ return(Enabled && DefaultCfg && Items.empty()); }
  TpBSlipType GetDefaultBoundType()const{ 
    return(DefaultCfg? DefaultCfg->GetBoundType(): BSLIP_None);
  }
  bool GetDefaultNoPen()const{ 
    return(DefaultCfg? DefaultCfg->GetNoPen(): false);
  }

  void GetConfigByMkBound(unsigned mkbound,TpBSlipType& btype,bool& nopen)const;
};


//##############################################################################
//# JDsMixBoundInfo
//##############################################################################
/// \brief Provides information on boundary configuration according Mk.

class JDsMixBoundInfo : protected JObject
{
private:
  std::vector<JDsMixBoundItem*> ItemsFx;
  std::vector<JDsMixBoundItem*> ItemsMv;
  std::vector<JDsMixBoundItem*> ItemsFt;

private:
  JDsMixBoundItem* FindConfig(TpBSlipType btype,bool nopen
    ,const std::vector<JDsMixBoundItem*>& items)const;

public:
  JDsMixBoundInfo();
  ~JDsMixBoundInfo();
  void Reset();
  void AddMk(TpParticles ptype,unsigned mk,byte bmode);
  void GetMkConfig(std::vector<std::string>& lines)const;
};


#endif

