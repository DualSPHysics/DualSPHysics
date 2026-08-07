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

//#############################################################################
//# Cambios:
//# =========
//# - Clase para la creacion de oleaje actuando sobre la velocidad de las 
//#   particulas. (28-10-2016)
//# - Comprueba opcion active en elementos de primer y segundo nivel. (19-03-2020)  
//#############################################################################

#ifndef _JRelaxZones_
#define _JRelaxZones_

#include "JObject.h"
#include "DualSphDef.h"
#include <string>
#include <vector>

//#define DISABLE_RZ     ///<It allows compile without RZ library.

class JXml;
class TiXmlElement;
class JLog2;
class JRelaxZone;
class JRelaxZoneExternal;
class JRelaxZoneUniform;
class JRelaxZoneMeshdata;

//##############################################################################
//# XML format in _FmtXML_SourceGeneration.xml.
//##############################################################################

//##############################################################################
//# JRelaxZones
//##############################################################################

#ifdef DISABLE_RZ
class JRelaxZones : protected JObject
{
public:
  JRelaxZones(bool useomp,bool usegpu,JLog2* log,std::string appname
    ,std::string dirdata,bool withfloatings,unsigned fluidbeginidp
    ,tdouble3 gravity3){}
  ~JRelaxZones(){}
  void Reset(){}
  static bool Available(){ return(false); }

  void LoadFileXml(const std::string& filexml,const std::string& place){}
  void LoadXml(const JXml* sxml,const std::string& place){}

  bool Use_Meshdata()const{ return(false); }

  void Init(std::string dircase,double timemax,double dp){}

  void VisuConfig(std::string txhead,std::string txfoot){}

  unsigned GetCount()const{ return(0); }
  unsigned GetCountExternal()const{ return(0); }
  unsigned GetCountUniform()const{ return(0); }
  unsigned GetCountMeshdata()const{ return(0); }

  void SetFluidVel(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble3* pos,const unsigned* idp,tfloat4* velrhop
    ,byte* rzid,float* rzfactor)const{}
  void SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble2* posxy,const double* posz,const unsigned* idp
    ,tfloat4* velrhop,byte* rzid,float* rzfactor)const{}
};


#else
class JRelaxZones : protected JObject
{
private:
  const bool UseOmp;
  const bool UseGpu;
  JLog2* Log;
  const std::string AppName;    ///<Nombre de aplicacion. Application Name.
  const std::string DirData;    ///<Directorio de datos. Data Directory.
  const bool WithFloatings;
  const unsigned FluidBeginIdp; ///<Idp for first fluid particle.
  const double Gravity;         ///<Gravity value (always positive).

  std::vector<JRelaxZone*> List;
  std::vector<JRelaxZoneExternal*> ListExternal; //-For external velocity (SWASH).
  std::vector<JRelaxZoneUniform* > ListUniform;  //-For uniform velocity.
  std::vector<JRelaxZoneMeshdata*> ListMeshdata; //-For meshdata velocity.

  bool UseMeshdata;

  void ReadXml_RelaxZone(bool wavereg,const JXml* sxml,TiXmlElement* ele);
  void ReadXml_RelaxZoneExternal(bool onedim,const JXml* sxml,TiXmlElement* ele);
  void ReadXml_RelaxZoneUniform(const JXml* sxml,TiXmlElement* ele);
  void ReadXml_RelaxZoneMeshdata(const JXml* sxml,TiXmlElement* ele);
  void ReadXml(const JXml* sxml,TiXmlElement* lis);
  void SaveDomainVtk(std::string fname,tdouble3 center,float width,double swl,double depth);

public:
  JRelaxZones(bool useomp,bool usegpu,JLog2* log,std::string appname
    ,std::string dirdata,bool withfloatings,unsigned fluidbeginidp
    ,tdouble3 gravity3);
  ~JRelaxZones();
  void Reset();
  static bool Available(){ return(true); }

  void LoadFileXml(const std::string& filexml,const std::string& place);
  void LoadXml(const JXml* sxml,const std::string& place);

  bool Use_Meshdata()const{ return(UseMeshdata); }

  void Init(std::string dircase,double timemax,double dp);

  void VisuConfig(std::string txhead,std::string txfoot);

  unsigned GetCount()const{ return(unsigned(List.size())); }
  unsigned GetCountExternal()const{ return(unsigned(ListExternal.size())); }
  unsigned GetCountUniform()const{ return(unsigned(ListUniform.size())); }
  unsigned GetCountMeshdata()const{ return(unsigned(ListMeshdata.size())); }

  void SetFluidVel(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble3* pos,const unsigned* idp,tfloat4* velrhop
    ,byte* rzid,float* rzfactor)const;
  void SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble2* posxy,const double* posz,const unsigned* idp
    ,tfloat4* velrhop,byte* rzid,float* rzfactor)const;
};
#endif

#endif

