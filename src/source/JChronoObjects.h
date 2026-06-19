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

//:#############################################################################
//:# Cambios:
//:# =========
//:# - Hace de interface con la libreria dsphchrono.dll. (03-05-2016).
//:# - Permite compilar sin librerias de CHRONO. (13-12-2019).
//:# - Permitidos SMooth Contacts (SMC) y ejecuciones Multi Core (17-01-2020).
//:# - Nuevo objeto link_coulomdamping (21-02-2020).
//:# - Nuevo objeto link_lulley (27-02-2020).
//:# - Se anade un bloque collision para activar o desactivar las colisiones en chrono (28-02-2020).
//:# - Comprueba opcion active en elementos de primer y segundo nivel. (19-03-2020). 
//:# - Lectura de Finite Element Analysis (FEA) (22-04-2020).
//:# - Nuevo objeto BeamIGA (FEA) (22-04-2020). 
//:# - Permite visualizar la configuracion de los objetos FEA (22-04-2020).
//:# - Permite la ejecucion de ChLinks con coeficientes variables de stiffness
//:#   y damping. (04-10-2020).
//:# - Contabiliza y muestra el numero de caras para las colisiones. (18-10-2020).
//:# - Permite imponer el valor de kfric de un objeto sobre otros. (30-10-2020).
//:# - Lectura de la etiqueta link_pointframe que permite conectar nodos FEA
//:#   a objetos rigidos. (09-11-2020).
//:# - Permite escalar fuerzas usando la etiqueta <scaleforce> (10-03-2021).
//:# - Permite reestablecer la simulacion a un estado guardado con SaveRestartState y LoadRestartState (03-06-2026).
//:# - Usa lectura generica de elemento o atributo implementada en JXml. (12-06-2026).
//:#############################################################################

/// \file JChronoObjects.h \brief Declares the class \ref JChronoObjects.

#ifndef _JChronoObjects_
#define _JChronoObjects_

#include "JObject.h"
#include "DualSphDef.h"

#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cstdlib>
#include <vector>

//#define DISABLE_CHRONO     ///<It allows compile without ChronoLib library.

class JLog2;
class JSphMk;
class JXml;
class JSpVtkShape;
class TiXmlElement;
class JBinaryData;
class JChronoData;
class JChValues;
class JChBody;
class JChLink;
class DSPHChronoLib;
class JLinearValue;
//<vs_chronofea_ini>
class JChNodeFea;
class JChBodyFloating;
class JChBodyFea;
//<vs_chronofea_end>

//##############################################################################
//# JChronoObjects
//##############################################################################
/// \brief Manages Chrono objects.

#ifdef DISABLE_CHRONO
#include "JChronoObjectsUndef.h"
#else
class JChronoObjects : protected JObject
{
protected:
  JLog2* Log;
  std::string DirData;
  std::string CaseName;
  const double Dp;
  const word MkBoundFirst;
  const bool Simulate2D;
  const double FtPause;

  bool UseVarLinkCoeff; ///<Indicates the use of variable coefficients
  bool UseVarScaleForce; ///<Indicates the use of variable coefficients
  std::vector<JLinearValue*> StiffnessV; ///<For variable stiffness
  std::vector<JLinearValue*> DampingV;   ///<For variable damping
  std::vector<JLinearValue*> ScaleForceV;///<For variable scaling forces

  int OmpThreads;        ///<Max number of OpenMP threads in execution on CPU host (minimum 1).
  bool UseDvi;           ///<Uses Differential Variational Inequality (DVI) method.
  bool UseCollision;     ///<Activates collisions between chrono objects.
  //<vs_chronofea_ini>
  unsigned FeaCollision;      ///<Collision mode for FEA elements
  double FeaCollisionOverlap; ///<Allowable overlap value
  //<vs_chronofea_end>

  bool WithMotion;       ///<Some Chrono object with geometry is a moving object.
  const tfloat3 Gravity; ///<Gravity acceleration. | Aceleracion por gravedad.

  void* Ptr_VtkSimple_AutoActual;
  void* Ptr_VtkSimple_AutoDp;

  JChronoData* ChronoDataXml; ///<Chrono data loaded from XML. | Datos de Chrono cargados del XML.
  DSPHChronoLib* ChronoLib;   ///<Object for the integrarion with Chrono Engine library. | Objeto para integracion con libreria de Chrono Engine.

  float CollisionDp;        ///<Allowed collision overlap according Dp (default=0.5).
  double SchemeScale;       ///<Scale value to create initial scheme of configuration.
  unsigned CollisionShapes; ///<Number of shapes for collisions created from VTK files.

  double SaveDataTime;  ///<Saves CSV with data exchange (0=all steps, <0:none).
  double NextTime;
  double LastTimeOk;

protected:
  unsigned CreateObjFiles(std::string idname,const std::vector<unsigned>& mkbounds
    ,std::string datadir,std::string mfile,byte normalmode,std::string diroutobj,std::string xmlrow);

  void LoadXml(const JXml* sxml,const std::string& place);
  void ReadXml(const JXml* sxml,TiXmlElement* lis);
  void ReadXmlValues(const JXml* sxml,TiXmlElement* lis,JChValues* values);
  std::string ReadXmlModelFile(const JXml* sxml,TiXmlElement* ele)const;
  std::string FormatChronoFloat(float v)const;
  void ReadChronoNscParams(const JXml* sxml,TiXmlElement* ele,const bool allowmat);
  void ReadChronoSmcParams(const JXml* sxml,TiXmlElement* ele,const bool allowmat);
  void ConfigMovingBodies(const JSphMk* mkinfo);
  void ConfigOmp();

  void CheckParams(const JChBody* body)const;
  void VisuValues(const JChValues* values)const;
  void VisuBody(const JChBody* body)const;
  void VisuBodyFea(const JChBody* body)const;//<vs_chronofea>
  void VisuLink(const JChLink* link)const;
  void SaveVtkSchemeSpring(JSpVtkShape* ss,word mk,word mk1,tdouble3 pt0,tdouble3 pt1
    ,double restlength,double radius,double revlength,int nside)const;
  void SaveVtkScheme()const;

  void SetVarLinkCoeff(const double timestep);
  void SetVarScaleForce(const double timestep);
  void ReadLinkCoeffs(JChLink* link,const JXml* sxml,TiXmlElement* ele,bool islinklock=false);
  void ReadScaleForces(const JXml* sxml,TiXmlElement* lis);

  //<vs_chronofea_ini>
  void ReadNodes(const JXml* sxml,TiXmlElement* lis)const;
  JChNodeFea* ReadSingleNode(const JXml* sxml,TiXmlElement* lis,const std::string xmlrow)const;
  void ConfigRectSection(const JXml* sxml,const TiXmlElement* elesec,const tdouble3 pa,const tdouble3 pb,const unsigned mkbound,tdouble3 &size);
  //<vs_chronofea_end>

public:
  JChronoObjects(const std::string& dirdata,const std::string& casename
    ,const JXml* sxml,const std::string& place,double dp,word mkboundfirst
	,tfloat3 g,const bool simulate2d,const double ftpause);
  ~JChronoObjects();
  void Reset();
  static bool Available(){ return(true); }

  bool UseDataDVI(word mkbound)const;
  bool GetUseCollision()const{ return(UseCollision); }
  unsigned GetCollisionShapes()const{ return(CollisionShapes); }

  bool ConfigBodyFloating(word mkbound,double mass,const tdouble3& center
    ,const tmatrix3d& inertia,const tint3& translationfree,const tint3& rotationfree
    ,const tfloat3& linvelini,const tfloat3& angvelini);

  void ConfigDataBodyFloating(word mkbound,float kfric,float sfric,float restitu,float young,float poisson);
  void ConfigDataBodyMoving  (word mkbound,float kfric,float sfric,float restitu,float young,float poisson);
  void ConfigDataBodyFixed   (word mkbound,float kfric,float sfric,float restitu,float young,float poisson);

  void Init(const JSphMk* mkinfo);
  void VisuConfig(std::string txhead, std::string txfoot)const;

  bool GetWithMotion()const{ return(WithMotion); }

  void SetFtData(word mkbound,const tfloat3& face,const tfloat3& fomegaace);
  void SetFtDataVel(word mkbound,const tfloat3& vlin,const tfloat3& vang);
  void GetFtData(word mkbound,tdouble3& fcenter,tfloat3& fvel,tfloat3& fomega)const;

  void SetMovingData(word mkbound,bool simple,const tdouble3& msimple,const tmatrix4d& mmatrix,double stepdt);

  void RunChrono(unsigned nstep,double timestep,double dt,bool predictor);

  void SavePart(int part);
  void SaveRestartState(JBinaryData* data)const;
  void LoadRestartState(JBinaryData* data);

  //<vs_chronofea_ini>
  DSPHChronoLib* GetChronoLib() const{ return(ChronoLib);     }
  JChronoData*   GetChronoData()const{ return(ChronoDataXml); }
  JChBodyFloating* ReadBodyFea(const JXml *sxml,TiXmlElement* ele,unsigned idb,const std::string idname,const word mkbound);
  //JChBodyMoving* ReadBodyFea(const JXml *sxml,TiXmlElement* ele,unsigned idb,const std::string idname,const word mkbound,double mass);
  //<vs_chronofea_end>
};
#endif //!DISABLE_CHRONO
#endif
