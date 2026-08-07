/*
<DUALSPHYSICS> Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

This file is part of DualSPHysics. 

DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

//:###############################################################################################
//:# Cambios:
//:# =========
//:# - Se crea la clase para manejar la transferencia de fuerzas y posiciones entre DSPH y 
//:#   Chrono (11-05-2020).
//:# - Se incorporan funciones para almacenar las particulas de cada objeto (12-05-2020).
//:# - Funcion para introducir fuerzas en el array para aplicarlas a los nodos de Chrono (15-05-2020).
//:# - Array de puntos para almcenar una linea virtual entre los extremos del Beam (18-05-2020).
//:# - Actualizacion de posiciones de las particulas en funcion del desplazamiento de los nodos (19-05-2020).
//:# - Actualizacion de velocidades de las particulas en funcion del desplazamiento de los nodos (10-06-2020).
//:# - Se agregan funciones para obtener las particulas donde se van a calcular las fuerzas
//:#   para aplicar a los nodos (11-06-2020).
//:# - Se incorpora una variable para conocer si el dominio es 2D o 3D (11-06-2020). 
//:# - Se incorpora un objeto JGaugeForce para calcular las fuerzas en el objeto FEA (11-06-2020).
//:# - Nuevas funciones para gestionar la transferencia de informacion entre CPU y GPU (19-06-2020).
//:# - Posibilidad de guardar VTK de los nodos mediente la funcion SaveVtkNodes() (18-09-2020).
//:# - Posibilidad de posiciones y fuerzas en fichero CSV mediente la funcion SaveCSV() (24-09-2020).
//:# - Gruarda ficheros csv y vtk de nodos por cada objeto FEA (26-10-2020).
//:# - Permite la deficion de objetos flexibles por rango de mkbound (02-11-2020).
//:# - Comprueba que ya existen objetos con los mkbounds definidos (03-11-2020).
//:# - Permite simulacion de objetos 3D (04-11-2020).
//:# - Se incopora la opcion de agregar fuerzas externas desde CSV (04-12-2020).
//:# - Permite aplicar fuerzas acumuladas de la interaccion de particulas y de fichero externo (06-12-2020).
//:# - Actualiza la celda y para evitar superposicion fluid-beam (09-02-2021).
//:# - Reserva correctamente la memoria para los arrays de desplazamientos de CPU y GPU para
//:#   cuando varia el Np (22-02-2021).
//:# - Se computa la rotacion de las particulas en funcion de la rotacion de los nodos para CPU (07-04-2021).
//:# - Se computa la rotacion de las particulas en funcion de la rotacion de los nodos para GPU (12-04-2021).
//:###############################################################################################

/// \file JChronoObjectsFea.h \brief Declares the class \ref JChronoObjectsFea.

//<vs_chronofea_ini>
#ifndef _JChronoObjectsFeaUndef_
#define _JChronoObjectsFeaUndef_

#ifdef DISABLE_CHRONO
#include "JObject.h"
#include "DualSphDef.h"
#include "TypesDef.h"
#ifdef _WITHGPU
#include "FunctionsCuda.h"
#endif

#include <string>
#include <vector>
#include <float.h>
#include <climits>

class JXml;
class JSphMk;
class JSphMkBlock;
class TiXmlElement;
class JChronoObjectFea;
class DSPHChronoLib;
class JChBodyFea;
class JChronoData;
class JSphCpu;
class JDsFtForcePoints;
struct StSaveData;


//##############################################################################
//# JChronoObjectsFea
//##############################################################################
/// \brief Manages a set of JChronoObjectFea

class JChronoObjectsFea : protected JObject
{
private:
  static JChronoData *ChronoDataXml; ///<Chrono data loaded from XML. | Datos de Chrono cargados del XML.
public:
JChronoObjectsFea(const JXml* sxml,const std::string &place
    ,bool cpu,bool simulate2D,double dp,unsigned casenfixed
    ,const JSphMk* mkinfo,JChronoData* chronodataxml,tfloat3 g){};
  ~JChronoObjectsFea(){};

  static JChronoData* GetChronoData(){ return(NULL); }

  unsigned GetChObjFeaCount()const{ return(0); }  /// Returns the number of JChronoObjectFea objects. | Devuelve el numero de objetos JChronoObjectsFea.
  
  void Init(const StFloatingData* ftobjs,const unsigned ftcount
    ,const unsigned casnpb,DSPHChronoLib* chronolib,const double timemax){};

  void ConfigDomain(const unsigned np,const unsigned* idp
    ,const typecode* code,const tdouble3* pos,const tfloat3* boundnor){};
  
  void SavePart(unsigned numfile){};

  bool UseFea(const word mkbound)const { return(false); };

  void VisuConfig(std::string txhead,std::string txfoot)const {};

  //void ComputeForcesCpu(const StFloatingData* ftobjs,const tfloat3* acec
  //,const unsigned* ridpmot,const double timestep);
 
  void ComputeForcesCpu(const tfloat3* acec,const unsigned* ridpmot
    ,JDsFtForcePoints* ftpoints,const double timestep){};

  void ConfigMooringForcePoints(JDsFtForcePoints* ftpoints){};
  void SyncMooringForcePoints(JDsFtForcePoints* ftpoints){};

  //void RunMotionCpu(const unsigned* idp,tdouble3* posc
  //  ,tfloat4* velrhoc,typecode* codec,const unsigned np,const double dt
  //  ,const unsigned nstep,const double timestep,const double timepart
  //  ,float scell,unsigned domcellcode,unsigned* dcellc,tdouble3 maprealposmin){}; 

  //void RunMotionCpu2(double dt,const JSphCpu* sphcpu,const unsigned* ridpmv
  //  ,const unsigned* idp,tdouble3* pos,unsigned* dcell,tfloat4* velrho
  //  ,typecode* code,tfloat3* boundnor){};
 
  void RunMotionCpu(double dt,const JSphCpu* sphcpu,const unsigned* ridpmot
    ,const unsigned* idp,tdouble3* pos,unsigned* dcell,tfloat4* velrho
    ,typecode* code,tfloat3* boundnor,unsigned nstep,double timestep){};

#ifdef _WITHGPU
  //void ComputeForcesGpu(const float4* ftobjsg,const unsigned ftcount
  //  ,const float3* aceg,const unsigned np,const unsigned* ridpmot
  //  ,const unsigned casenfloat,const double timestep){};
  
  void ComputeForcesGpu(const float3* aceg,const unsigned* ridpmot
      ,JDsFtForcePoints* ftpoints,const double timestep){};

  //void RunMotionGpu(const unsigned* idpg,double2* posxyg
  //  ,double* poszg,float4* velrhog,const typecode* codeg,const unsigned np
  //  ,const double dt,const unsigned nstep,const double timestep,const double timepart
  //  ,float scell,unsigned domcellcode,unsigned* dcell,tdouble3 maprealposmin){};	

  //void RunMotionGpu2(double dt,const unsigned* ridpmv,double2* posxy,double* posz
  //  ,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor){};

  void RunMotionGpu(bool periactive,double dt,const unsigned* ridpmot,const unsigned* idp,double2* posxy
    ,double* posz,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor
    ,unsigned nstep,double timestep){};
#endif	

  void GetStress(const unsigned np,const unsigned* idp,const tdouble3* pos,double* stress){};

};

//##############################################################################
//# JChronoObjectFea
//##############################################################################
/// \brief Manages the particles of a Chrono FEA

class JChronoObjectFea : protected JObject
{
private:  
 public:
  JChronoObjectFea(const JXml* sxml,TiXmlElement* lis,word mkbound
    ,bool cpu,bool simulate2d,double dp,unsigned casenfixed
    ,tfloat3 g,bool savecsv,bool savevtknodes,bool savevtkgeometry,const StSaveData& s
    ,std::string path,bool usechrono=true,bool userot=true,bool debug=false){};
  ~JChronoObjectFea(){};

  word        GetMkBound()   const{ return(0);} ///<Returns the Mkbound value. | Devuelve el valor de Mkbound
  std::string GetMkBoundTxt()const{ return(""); } ///<Returns the Mkbound value as a text. | Devuelve el valor de Mkbound como texto.
  unsigned    GetFtIdx()     const{ return(0); }  ///<Returns the index of the floating body in the  global array of StFloatingData. | Devuelve el indce del flotante in el array global de StFloatingData.
  
  void ConfigDomain(const JSphMkBlock* mkblock,const unsigned np,const unsigned* idp
    ,const typecode* code,const tdouble3* pos,const tfloat3* boundnor){};

  void Init(DSPHChronoLib* chronolib,const double timemax
    ,const JSphMk* mkinfo,const StFloatingData ftobj
    ,const unsigned ftidx,const unsigned casnpb){};
 
  void SavePart(unsigned part)const {};

  void VisuConfig()const {};
    
  //void ComputeForcesCpu(const StFloatingData ftobj,const tfloat3* acec
  //,const unsigned* ftridp,const double timestep){};
 
  void ComputeForcesCpu(const tfloat3* acec,const unsigned* ftridp
    ,JDsFtForcePoints* ftpoints,const double timestep){};

  void ConfigMooringForcePoints(JDsFtForcePoints* ftpoints){};
  void SyncMooringForcePoints(JDsFtForcePoints* ftpoints){};

  //void RunMotionCpu(const unsigned* idpc,tdouble3* posc
  //  ,tfloat4* velrhoc,typecode* codec,const unsigned np,const double dt
  //  ,const unsigned nstep,const double timestep,const double timepart
  //  ,float scell,unsigned domcellcode,unsigned* dcellc,tdouble3 maprealposmin){}; 

  //void RunMotionCpu2(double dt,const JSphCpu* sphcpu,const unsigned* ridpmv,const unsigned* idp
  //  ,tdouble3* pos,unsigned* dcell,tfloat4* velrho,typecode* code,tfloat3* boundnor){};
  
  void RunMotionCpu(double dt,const JSphCpu* sphcpu,const unsigned* ftridp,const unsigned* idp
    ,tdouble3* pos,unsigned* dcell,tfloat4* velrho,typecode* code,tfloat3* boundnor
    ,unsigned nstep,double timestep){};
#ifdef _WITHGPU

  //void ComputeForcesGpu(const tfloat4 ftobj,const tfloat3* acec
  //,const unsigned* ftridp,const double timestep){};

 void ComputeForcesGpu(const float3* acec,const unsigned* ftridp
   ,JDsFtForcePoints* ftpoints,const double timestep){};

 //void RunMotionGpu(const unsigned* idpg,double2* posxyg,double* poszg
  //  ,float4* velrhog,const typecode* codeg,const unsigned np
  //  ,const double dt,const unsigned nstep,const double timestep
  //  ,const double timepart ,float scell,unsigned domcellcode
  //  ,unsigned* dcell,tdouble3 maprealposmin){};

  //void RunMotionGpu2(double dt,const unsigned* ridpmv,double2* posxy,double* posz
  //  ,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor){};

  void RunMotionGpu(bool periactive,double dt,const unsigned* ftridp,const unsigned* idp,double2* posxy
    ,double* posz,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor
    ,unsigned nstep,double timestep){};
#endif

  void GetStress(const unsigned np,const unsigned* idp,const tdouble3* pos,double* stress){};
};
#endif //DISABLE_CHRONO
#endif //!_JChronoObjectsFea_
//<vs_chronofea_end>
