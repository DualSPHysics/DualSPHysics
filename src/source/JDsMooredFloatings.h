//HEAD_DSTOOLS
/* 
 <DualSPHysics codes>  Copyright (c) 2025 by Dr Jose M. Dominguez
 All rights reserved.

 DualSPHysics is an international collaboration between:
 - EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 - School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 Redistribution and use in source and binary forms, with or without modification, are permitted provided that 
 the following conditions are met:
 * Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
 * Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer
   in the documentation and/or other materials provided with the distribution.
 * Neither the name of the DualSPHysics nor the names of its contributors may be used to endorse or promote products derived 
   from this software without specific prior written permission.
 
 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, 
 BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT 
 SHALL THE COPYRIGHT OWNER BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES 
 (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
 HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) 
 ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

//:#############################################################################
//:# Cambios:
//:# =========
//:# - Gestion de moorings usando la libreria MoorDynPlus. (06-02-2017)
//:# - Inclusion en codigo DualSPHysics v4.2.073. (13-08-2018)
//:# - Actualiza coupling con MoorDynPlus. (23-12-2019)
//:# - Saves VTK files in MooringsVtk directory. (24-12-2019)
//:# - Muestra warning en el caso de que la gravedad no sea definida solo en Z
//:#   y error en caso de ser cero. (12-03-2020)
//:# - Objeto JXml pasado como const para operaciones de lectura. (19-03-2020)  
//:# - Comprueba opcion active en elementos de primer y segundo nivel. (19-03-2020)  
//:# - Cambio de nombre de J.MooredFloatings a J.DsMooredFloatings. (28-06-2020)
//:# - Permite incorporar la interaccion del fluido con los amarres. (24-12-2025)
//:# - Permite visualizar magnitudes fisicas de los amarres en VTK. (24-12-2025)
//:# - Permite reestablecer la simulacion de los amarres. (02-06-2026)
//:#############################################################################

/// \file JDsMooredFloatings.h \brief Declares the class \ref JDsMooredFloatings.

#ifndef _JDsMooredFloatings_
#define _JDsMooredFloatings_

#include "JObject.h"
#include "DualSphDef.h"
#include "JArraysCpu.h"
#include "JCellDivCpu.h"

#ifdef _WITHGPU
#include "JCellDivDataGpu.h"
#endif // _WITHGPU

#include <string>
#include <vector>
#include <cmath>

class JLog2;
class JXml;
class JBinaryData;
class TiXmlElement;
class JDsFtForcePoints;


//##############################################################################
//# XML format in _FmtXML_Moorings.xml.
//##############################################################################

//##############################################################################
//# JDsMooredFloating
//##############################################################################
/// \brief Manages a moored floating body.

class JDsMooredFloating : protected JObject
{
public:
  typedef struct StrLinkData{
    unsigned ftid;     ///<Number of floating body.
    unsigned fairnum;  ///<Number of fairlead.
    tdouble3 linkpos;  ///<Link point in the floating (initial position).
    word ptid;         ///<Ptid in JDsFtForcePoints object.
    StrLinkData(unsigned xftid,unsigned xfairnum,const tdouble3& xlinkpos,word xptid){ 
      ftid=xftid; fairnum=xfairnum; linkpos=xlinkpos; ptid=xptid;
    }
  }StLinkData;

private:
  JLog2* Log;
  unsigned FtIdx;  ///<Number of floating with moorings.
  unsigned FtId;   ///<Number of floating in the general list of floatings.

  std::vector<StLinkData> Fairleads;

public:
  const word FloatingMkBound;   ///<Mkbound of the Floating body the mooring is linked to.

  JDsMooredFloating(word mkbound);
  ~JDsMooredFloating();
  void Reset();

  void ConfigIds(unsigned ftidx,unsigned ftid);
  void AddFairlead(unsigned fairnum,const tdouble3& linkpos,word ptid);
  
  void VisuConfig()const;

  unsigned GetFtIdx()const{ return(FtIdx); }
  unsigned GetFtId()const{ return(FtId); }
  unsigned FairCount()const{ return(unsigned(Fairleads.size())); }
  StLinkData GetFairlead(unsigned fairnum)const;

};

//##############################################################################
//# JDsMooredFloating
//##############################################################################
/// \brief Manages set of moored floating bodies.

class JDsMooredFloatings : protected JObject
{
private:
  struct StMdpConfig{
    unsigned nftm;

    unsigned* ftmkb;
    tdouble3* ftvellin;
    tdouble3* ftvelang;
    tdouble3* ftcenter;
    tfloat3*  ftangles;

    std::string filexml;
    std::string nodexml;

    StMdpConfig() {
      nftm=0;
      ftmkb=NULL;
      ftvellin=NULL;
      ftvelang=NULL;
      ftcenter=NULL;
      ftangles=NULL;
    }

    void Free()  {
      delete[] ftmkb;    ftmkb=NULL;
      delete[] ftvellin; ftvellin=NULL;
      delete[] ftvelang; ftvelang=NULL;
      delete[] ftcenter; ftcenter=NULL;
      delete[] ftangles; ftangles=NULL;
    }
  };

  JLog2* Log;
  const std::string DirCase;
  const std::string CaseName;
  const tfloat3 Gravity;
  const double TimeMax;
  const double DtOut;
  std::string FileLines;
  std::string MdpDir;  ///<Work directory for MoorDynPlus.

  tdouble3 DomPosMin;  ///<Lower limit of simulation + edge (KernelSize) if periodic conditions. DomPosMin=Map_PosMin+(DomCelIni*Scell); | Limite inferior de simulacion + borde (KernelSize) si hay condiciones periodicas. 
  tdouble3 DomPosMax;  ///<Upper limit of simulation + edge (KernelSize) if periodic conditions. DomPosMax=min(Map_PosMax,Map_PosMin+(DomCelFin*Scell)); | Limite inferior de simulacion + borde (KernelSize) si hay condiciones periodicas. 

  float MinKerSum;     ///<Minimum kernel to compute the velocity on a node

  double StartTime;    ///<Start time of the application of mooring forces. (def=0).
  double StartRamp;    ///<Ramp time after start time. (def=0).
  double StartEnd;     ///<End time of ramp time. (def=0).

  bool SvVtkLines;     ///<Saves vtk with mooring lines (def=true).
  bool SvVtkMoorings;  ///<Saves vtk with moorings (def=true).
  bool SvVtkNodes;     ///<Saves vtk with nodes (def=true).
  bool SvCsvPoints;    ///<Saves csv with link points (def=true). 
  bool SvVtkPoints;    ///<Saves vtk with link points (def=false).
  bool SphFluidVel;    ///<Activates the computation of fluid velocities on the mooring nodes (def=false).
  
  std::vector<JDsMooredFloating*> Floatings; ///<List of floatings with moorings.

  bool MoorDynPlusReady;    ///<Indicate if MoorDynPlus was initializated.
  bool RestoreFairs; ///<Indicates if the fairlead positions should be restored in MoorDynPlus (def=false).

  bool FairArrays;          ///<Indicate if the fairlead arrays were initializated.
  unsigned FairNftm;        ///<Number of moored floatings.
  unsigned* FairFtmNum;     ///<Number of fairleads per each moored floating [FairNftm].
  double*** FairleadPos;    ///<Stores link positions  [FairNftm][FairFtmNum[cf]][3].  
  double*** FairleadVel;    ///<Stores link velocities [FairNftm][FairFtmNum[cf]][3].  
  double*** FairleadForce;  ///<Stores link forces     [FairNftm][FairFtmNum[cf]][3].  

  bool NodeArrays;          ///<Indicate if the node arrays were initializated.
  unsigned LineCount;       ///<Number of mooring lines.
  unsigned NodeCount;       ///<Number of nodes in the mooring lines.
  tdouble3* NodePos;        ///<Node positions [NodeCount].
  tfloat3* NodeVel;         ///<Node velocities [NodeCount].
  unsigned* NodeIdB;        ///<Starting node id of each line stored in the arrays [LineCount].

  //double SaveDataTime;    ///<Saves CSV with data exchange (0=all steps, <0:none).
  //double NextTime;
  //double LastTimeOk;

  unsigned GetFloatingByMkbound(word mkbound)const;
  void ReadXml(const JXml* sxml,TiXmlElement* ele);
  void ConfigFloatings(unsigned ftcount,const StFloatingData* ftdata);
  void AllocFairMemory();
  void AllocNodeMemory();
  void FreeFairMemory();
  void FreeNodeMemory();
  void PrepareData();
  void TransferData();
  void LoadFairleadData(JDsFtForcePoints* forcepoints);
  void ComputeForces(unsigned nstep,double timestep,double dt,JDsFtForcePoints* forcepoints);

  template<TpKernel tker> void ComputeVelCpu(const tdouble3* pos,const typecode* code
    ,const tfloat4* velrho,const StCteSph& csp,const StDivDataCpu& dvd,unsigned ncount
    ,const tdouble3* npos,tfloat3* nvel);
#ifdef _WITHGPU
  template<TpKernel tker> void ComputeVelGpu(const double2* posxy,const double* posz
    ,const typecode* code,const float4* velrho,const StCteSph& csp,const StDivDataGpu& dvd
    ,unsigned ncount,const tdouble3* npos,tfloat3* nvel);
#endif // _WITHGPU

public:
  JDsMooredFloatings(std::string dircase,std::string casename,tfloat3 gravity,double timemax,double dtout);
  ~JDsMooredFloatings();
  void Reset();
  void LoadXml(const JXml* sxml,const std::string& place);
  void PreInit(unsigned ftcount,const StFloatingData* ftdata,tdouble3 domposmin,tdouble3 domposmax,StMdpConfig& cfg);
  void PostInit(JDsFtForcePoints* forcepoints,StMdpConfig& cfg);
  void Init(unsigned ftcount,const StFloatingData* ftdata,JDsFtForcePoints* forcepoints,tdouble3 domposmin,tdouble3 domposmax);
  void InitFairleadPos(JDsFtForcePoints* forcepoints);
  void LoadRestartState(unsigned ftcount,const StFloatingData* ftdata,JDsFtForcePoints* forcepoints,tdouble3 domposmin,tdouble3 domposmax,JBinaryData* restartdata);
  void SaveRestartState(JBinaryData* data)const;

  void VisuConfig(std::string txhead,std::string txfoot)const;

  void ComputeForcesCpu(unsigned nstep,double timestep,double dt,const tdouble3* pos
    ,const typecode* code,const tfloat4* velrho,const StCteSph& csp,const StDivDataCpu& dvd
    ,JDsFtForcePoints* forcepoints);
  void ComputeForcesCpu(unsigned nstep,double timestep,double dt,JDsFtForcePoints* forcepoints);

#ifdef _WITHGPU
  void ComputeForcesGpu(unsigned nstep,double timestep,double dt,const double2* posxy
    ,const double* posz,const typecode* code,const float4* velrho,const StCteSph& csp
    ,const StDivDataGpu& dvd,JDsFtForcePoints* forcepoints);
#endif // _WITHGPU

  void SaveVtkMoorings(unsigned numfile,bool svlines)const;
  void SaveVtkNodes(unsigned numfile)const;
  void SaveData(unsigned numfile)const;

  unsigned FtCount()const{ return(unsigned(Floatings.size())); }
};


#endif


