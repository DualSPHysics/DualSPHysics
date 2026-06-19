//HEAD_DSTOOLS
/* 
<DUALSPHYSICS>  Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.joes.2025.12.001).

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
//:# - Gestiona la aplicacion de fuerzas externas a floatings. (07-02-2017)
//:# - Inclusion en codigo DualSPHysics v4.2.073. (13-08-2018)
//:# - Cambia uso de JFormatFiles2 por JVtk Lib. (12-12-2019)
//:# - Actualiza coupling con MoorDynPlus. (23-12-2019)
//:# - Saves VTK files in MooringsVtk directory. (24-12-2019)
//:# - Cambio de nombre de J.SphFtForcePoints a J.DsFtForcePoints. (28-06-2020)
//:# - Se proporcionan datos de fuerzas en lugar de aceleraciones. (24-11-2021)
//#############################################################################

/// \file JDsFtForcePoints.h \brief Declares the class \ref JDsFtForcePoints.

#ifndef _JDsFtForcePoints_
#define _JDsFtForcePoints_

#include "JObject.h"
#include "DualSphDef.h"
#include <string>
#include <vector>
#include <cmath>

class JLog2;
class JSphMk;

//##############################################################################
//# JDsFtForcePoints
//##############################################################################
/// \brief Allows external forces to be imposed on floating objects.

class JDsFtForcePoints : protected JObject
{
private:
  JLog2* Log;
  const bool Cpu;
  const double Dp;     ///<Initial distance between particles [m].

  bool SvCsvPoints;    ///<Saves csv with link points (def=true). 
  bool SvVtkPoints;    ///<Saves vtk with link points (def=false).

  byte PeriActive;
  bool PeriX;          ///<Periodic conditions in X.
  bool PeriY;          ///<Periodic conditions in Y.
  bool PeriZ;          ///<Periodic conditions in Z.
  tdouble3 PeriXinc;   ///<Value that is added at the outer limit to modify the position.
  tdouble3 PeriYinc;   ///<Value that is added at the outer limit to modify the position.
  tdouble3 PeriZinc;   ///<Value that is added at the outer limit to modify the position.

  const word FtCount; ///<Number of floating objects.
  float* FtRadius;    ///<Maximum distance between particles and center [FtCount].
  float* FtMass;      ///<Mass of the floating object [FtCount].
  bool*  FtUseFea;    ///<Indicates if the floating object is managed as FEA [FtCount].

  word* FtCountPt;    ///<Number of points for each floating [FtCount].
  word* FtBeginPt;    ///<Begin of points for each floating [FtCount].

  //-Variables to apply forces on floating bodies.
  word PtCount;       ///<Total number of points.
  word*  PtId;        ///<Id for points (for initialization) [PtCount].
  word*  PtFtid;      ///<Id of floating (for initialization) [PtCount].
  word*  PtMkBound;   ///<MkBound of floating [PtCount].
  float* PartDist;    ///<Initial distance to nearest particle [PtCount].

  double TimeStep;    ///<Current instant of the simulation.
  tdouble3* PtPos;    ///<Application position [PtCount].
  tfloat3*  PtVel;    ///<Velocity [PtCount].
  tfloat3*  PtForce;  ///<Force [PtCount].

  word SelFtCount;      ///<Number of floating objects with force points.  
  word* SelFtIndex;     ///<Index to selected floatings. Uses USHRT_MAX when index is invalid [FtCount].
  word* SelFtid;        ///<Id of floating [SelFtCount].
  tdouble3* SelFtCenter;   ///<Center of the selected floating [SelFtCount].
  tfloat3*  SelFtForceLin; ///<Total sum of linear forces of each selected floating [SelFtCount].
  tfloat3*  SelFtForceAng; ///<Total sum of angular forces of each selected floating [SelFtCount].

private:
  void AllocMemoryFt(word ftcount);
  void AllocMemorySelFt(word selftcount);
  void ResizeMemoryPt(word ptcount);
  inline tfloat3 FtPeriodicDist(const tdouble3& pos,const tdouble3& center,float radius)const;
  void ConfigPeri(byte periactive,bool perix,bool periy,bool periz,tdouble3 perixinc,tdouble3 periyinc,tdouble3 perizinc);
  void SaveVtkPoints(unsigned numfile)const;
  void SaveCsvPoints(unsigned numfile)const;

public:
  JDsFtForcePoints(bool iscpu,double dp,unsigned ftcount);
  ~JDsFtForcePoints();
  void Reset();
  llong GetAllocMemory()const;

  void SetSaveData(bool savecsv,bool savevtk){ SvCsvPoints|=savecsv; SvVtkPoints|=savevtk; }
  word AddPoint(unsigned ftid,word ftmkb,const tdouble3& pos);
  word GetIdx(word ptid)const;

  void Config(unsigned ftcount,const StFloatingData* ftdata,byte periactive
    ,bool perix,bool periy,bool periz,tdouble3 perixinc,tdouble3 periyinc,tdouble3 perizinc);
  void CheckPoints(const JSphMk* mkinfo,unsigned np,const tdouble3* pos);

  void VisuConfig(std::string txhead,std::string txfoot,unsigned ftcount,const StFloatingData* ftdata)const;

  void UpdatePoints(double timestep,double dt,bool ftpaused,const StFloatingData* ftdata);

  tdouble3 GetPos(word idx)const{ return(PtPos[idx]); }
  tfloat3 GetVel(word idx)const{ return(PtVel[idx]); }

  word GetPtCount()const{ return(PtCount); }
  const word*     GetPtMkBound()const{ return(PtMkBound); }
  const tdouble3* GetPtPos    ()const{ return(PtPos);     }
  const tfloat3*  GetPtForce  ()const{ return(PtForce);   }

  void SetPointPosVel(word idx,const tdouble3& pos,const tfloat3& vel){ PtPos[idx]=pos; PtVel[idx]=vel; }
  void SetForce(word idx,const tfloat3& force){ PtForce[idx]=force; }
  void ComputeForcesSum();
  void GetFtForcesSum(tfloat6* ftoforces)const;

  void SaveData(unsigned numfile)const;
};


#endif


