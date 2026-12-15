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

/// \file JDsRestartLoad.h \brief Declares the class \ref JDsRestartLoad.

#ifndef _JDsRestartLoad_
#define _JDsRestartLoad_

#include "JObject.h"
#include "TypesDef.h"
#include "DualSphDef.h"

class JLog2;
class JBinaryData;
class JSphMk;

//##############################################################################
//# JDsRestartLoad
//##############################################################################
/// \brief Loads extra data for restart option.

class JDsRestartLoad : protected JObject
{
protected:
  static const unsigned FormatVerDef=250402;   ///<Version de formato by default.
  JLog2* Log;

  const unsigned CaseNbound;   ///<Number of boundary particles ( \ref Nfixed + \ref Nmoving + \ref Nfloat ).
  const unsigned CaseNfixed;   ///<Number of fixed boundary particles. 
  const unsigned CaseNmoving;  ///<Number of moving boundary particles. 
  const unsigned CaseNfloat;   ///<Number of floating boundary particles. 

  std::string DirRestart;   ///<Data Directory (restartdata).
  int Cpart;
  std::string FileData;

  //-Normal data of fixed particles.
  unsigned FixedNorBegin; ///<First idp of fixed boundary with valid normal.
  unsigned FixedNorSize;  ///<Number of normals to save up to the last valid normal.
  tfloat3* FixedNormals;  ///<Selected boundary normals [FixedNorSize].

  //-Normal data of moving and floating particles.
  unsigned VarNorBegin;   ///<First idp of boundary (moving or float) with valid normal.
  unsigned VarNorSize;    ///<Number of normals to save up to the last valid normal.
  tfloat3* VarNormals;    ///<Selected boundary normals [VarNorSize].

  //-Floating data (initial).
  unsigned  FtCount;   ///<Number of floating objects.
  float*    FtRadius;
  byte*     FtChrono;
  //-Floating data (PART).
  tdouble3* FtCenter;
  tfloat3*  FtAngles;
  tfloat3*  FtVel;
  tfloat3*  FtOmega;
  tfloat3*  FtAceLin;
  tfloat3*  FtAceAng;

  //-Variables to restart.
  double PartBeginTimeStep;
  ullong PartBeginTotalNp;  ///<Total number of simulated particles.
  double SymplecticDtPre;   ///<Previous Dt to use with Symplectic.
  double DemDtForce;        ///<Dt for tangencial acceleration in DEM calculations.

  //-MkInfo with MK domain limits computed from PartBegin data.
  JSphMk* MkInfoBegin;

  //-Loaded PART extra data.
  JBinaryData* PartData; ///<PART extra restart data from external libraries (e.g. Chrono, MoorDynPlus).

protected:
  static std::string GetFileNameInit();
  static std::string GetFileNamePart(int cpart);
  void LoadFileData(const std::string& file,JBinaryData* data);
  void LoadInitData();
  void LoadVarNormals(JBinaryData* data);

  void ResetFtData();
  void AllocateFtData(unsigned ftcount);
  void LoadFtInitData(JBinaryData* data);
  void LoadFtPartData(JBinaryData* data);

public:
  JDsRestartLoad(unsigned casenbound,unsigned casenfixed
    ,unsigned casenmoving,unsigned casenfloat,JLog2* log);
  ~JDsRestartLoad();
  void Reset();
  void ResetNormals();

  void LoadPartData(std::string dirrestart,int cpart);
  void LoadBeginVars(double timestep,ullong totalnp,double symdtpre
    ,double demdtpre);
  void LoadMkInfoBegin(const JSphMk* mkinfobegin);


  void GetNormals(unsigned nbound,tfloat3* boundnor)const;
  void GetFtData(unsigned ftcount,StFloatingData* ftobjs)const;
  JBinaryData* GetPartData()const{ return(PartData); }

  double GetPartBeginTimeStep()const{ return(PartBeginTimeStep); }
  ullong GetPartBeginTotalNp()const{  return(PartBeginTotalNp);  }
  double GetSymplecticDtPre()const{   return(SymplecticDtPre);   }
  double GetDemDtForce()const{        return(DemDtForce);        }

  const JSphMk* GetMkInfoBegin()const{ return(MkInfoBegin); }

};

#endif

