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

/// \file JDsRestartSave.h \brief Declares the class \ref JDsRestartSave.

#ifndef _JDsRestartSave_
#define _JDsRestartSave_

#include "JObject.h"
#include "TypesDef.h"
#include "DualSphDef.h"

class JLog2;
class JBinaryData;
class JRangeFilter;
class JDsMooredFloatings;
class JChronoObjects;

//##############################################################################
//# JDsRestartSave
//##############################################################################
/// \brief Saves extra data for restart option.

class JDsRestartSave : protected JObject
{
protected:
  static const unsigned FormatVerDef=250402;   ///<Version de formato by default.
  JLog2* Log;

  const std::string AppName;    ///<Nombre de aplicacion. Application Name.
  const std::string DirRestart; ///<Data Directory (restartdata).
  const unsigned CaseNbound;    ///<Number of boundary particles ( \ref Nfixed + \ref Nmoving + \ref Nfloat ).
  const unsigned CaseNfixed;    ///<Number of fixed boundary particles. 
  const unsigned CaseNmoving;   ///<Number of moving boundary particles. 
  const unsigned CaseNfloat;    ///<Number of floating boundary particles. 

  int SvParts; ///<Part interval (or list) for saving extra data for restart option (default=empty=disabled)
  JRangeFilter* FilterParts;

  //-Initial data.
  JBinaryData* InitDat;

  //-Normal data of moving and floating particles.
  unsigned VarNorBegin; ///<First idp of boundary (moving or float) with valid normal.
  unsigned VarNorSize;  ///<Number of normals to save up to the last valid normal.

  unsigned FtCount;     ///<Number of floating objects.

  unsigned FpFtCount;   ///<Number of selected floating bodies.

  int Cpart;
  JBinaryData* Data;

protected:
  static std::string GetFileNameInit();
  static std::string GetFileNamePart(int cpart);
  void NormalsValidRange0(unsigned idini,unsigned idend,const tfloat3* boundnor
    ,unsigned& idbeg, unsigned& idsize)const;
  void NormalsValidRange(unsigned idini,unsigned idend,unsigned np
    ,const unsigned* idp,const tfloat3* boundnor,unsigned& idbeg
    ,unsigned& idsize)const;

public:
  JDsRestartSave(std::string appname,std::string dirrestart
    ,unsigned casenbound,unsigned casenfixed,unsigned casenmoving
    ,unsigned casenfloat,JLog2* log);
  ~JDsRestartSave();
  void Reset();

  void ConfigInit(std::string svparts,unsigned np,const unsigned* idp
    ,const tfloat3* boundnor,unsigned ftcount,const StFloatingData* ftobjs);
  void SaveInitData();

  bool CheckSave(int cpart)const;
  unsigned GetVarNorSize()const{ return(VarNorSize); }

  void ConfigPartData(int cpart,double timestep,int nstep);
  void AddNormals(unsigned nsave,const unsigned* idp,const tfloat3* boundnor);
  void AddFtData(unsigned ftcount,const StFloatingData* ftobjs);
  void AddMoorDynPlusData(const JDsMooredFloatings* moorings);
  void AddChronoData(const JChronoObjects* chrono);
  void SavePartData();
};

#endif

