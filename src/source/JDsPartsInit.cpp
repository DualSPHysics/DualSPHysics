//HEAD_DSPH
/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JDsPartsInit.cpp \brief Implements the class \ref JDsPartsInit.

#include "JDsPartsInit.h"
#include "JSphMk.h"
#include "JAppInfo.h"
#include "Functions.h"
#include "FunctionsMath.h"

#include <cfloat>
#include <algorithm>
#include <cstring>

using namespace std;

//##############################################################################
//# JDsPartsInit
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JDsPartsInit::JDsPartsInit(bool simulate2d,double simulate2dposy,double dp
  ,unsigned casenp,unsigned casenfixed,unsigned casenmoving,unsigned casenfloat
  ,const JSphMk* mkinfo,unsigned np,const tdouble3* pos,const unsigned* idp)
  :Simulate2D(simulate2d),Simulate2DPosY(simulate2dposy),Dp(dp)
  ,CaseNp(casenp),CaseNfixed(casenfixed),CaseNmoving(casenmoving)
  ,CaseNfloat(casenfloat),CaseNbound(casenfixed+casenmoving+casenfloat)
  ,CaseNfluid(CaseNp-CaseNbound)
{
  ClassName="JDsPartsInit";
  Pos=NULL;
  Code=NULL;
  Reset();
  MkInfo=mkinfo;
  LoadParticleData(np,pos,idp);
}

//==============================================================================
/// Destructor.
//==============================================================================
JDsPartsInit::~JDsPartsInit(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JDsPartsInit::Reset(){
  MkInfo=NULL;
  FreeParticleData();
}

//==============================================================================
/// Free memory for particle data.
//==============================================================================
void JDsPartsInit::FreeParticleData(){
  Np=0;
  delete[] Pos;  Pos=NULL;
  delete[] Code; Code=NULL;
}

//==============================================================================
/// Allocates dynamic memory and loads initial particle data sorted by idp.
//==============================================================================
void JDsPartsInit::LoadParticleData(unsigned np,const tdouble3* pos
  ,const unsigned* idp)
{
  if(np!=CaseNp)Run_Exceptioon("Number of particles does not match CaseNp.");
  FreeParticleData();
  Np=np;
  if(Np){
    //-Allocates memory.
    try{
      Pos=new tdouble3[Np];
      Code=new typecode[Np];
    }
    catch(const std::bad_alloc){
      Run_Exceptioon("Could not allocate the requested memory.");
    }
    //-Loads particle data sorted by idp.
    memset(Pos ,255,sizeof(tdouble3)*Np);
    memset(Code,255,sizeof(typecode)*Np);
    for(unsigned p=0;p<np;p++){
      const unsigned id=idp[p];
      Pos [id]=pos[p];
      Code[id]=MkInfo->GetCodeById(id);
    }
  }
}

