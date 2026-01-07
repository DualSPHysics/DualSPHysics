/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 
 
 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

#ifndef _JRelaxZoneUniform_
#define _JRelaxZoneUniform_

#include "JObject.h"
#include "DualSphDef.h"
#include "JMatrix4.h"
#include <string>
#include <vector>

class JXml;
class TiXmlElement;
class JLog2;
class JLinearValue;
class JRelaxZoneUniformGpu;

//##############################################################################
//# JRelaxZoneUniform (for uniform velocity)
//##############################################################################
class JRelaxZoneUniform : protected JObject
{
protected:
  const bool UseGpu;
  JRelaxZoneUniformGpu* RzUniformGpu;

  JLog2 *Log;
  const word Id;                //-Identificador.
  const unsigned FluidBeginIdp; //-Idp for first fluid particle.
  const double Start;          //-Start time.
  const double Duration;       //-Movement duration, Zero is the end of simulation.
  const double TimeEnd;        //-End of application.
  const float CoefDt;          //-Multiplies by dt value in the calculation (using 0 is not applied).
  const float FunAlpha;        //-Coefficient alpha or psi for updating velocity function (def=0.9).
  const float FunBeta;         //-Coefficient beta for updating velocity function (def=1).
  const double FunCoefSub;     //-Coefficient calculated from FunAlpha and FunBeta.
  const double FunCoefDiv;     //-Coefficient calculated from FunAlpha and FunBeta.

  float Width;           //-Ancho de aplicacion.
  float WidthHalf;       //-Mitad de ancho de aplicacion.
  tfloat3 Center;        //-Punto central.
  tplane3f CenPla;       //-Plano central.

  //For arbitrary rotation of domain.
  tplane3f DomPla1;  
  tplane3f DomPla2;
  tplane3f DomPla3;
  float DomSize1;
  float DomSize2;
  float DomSize3;

  tfloat3 Direction;
  float Vel;
  JLinearValue *TimeVelData;   ///<Input velocity in time.

  static double CalcFunctionCoef(bool coefsub,float alpha,float beta);
  JMatrix4d ReadRotate3D(const JXml *sxml,TiXmlElement* ele);

  void ReadXml(const JXml *sxml,TiXmlElement* lis);

public:
  JRelaxZoneUniform(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp
    ,double start,double duration,float coefdt,float funalpha,float funbeta
    ,const JXml *sxml,TiXmlElement* lis);
  ~JRelaxZoneUniform();
  void Reset();
    
  word GetId()const{ return(Id); }
  void GetConfig(std::vector<std::string> &lines,bool full=false)const;

  void SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop);
  void SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop);
};


#endif

