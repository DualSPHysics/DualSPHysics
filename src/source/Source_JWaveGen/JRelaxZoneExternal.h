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

#ifndef _JRelaxZoneExternal_
#define _JRelaxZoneExternal_

#include "JObject.h"
#include "DualSphDef.h"
#include <string>
#include <vector>

class JXml;
class TiXmlElement;
class JLog2;
class JRelaxZoneGridVel;
class JRelaxZoneDrift;
class JRelaxZonesExternalGpu;

//##############################################################################
//# JRelaxZoneExternal (for external velocity (SWASH))
//##############################################################################
class JRelaxZoneExternal : protected JObject
{
protected:
  const bool UseGpu;
  JRelaxZonesExternalGpu* RzExternalGpu;

  JLog2 *Log;
  const word Id;                //-Identificador.
  const unsigned FluidBeginIdp; //-Idp for first fluid particle.
  const double Start;          //-Start time.
  const double Duration;       //-Movement duration, Zero is the end of simulation.
  const double Depth;          //-Fluid depth. It is necessary for drift correction (def=0).
  const double Swl;            //-Still water level (free-surface water). It is necessary for drift correction (def=0).
  const tdouble3 Center;       //-Centro de generacion.
  const float Width;           //-Ancho de generacion.
  const float WidthHalf;       //-Mitad de ancho de generacion.
  const tdouble3 MotionDir;    //-Direccion de movimiento.

  const float DriftCorrection; ///<Coefficient of drift correction applied in velocity X. 0:Disabled, 1:Full correction (def=0)
  const bool DriftSave;        ///<Saves drift data.
  JRelaxZoneDrift *DriftObj;   ///<Object to save drift data (DriftData!=NULL).

  const tfloat3 CoefDir;       //-Coefficients for each direction.
  const float CoefDt;          //-Multiplies by dt value in the calculation (using 0 is not applied).
  const float FunAlpha;        //-Coefficient alpha or psi for updating velocity function (def=0.9).
  const float FunBeta;         //-Coefficient beta for updating velocity function (def=1).
  const double FunCoefSub;     //-Coefficient calculated from FunAlpha and FunBeta.
  const double FunCoefDiv;     //-Coefficient calculated from FunAlpha and FunBeta.

  //-Define ficheros CSV con velocidad externa (SWASH) a cargar.
  const std::string FilesName; //-Nombre principal de ficheros CSV con velocidad.
  const unsigned FilesXini;    //-Primer fichero en X.
  const unsigned FilesXcount;  //-Numero de ficheros en X.
  const unsigned FilesYini;    //-Primer fichero en Y.
  const unsigned FilesYcount;  //-Numero de ficheros en Y.
  const bool LoadVelz;         //-Carga tambien ficheros de velocidad en Z.
  const tdouble3 MoveData;     //-Movement of data in CSV files.
  const double XmlDpz;         //-Distancia vertical entre puntos en funcion del dp para cada columna de datos o fichero CSV.
  const unsigned Smooth;       //-Nivel de suavizado.


  double TimeEnd;     //-End of movement.
  double Dpz;         //-Valor calculado a partir de XmlDpz y el Dp de la simulacion.

  JRelaxZoneGridVel *GridVel;


  static double CalcFunctionCoef(bool coefsub,float alpha,float beta);
  //std::string GetFileNameBase()const;
  void ConfigTimeMax(double timemax);
  void ConfigDrift();
  tdouble2* GetZsurfExternal(double x,double y,unsigned &nt);

public:
  JRelaxZoneExternal(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp,double start,double duration
    ,double depth,double swl
    ,tdouble3 center,float width,tdouble3 motiondir
    ,JRelaxZoneDrift *driftobj
    ,tfloat3 coefdir,float coefdt
    ,float funalpha,float funbeta
    ,std::string filesname,unsigned inix,unsigned nx,unsigned iniy,unsigned ny
    ,bool loadvelz,tdouble3 movedata,double xmldpz,unsigned smooth);
  ~JRelaxZoneExternal();
  void Reset();

  void CheckConfig()const;

  void GetConfig(std::vector<std::string> &lines,bool full=false)const;
  void Init(std::string dircase,double timemax,double dp);
  void SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop);
  void SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop);

  word GetId()const{ return(Id); }
};


#endif

