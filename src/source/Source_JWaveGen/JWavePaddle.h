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

//#############################################################################
//# Cambios:
//# =========
//# - Se escriben las unidades en las cabeceras de los ficheros CSV. (26-04-2018)
//# - El AWAS para spectrum usa la amplitud de generacion regular para determinar
//#   el limite de desplazamiento permitido en la correccion del drift. (23-07-2018)
//# - Ahora devuelve los datos de motion como StMotionData. (11-09-2019)
//# - El movimiento de los paddles se devuelve como StWvPaddleMotion. (23-08-2022)
//# - Se separan las clases JWavePaddle en distintos ficheros. (23-08-2022)
//#############################################################################

#ifndef _JWavePaddle_
#define _JWavePaddle_

#include "JWaveDef.h"
#include "JObject.h"
#include <string>
#include <vector>

class JLog2;
class JXml;
class TiXmlElement;
class JWaveAwasZsurf;

//##############################################################################
//# JWavePaddle
//##############################################################################
class JWavePaddle : protected JObject
{
protected:
  JLog2 *Log;
  const TpPaddle Type;         //-Tipo de paddle.
  const TpWaves WaveType;      //-Tipo de olas.
  const word MkBound;          //-Mk-bound de particulas seleccionadas.
  const double Gravity;        //-Gravity value (always positive).
  const double Depth;          //-Water depth.
  const double VariableDraft;  //-Position of the wavemaker hinge (above the bottom <0; below the bottom >0) (default=0)
  const double InitialRamp;    //-Initial ramp (in seconds).
  const double Start;          //-Start time.
  const double Duration;       //-Movement duration, Zero is the end of simulation.
  const tdouble3 PistonDir;           //-Direccion de movimiento en piston.
  const tdouble3 FlapAxis0,FlapAxis1; //-Eje de rotacion en el flap.
  const bool Wave2ndOrder;     //-Use 2nd order wave generation.

  std::vector<StWvSaveMotion> VecSvMotion; //-Parameters for SaveMotion file (CSV).
  std::vector<std::string>  ExtraInfo;   //-Stores extra configuration information.

  double TimeMax;     ///<Time of simulation.
  double TimeOut;     ///<Time for output data.

  double TimeEnd;     //-End of movement.

  StWvPaddleMotion MotionDat; //-Datos de movimiento.

  //-Valores de ultima posicion calculada.
  double LastTime;  
  double LastPos;

  JWaveAwasZsurf *AwasZsurf;

  std::string GetFileNameBase()const;
  void ConfigTimeMax(double timemax);

  static double CalcCtePos2nd(bool piston,double depth,double variabledraft,double wavelength,double waveheight);
  static double CalcPistonAceMax(double period,double amplitude);
  static double CalcPistonAceMax(double gravity,double period,double height,double depth,double gainstroke);


public:
  JWavePaddle(JLog2 *log,TpPaddle type,TpWaves wavetype,word mkbound
    ,double gravity,double depth,double variabledraft,bool wave2ndorder
    ,double ramp,double start,double duration
    ,const std::vector<StWvSaveMotion> &svmotion
    ,tdouble3 pistondir,tdouble3 flapaxis0,tdouble3 flapaxis1);
  virtual ~JWavePaddle();
  virtual void Reset();
  void DefineAwasZsurf(const JXml *sxml,TiXmlElement* lis);
  void CheckConfig()const;

  void AddConfigInfo(std::string extrainfo);
  virtual void GetConfig(std::vector<std::string> &lines,bool full)const;

  virtual const StWvPaddleMotion& GetMotion(bool svdata,double timestep,double dt)=0;
  virtual const StWvPaddleMotion& GetMotionAce(bool svdata,double timestep,double dt)=0;
  virtual double CalcElevation(double time,double x,bool order2)const=0;

  const TpWaves GetWaveType()const{ return(WaveType); }

  double GetStart   ()const{ return(Start); }
  double GetDuration()const{ return(Duration); }

  word GetMkBound()const{ return(MkBound); }

  virtual void Init(double timemax,double timeout,const StWvDimensions& awasdims
    ,const StWvDimensions& awasdimsbeg)=0;
  JWaveAwasZsurf* GetAwasZsurf(){ return(AwasZsurf); } 
  double GetAwasCorrection(double timestep,bool svdata,double dt,double xmov);
};


#endif

