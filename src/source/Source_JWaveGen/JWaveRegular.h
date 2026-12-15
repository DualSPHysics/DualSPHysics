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

#ifndef _JWaveRegular_
#define _JWaveRegular_

#include "JWaveDef.h"
#include "JObject.h"
#include <string>
#include <vector>

//##############################################################################
//# JWaveRegular
//##############################################################################
class JWaveRegular : protected JObject
{
public:
  const double Gravity;      //-Gravity value (always positive).
  const double Depth;        //-Fluid depth.
  const double WaveHeight;   //-Wave height.
  const double WavePeriod;   //-Wave period.
  const double WaveFreq;     //-Wave frequency.  WaveFreq=1./WavePeriod
  const double InitialPhase; //-Initial wave phase (in radians).

protected:
  double WaveLength;         //-Longitud de onda.
  double CteKl;              //-Wave number. CteKl=(PI+PI)/WaveLength
  double Celerity;           //-Wave celerity. Celerity=Gravity*WavePeriod/TWOPI*tanh(CteKl*Depth);
  double CteEle2nd;          //-Constante para calcular elevation de 2nd orden.
  double CteVel2nd;          //-Constante para calcular velocity de 2nd orden.
  double CteDriftX;          //-Constante para calcular drift en X.


  void ConfigWaveData();

public:
  JWaveRegular(double gravity,double depth,double waveheight,double waveperiod,double initialphase);
  ~JWaveRegular();
  void Reset();

  double GetWaveLength()const{ return(WaveLength); }


  //-Wave functions.
  double CalcElevation(double time,double initialramp,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double initialramp,double x,double z,bool order2)const;
  double CalcDriftX(double z)const;

  //-Static functions for waves.
  static double CalcWaveLengthSimple(double gravity,double depth,double period);
  static double CalcWaveLength(double gravity,double depth,double period);
  static double CalcCteKl(double wavelength);
  static double CalcCelerity(double gravity,double depth,double waveperiod,double wavelength);
  static double CalcCteEle2nd(double depth,double fixeddepth,double wavelength,double waveheight);
  static double CalcCteVel2nd(double gravity,double depth,double waveheight,double waveperiod,double wavelength);
  static double CalcCteDriftX(double depth,double waveheight,double waveperiod,double wavelength);
  static double CalcFunRamp(double time,double initialramp);

  static void RelativeDepth(double depth,double wavelength,std::vector<std::string> &lines);
  static void WarningCriteria(double depth,double waveheight,double wavelength,std::vector<std::string> &lines);

  //-Static functions for paddles.
  static double CalcBisel(bool piston,double depth,double variabledraft,double wavelength);
  static double CalcStroke(double height,double bisel,double gainstroke);
  static double Calc_Stroke(bool piston,double height,double period,double gravity
    ,double depth,double variabledraft,double wavelength,double gainstroke);

  //-Other static functions.
  static StWvWavesData* CalcWavesData(unsigned ntimes,const tdouble2 *time_eta,unsigned &nwaves);
};


#endif

