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

#ifndef _JWavePaddleSpe_
#define _JWavePaddleSpe_

#include "JWavePaddle.h"

class JWaveSpectrum;

//##############################################################################
//# JWavePaddleSpectrum
//##############################################################################
class JWavePaddleSpectrum : public JWavePaddle
{
private:
  const bool UseOmp;
  const bool UseGpu;

  const bool Jonswap;            //-Espectro de energia (Jonswap o Pierson-Mmoskowitz)
  const TpDiscret Discret;       //-Spectrum discretization: regular,random,stretched (def=stretched)
  const double WaveHeights;      //-Significant wave height.
  const double WavePeriodp;      //-Peak Wave period.
  const double GainStroke;       //-Gain factor to amplify/reduce the paddle stroke (default=1).
  const double PeakCoef;         //-Peak enhancement coefficient for JONSWAP (def=3.3). 
  const unsigned WavesCount;     //-Number of waves to create irregular waves.
  const unsigned RandomSeed;     //-Random seed to initialize a pseudorandom number generator.
  double SerieIni;               //-Initial time in irregular wave serie.
  bool AutoFit;                  //-Ajuste automatico de SerieIni para que empieze en desplazamiento cero.
  const StWvSaveSerie SvSerie;           //-Parameters for SaveSerie file (CSV).
  const StWvSaveSerieWaves SvSerieWaves; //-Parameters for SvSerieWaves file (CSV).
  const double CalcSerieLength;  //-Calcula la longitud de la serie hasta un maximo de CalcSerieLength segundos (0:No hace nada).
  double PistonAceMax;           //-Aceleracion maxima del piston para tiempo de simulacion.   

  JWaveSpectrum *Spectrum;
  double SerieLength;        //-Longitud de la serie (0:Sin calcular).
  unsigned SerieLengthWaves; //-Longitud de la serie en olas (0:Sin calcular).

  double CalcPosition(double time,bool order2)const;
  double CalcElevationOld(double time)const;
  double CalcElevation(double time,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double x,double z,bool order2)const;
  void SaveMotions()const;
  double AutoFitSerieIniLimit(double dt)const;
  void AutoFitSerieIni();
  void AutoFitSerieIni_old();
  void InitBasic(double timemax,double timeout);
  double ComputeMotionAce(double time,double dtmin)const;
  tdouble2 ComputeMotionAceInterval(double dtmin,bool inc,double t0,double t1,double ace0,double ace1)const;
  double ComputeMotionAceMax(double serieini,double timemax)const;

public:
  JWavePaddleSpectrum(bool useomp,bool usegpu,JLog2 *log
    ,TpPaddle type,TpWaves wavetype,word mkbound
    ,double gravity,double depth,double variabledraft,bool wave2ndorder
    ,double ramp,double start,double duration
    ,const std::vector<StWvSaveMotion> &svmotion
    ,tdouble3 pistondir,tdouble3 flapaxis0,tdouble3 flapaxis1
    ,bool jonswap,TpDiscret discret,double waveheights,double waveperiodp
    ,double gainstroke,double peakcoef,unsigned wavescount
    ,unsigned randomseed,double serieini,bool autofit,StWvSaveSerie svserie
    ,StWvSaveSerieWaves svseriewaves,double calcserielength);
  ~JWavePaddleSpectrum();
  void Reset();
  void GetConfig(std::vector<std::string> &lines,bool full=false)const;
  void SaveMotion(int num,StWvSaveMotion sv,std::string fname="")const;
  void SaveSerie(StWvSaveSerie sv,std::string fname="");
  void SaveSerieWaves(std::string file,StWvSaveSerieWaves sv,bool order2);
  void SaveEnergySpectra(std::string file);

  const StWvPaddleMotion& GetMotion   (bool svdata,double timestep,double dt);
  const StWvPaddleMotion& GetMotionAce(bool svdata,double timestep,double dt);

  void Init(double timemax,double timeout,const StWvDimensions& awasdims0
    ,const StWvDimensions& awasdimsbeg);
};


#endif

