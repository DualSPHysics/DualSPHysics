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

#ifndef _JWavePaddleFoc_
#define _JWavePaddleFoc_

#include "JWavePaddle.h"

class JWaveSpeFocused;

//##############################################################################
//# JWavePaddleFocused
//##############################################################################
class JWavePaddleFocused : public JWavePaddle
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

  //-Initial parameters for focused waves.
  const double FocXf;          //-Focused location.
  const double FocPhase;       //-Focused phase [rad] (default=0).
  const double FocPreTime;     //-Initial extra time for focus generation (default=5).
  const double FocWavesNum;    //-Number of waves to compute maximum wave height FocWaveMaxH (def=1000).
  const double FocWavesTime;   //-Time to compute maximum wave height FocWaveMaxH.
  const double FinalRampTf;    //-Final time for paddle motion (def=DBL_MAX disabled).
  const double FinalRampTi;    //-Initial time of final ramp for paddle motion (def=DBL_MAX disabled).
  const double FinalRampTr;    //-Ramp time before final time motion (def=0 disabled).
  const double SerieIni;       //-Initial time cut (ALWAYS ZERO, USE FocPreTime).

  double PistonAceMax; //-Aceleracion maxima del piston para tiempo de simulacion.   

  JWaveSpeFocused *FocSpectrum;

private:
  static double ComputeFinalRampTf(double framptf,double framptr);
  static double ComputeFinalRampTr(double framptf,double framptr);
  static double ComputeFinalRampTi(double framptf,double framptr);

  double CalcPosition(double time,bool order2)const;
  double CalcElevation(double time,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double x,double z,bool order2)const;
  void SaveMotions()const;
  void InitBasic(double timemax,double timeout);
  double ComputeMotionAce(double time,double dtmin)const;
  tdouble2 ComputeMotionAceInterval(double dtmin,bool inc,double t0,double t1,double ace0,double ace1)const;
  double ComputeMotionAceMax(double serieini,double timemax)const;

public:
  JWavePaddleFocused(bool useomp,bool usegpu,JLog2 *log
    ,TpPaddle type,TpWaves wavetype,word mkbound
    ,double gravity,double depth,double variabledraft,bool wave2ndorder
    ,double ramp,double start,double duration
    ,const std::vector<StWvSaveMotion> &svmotion
    ,tdouble3 pistondir,tdouble3 flapaxis0,tdouble3 flapaxis1
    ,bool jonswap,TpDiscret discret,double waveheights,double waveperiodp
    ,double gainstroke,double peakcoef,unsigned wavescount,unsigned randomseed
    ,double xf,double fphase,double pretime,double wmaxnum,double wmaxtime
    ,double framptf,double framptr);
  ~JWavePaddleFocused();
  void Reset();
  void GetConfig(std::vector<std::string> &lines,bool full=false)const;
  void SaveMotion(int num,StWvSaveMotion sv,std::string fname="")const;
  void SaveEnergySpectra(std::string file);

  const StWvPaddleMotion& GetMotion   (bool svdata,double timestep,double dt);
  const StWvPaddleMotion& GetMotionAce(bool svdata,double timestep,double dt);

  void Init(double timemax,double timeout,const StWvDimensions& awasdims0
    ,const StWvDimensions& awasdimsbeg);
};


#endif

