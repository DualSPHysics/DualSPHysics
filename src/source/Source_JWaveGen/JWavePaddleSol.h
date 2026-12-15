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

#ifndef _JWavePaddleSol_
#define _JWavePaddleSol_

#include "JWavePaddle.h"

//##############################################################################
//# JWavePaddleSolitary
//##############################################################################
class JWavePaddleSolitary : public JWavePaddle
{
public:
  static const unsigned MAXWAVES=10;
  /// Structure with configuration of several solitary waves.
  typedef struct{
    unsigned wavescount;            //-Number of waves.
    double startcoef[MAXWAVES];     //-Defines start of next wave according to period of previous wave. (def=1).
    double durationcoef[MAXWAVES];  //-Coefficient of movement duration (def=1).
    double waveheight[MAXWAVES];    //-Wave height.
  }StSolWavesConfig;

private:
  const TpSolitary Theory;       //-Theory used to generate the solitary wave.
  const unsigned WaveCount;      //-Number of solitary waves. 
  double StartCoef[MAXWAVES];    //-Defines start of next wave according to period of previous wave. (def=1).
  double WaveHeight[MAXWAVES];   //-Wave height.
  double DurationCoef[MAXWAVES]; //-Coefficient to multiply the generation time calculated.

  double CteBeta   [MAXWAVES];   //-Constante Beta.
  double CteCkdv   [MAXWAVES];   //-Constante para calculos.
  double CteTf     [MAXWAVES];   //-Constante para calculos.
  double WaveLength[MAXWAVES];   //-Longitud de onda.
  double Celerity  [MAXWAVES];   //-Celerity of wave. Celerity = sqrt(Gravity*(WaveHeight+Depth))
  double GenTime   [MAXWAVES];   //-Duration of movement of piston (DurationCoef applied).
  double Stroke    [MAXWAVES];   //-Stroke of paddle.  Stroke = 4.*sqrt((WaveHeight*Depth)/3)
  double Amplitude [MAXWAVES];   //-Amplitud de piston en m (piston).  Amplitude = Stroke/2
  double TimeStart [MAXWAVES];   //-Time to start wave.
  double TimeOver  [MAXWAVES];   //-Time to start overlapping with next wave.
  double TimeFinish[MAXWAVES];   //-Time to finish wave.

  double CalcGoringImplicitX(double depth,double waveheight,double amplitude,double k,double c,double df,double xmin,double t0)const;
  double CalcPositionWave(unsigned w,double time)const;

  double CalcPosition(double time)const;
  double CalcElevation(double time,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double x,double z)const;
  void SaveMotions()const;
  void SaveMotion(int num,StWvSaveMotion sv)const;
  void SaveWaveHeight()const;
  void InitBasic(double timemax,double timeout);

public:
  JWavePaddleSolitary(JLog2 *log,TpPaddle type,TpWaves wavetype,word mkbound
    ,TpSolitary theory,double gravity,double depth,const StSolWavesConfig &configwaves
    ,double start,tdouble3 pistondir
    ,const std::vector<StWvSaveMotion> &svmotion);
  ~JWavePaddleSolitary(){ DestructorActive=true; Reset(); }
  void Reset();
  void GetConfig(std::vector<std::string> &lines,bool full=false)const;
  const StWvPaddleMotion& GetMotion   (bool svdata,double timestep,double dt);
  const StWvPaddleMotion& GetMotionAce(bool svdata,double timestep,double dt);

  void Init(double timemax,double timeout,const StWvDimensions& awasdims0
    ,const StWvDimensions& awasdimsbeg);
};




#endif

