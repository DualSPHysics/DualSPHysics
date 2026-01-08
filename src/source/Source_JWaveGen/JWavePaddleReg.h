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

#ifndef _JWavePaddleReg_
#define _JWavePaddleReg_

#include "JWavePaddle.h"

class JWaveRegular;
class JWaveFile;

//##############################################################################
//# JWavePaddleRegular
//##############################################################################
class JWavePaddleRegular : public JWavePaddle
{

private:
  bool Static;               //-Indica que no tiene movimiento impuesto. 
  const double WaveHeight;   //-Wave height.
  const double WavePeriod;   //-Wave period.
  const double GainStroke;   //-Gain factor to amplify/reduce the paddle stroke (default=1).
  const double InitialPhase; //-Initial wave phase (in radians).

  JWaveRegular *WaveRegular; //-Object with definition of regular wave. 


  double Bisel;         //-Bisel value (B=H/So).
  double CtePos2nd;     //-Constante para calculo de posicion de piston para 2nd orden.

  double Stroke;        //-Stroke de paddle.  Stroke = 2*Amplitude
  double Amplitude;     //-Amplitud movimiento del paddle en m (piston) o grados (flap).  Amplitude = Stroke/2 = WaveHeight/(2*Bisel)

  double PistonAceMax;  //-Aceleracion maxima del piston para tiempo de simulacion.   

  //-Vars para uso de usefiledata.
  const std::string UseFileName;
  const double UseFileSwlMod;
  JWaveFile *UseFile;

  double CalcPosition(double time,bool order2)const;
  double CalcElevation(double time,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double x,double z,bool order2)const;

  void SaveMotions()const;
  void InitBasic(double timemax,double timeout);

public:
  JWavePaddleRegular(JLog2 *log,TpPaddle type,TpWaves wavetype,word mkbound
    ,double gravity,double depth,double variabledraft,bool wave2ndorder
    ,double ramp,double start,double duration
    ,const std::vector<StWvSaveMotion> &svmotion
    ,tdouble3 pistondir,tdouble3 flapaxis0,tdouble3 flapaxis1
    ,double waveheight,double waveperiod,double gainstroke,double initialphase
    ,std::string usefilename,double usefileswlmod);
  ~JWavePaddleRegular();
  void Reset();
  void GetConfig(std::vector<std::string> &lines,bool full=false)const;
  void SaveMotion(int num,StWvSaveMotion sv,std::string fname="")const;

  const StWvPaddleMotion& GetMotion   (bool svdata,double timestep,double dt);
  const StWvPaddleMotion& GetMotionAce(bool svdata,double timestep,double dt);

  void Init(double timemax,double timeout,const StWvDimensions& awasdims0
    ,const StWvDimensions& awasdimsbeg);
};


#endif

