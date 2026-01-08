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

#ifndef _JRelaxZone_
#define _JRelaxZone_

#include "JWaveDef.h"
#include "JObject.h"
#include "DualSphDef.h"
#include <string>
#include <vector>

class JXml;
class TiXmlElement;
class JLog2;
class JWaveRegular;
class JWaveSpectrum;
class JRelaxZoneDrift;
class JRelaxZoneRegularGpu;
class JRelaxZoneSpectrumGpu;

//##############################################################################
//# JRelaxZone
//##############################################################################
class JRelaxZone : protected JObject
{
protected:
  const bool UseGpu;
  JLog2 *Log;
  const word Id;                //-Identificador.
  const unsigned FluidBeginIdp; //-Idp for first fluid particle.
  const TpWaves WaveType;       //-Tipo de olas.
  const double Gravity;         //-Gravity value (always positive).
  const double Depth;           //-Fluid depth.
  const double Swl;             //-Still water level (free-surface water).
  const double InitialRamp;     //-Initial ramp (in seconds).
  const double Start;           //-Start time.
  const double Duration;        //-Movement duration, Zero is the end of simulation.
  const StWvSaveMotion SvMotion;  //-Parameters for SaveMotion file (CSV).
  const tdouble3 Center;        //-Centro de generacion.
  const float Width;            //-Ancho de generacion.
  const float WidthHalf;        //-Mitad de ancho de generacion.
  const tdouble3 MotionDir;     //-Direccion de movimiento.
  const bool Wave2ndOrder;      //-Use 2nd order wave generation.

  const float DriftCorrection; ///<Coefficient of drift correction applied in velocity X. 0:Disabled, 1:Full correction (def=0)
  const bool DriftSave;        ///<Saves drift data. ->driftpdte
  JRelaxZoneDrift *DriftObj;   ///<Object to save drift data (DriftData!=NULL). ->driftpdte

  const tfloat3 CoefDir;       //-Coefficients for each direction.
  const float CoefDt;          //-Multiplies by dt value in the calculation (using 0 is not applied).
  const float FunAlpha;        //-Coefficient alpha or psi for updating velocity function (def=0.9).
  const float FunBeta;         //-Coefficient beta for updating velocity function (def=1).
  const double FunCoefSub;     //-Coefficient calculated from FunAlpha and FunBeta.
  const double FunCoefDiv;     //-Coefficient calculated from FunAlpha and FunBeta.

  double TimeEnd;              //-End of motion.

  std::string GetFileNameBase()const;
  void ConfigTimeMax(double timemax);

  static double CalcFunctionCoef(bool coefsub,float alpha,float beta);


  //-Variables for debug.
  unsigned NumSetFluidVelDg;
  unsigned SizeDg;
  unsigned *DgNum;
  tfloat3 *DgPos;
  tfloat3 *DgVelSph;
  tfloat3 *DgVelWave;
  tfloat3 *DgVelFinal;
  tfloat3 *DgVelPrc;      //-Tanto por uno de v target vs=abs(vt-vf)/vt.

  void FreeMemoryDg();
  void AllocMemoryDg(unsigned size);


public:
  JRelaxZone(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp,TpWaves wavetype,bool wave2ndorder
    ,double gravity,double depth,double swl,double ramp,double start,double duration
    ,tdouble3 center,float width,tdouble3 motiondir
    ,JRelaxZoneDrift *driftobj
    ,tfloat3 coefdir,float coefdt
    ,float funalpha,float funbeta
    ,StWvSaveMotion svmotion);
  virtual ~JRelaxZone();
  virtual void Reset();

  void CheckConfig()const;

  virtual void GetConfig(std::vector<std::string> &lines,bool full)const;
  virtual double CalcElevation(double time,double x,bool order2)const=0;
  virtual void Init(double timemax)=0;
  virtual void SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop)=0;
  virtual void SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop)=0;

  word GetId()const{ return(Id); }
};


//##############################################################################
//# JRelaxZoneRegular
//##############################################################################
class JRelaxZoneRegular : public JRelaxZone
{
private:
  JRelaxZoneRegularGpu* RzRegGpu;

  bool Static;               //-Indica que no tiene movimiento impuesto. 
  const double WaveHeight;   //-Wave height.
  const double WavePeriod;   //-Wave period.
  const double InitialPhase; //-Initial wave phase (in radians).

  JWaveRegular *WaveRegular; //-Object with definition of regular wave. 

  double CalcElevation(double time,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double initialramp,double x,double z,bool order2)const;
  double CalcDriftX(double z)const;

  void SaveMotion(StWvSaveMotion sv);
  void InitBasic(double timemax);

  //void DgSaveVtk()const;


public:
  JRelaxZoneRegular(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp,TpWaves wavetype,bool wave2ndorder
    ,double gravity,double depth,double swl,double ramp,double start,double duration
    ,tdouble3 center,float width,tdouble3 motiondir
    ,JRelaxZoneDrift *driftobj
    ,tfloat3 coefdir,float coefdt
    ,float funalpha,float funbeta
    ,double waveheight,double waveperiod,double initialphase
    ,StWvSaveMotion svmotion);
  ~JRelaxZoneRegular();
  void Reset();
  void Init(double timemax){ InitBasic(timemax); }
  void GetConfig(std::vector<std::string> &lines,bool full=false)const;
  //void SaveSetFluidVelDg_old(double timestep,double dt,unsigned n,unsigned pini,const tdouble3 *pos,const word *code,const tfloat4 *velrhop);
  //void SaveSetFluidVelDg(double pih,tdouble3 coeff,double timestep,double dt,unsigned n,unsigned pini,const tdouble3 *pos,const typecode *code,const tfloat4 *velrhop);
  void SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop);
  void SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop);
};


//##############################################################################
//# JRelaxZoneSpectrum
//##############################################################################
class JRelaxZoneSpectrum : public JRelaxZone
{
private:
  const bool UseOmp;
  JRelaxZoneSpectrumGpu* RzIrregGpu;

  const bool Jonswap;            //-Espectro de energia (Jonswap o Pierson-Mmoskowitz)
  const TpDiscret Discret;       //-Spectrum discretization: regular,random,stretched (def=stretched)
  const double WaveHeights;      //-Significant wave height.
  const double WavePeriodp;      //-Peak Wave period.
  const double PeakCoef;         //-Peak enhancement coefficient for JONSWAP (def=3.3). 
  const unsigned WavesCount;     //-Number of waves to create irregular waves.
  const unsigned RandomSeed;     //-Random seed to initialize a pseudorandom number generator.
  double SerieIni;               //-Initial time in irregular wave serie.
  const StWvSaveSerie SvSerie;           //-Parameters for SaveSerie file (CSV).
  const StWvSaveSerieWaves SvSerieWaves; //-Parameters for SvSerieWaves file (CSV).
  const double CalcSerieLength;  //-Calcula la longitud de la serie hasta un maximo de CalcSerieLength segundos (0:No hace nada).

  JWaveSpectrum *Spectrum;
  double SerieLength;        //-Longitud de la serie (0:Sin calcular).
  unsigned SerieLengthWaves; //-Longitud de la serie en olas (0:Sin calcular).

  void PrepareWaveDataGpu();
  double CalcPosition(double time,bool order2)const;
  double CalcElevation(double time,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double initialramp,double x,double z,bool order2)const;
  void SaveMotion(StWvSaveMotion sv);
  void InitBasic(double timemax);

public:
  JRelaxZoneSpectrum(bool useomp,bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp,TpWaves wavetype,bool wave2ndorder
    ,double gravity,double depth,double swl,double ramp,double start,double duration
    ,tdouble3 center,float width,tdouble3 motiondir
    ,JRelaxZoneDrift *driftobj
    ,tfloat3 coefdir,float coefdt
    ,float funalpha,float funbeta
    ,bool jonswap,double peakcoef,TpDiscret discret,double waveheights,double waveperiodp
    ,unsigned wavescount,unsigned randomseed,double serieini
    ,StWvSaveMotion svmotion,StWvSaveSerie svserie,StWvSaveSerieWaves svseriewaves,double calcserielength);
  ~JRelaxZoneSpectrum();
  void Reset();
  void Init(double timemax){ InitBasic(timemax); }
  void GetConfig(std::vector<std::string> &lines,bool full=false)const;
  void SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop);
  void SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
    ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop);
};


#endif

