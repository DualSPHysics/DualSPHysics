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

#ifndef _JRelaxZoneDrift_
#define _JRelaxZoneDrift_

#include "DualSphDef.h"
#include "JObject.h"
#include "JWaveDef.h"
#include "JSaveCsv2.h"
#include <string>

class JLog2;
class JSaveCsv;
class JWaveSpectrum;

//##############################################################################
//# JRelaxZoneDrift
//##############################################################################
class JRelaxZoneDrift : protected JObject
{
public:
  ///Types of drift corrections.
  typedef enum{ 
    DRIFT_Regular,
    DRIFT_Irregular,
    DRIFT_IrregularExternal
  }TpDrift;

protected:
  JLog2 *Log;
  const word Id;           ///<Identificador.
  const TpDrift Type;      ///<Type of drift (regular, irregular or irregular-external).
  const double Gravity;    ///<Gravity value (always positive).
  const double Depth;      ///<Fluid depth.

  bool Active;             ///<Drift correction is active.
  float Correction;        ///<Coefficient of drift correction applied in velocity X. 0:Disabled, 1:Full correction (def=0)

  float InitialRamp;       ///<Ignore waves from external data in initial seconds (def=0).

  //-Variables for correction using irregular waves.
  unsigned WavesSize;      ///<Number of waves with data.
  double *WavesTini;       ///<Begining of waves. [WavesSize]
  double *WavesHeight;     ///<Height of waves. [WavesSize]
  double *WavesPeriod;     ///<Period of waves. [WavesSize]
  double *WavesCteDriftX;  ///<Constant to calculate drift-X of waves. [WavesSize]
  double *WavesCte2Kl;     ///<Constant 2 to calculate drift-X of waves (2*(PI+PI)/WaveLength). [WavesSize]

  double TimeSmooth;       ///<Time to smooth transition between waves.
  unsigned SelWave;        ///<Index to current wave.

  unsigned DriftX_Wave0;   ///<Index to first wave (It is used in CalcIrregDriftXFinal()).
  double DriftX_Fun;       ///<Weight of second wave (It is used in CalcIrregDriftXFinal()).

  ////-Variables for saving drift.
  //bool SaveDrift;
  //double Xmin;
  //double Xmax;
  //float TimeRefresh; 

  //unsigned NumTime;     //-Number of saved times. 
  //double NextTime;      //-Next time to calculate drift. 
  //int NpfBase;          //-Initial number of fluid particles between Xmin and Xmax. 
  //int NpfDrift;         //-Current drift. 
  //jcsv::JSaveCsv2 *DriftCsv;   //-Object to save drift data in CSV.

  void ResetIrregDrift();
  inline unsigned SelectWave(double timewave);
  double CalcIrregDriftXSimple(unsigned selwave,double z)const;

  //void UpdateDriftData(double timestep,unsigned npf); ->driftpdte
  
public:
  JRelaxZoneDrift(JLog2 *log,word id,TpDrift type,double gravity,double depth,float correction,float iniramp);
  ~JRelaxZoneDrift();
  void Reset();

  void ConfigWavesDrift(unsigned nwaves,const StWvWavesData *waves,double start,double duration);
  //void ConfigSaveDrift(bool active,double xmin=0,double xmax=0,float trefresh=0); ->driftpdte

  bool GetActive()const{ return(Active); }
  float GetCorrection()const{ return(Correction); }
  float GetInitialRamp()const{ return(InitialRamp); }
  bool GetSaveDrift()const{ return(false); }
  
  //-Methods to compute irregular drift correction.
  void CalcIrregDriftXInit(double timewave);
  double CalcIrregDriftXFinal(double z)const;
  double CalcIrregDriftXFull(double timewave,double z);
  void GetIrregDriftXCoefs(float driftcorrection,double &fun,double &ctd,double &ctd2,double &ctd_2,double &ctd2_2)const;


//  //-Methods to save drift data. ->driftpdte
//  bool CheckTime(double timestep)const{ return(timestep>=NextTime); }
//  void ComputeDriftOmp(double timestep,unsigned n,unsigned pini,const tdouble3 *pos,const typecode *code);
//#ifdef _WITHGPU
//  void ComputeDriftGpu(double timestep,unsigned n,unsigned pini,const double2 *posxy,const typecode *code);
//#endif
//
//  void SaveDriftData();

};


#endif

