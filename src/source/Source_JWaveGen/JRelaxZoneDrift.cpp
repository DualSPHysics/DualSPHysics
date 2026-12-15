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

#include "JRelaxZoneDrift.h"
#include "JWaveRegular.h"
#include "JWaveSpectrum.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "Functions.h"
#include "JSaveCsv2.h"
#include "OmpDefs.h"
#include "DualSphDef.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <algorithm>

using namespace std;

//##############################################################################
//# JRelaxZoneDrift
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZoneDrift::JRelaxZoneDrift(JLog2 *log,word id,JRelaxZoneDrift::TpDrift type
  ,double gravity,double depth,float correction,float iniramp)
  :Log(log),Id(id),Type(type),Gravity(fabs(gravity)),Depth(depth)
{
  ClassName="JRelaxZoneDrift";
  WavesTini=WavesHeight=WavesPeriod=WavesCteDriftX=WavesCte2Kl=NULL;
  //DriftCsv=NULL; ->driftpdte
  Reset();
  Correction=correction;
  if(Correction<0)Correction=0;
  Active=(Correction>0);
  if(Type==DRIFT_IrregularExternal)InitialRamp=iniramp;
}

//==============================================================================
// Destructor.
//==============================================================================
JRelaxZoneDrift::~JRelaxZoneDrift(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZoneDrift::Reset(){
  Active=false;
  Correction=0;
  InitialRamp=0;
  ResetIrregDrift();
  //ConfigSaveDrift(false); ->driftpdte
}

//==============================================================================
/// Initialization of variables for drift correction (Frees memory allocation).
//==============================================================================
void JRelaxZoneDrift::ResetIrregDrift(){
  WavesSize=0;
  delete[] WavesTini;       WavesTini=NULL;
  delete[] WavesHeight;     WavesHeight=NULL;
  delete[] WavesPeriod;     WavesPeriod=NULL;
  delete[] WavesCteDriftX;  WavesCteDriftX=NULL;
  delete[] WavesCte2Kl;     WavesCte2Kl=NULL;
  TimeSmooth=0;
  SelWave=0;
  DriftX_Wave0=0;
  DriftX_Fun=0;
}

//==============================================================================
/// Configures drift correction for generic waves.
//==============================================================================
void JRelaxZoneDrift::ConfigWavesDrift(unsigned nwaves,const StWvWavesData* waves,double start,double duration){
  if(!Depth)Run_Exceptioon("Depth is invalid for drift correction.");
  //Log->Printf("-----> nwaves:%u start:%f duration:%f",nwaves,start,duration);
  if(!nwaves || !waves)Run_Exceptioon("Number of waves is invalid.");
  //-Ignore initial waves (WavesRamp).
  while(nwaves && waves[0].timeini<InitialRamp){
    //Log->Printf("----> Elimina wave tini:%f H:%f T:%f",waves[0].timeini,waves[0].waveheight,waves[0].waveperiod);
    nwaves--;
    waves=waves+1;
  }
  //-Allocates memory for drift correction.
  WavesSize=nwaves;
  try{
    WavesTini     =new double[WavesSize];
    WavesHeight   =new double[WavesSize];
    WavesPeriod   =new double[WavesSize];
    WavesCteDriftX=new double[WavesSize];
    WavesCte2Kl   =new double[WavesSize];
  }
  catch(const std::bad_alloc){
    Run_Exceptioon("Could not allocate the requested memory.");
  }
  //-Stores data of waves.
  double periodmin=waves[0].waveperiod;
  for(unsigned c=0;c<WavesSize;c++){
    WavesTini[c]=waves[c].timeini;
    WavesHeight[c]=waves[c].waveheight;
    WavesPeriod[c]=waves[c].waveperiod;
    const double wavelength=JWaveRegular::CalcWaveLength(Gravity,Depth,WavesPeriod[c]);
    WavesCteDriftX[c]=JWaveRegular::CalcCteDriftX(Depth,WavesHeight[c],WavesPeriod[c],wavelength);
    WavesCte2Kl[c]=2.*JWaveRegular::CalcCteKl(wavelength);
    periodmin=min(periodmin,WavesPeriod[c]);
  }
  TimeSmooth=periodmin/10.;//-Suaviza al 10% del periodo minimo.
  SelWave=0;
  //-Saves CSV file with data of waves for debug.
  if(1){
    const string file=AppInfo.GetDirOut()+fun::PrintStr("RelaxZone_id%u_IrregDrift_Wavesdata.csv",Id);
    Log->AddFileInfo(file,"Saves CSV file with data of waves for debug.");
    jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
    //-Graba cabecera.
    scsv.SetHead();
    scsv << "Tini [s];WaveHeight [m];WavePeriod [s];CteDrift1;CteDrift2" << jcsv::Endl();
    //-Graba detalle.
    scsv.SetData();
    for(unsigned c=0;c<WavesSize;c++){
      scsv << fun::PrintStr("%f;%f;%f;%20.12E;%20.12E",WavesTini[c],WavesHeight[c],WavesPeriod[c],WavesCteDriftX[c],WavesCte2Kl[c]) << jcsv::Endl();
    }
  }
  //-Saves CSV file with drift correction for debug.
  if(1){
    const string file=AppInfo.GetDirOut()+fun::PrintStr("RelaxZone_id%u_IrregDrift_Correction.csv",Id);
    Log->AddFileInfo(file,"Saves CSV file with drift correction for debug.");
    jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
    //-Graba cabecera.
    scsv << "Timestep [s];Wave;CorrWave;Correction" << jcsv::Endl();
    //-Graba detalle.
    scsv.SetData();
    const double dt=TimeSmooth/10.;
    const double tmax=duration;
    const unsigned nt=min(unsigned(tmax/dt)+2,100000u);//-Se limita a 100000 tiempos
    //Log->Printf("-----> nt:%u TimeSmooth:%f",nt,TimeSmooth);
    tdouble4 datam1=TDouble4(DBL_MAX);
    double lasttime=0;
    for(unsigned ct=0;ct<nt;ct++){
      const double timewave=dt*ct;
      const double corr=CalcIrregDriftXFull(timewave,0);
      const double corrwave=CalcIrregDriftXSimple(SelWave,0);
      if(!ct || corr!=datam1.z || ct+1==nt){
        if(ct>0 && lasttime!=datam1.x){
          scsv << fun::PrintStr("%20.12E;%u;%20.12E;%20.12E",datam1.x+start,unsigned(datam1.y),datam1.z,datam1.w) << jcsv::Endl();
        }
        scsv << fun::PrintStr("%20.12E;%u;%20.12E;%20.12E",timewave+start,SelWave,corrwave,corr) << jcsv::Endl();
        lasttime=timewave;
      }
      datam1=TDouble4(timewave,SelWave,corrwave,corr);
    }
  }
}

//==============================================================================
/// Returns the number of wave in the indicated time.
//==============================================================================
unsigned JRelaxZoneDrift::SelectWave(double timewave){
  if(WavesTini[SelWave]>timewave)SelWave=0;
  while(SelWave+1<WavesSize && WavesTini[SelWave+1]<timewave)SelWave++;
  return(SelWave);
}

//==============================================================================
/// Returns drift correction using the wave selwave in z position.
//==============================================================================
double JRelaxZoneDrift::CalcIrregDriftXSimple(unsigned selwave,double z)const{
  return(WavesCteDriftX[selwave]*cosh(WavesCte2Kl[selwave]*(Depth+z)));
}

//==============================================================================
/// Calculates DriftX_Wave0 and DriftX_Fun to compute drift correction in
/// CalcIrregDriftXFinal().
//==============================================================================
void JRelaxZoneDrift::CalcIrregDriftXInit(double timewave){
  SelectWave(timewave);
  const double twave=timewave-WavesTini[SelWave];
  const double trest=WavesPeriod[SelWave]-twave;
  const byte mode=(SelWave>0 && twave<TimeSmooth? 1: (SelWave+1<WavesSize && trest<TimeSmooth? 2: 0));
  DriftX_Wave0=SelWave+(mode==1? -1: 0);
  if(mode){
    const float t=float((mode==1? twave: -trest)/TimeSmooth);
    DriftX_Fun=(tanh(t*2.5f)/tanh(2.5f)+1)/2;
  }
  else DriftX_Fun=0;
}  

//==============================================================================
/// Returns drift correction according z (SWL==0) using DriftX_Wave0 and DriftX_Fun 
/// calculated in CalcIrregDriftXInit().
//==============================================================================
double JRelaxZoneDrift::CalcIrregDriftXFinal(double z)const{
  double corr=CalcIrregDriftXSimple(DriftX_Wave0,z);
  if(DriftX_Fun){
    const double corr1=CalcIrregDriftXSimple(DriftX_Wave0+1,z);
    corr=corr1*DriftX_Fun+corr*(1.f-DriftX_Fun);
  }
  return(corr);
}

//==============================================================================
/// Returns drift correction according time and z.
//==============================================================================
double JRelaxZoneDrift::CalcIrregDriftXFull(double timewave,double z){
  CalcIrregDriftXInit(timewave);
  return(CalcIrregDriftXFinal(z));
}

//==============================================================================
/// Returns coefficients for drift correction according last call to CalcIrregDriftXInit().
//==============================================================================
void JRelaxZoneDrift::GetIrregDriftXCoefs(float driftcorrection,double &fun,double &ctd,double &ctd2,double &ctd_2,double &ctd2_2)const{
  fun=DriftX_Fun;
  ctd=WavesCteDriftX[DriftX_Wave0]*driftcorrection;
  ctd2=WavesCte2Kl[DriftX_Wave0];
  ctd_2=WavesCteDriftX[DriftX_Wave0+1]*driftcorrection;
  ctd2_2=WavesCte2Kl[DriftX_Wave0+1];
}

////==============================================================================
///// Calculo simple...
////==============================================================================
//double JRelaxZoneDrift::CalcIrregDriftX(double timewave,double z){
//  double corr=0;
//  SelectWave(timewave);
//  const double twave=timewave-WavesTini[SelWave];
//  const double trest=WavesPeriod[SelWave]-twave;
//  const double corr1=CalcIrregDriftXSimple(SelWave,z);
//  if(SelWave>0 && twave<TimeSmooth){
//    const double corr0=CalcIrregDriftXSimple(SelWave-1,z);
//    const float t=float(twave/TimeSmooth);
//    const float f1=(tanh(t*2.5f)/tanh(2.5f)+1)/2;
//    corr=corr1*f1+corr0*(1.f-f1);
//  }
//  else if(SelWave+1<WavesSize && trest<TimeSmooth){
//    const double corr2=CalcIrregDriftXSimple(SelWave+1,z);
//    const float t=float(-trest/TimeSmooth);
//    const float f1=(tanh(t*2.5f)/tanh(2.5f)+1)/2;
//    corr=corr2*f1+corr1*(1.f-f1);
//  }
//  else corr=corr1;
//  return(corr);
//}

////==============================================================================
///// Configures saving drift data.
////==============================================================================
//void JRelaxZoneDrift::ConfigSaveDrift(bool active,double xmin,double xmax,float trefresh){ ->driftpdte
//  SaveDrift=active;
//  Xmin=Xmax=0;
//  TimeRefresh=0;
//  NumTime=0;
//  NextTime=0;
//  NpfBase=NpfDrift=0;
//  delete DriftCsv;  DriftCsv=NULL;
//  if(SaveDrift){
//    Xmin=xmin;
//    Xmax=xmax;
//    TimeRefresh=trefresh;
//    if(TimeRefresh<=0)Run_Exceptioon("TimeRefresh value is invalid.");
//  }
//}

////==============================================================================
///// Saves drift of fluid particles.
////==============================================================================
//void JRelaxZoneDrift::UpdateDriftData(double timestep,unsigned npf){  ->driftpdte
//  if(!NumTime)NpfBase=int(npf);
//  NpfDrift=int(npf)-NpfBase;
//  NumTime++; 
//  NextTime=TimeRefresh*NumTime;
//  if(!DriftCsv){
//    const string file=AppInfo.GetDirOut()+fun::PrintStr("RelaxZone_Drift_id%04u.csv",Id);
//    Log->AddFileInfo(file,"Saves drift of fluid particles.");
//    DriftCsv=new jcsv::JSaveCsv2(file,false,AppInfo.GetCsvSepComa());
//    DriftCsv->SetHead();
//    *DriftCsv << fun::PrintStr("Time [s];Drift;;NpfInitial:;%u",NpfBase) << jcsv::Endl(); 
//    DriftCsv->SetData();
//    *DriftCsv << jcsv::Fmt(jcsv::TpDouble1,"%f");
//  }
//  *DriftCsv << timestep << NpfDrift << jcsv::Endl(); 
//  //if(NpfDrift)Log->Printf("t:%f  drift:%d",timestep,NpfDrift);
//}

////==============================================================================
///// Computes drift on CPU. Counts fluid particles between xmin and xmax.
////==============================================================================
//void JRelaxZoneDrift::ComputeDriftOmp(double timestep,unsigned n,unsigned pini,const tdouble3 *pos,const typecode *code){
//  const int nth=omp_get_max_threads();
//  unsigned count[OMP_MAXTHREADS*OMP_STRIDE];
//  for(int th=0;th<nth;th++)count[th*OMP_STRIDE]=0;
//  //-Starts execution using OpenMP.
//  const int inp=int(n);
//  #pragma omp parallel for schedule (static) if(inp>OMP_LIMIT_COMPUTEMEDIUM)
//  for(int p=0;p<inp;p++){
//    const unsigned p1=pini+unsigned(p);
//    const double px=pos[p1].x;
//    if(Xmin<=px && px<Xmax){
//      const typecode cod=(code? code[p1]: 0);
//      if(!code || (CODE_IsNormal(cod) && CODE_IsFluid(cod))){
//        count[omp_get_thread_num()*OMP_STRIDE]++;
//      }
//    }
//  }
//  //-Calculates final result and updates drift.
//  unsigned nf=count[0];
//  for(int th=1;th<nth;th++)nf+=count[th*OMP_STRIDE];
//  UpdateDriftData(timestep,nf);
//}
//
//#ifdef _WITHGPU
////==============================================================================
///// Computes drift on GPU. Counts fluid particles between xmin and xmax.
////==============================================================================
//void JRelaxZoneDrift::ComputeDriftGpu(double timestep,unsigned n,unsigned pini,const double2 *posxy,const typecode *code){
//  const unsigned nf=curelaxzone::ComputeDrift(n,pini,Xmin,Xmax,posxy,code);
//  UpdateDriftData(timestep,nf);
//}
//#endif
//
//
////==============================================================================
///// Saves drift data in CSV file.
////==============================================================================
//void JRelaxZoneDrift::SaveDriftData(){
//  if(DriftCsv)DriftCsv->SaveData();
//}







