/*
 <DUALSPHYSICS> Copyright (c) 2025 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JChronoObjectsFEA.cpp \brief Implements the class \ref JChronoObjectsFEA.

#ifndef DISABLE_CHRONO

//<vs_chronofea_ini>
#include "JChronoObjectsFEA.h"
#include "JChronoData.h"
#include "DSPHChronoLib.h"
#include "JSpVtkShape.h"
#include "JSpVtkData.h"
#include "FunGeo3d.h"
#include "JAppInfo.h"
#include "JRangeFilter.h"
#include "FunctionsMath.h"
#include "JMatrix4.h"
#include "JBeamPoints.h"
#include "JSphCpu.h"
#include "JDataArrays.h"
#include "JDsFtForcePoints.h"

#ifdef _WITHGPU
  #include "JChronoObjectsFEA_ker.h"
  #include "FunctionsCuda.h"
  #include "JSphGpu_ker.h"
#endif //_WITHGPU

#include <algorithm>
#include <cmath>

#ifndef max
#define max(a,b)            (((a) > (b)) ? (a) : (b))
#endif

#ifndef min
#define min(a,b)            (((a) < (b)) ? (a) : (b))
#endif


//==============================================================================
/// Functions to sort vector by 3D real numbers.
/// Funciones para ordenar vectores por numeros reales 3D.
/// ----------------------------------------------------------------------------
/// \param a      First point.
/// \param b      Second point.
/// \return bool  Indicates if the consition is true
//==============================================================================
inline bool gtreal(tdouble3 a,tdouble3 b){return fun::IsGtEqual(a,b,DBL_EPSILON);}
inline bool ltreal(tdouble3 a,tdouble3 b){return fun::IsLtEqual(a,b,DBL_EPSILON);}

//==============================================================================
/// Returns the index where the given mkbound is allocated.
/// Devuelve el indice donde esta asignado el mkbound dado.
/// ----------------------------------------------------------------------------
/// \param ftobjs   Array of floating data structure.
/// \param ftcount  Number of floating objects.
/// \param mkbound  Identifier of the required floating object.
/// \return ftidx   Index of the array where the given mkbound is allocated.
//==============================================================================
int GetFtDataByMkbound(const StFloatingData* ftobjs
  ,const unsigned ftcount,const unsigned mkbound){
  int ftidx=-1;
  if(ftobjs && ftcount)for(unsigned f=0;f<ftcount && ftidx<0;f++)if(mkbound==ftobjs[f].mkbound)ftidx=f;
  return(ftidx);
}

#ifdef _WITHGPU
//==============================================================================
/// Loads data in the arrays for GPU.
/// Carga datos en los arrays para GPU.
///------------------------------------------------------------------------------
/// \param dst   GPU destination array to load the data.
/// \param src   CPU source array with the data to load.
/// \param size  Number of elements to load.
//==============================================================================
void DataUp(double3* dst,const tdouble3* src,const unsigned size){
  if(size){
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(double3)*size ,cudaMemcpyHostToDevice);
    //if(err!=0)printf("#>DataUp(double3) Failed in cudaMemcpy loading data to Blockp. (err: %d)\n",err);
  }
}

//==============================================================================
/// Loads data in the arrays for GPU.
/// Carga datos en los arrays para GPU.
///------------------------------------------------------------------------------
/// \param dst   GPU destination array to load the data.
/// \param src   CPU source array with the data to load.
/// \param size  Number of elements to load.
//==============================================================================
void DataUp(unsigned* dst,const unsigned* src,const unsigned size){
  if(size){
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(unsigned)*size ,cudaMemcpyHostToDevice);
    //if(err!=0)printf("#>DataUp(unsigned) Failed in cudaMemcpy loading data to dst. (err: %d)\n",err);
  }
}

//==============================================================================
/// Downloads data in the arrays for GPU.
/// Descarga datos en los arrays para GPU.
///------------------------------------------------------------------------------
/// \param dst   CPU destination array to download the data.
/// \param src   GPU source array with the data to load.
/// \param size  Number of elements to load.
//==============================================================================
void DataDown(float3* dst,const float3* src,const unsigned size){
  if(size){
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(float3)*size ,cudaMemcpyDeviceToHost);
    //if(err!=0)printf("#>DataDown(float3) Fallo en cudaMemcpy downloading data to dst. (err: %d)\n",err);
  }
}

//==============================================================================
/// Downloads data in the arrays for GPU.
/// Descarga datos en los arrays para GPU.
///------------------------------------------------------------------------------
/// \param dst   CPU destination array to download the data.
/// \param src   GPU source array with the data to load.
/// \param size  Number of elements to load.
//==============================================================================
void DataDown(float4* dst,const float4* src,const unsigned size){
  if(size){
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(float4)*size ,cudaMemcpyDeviceToHost);
    //if(err!=0)printf("#>DataDown(float4) Fallo en cudaMemcpy downloading data to dst. (err: %d)\n",err);
  }
}
#endif //_WITHGPU

//-Defines the static members.
//-Define los miembros static.
JChronoData* JChronoObjectsFEA::ChronoDataXml;

//##############################################################################
//# JChronoObjectsFEA
//##############################################################################
/// \brief Manages a set of JChronoObjectFEA

//==============================================================================
/// Constructor
/// ----------------------------------------------------------------------------
/// \param sxml           Manage the XML document using library TinyXML.
/// \param place          Starting tag to read the configuration in the XML.
/// \param dp             The distance between particles.
/// \param mkinfo         Manages the info of particles according Mk.
/// \param simulate2d     Indicates if the simulation is in 2-Dimension.
/// \param cpu            Indicates if the simulation is executed only on CPU.
/// \param chronodataxml  Pointer to Chrono data loaded from XML.
//==============================================================================
JChronoObjectsFEA::JChronoObjectsFEA(const JXml* sxml,const std::string& place
  ,bool cpu,bool simulate2D,double dp,unsigned casenfixed,const JSphMk* mkinfo
  ,JChronoData* chronodataxml,tfloat3 g)
  :Log(AppInfo.LogPtr()),Cpu(cpu),Simulate2D(simulate2D),Dp(dp),CaseNfixed(casenfixed)
  ,MkInfo(mkinfo),Gravity(g)
{
  //if(!simulate2D)Run_Exceptioon("3D-Simulations are disabled using FEA since it does not work properly.");
  ClassName="JChronoObjectsFEA";
  Reset();
  ChronoDataXml=chronodataxml;
  LoadXml(sxml,place);
}

//==============================================================================
/// Destructor
//==============================================================================
JChronoObjectsFEA::~JChronoObjectsFEA(){
  for(unsigned c=0;c<ChObjFeaCount;c++)delete ChFeaList[c];
  Reset();
}

//==============================================================================
/// Initialisation of variables.
/// Inicializacion de variables.
//==============================================================================
void JChronoObjectsFEA::Reset(){
  ChObjFeaCount=0;
  ChFeaList.clear();
  ChronoDataXml=NULL;
}

//==============================================================================
/// Loads data from XML file.
/// Carga datos del fichero XML.
///-------------------------------------------------------------------------------
/// \param sxml   Manage the XML document using library TinyXML.
/// \param place  Starting tag to read the configuration in the XML.
//==============================================================================
void JChronoObjectsFEA::LoadXml(const JXml* sxml,const std::string& place){
  TiXmlNode* node=sxml->GetNodeSimple(place,true);
  if(!node)Run_Exceptioon(std::string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node))ReadXml(sxml,node->ToElement());
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
/// Lee la lista de condiciones iniciales en el XML.
///------------------------------------------------------------------------------
/// \param sxml  Manage the XML document using library TinyXML.
/// \param lis   Element from library TinyXML which contains information about a XML tag.
//==============================================================================
void JChronoObjectsFEA::ReadXml(const JXml* sxml,TiXmlElement* lis){
  //-Loads list of configfea.
  //-Carga la lista de configfea.

  //-Checks valid options in <chrono><configfea>.
  sxml->CheckElementNames(lis,true,"*floating savedata savevtk savevtk_nodes savevtk_geo savevtknodes savevtkgeo");
  //-Loads general configuration.
  StSaveData sdata;
  sdata.dtout=sxml->ReadElementFloat(lis,"savedata","value",true,-1.f); 
  const bool savedata=(sdata.dtout>=0); 
  const std::string savevtknodesele=(sxml->ExistsElement(lis,"savevtk_nodes")? "savevtk_nodes": "savevtknodes");
  const std::string savevtkgeoele  =(sxml->ExistsElement(lis,"savevtk_geo"  )? "savevtk_geo"  : "savevtkgeo");
  const bool savevtk=sxml->ReadElementBool(lis,"savevtk","value",true,false);
  const bool savevtknodes=sxml->ReadElementBool(lis,savevtknodesele,"value",true,savevtk);
  const bool savevtkgeo=sxml->ReadElementBool(lis,savevtkgeoele,"value",true,savevtk);
  //-Loads list of configfea.
  if(savedata){
    TiXmlElement* sdele=lis->FirstChildElement("savedata");
    sxml->CheckElementNames(sdele,true,"start finish precision");
    if(sxml->ExistsElement(sdele,"start") )   sdata.start    =sxml->ReadElementFloat(sdele,"start" ,"value",true,0);
    if(sxml->ExistsElement(sdele,"finish"))   sdata.finish   =sxml->ReadElementFloat(sdele,"finish","value",true,-1.f);
    if(sxml->ExistsElement(sdele,"precision"))sdata.precision=sxml->ReadElementUnsigned(sdele,"precision","value",true,6);
  }
 
  //-Loads list of configfea.
  TiXmlElement* ele=lis->FirstChildElement("floating");
  while(ele){
    //-Read the mode. | Lee el modo.
    bool dg=(sxml->GetAttributeBool(ele,"debug",true,false));
    //-Enable/Disable the use of Chrono. | Habilita/Deshabilita el uso de Chrono.
    bool usech=(sxml->GetAttributeBool(ele,"usechrono",true,true));  
    //-Read the mkbound values. | Lee los valores de mkbound.
    std::vector<unsigned> mkbounds;
    JRangeFilter rg(sxml->GetAttributeStr(ele,"mkbound"));
    rg.GetValues(mkbounds);
    const unsigned nmkbounds=unsigned(mkbounds.size());
    for(unsigned cmk=0;cmk<nmkbounds;cmk++){
      const word mkbound=word(mkbounds[cmk]);
      //-Check if exists. | Comprueba si existe.
      const JChBody* body=ChronoDataXml->GetBodyByMk(mkbound);
      if(!body->GetUseFEA())Run_Exceptioon(fun::PrintStr("The FEA body (mkbound=%u) is missing. Check if it was created using <feafloating>.",mkbound));
      //-Creates each FEA object. |Crea cada objeto FEA.
      JChronoObjectFEA* chronofea=new JChronoObjectFEA(sxml,ele,mkbound,Cpu,Simulate2D
       ,Dp,CaseNfixed,Gravity,savedata,savevtknodes,savevtkgeo,sdata,"fea_data",usech,dg);	//-Create the object to manage the particles. | Crea el objeto para gestionar las particulas.
      ChFeaList.push_back(chronofea);	//-Add to the vector. | Agrega al vector.
    }
    ele=ele->NextSiblingElement();
  }
  ChObjFeaCount=(unsigned)ChFeaList.size();
  if(!ChObjFeaCount)Run_Exceptioon("There are no \'configfea\'");
}

//==============================================================================
/// Configures the particles of each JChronoObjectFEA object. 
/// Configura las particulas de cada objeto JChronoObjectFEA.
///------------------------------------------------------------------------------
/// \param np       Number of particles in the domain. 
/// \param idp      Array of particle ids.
/// \param code     Array of particle codes.
/// \param pos      Array of particle positions.
/// \param boundnor Array of Normal (x,y,z) pointing from boundary particles to ghost nodes.
//==============================================================================
void JChronoObjectsFEA::ConfigDomain(const unsigned np,const unsigned* idp
  ,const typecode* code,const tdouble3* pos,const tfloat3* boundnor)
{
  for(unsigned c=0;c<ChObjFeaCount;c++){
    const word mkbound=ChFeaList[c]->GetMkBound();
    const unsigned idb=MkInfo->GetMkBlockByMkBound(mkbound);	//Get id for the block with the same mkbound
    if(idb>=MkInfo->Size())Run_Exceptioon(fun::PrintStr("Object with mkbound=%u was not created in \'<mainlist>\'.",mkbound));
    const JSphMkBlock* mkblock=MkInfo->Mkblock(idb);
    ChFeaList[c]->ConfigDomain(mkblock,np,idp,code,pos,boundnor);
  }
}

//==============================================================================
/// Initialisation of parametres of each JChronoObjectFEA object.
/// Inicializacion de los parametrosde cada objeto JChronoObjectFEA.
///------------------------------------------------------------------------------
/// \param ftobjs     Array of structures with the floating object information.
/// \param ftcount    Number of floating bodies. 
/// \param casnpb     Number of particles of the boundary block.
/// \param chronolib  Pointer to the interface between DualSPHysics and Chrono.
/// \param timemax    Time of simulation.
//==============================================================================
void JChronoObjectsFEA::Init(const StFloatingData* ftobjs,const unsigned ftcount
  ,const unsigned casnpb,DSPHChronoLib* chronolib,const double timemax){
  for(unsigned c=0;c<ChObjFeaCount;c++){
    JChronoObjectFEA* objfea=ChFeaList[c];
    const word mkbound=objfea->GetMkBound();
    //-Get floating data.
    //-Coge los datos del floating.
    const int ftidx=GetFtDataByMkbound(ftobjs,ftcount,mkbound);
    if(ftidx<0 || ftidx>=(int)ftcount)Run_Exceptioon(fun::PrintStr("Floating object is missing (mkbound=%u).",mkbound));
    StFloatingData ftobj=ftobjs[ftidx];
    objfea->Init(chronolib,timemax,MkInfo,ftobj,ftidx,casnpb);
  }
}

//==============================================================================
/// Stores the stress of each each JChronoObjectFEA object.
/// Almacena el estres de cada objeto JChronoObjectFEA.
///------------------------------------------------------------------------------
/// \param np      Number of particles in the domain. 
/// \param idp     Array of particle ids.
/// \param pos     Array of particle positions.
/// \param stress  Array of particle stress.
//==============================================================================
void JChronoObjectsFEA::GetStress(const unsigned np,const unsigned* idp
  ,const tdouble3* pos,double* stress){
  for(unsigned c=0;c<ChObjFeaCount;c++)
    ChFeaList[c]->GetStress(np,idp,pos,stress);
}

//==============================================================================
/// Applies forces to each JChronoObjectFEA object. 
/// Aplica fuerzas a cada objeto JChronoObjectsFEA.
///------------------------------------------------------------------------------
/// \param acec      Array of accelerations.
/// \param ridpmot   Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param timestep  The current time of the simulation.
//==============================================================================
void JChronoObjectsFEA::ComputeForcesCpu(const tfloat3* acec,const unsigned* ridpmot
  ,JDsFtForcePoints* ftpoints,const double timestep){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->ComputeForcesCpu(acec,ridpmot,ftpoints,timestep);
}

//==============================================================================
/// Assigns mooring force points to FEA nodes.
/// Asigna los puntos de fuerza de amarre a nodos FEA.
//==============================================================================
void JChronoObjectsFEA::ConfigMooringForcePoints(JDsFtForcePoints* ftpoints){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->ConfigMooringForcePoints(ftpoints);
}

//==============================================================================
/// Updates mooring force points with their assigned FEA node position and velocity.
/// Actualiza los puntos de amarre con posicion y velocidad del nodo FEA asignado.
//==============================================================================
void JChronoObjectsFEA::SyncMooringForcePoints(JDsFtForcePoints* ftpoints){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->SyncMooringForcePoints(ftpoints);
}

#ifdef _WITHGPU
//==============================================================================
/// Applies forces to each JChronoObjectFEA object. 
/// Aplica fuerzas a cada objeto JChronoObjectsFEA.
///------------------------------------------------------------------------------
/// \param aceg        Array of accelerations.
/// \param ridpmotg    Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param timestep    The current time of the simulation.
//==============================================================================
void JChronoObjectsFEA::ComputeForcesGpu(const float3* aceg,const unsigned* ridpmotg
  ,JDsFtForcePoints* ftpoints,const double timestep){
  //-Apply forces to each beam.
  //-Aplica fuerzas a cada viga.
  for(unsigned c=0;c<ChObjFeaCount;c++){
    JChronoObjectFEA* objfea=ChFeaList[c];
    objfea->ComputeForcesGpu(aceg,ridpmotg,ftpoints,timestep);
  }
}
#endif //_WITHGPU

//==============================================================================
/// Computes the motion for each JChronoObjectFEA object on CPU.
//==============================================================================
void JChronoObjectsFEA::RunMotionCpu(double dt,const JSphCpu* sphcpu
  ,const unsigned* ridpmot,const unsigned* idp,tdouble3* pos
  ,unsigned* dcell,tfloat4* velrho,typecode* code
  ,tfloat3* boundnor,unsigned nstep,double timestep)
{
  for(unsigned c=0;c<ChObjFeaCount;c++)
    ChFeaList[c]->RunMotionCpu(dt,sphcpu,ridpmot,idp,pos,dcell,velrho,code,boundnor,nstep,timestep);
}

#ifdef _WITHGPU
//==============================================================================
/// Computes the motion for each JChronoObjectFEA object on GPU.
//==============================================================================
void JChronoObjectsFEA::RunMotionGpu(bool periactive,double dt,const unsigned* ridpmot
  ,const unsigned* idp,double2* posxy,double* posz,unsigned* dcell,float4* velrho,typecode* code
  ,float3* boundnor,unsigned nstep,double timestep)
{
  for(unsigned c=0;c<ChObjFeaCount;c++)
    ChFeaList[c]->RunMotionGpu(periactive,dt,ridpmot,idp,posxy,posz,dcell,velrho,code,boundnor,nstep,timestep);
}
#endif

//==============================================================================
/// Saves special data for each PART.
/// Guarda datos especiales para cada PART.
///------------------------------------------------------------------------------
/// \param part  Next part to save.
//==============================================================================
void JChronoObjectsFEA::SavePart(unsigned part){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->SavePart(part);
}

//==============================================================================
/// Returns true if there is some FEA object with the given mkbound. 
/// Retorna true si hay algun objeto FEA con el mkbound dado.
///------------------------------------------------------------------------------
/// \param mkbound  The mkbound to search.
/// \return usefea  True if the required mkbound uses FEA.
//==============================================================================
bool JChronoObjectsFEA::UseFea(const word mkbound)const{
  bool usefea=false;
  for(unsigned c=0;c<ChObjFeaCount && !usefea;c++)if(mkbound==ChFeaList[c]->GetMkBound())usefea=true;
  return (usefea);
}

//==============================================================================
/// Shows FEA configuration using Log.
/// Muestra la configuracion FEA usando Log.
//==============================================================================
void JChronoObjectsFEA::VisuConfig(std::string txhead,std::string txfoot)const{
  if(!txhead.empty())Log->Print(txhead);
  Log->Printf("  FEA objects...: %u",ChObjFeaCount);
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->VisuConfig();
  if(!txfoot.empty())Log->Print(txfoot);
}

//##############################################################################
//# JChronoObjectFEA
//##############################################################################
/// \brief Manages the particles of a Chrono FEA Object  

//==============================================================================
/// Constructor
/// ----------------------------------------------------------------------------
/// \param sxml        Manage the XML document using library TinyXML.
/// \param lis         Starting tag to read the configuration in the XML.
/// \param mkbound     Initial distance between particles.
/// \param dp          Manages the info of particles according Mk.
/// \param simulate2d  Indicates if the simulation is in 2-Dimension.
/// \param savecsv     Indicates if the data is saved in a CSV file.
/// \param savevtknodes    Indicates if the node VTK files are generated.
/// \param savevtkgeometry Indicates if the geometry VTK files are generated.
/// \param cpu         Indicates if the simulation is executed only on CPU.
/// \param debug       Indicates if the debug mode is enabled to show extra info.
//==============================================================================
JChronoObjectFEA::JChronoObjectFEA(const JXml* sxml,TiXmlElement* lis
  ,word mkbound,bool cpu,bool simulate2d,double dp,unsigned casenfixed
  ,tfloat3 g,bool savecsv,bool savevtknodes,bool savevtkgeometry,const StSaveData &sdata
  ,std::string path,bool usechrono,bool debug)
  :Log(AppInfo.LogPtr()),Mkbound(mkbound),Cpu(cpu),Dp(dp),Simulate2D(simulate2d)
  ,CaseNfixed(casenfixed),Gravity(g),SvCsv(savecsv),SvVtkNodes(savevtknodes)
  ,SvVtkGeometry(savevtkgeometry)
  ,DataDir(path),UseChrono(usechrono),Debug(debug)
{
  LinearForce=NULL;  LinearLoad=NULL;

  InitPos=NULL;     InitBoundNor=NULL; DebugInitPos=NULL;
  PartNodNum=NULL;  PartNodPos=NULL;   PartNodNor=NULL; PartRelPos=NULL;
#ifdef _WITHGPU
  PartNodNumg=NULL; PartNodPosg=NULL;  PartNodNorg=NULL;
#endif
  NodVec1=NULL;     NodVec2=NULL; NodInitPos=NULL;
#ifdef _WITHGPU
  CpyPosxy=NULL;    CpyPosz=NULL;     CpyBoundNor=NULL;
  CpyPosxyg=NULL;   CpyPoszg=NULL;    CpyBoundNorg=NULL;
#endif

  Idp=NULL;         //-Arrays for particles.
  BlockPos=NULL;    Blockp=NULL; //-Arrays for Blocks.
  MooringPtCount=0; MooringPtNode=NULL; MooringPtOffset=NULL;
#ifdef _WITHGPU

  Blockpg=NULL;                 //-Arrays for Blocks GPU.
#endif // _WITHGPU
  Reset();
  ClassName="JChronoObjectFEA";
  Mkbtxt=fun::PrintStr("(mkbound=%u)",Mkbound);
  if(SvCsv)SetSaveData(sdata);
  ReadXml(sxml,lis);
}

//==============================================================================
/// Destructor
//==============================================================================
JChronoObjectFEA::~JChronoObjectFEA(){
  FreeMemory();
}

//==============================================================================
/// Initialisation of variables.
/// Inicializacion de variables.
//==============================================================================
void JChronoObjectFEA::Reset(){
  ComputeStress=false;

  FreeMemory();
  Radius=0;
  NodeCount=BlockCount=0;

  Mk=0;
  Code=0;
  Count=IdBegin=0;

  BeamWidth=0;
  Yref=0;

  FromSph=true;
  UseExtForce=false;
  UseExtLoad=false;
  UseLinLoads=false;
  UseGravity=Backward=false;

  FileName="";
  LinearVelini=AngularVelini=UniVec=TDouble3(0);
  DtOut=0;   Precision=6;
  Length=0;  SegLen=0; BeamLen=0;
  Code=0;    FtIdx=-1;  //ForceCount=0;
  Massp=0;

  BodyFEA=NULL;  
  LinearForce=NULL;
  LinearLoad=NULL;

  Pa0=Pb0=TDouble3(DBL_MAX);
}

//==============================================================================
/// Frees array and pointer memory.
/// Libera la memoria de arrays y punteros.
//==============================================================================
void JChronoObjectFEA::FreeMemory(){
  delete LinearForce; LinearForce=NULL;
  delete LinearLoad;  LinearLoad=NULL;

  //-Temporary arrays for initialisation.
  delete[] InitPos;      InitPos     =NULL;
  delete[] InitBoundNor; InitBoundNor=NULL;
  delete[] DebugInitPos; DebugInitPos=NULL;

  //-Particle data accoring to beam element.
  delete[] PartNodNum; PartNodNum=NULL;
  delete[] PartNodPos; PartNodPos=NULL;
  delete[] PartNodNor; PartNodNor=NULL;
  delete[] PartRelPos; PartRelPos=NULL;
#ifdef _WITHGPU
  if(!Cpu){
    if(PartNodNumg)cudaFree(PartNodNumg); PartNodNumg=NULL; 
    if(PartNodPosg)cudaFree(PartNodPosg); PartNodPosg=NULL; 
    if(PartNodNorg)cudaFree(PartNodNorg); PartNodNorg=NULL; 
  }
#endif

  //-Auxiliary memory for nodes. 
  delete[] NodVec1;    NodVec1=NULL;
  delete[] NodVec2;    NodVec2=NULL;
  delete[] NodInitPos; NodInitPos=NULL;

#ifdef _WITHGPU
  //-Auxiliary CPU memory to GPU transfer. 
  delete[] CpyPosxy;    CpyPosxy=NULL;
  delete[] CpyPosz;     CpyPosz=NULL;
  delete[] CpyBoundNor; CpyBoundNor=NULL;
  //-Auxiliary GPU memory to GPU transfer. 
  if(!Cpu){
    if(CpyPosxyg   )cudaFree(CpyPosxyg);    CpyPosxyg=NULL; 
    if(CpyPoszg    )cudaFree(CpyPoszg);     CpyPoszg=NULL; 
    if(CpyBoundNorg)cudaFree(CpyBoundNorg); CpyBoundNorg=NULL; 
  }
#endif

  //-Arrays for particles
  delete[] Idp; Idp=NULL;

  //-Arrays for blocks
  delete[] BlockPos;  BlockPos=NULL;
  delete[] Blockp;    Blockp  =NULL;

  FreeMooringForcePoints();

  //-Arrays for GPU
#ifdef _WITHGPU
  if(Blockpg)cudaFree(Blockpg); Blockpg=NULL; 
#endif // _WITHGPU
}


//==============================================================================
/// Frees mooring point to FEA node mapping.
/// Libera la asignacion de puntos de amarre a nodos FEA.
//==============================================================================
void JChronoObjectFEA::FreeMooringForcePoints(){
  delete[] MooringPtNode; MooringPtNode=NULL;
  delete[] MooringPtOffset; MooringPtOffset=NULL;
  MooringPtCount=0;
}

//==============================================================================
/// Allocate memory for particle arrays. 
/// Reserva memoria para los arrays de particulas.
/// ----------------------------------------------------------------------------
/// \param usenormals    Indicates if it is using normals.
//==============================================================================
void JChronoObjectFEA::AllocateParticleArray(bool usenormals){
  if(Count && Np){
    try{
      //-Temporary arrays for initialisation.
      InitPos=new tdouble3[Count];
      if(usenormals)InitBoundNor=new tfloat3[Count];
      if(Debug)DebugInitPos=new tdouble3[Count];

      //-Particle data accoring to beam element.
      PartNodNum=new unsigned[Count];
      PartNodPos=new tfloat3 [Count];
      PartRelPos=new tfloat3 [Count];
      if(usenormals)PartNodNor=new tfloat3[Count];

      #ifdef _WITHGPU
      if(!Cpu){
        fcuda::Malloc(&PartNodNumg,Count);
        fcuda::Malloc(&PartNodPosg,Count);
        if(usenormals)fcuda::Malloc(&PartNodNorg,Count);
      }
      #endif

      Idp   =new unsigned[Count];
      Blockp=new unsigned[Count];
    }
    catch(const std::bad_alloc){ 
      Run_Exceptioon(fun::PrintStr("Could not allocate the requested memory beam particles.")); 
    }
    memset(Idp   ,0,sizeof(unsigned)*Count);
    memset(Blockp,0,sizeof(unsigned)*Count);
  }
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
/// Lee la lista de condiciones iniciales en el XML.
///------------------------------------------------------------------------------
/// \param sxml  Manage the XML document using library TinyXML.
/// \param lis   Element from library TinyXML which contains information about a XML tag.
//==============================================================================
void JChronoObjectFEA::ReadXml(const JXml* sxml,TiXmlElement* lis){
  sxml->CheckElementNames(lis,true,"loadforces loadloads linearloads linearvelini angularvelini");
  //-Forces from file.
  //-Fuerzas desde fichero.
  if(sxml->ExistsElement(lis,"loadforces")){
    TiXmlElement* ele=lis->FirstChildElement("loadforces");
    UseExtForce=true;
    FileName=sxml->GetAttributeStr(ele,"file");
    FromSph =!(sxml->GetAttributeBool(ele,"onlyfile",true,false));
    if(FileName.empty()) Run_ExceptioonFile(fun::PrintStr("File name cannot be empty."),sxml->ErrGetFileRow(ele)); 
  }
  if(sxml->ExistsElement(lis,"loadloads")){
    TiXmlElement* ele=lis->FirstChildElement("loadloads");
    UseExtLoad=true;
    FileName=sxml->GetAttributeStr(ele,"file");
    FromSph =!(sxml->GetAttributeBool(ele,"onlyfile",true,false));
    if(FileName.empty()) Run_ExceptioonFile(fun::PrintStr("File name cannot be empty."),sxml->ErrGetFileRow(ele)); 
  }
  //-Linear loads.
  //-Cargas lineales.
  {
    UseLinLoads=sxml->ReadElementBool(lis,"linearloads" ,"value",true,false);
    if(UseExtLoad)UseLinLoads=true;
  }

  //-Initial linear and angular velocities.
  //-Velocidades lineales y angulares iniciales.
  {
    LinearVelini =sxml->ReadElementDouble3(lis,(sxml->ExistsElement(lis,"linearvelini" )? "linearvelini" : "velini"  ),true);
    AngularVelini=sxml->ReadElementDouble3(lis,(sxml->ExistsElement(lis,"angularvelini")? "angularvelini": "omegaini"),true);
  }
  //-Configures DPSHChronoLib with the initial data.
  //-Configura DPSHChronoLib con los datos iniciales.
  ConfigChronoLib();
}


//==============================================================================
/// Sets initial data for FEA objects in DSPHChronoLib.
/// Establece datos iniciales para los objetos FEA en DSPHChronoLib.
//==============================================================================
void JChronoObjectFEA::ConfigChronoLib(){
  JChronoData* chronodataxml=JChronoObjectsFEA::GetChronoData();
  if(!chronodataxml)Run_Exceptioon(fun::PrintStr("Chrono data is missing %s.",Mkbtxt.c_str()));
  JChBodyFEA* body=(JChBodyFEA* )chronodataxml->GetBodyByMk(Mkbound);
  if(!body)Run_Exceptioon(fun::PrintStr("Body is missing %s.",Mkbtxt.c_str()));
  //-Update properties.
  //-Actualiza propiedades.
  body->SetUseLinLoads(UseLinLoads);
  //-Set initial conditions.
  //-Establece las condiciones iniciales.
  if(LinearVelini!=TDouble3(0) || AngularVelini!=TDouble3(0)) body->SetVelIni(ToTFloat3(LinearVelini),ToTFloat3(AngularVelini));
}

//==============================================================================
/// Allocate memory for block arrays. 
/// Reserva memoria para los arrays de bloques.
//==============================================================================
void JChronoObjectFEA::AllocateBlockArray(){
  if(BlockCount){
    try{
      BlockPos=new tdouble3[BlockCount];
    }
    catch(const std::bad_alloc){ Run_Exceptioon(fun::PrintStr("Could not allocate the requested memory.")); }
    memset(BlockPos,0,sizeof(tdouble3)*BlockCount);
  }
}

#ifdef _WITHGPU
//==============================================================================
/// Allocate memory for the point arrays for GPU. 
/// Reserva memoria para los arrays de puntos para GPU.
///------------------------------------------------------------------------------
/// \param resize  Indicates the arrays with information for the beams changed.
//==============================================================================
void JChronoObjectFEA::AllocateArrayGpu(bool resize){
  if(Count && resize){
    if(Blockpg) cudaFree(Blockpg);
    cudaMalloc((void **)&Blockpg,sizeof(unsigned)*Count);
  }
}
#endif //_WITHGPU

//==============================================================================
/// Configuaration of body particles.
/// Configuracion de las particulas del cuerpo
///------------------------------------------------------------------------------
/// \param mkblock      Info of each block of particles for the object FEA.
/// \param np           Number of particles in the domain. 
/// \param idp          Array of particle ids.
/// \param code         Array of particle codes.
/// \param pos          Array of particle positions.
/// \param boundnor  Array of Normal (x,y,z) pointing from boundary particles to ghost nodes.
//==============================================================================
void JChronoObjectFEA::ConfigDomain(const JSphMkBlock* mkblock,const unsigned np
  ,const unsigned* idp,const typecode* code,const tdouble3* pos
  ,const tfloat3* boundnor)
{
  const bool usenormals=(boundnor!=NULL);
  //-Initialisation of variables.
  Mk=mkblock->Mk;
  Code=mkblock->Code;
  Count=mkblock->Count;
  IdBegin=mkblock->Begin;
  Np=np; 
  //-Allocate memory. Needed after Count initialisation.
  //-Reserva memoria. Necesario despues de la inicializacion de Count.
  AllocateParticleArray(usenormals); 
#ifdef _WITHGPU
  AllocateArrayGpu(true);
#endif //_WITHGPU

  //-Store the ids and positions of each particle that compose the body.
  //-Almacena los ids y posiciones de cada particula que compone el cuerpo.
  const int pini =int(IdBegin);
  const int count=int(IdBegin+Count);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(count>OMP_LIMIT_COMPUTEMEDIUM)
  #endif
  for(int p=pini;p<count;p++){
    const unsigned pp=p-IdBegin;
    if(p!=idp[p])Run_Exceptioon("Beam particles are not sorted by Idp.");
    InitPos[pp]=pos[p];
    if(DebugInitPos)DebugInitPos[pp]=pos[p];
    Idp    [pp]=idp[p];
    if(usenormals)InitBoundNor[pp]=boundnor[p];
  }
}

//==============================================================================
/// Initialisation of parametres of the ChronoFEA object.
/// Inicializacion de los parametros del objeto ChronoFEA.
///------------------------------------------------------------------------------
/// \param chronolib  Pointer to the interface between DualSPHysics and Chrono.
/// \param timemax    Time of simulation.
/// \param mkinfo     Manages the info of particles according Mk.
/// \param ftobj      Structure with the floating object information.
/// \param ftidx      Index of the floating body in the array of StFloatingData.
/// \param casnpb     Number of particles of the boundary block.
//==============================================================================
void JChronoObjectFEA::Init(DSPHChronoLib* chronolib,const double timemax
  ,const JSphMk* mkinfo,const StFloatingData ftobj,const unsigned ftidx
  ,const unsigned casnpb){
  //-Reads the floating data. 
  //-Lee los datos del floating.
  Massp=ftobj.massp;
  FtIdx=ftidx;
  //-Reads the input data. 
  //-Lee los datos de entrada.
  const JChronoData* chdata=chronolib->GetChronoData();
  BodyFEA=(JChBodyFEA*)chdata->GetBodyByMk(Mkbound);
  if(!BodyFEA)Run_Exceptioon(fun::PrintStr("BodyFEA is missing %s.",Mkbtxt.c_str()));
  BodyFEA->SetFixed(!UseChrono);
  //UseGravity=BodyFEA->GetUseGravity();

  //-Enables the stress calculation for 2D and 3D beams.
  ComputeStress=true;

  Pa0=BodyFEA->GetNodeA().GetPos();
  Pb0=BodyFEA->GetNodeB().GetPos();
  UniVec=fgeo::VecUnitary(Pb0-Pa0); //-Vector of direction normalized. | Vector de direccion normalizado.
  if(Simulate2D && fun::IsEqual(Pa0.y,Pb0.y,DBL_EPSILON))Yref=Pa0.y; //- Y reference for 2D cases

  //const tdouble3 fp=BodyFEA->GetFirstPos()*UniVec;
  //const tdouble3 lp=BodyFEA->GetLastPos ()*UniVec;
  //Backward=(fp>=lp);
  
  //-Gets the parameters of the beam. 
  //-Obtiene los parametros de la viga.
  NodeCount=BodyFEA->GetNodeCount();
  BlockCount=UseLinLoads?NodeCount:NodeCount+1;
  SegLen=std::abs(fgeo::PointsDist(Pa0,Pb0)/(NodeCount-1));
  BeamLen=std::abs(fgeo::PointsDist(Pa0,Pb0));

  //-Checks data. 
  //-Comprueba datos.
  if(Simulate2D && fun::IsEqual(UniVec,TDouble3(0,1,0),DBL_EPSILON))
    Run_Exceptioon(fun::PrintStr("The axial direction of the beam in Y-direction is not allowed in 2D simulations."));
  if(!NodeCount) Run_Exceptioon(fun::PrintStr("Number of nodes of the BodyFEA cannot be 0 %s." ,Mkbtxt.c_str()));
  if(!BlockCount)Run_Exceptioon(fun::PrintStr("Number of blocks of the BodyFEA cannot be 0 %s.",Mkbtxt.c_str()));
  if(!SegLen)    Run_Exceptioon(fun::PrintStr("The length of each segment cannot be 0 [m] %s." ,Mkbtxt.c_str()));
  if(!BeamLen)   Run_Exceptioon(fun::PrintStr("The length of the beam cannot be 0 [m] %s." ,Mkbtxt.c_str()));
  if(!UseChrono) Log->PrintfWarning("This message is a notice: The use of Chrono is disabled for %s",Mkbtxt.c_str());
  
  //-Creates and configures the blocks to calculate forces and assign particle to each them. 
  //-Crea y configura los bloques para calcular fuerzas y asigna particulas a cada uno de ellos.
  ConfigBlocks();
  #ifdef _WITHGPU
  if(!Cpu)DataUp(Blockpg,Blockp,Count);
  #endif

  //-Initial configutration starting from initial particle data.
  const bool usenormals=(PartNodNor!=NULL);
  //-Defines position and normals of particles according to the beam.
  const tdouble3* nodpos=BodyFEA->GetPosArray();
  JBeamPoints::ComputePartDataNode(NodeCount,nodpos
    ,Count,InitPos,InitBoundNor,PartNodNum,PartNodPos,PartNodNor,Simulate2D);
  if(ComputeStress)JBeamPoints::ComputePartRelPos(NodeCount,nodpos,Count,PartNodNum,InitPos,PartRelPos,Simulate2D);
  //-Free memory for initial particle data.
  delete[] InitPos;      InitPos=NULL;
  delete[] InitBoundNor; InitBoundNor=NULL;

  //-Copy particle data on GPU memory.
  #ifdef _WITHGPU
  if(!Cpu){
    cudaMemcpy(PartNodNumg,PartNodNum,sizeof(unsigned)*Count,cudaMemcpyHostToDevice);
    cudaMemcpy(PartNodPosg,PartNodPos,sizeof(float3)*Count,cudaMemcpyHostToDevice);
    if(PartNodNor)cudaMemcpy(PartNodNorg,PartNodNor,sizeof(float3)*Count,cudaMemcpyHostToDevice);
  }
  #endif
  //-Computes width of beam for visualisation.
  float pmin=PartNodPos[0].x,pmax=PartNodPos[0].x;
  for(unsigned p=0;p<Count;p++){
    const tfloat3 ps=PartNodPos[p];
    pmin=min(pmin,ps.x);
    pmax=max(pmax,ps.x);
  }
  BeamWidth=pmax-pmin;
  //-Allocates auxiliary memory for nodes.
  NodVec1=new tdouble3[NodeCount];
  NodVec2=new tdouble3[NodeCount];
  NodInitPos=new tdouble3[NodeCount];
  memcpy(NodInitPos,nodpos,sizeof(tdouble3)*NodeCount);
  if(SvCsv && Debug)SaveDebugCompareCsv(0,0,0);
  //-Allocates auxiliary memory for GPU transfer.
  #ifdef _WITHGPU
  if(!Cpu){
    CpyPosxy   =new tdouble2[Count];
    CpyPosz    =new double  [Count];
    if(usenormals)CpyBoundNor=new tfloat3 [Count];
    fcuda::Malloc(&CpyPosxyg,Count);
    fcuda::Malloc(&CpyPoszg ,Count);
    if(usenormals)fcuda::Malloc(&CpyBoundNorg,Count);
  }
  #endif
  //-Saves VTK with initial configuration of beam.
  if(SvVtkGeometry){
    Log->AddFileInfo("CfgFea_mkbound_??.vtk","Saves VTK file with initial FEA beam geometry.");
    SaveVtkBeam(fun::PrintStr("CfgFea__mkbound_%02d",Mkbound));
  }

  //-Configure the way to apply the forces.
  //-Configura la manera de aplicar las fuerzas.
  if(UseExtForce){
    LinearForce=new JLinearValue(FileName,NodeCount*3); 
    LinearForce->LoadFile(FileName);
  }
  if(UseExtLoad){
    LinearLoad=new JLinearValue(FileName,(NodeCount-1)*3); 
    LinearLoad->LoadFile(FileName);
  }
   if(!UseExtForce  && !UseExtLoad && !FromSph) Run_Exceptioon(fun::PrintStr("No method was found to apply forces %s.",Mkbtxt.c_str()));

}

//==============================================================================
/// Establishes the blocks to calculate forces for each node.
/// Establece los limites para calcular fuerzas para cada nodo.
//==============================================================================
void JChronoObjectFEA::ConfigBlocks(){
  //-Reserves memory for the array of blocks.
  //-Reserva memoria para el array de bloques.
  AllocateBlockArray();
  if(!BlockPos) Run_Exceptioon(fun::PrintStr("Cannot configure the blocks to calculate forces for ChronoFEA object %s. The memory was not allocated.",Mkbtxt.c_str()));
  unsigned blcount=0;
  const tdouble3* pos=BodyFEA->GetPosArray();
  if(UseLinLoads){
    memcpy(BlockPos,pos,sizeof(tdouble3)*NodeCount);
  }
  else{
    //-Store the start of the beam.
    //-Almacena el comienzo de la viga.
    const tdouble3 pos0=BodyFEA->GetFirstPos();
    BlockPos[blcount++]=pos0; //-Start position of the beam. | Posicion inicial de la viga.
    for(unsigned n=0;n<NodeCount-1 && blcount<BlockCount-1;n++){
      const tdouble3 pos1=pos[n  ];         //-Current node. | Node actual.
      const tdouble3 pos2=pos[n+1];         //-Next node.    | Siguiente nodo.
      //const tdouble3 block=fun::Double3ToAbs((pos1+pos2)/2); //-Calculate the midpoint between two nodes. | Calcula el punto medio entre dos nodos. 
      const tdouble3 block=(pos1+pos2)/2; //-Calculate the midpoint between two nodes. | Calcula el punto medio entre dos nodos. 
      BlockPos[blcount++]=block; //-Store the number of block. | Almacena el numero de bloque.
    }
    if(blcount!=NodeCount)Run_Exceptioon(fun::PrintStr("Cannot configure the blocks of particles %s.",Mkbtxt.c_str()));
    //-Store the end of the beam.
    //-Almacena el final de la viga.
    const tdouble3 posl=BodyFEA->GetLastPos();
    BlockPos[BlockCount-1]=posl; //-End position of the beam. | Posicion final de la viga.
  }
  //-Assign block to each particle.
  //-Asigna bloque a cada particula.
  const int count=int(Count);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(count>OMP_LIMIT_COMPUTEMEDIUM)
  #endif
  for(int p=0;p<count;p++){ Blockp[p]=GetBlockByPos(InitPos[p]);}//-Stores the block associated of each particle. | Almacena el bloque asociado a cada particula.
  SaveVtkBlock();
}

//==============================================================================
/// Returns the index block assigned to the current particle position.
/// Devuelve el indice del limite asignado a la posicion de la particula actual.
///------------------------------------------------------------------------------
/// \param  pos    Particle position.
/// \return index  The index of the block assigned to the given particle.
//==============================================================================
unsigned JChronoObjectFEA::GetBlockByPos(const tdouble3 pos) const
{
  int index=-1;
  const double axitol=Dp*0.10;// axial tolerance along the beam
  const double radtol=DBL_MAX;// radial tolerance (distance to beam centerline)

  //-Scalar coordinate of the particle along the beam axis
  //-Coordenada escalar de la particula a lo largo del eje de la viga
  const double sP=fgeo::ProductScalar(pos,UniVec);

  //-Iterate blocks defined by consecutive nodes [b,b+1]
  //-Itera bloques definidos por nodos consecutivos [b,b+1]
  for (unsigned b=0; b<BlockCount-1 && index<0;b++) {
    const tdouble3 b1=BlockPos[b];
    const tdouble3 b2=BlockPos[b+1];

    //-Axial coordinates of block endpoints
    //-Coordenadas axiales de los extremos del bloque
    const double s1=fgeo::ProductScalar(b1,UniVec);
    const double s2=fgeo::ProductScalar(b2,UniVec);
    const double smin=(s1<s2?s1:s2);
    const double smax=(s1<s2?s2:s1);

    //-Axial inclusion test with tolerance
    //-Test de inclusion axial con tolerancia
    const bool axialin=(sP+axitol>=smin) && (sP-axitol<=smax);
    if (!axialin) continue;

    //-Optional radial gate: point-to-segment orthogonal distance (if DBL_MAX then disabled)
    //-Compuerta radial opcional: distancia ortogonal punto-segmento (si DBL_MAX entonces deshabilitado)
    if(radtol==DBL_MAX) index=static_cast<int>(b);
    else{
      const tdouble3 cP=fgeo::LineOrthogonalPoint(pos,b1,b2);  // closest point on segment
      const double   r =fgeo::PointsDist(pos,cP);              // perpendicular (orthogonal) distance
      if (r<=radtol+1e-10) index=static_cast<int>(b);
    }
  }

  //-Edge case: particle projects at the very end of the beam
  //-Caso extremo: la particula proyecta en el extremo de la viga
  if (index<0) {
    const double sfirst=fgeo::ProductScalar(BlockPos[0],UniVec);
    const double slast =fgeo::ProductScalar(BlockPos[BlockCount-1],UniVec);
    const double smin=(sfirst<slast?sfirst:slast);
    const double smax=(sfirst<slast?slast :sfirst);
    if (std::fabs(sP-smax)<=axitol) index=static_cast<int>(BlockCount-2); // last block index
  }

  //-Final checks
  //-Comprobaciones finales
  if (index<0)
    Run_Exceptioon(fun::PrintStr(
      "Cannot assign the particle (%s) to any block. The limits of the beam are [(%s),(%s)].",
      fun::Double3gStr(pos).c_str(),
      fun::Double3gStr(BodyFEA->GetFirstPos()).c_str(),
      fun::Double3gStr(BodyFEA->GetLastPos()).c_str(),
      Mkbtxt.c_str()));

  //-Bounds check against number of blocks (BlockCount-1), not NodeCount
  //-Comprobacion de limites contra el numero de bloques (BlockCount-1), no NodeCount
  if (index >= static_cast<int>(BlockCount-1)) 
    Run_Exceptioon(fun::PrintStr("Index of block exceeds number of blocks %s.",Mkbtxt.c_str()));

  //-Return the index of the block
  //-Devuelve el indice del bloque
  return static_cast<unsigned>(index);
}

//==============================================================================
/// Returns the index of the nearest node to the given position.
/// Busca el nodo mas cercano a la posicion dada.
///------------------------------------------------------------------------------
/// \param  pos    Position to search the nearest node.
/// \return index  The index of the nearest node to the given position.
//==============================================================================
unsigned JChronoObjectFEA::GetNodeByPos(const tdouble3 pos) const
{
  if(NodeCount==0)return 0u;
  const tdouble3* nodepos=(BodyFEA? BodyFEA->GetPosArray():NodInitPos);
  if(!nodepos) return 0u;
  unsigned nearest=0u;
  double dist1=fgeo::PointsDist2(nodepos[0],pos);
  for(unsigned i=1;i<NodeCount;i++){
    const double dist2=fgeo::PointsDist2(nodepos[i], pos);
    if(dist2<dist1){dist1=dist2;nearest=i;}
  }
  return nearest;
}

//unsigned JChronoObjectFEA::GetBlockByPos2(const tdouble3 pos)const{
//  int index=-1;
//  const double tolerance=Dp*0.1; //-The allowed tolerance to assign particles to blocks. | Tolerancia permitida para la asignacion de particulas a bloques.
//  //const tdouble3 margin=TDouble3(Dp*0.5)*UniVec; //-The allowed margin to accept particles inside the blocks. | Margen permitido para aceptar partculas dentro de los bloques.
//  for(unsigned b=0;b<BlockCount-1 && index<0;b++){
//    tdouble3 b1=BlockPos[b  ]; //-Start position of the current block. | Posicion inicial del bloque actual.
//    tdouble3 b2=BlockPos[b+1]; //-End position of the current block.   | Posicion final del bloque actual. 
//    tdouble3 lortho=fgeo::LineOrthogonalPoint(pos,b1,b2);
//    tdouble3 posd=pos*UniVec;
//
//    const tdouble3 b1min=Backward?b2:b1;    //-Initial position of the current block in function of the direction. | Posicion inicial del bloque actual en funcion de la direccion.
//    const tdouble3 b2max=Backward?b1:b2;    //-End position of the current block in function of the direction. | Posicion final del bloque actual en funcion de la direccion.
//    if(fun::IsGtEqual(lortho,b1min,tolerance) && fun::IsLtEqual(lortho,b2max,tolerance))index=b; //-Checks if the particle belongs to the block. | Comprueba si la particula pertenece al bloque.
//  } 
//  if(index<0)
//	  Run_Exceptioon(fun::PrintStr("Cannot assign the particle (%s) to any block. The limits of the beam are [(%s),(%s)]."
//		,fun::Double3gStr(pos).c_str(),fun::Double3gStr(BodyFEA->GetFirstPos()).c_str()
//		,fun::Double3gStr(BodyFEA->GetLastPos()).c_str(),Mkbtxt.c_str()));
//  if(index>=(int)NodeCount)Run_Exceptioon(fun::PrintStr("Index of block overages the number of nodes %s.",Mkbtxt.c_str()));
//  return((unsigned)index);
//}

//==============================================================================
/// Applies forces to each node to compute them with Chrono. 
/// Aplica fuerzas a cada nodo para computarlas con Chrono.
///------------------------------------------------------------------------------
/// \param acec      Array of accelerations.
/// \param ridpmot   Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param ftpoints  Structure with the information of the forces to apply to mooring points.
/// \param timestep  The current time of the simulation [s].
//==============================================================================
void JChronoObjectFEA::ComputeForcesCpu(const tfloat3* acec,const unsigned* ridpmot
  ,JDsFtForcePoints* ftpoints,const double timestep){
  if(UseChrono){
    if(UseExtForce)ReadExtForcesFile(timestep);
    if(UseExtLoad) ReadExtLoadsFile (timestep);
    if(FromSph)ComputeSphCpu(acec,ridpmot);
    if(ftpoints)ComputeExtForceMoorings(ftpoints);
  }
}

//==============================================================================
/// Assigns each mooring force point to the nearest FEA node.
/// Asigna cada punto de amarre al nodo FEA mas cercano.
//------------------------------------------------------------------------------
/// \param ftpoints   Structure with the information of the forces to apply to mooring points.
//==============================================================================
void JChronoObjectFEA::ConfigMooringForcePoints(JDsFtForcePoints* ftpoints){
  FreeMooringForcePoints();
  if(!UseChrono || !BodyFEA || !ftpoints)return;
  const word ptcount=ftpoints->GetPtCount();
  if(!ptcount)return;

  try{
    MooringPtNode=new unsigned[ptcount];
    MooringPtOffset=new tdouble3[ptcount];
  }
  catch(const std::bad_alloc){
    Run_Exceptioon("Could not allocate the requested memory for mooring force points.");
  }
  MooringPtCount=ptcount;
  for(word pt=0;pt<MooringPtCount;pt++){
    MooringPtNode[pt]=UINT_MAX;
    MooringPtOffset[pt]=TDouble3(0);
  }

  const word* ptmkbound=ftpoints->GetPtMkBound();
  const tdouble3* ptpos=ftpoints->GetPtPos();
  const tdouble3* nodepos=BodyFEA->GetPosArray();
  const tdouble3* nodevel=BodyFEA->GetVelArray();
  for(word pt=0;pt<MooringPtCount;pt++)if(ptmkbound[pt]==Mkbound){
    const unsigned node=GetNodeByPos(ptpos[pt]);
    MooringPtNode[pt]=node;
    if(nodepos && nodevel){
      MooringPtOffset[pt]=ptpos[pt]-nodepos[node];
      ftpoints->SetPointPosVel(pt,nodepos[node]+MooringPtOffset[pt],ToTFloat3(nodevel[node]));
    }
  }
}

//==============================================================================
/// Updates mooring force points with their assigned FEA node position and velocity.
/// Actualiza los puntos de amarre con posicion y velocidad del nodo FEA asignado.
//------------------------------------------------------------------------------
/// \param ftpoints   Structure with the information of the mooring force points.
//==============================================================================
void JChronoObjectFEA::SyncMooringForcePoints(JDsFtForcePoints* ftpoints){
  if(!UseChrono || !BodyFEA || !ftpoints)return;
  if(!MooringPtNode || !MooringPtOffset || MooringPtCount!=ftpoints->GetPtCount())ConfigMooringForcePoints(ftpoints);
  if(!MooringPtNode || !MooringPtOffset)return;
  const tdouble3* nodepos=BodyFEA->GetPosArray();
  const tdouble3* nodevel=BodyFEA->GetVelArray();
  if(!nodepos || !nodevel)return;
  for(word pt=0;pt<MooringPtCount;pt++){
    const unsigned node=MooringPtNode[pt];
    if(node!=UINT_MAX)ftpoints->SetPointPosVel(pt,nodepos[node]+MooringPtOffset[pt],ToTFloat3(nodevel[node]));
  }
}

//==============================================================================
/// Applies forces to each node to compute them with Chrono for mooring points.
/// Aplica fuerzas a cada nodo para computarlas con Chrono para puntos de amarre.
//------------------------------------------------------------------------------
/// \param ftpoints   Structure with the information of the forces to apply to mooring points.
//==============================================================================
void JChronoObjectFEA::ComputeExtForceMoorings(JDsFtForcePoints* ftpoints){
  if(!UseChrono || !BodyFEA || !ftpoints)return;
  SyncMooringForcePoints(ftpoints);
  if(!MooringPtNode)return;

  tdouble3* force=new tdouble3[NodeCount];
  memset(force,0,sizeof(tdouble3)*NodeCount);
  if(BodyFEA->GetForceArray())memcpy(force,BodyFEA->GetForceArray(),sizeof(tdouble3)*NodeCount);

  bool found=false;
  const tfloat3* ptforce=ftpoints->GetPtForce();
  for(word pt=0;pt<MooringPtCount;pt++){
    const unsigned node=MooringPtNode[pt];
    if(node==UINT_MAX)continue;
    force[node]=force[node]+ToTDouble3(ptforce[pt]);
    found=true;
  }
  if(found)BodyFEA->UpdateForce(force);
  delete[] force; force=NULL;
}

//==============================================================================
/// Shows FEA object configuration using Log.
/// Muestra la configuracion del objeto FEA usando Log.
//==============================================================================
void JChronoObjectFEA::VisuConfig()const{
  Log->Printf("  FEA mkbound=%u:",Mkbound);
  Log->Printf("    Chrono.......: %s",UseChrono?"Yes":"No");
  Log->Printf("    Particles....: %u  id:(%u-%u)",Count,IdBegin,(Count? IdBegin+Count-1: IdBegin));
  Log->Printf("    Nodes........: %u  Segments:%u",NodeCount,(NodeCount? NodeCount-1: 0));
  Log->Printf("    Length.......: %g [m]  Segment:%g [m]",BeamLen,SegLen);
  Log->Printf("    Beam axis....: (%s)",fun::Double3gStr(UniVec).c_str());
  Log->Printf("    Floating Idx.: %u",FtIdx);
  Log->Printf("    Mass/particle: %g [kg]",Massp);
  Log->Printf("    Forces.......: SPH:%s  ExtForce:%s  ExtLoad:%s  LinearLoads:%s"
    ,FromSph?"Yes":"No",UseExtForce?"Yes":"No",UseExtLoad?"Yes":"No",UseLinLoads?"Yes":"No");
  Log->Printf("    Save data....: CSV:%s  VTK nodes:%s  VTK geometry:%s  dt:%g"
    ,SvCsv?"Yes":"No",SvVtkNodes?"Yes":"No",SvVtkGeometry?"Yes":"No",DtOut);
  if(MooringPtNode){
    unsigned mapped=0;
    for(word pt=0;pt<MooringPtCount;pt++)if(MooringPtNode[pt]!=UINT_MAX)mapped++;
    Log->Printf("    Mooring pts..: %u/%u mapped to FEA nodes",mapped,MooringPtCount);
  }
}

#ifdef _WITHGPU
//==============================================================================
/// Applies forces to each node to compute them with Chrono for GPU. 
/// Aplica fuerzas a cada nodo para computarlas con Chrono para GPU.
///------------------------------------------------------------------------------
/// \param aceg      Array of accelerations on GPU.
/// \param ridpmotg  Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param timestep  The current time of the simulation [s].
//==============================================================================
void JChronoObjectFEA::ComputeForcesGpu(const float3* aceg,const unsigned* ridpmotg
  ,JDsFtForcePoints* ftpoints,const double timestep){
  if(UseChrono){
    if(UseExtForce)ReadExtForcesFile(timestep);
    if(UseExtLoad) ReadExtLoadsFile (timestep);
    if(FromSph)ComputeSphGpu(aceg,ridpmotg);
    if(ftpoints)ComputeExtForceMoorings(ftpoints);
  }
}
#endif

//==============================================================================
/// Writes the forces to apply to each node in force array.
/// Escribe las fuerzas a aplicar para cada nodo en el array de fuerzas.
///------------------------------------------------------------------------------
/// \param timestep  The current time of the simulation [s].
//==============================================================================
void JChronoObjectFEA::ReadExtForcesFile(double timestep){
  //-Get forces from external file.
  //-Coge las fuerzas de fichero externo.
  tdouble3* force=LinearForce->GetValue3dArray(timestep,NodeCount);
  
  //-The forces must be reversed for backward crossed.
  //-Las fuerzas deben estar revertidas para recorridos hacia atras.
  //if(Backward) std::reverse(force,force+NodeCount);
  
  //-Update the resulting forces in Chrono.
  //-Actualiza las fuerzas resultantes en Chrono.
  BodyFEA->UpdateForce(force);
  
  //-Free memory of auxiliary array.
  //-Elimina la memoria del array auxiliar.
  delete[] force; force=NULL;
}

//==============================================================================
/// Writes the loads to apply to each beam in load array.
/// Escribe las cargas a aplicar para cada viga en el array de cargas.
///------------------------------------------------------------------------------
/// \param timestep  The current time of the simulation [s].
//==============================================================================
void JChronoObjectFEA::ReadExtLoadsFile(double timestep){
  //-Get forces from external f ile.
  //-Coge las fuerzas de fichero externo.
  tdouble3* load=LinearLoad->GetValue3dArray(timestep,NodeCount-1);
  
  //-The loads must be reversed for backward crossed.
  //-Las cargas deben estar revertidas para recorridos hacia atras.
  //if(Backward) std::reverse(force,force+NodeCount);
  
  //-Update the resulting loads in Chrono.
  //-Actualiza las cargas resultantes en Chrono.
  BodyFEA->UpdateLoad(load);
  
  //-Free memory of auxiliary array.
  //-Elimina la memoria del array auxiliar.
  delete[] load; load=NULL;
}

//==============================================================================
/// Applies external contributions and updates Chrono forces or loads.
/// Aplica contribuciones externas y actualiza fuerzas o cargas en Chrono.
//------------------------------------------------------------------------------
/// \param values    Array of forces or loads to apply to each node or segment.
/// \param vcount    Number of nodes or segments to apply the forces or loads.
//==============================================================================
void JChronoObjectFEA::ApplyForcesLoads(tdouble3* values,unsigned vcount){
  if(UseLinLoads){
    if(UseExtLoad && BodyFEA->GetLoadArray()){
      const tdouble3* extload=BodyFEA->GetLoadArray();
      for(unsigned n=0;n<vcount;n++)values[n]=values[n]+extload[n];
    }
    for(unsigned n=0;n<vcount;n++)values[n]=values[n]/SegLen;
    BodyFEA->UpdateLoad(values);
  }
  else{
    if(UseExtForce && BodyFEA->GetForceArray()){
      const tdouble3* extforce=BodyFEA->GetForceArray();
      for(unsigned n=0;n<vcount;n++)values[n]=values[n]+extforce[n];
    }
    //-Add the contribution of forces for beam elements.
    //-Agrega la contribucion de fuerzas para elementos de viga.
    BodyFEA->UpdateForce(values);
  }
}

/// Applies SPH particle interaction as nodal forces or distributed beam loads.
/// Aplica la interaccion SPH como fuerzas nodales o cargas distribuidas.
//==============================================================================
void JChronoObjectFEA::ComputeSphCpu(const tfloat3* acec,const unsigned* ridpmot){
  //-Calculate the contribution of SPH interaction for each node.
  //-Calcula la contribucion de la interaccion SPH para cada nodo.
  const unsigned vcount=UseLinLoads? NodeCount-1: NodeCount; //-Number of segments (nodes-1) or nodes. | Numero de segmentos (nodos-1) o nodos.
  tdouble3* values=new tdouble3[vcount];
  memset(values,0,sizeof(tdouble3)*vcount);

  const int count=int(Count);
  const unsigned fpini=IdBegin-CaseNfixed;
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(count>OMP_LIMIT_COMPUTEMEDIUM)
  #endif
  for(int cid=0;cid<count;cid++){
    const unsigned pid =ridpmot[fpini+cid];
    const unsigned n   =Blockp[cid];     //-Node/load index. | Indice de nodo/carga.
    const tfloat3 facep=acec[pid]*Massp; //-Calcule the force. | Calcula la fuerza.
    //-Accumulates the force/load contribution for the current block.
    //-Acumula la contribucion de fuerza/carga para el bloque actual.
    {
      #pragma omp atomic
      values[n].x+=facep.x;
      #pragma omp atomic
      values[n].y+=facep.y;
      #pragma omp atomic
      values[n].z+=facep.z;
    }
  }

  //-Update the resulting forces/loads in Chrono.
  //-Actualiza las fuerzas/cargas resultantes en Chrono.
  ApplyForcesLoads(values,vcount);
  delete[] values; values=NULL;
}

#ifdef _WITHGPU
//==============================================================================
/// Applies SPH particle interaction as nodal forces or distributed beam loads on GPU.
/// Aplica la interaccion SPH como fuerzas nodales o cargas distribuidas en GPU.
//==============================================================================
void JChronoObjectFEA::ComputeSphGpu(const float3* aceg,const unsigned* ridpmotg){
  //-Update forces/loads on GPU.
  //-Actualiza fuerzas/cargas en GPU.
  const unsigned vcount=UseLinLoads? NodeCount-1: NodeCount; //-Number of segments (nodes-1) or nodes. | Numero de segmentos (nodos-1) o nodos.
  double3* valuesg=NULL;
  cudaMalloc((void**)&valuesg,sizeof(double3)*vcount);
  cudaMemset(valuesg,0,sizeof(double3)*vcount);
  cuchfea::ComputeForcesSph(Count,unsigned(IdBegin-CaseNfixed),Massp,ridpmotg,Blockpg,aceg,valuesg);

  //-Copies the resulting forces/loads from GPU to CPU.
  //-Copia las fuerzas/cargas resultantes de GPU a CPU.
  double3* valuesc=new double3[vcount];
  cudaMemcpy(valuesc,valuesg,sizeof(double3)*vcount,cudaMemcpyDeviceToHost);
  cudaFree(valuesg); valuesg=NULL;

  tdouble3* values=new tdouble3[vcount];
  for(unsigned n=0;n<vcount;n++)values[n]=TDouble3(valuesc[n].x,valuesc[n].y,valuesc[n].z);
  delete[] valuesc; valuesc=NULL;

  //-Update the resulting forces/loads in Chrono.
  //-Actualiza las fuerzas/cargas resultantes en Chrono.
  ApplyForcesLoads(values,vcount);
  delete[] values; values=NULL;
}
#endif

//==============================================================================
/// Updates position and normals of particles according to the nodes.
///------------------------------------------------------------------------------
/// \param dt           Step time of the simulation [s].
/// \param sphcpu       Pointer to a JSphCpu object.
/// \param ridpmot      Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param idp          Array of particle ids.
/// \param pos          Array of particle positions.
/// \param dcell        Cells inside DomCells coded with DomCellCode.
/// \param velrho       Array of particle velocities.
/// \param code         Array of particle codes.
/// \param boundnor     Array of Normal (x,y,z) pointing from boundary particles to ghost nodes.
/// \param nstep        Number of step of the simulation.
/// \param timestep     The current time of the simulation [s].
//==============================================================================
void JChronoObjectFEA::RunMotionCpu(double dt,const JSphCpu* sphcpu
  ,const unsigned* ridpmot,const unsigned* idp,tdouble3* pos
  ,unsigned* dcell,tfloat4* velrho,typecode* code
  ,tfloat3* boundnor,unsigned nstep,double timestep)
{ 
  const bool normals=(PartNodNor!=NULL);
  const tdouble3* nodpos=BodyFEA->GetPosArray();
  //-Compute current space vectors of nodes.
  JBeamPoints::ComputeAllNodeVectors(NodeCount,nodpos,NodVec1,NodVec2,Simulate2D);
  //-Update position, velocity and normals starting from node positions.
  const int ini=int(IdBegin-CaseNfixed);
  const int count=int(Count);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(count>OMP_LIMIT_COMPUTEMEDIUM)
  #endif
  for(int cid=0;cid<count;cid++){
    const unsigned p=ridpmot[cid+ini];
    if(p!=UINT_MAX){
      //-If the particle does not belong to the body, it is an error.
      if(idp[p]!=IdBegin+cid) Run_Exceptioon(fun::PrintStr("The idp[%d]=%d of the particle does not belong to the body (mkbound=%u)",p,idp[p],Mkbound));
      //-Calculate the new position of the particle.
      const tfloat3 pnp=PartNodPos[cid];
      const unsigned cn=PartNodNum[cid];
      const tdouble3 pn1=nodpos[cn];
      const tdouble3 pn2=nodpos[cn+1];
      const tdouble3 pn1b=pn1+NodVec1[cn  ]*pnp.x+NodVec2[cn  ]*pnp.y;
      const tdouble3 pn2b=pn2+NodVec1[cn+1]*pnp.x+NodVec2[cn+1]*pnp.y;
      const tdouble3 ps=pn1b + (pn2b-pn1b)*pnp.z;
      const tdouble3 ps0=pos[p];
      const double dx=ps.x-ps0.x;
      const double dy=(Simulate2D? 0: ps.y-ps0.y);
      const double dz=ps.z-ps0.z;
      //-Update position and velocity of the particle.
      sphcpu->UpdatePos(ps0,dx,dy,dz,false,p,pos,dcell,code);
      velrho[p].x=float(dx/dt);  
      velrho[p].y=float(dy/dt);  
      velrho[p].z=float(dz/dt);
      //-Calculate the new normal of the particle.
      if(normals){
        const tfloat3 pnpg=PartNodNor[cid];
        if(pnpg.x!=FLT_MAX){
          const tdouble3 pn1bg=pn1+NodVec1[cn  ]*pnpg.x+NodVec2[cn  ]*pnpg.y;
          const tdouble3 pn2bg=pn2+NodVec1[cn+1]*pnpg.x+NodVec2[cn+1]*pnpg.y;
          const tdouble3 psg=pn1bg+(pn2bg-pn1bg)*pnpg.z;
          boundnor[p]=ToTFloat3(psg-ps);
        }
        else boundnor[p]=TFloat3(0,0,0);
      }
    }
  }
  //-Save data.
  if(SvCsv){
    SaveCsv(dt,nstep,timestep);
    if(Debug){
      tdouble3* actual=new tdouble3[Count];
      const unsigned ini=IdBegin-CaseNfixed;
      for(unsigned cid=0;cid<Count;cid++){
        const unsigned pid=ridpmot[cid+ini];
        actual[cid]=(pid<Np && idp[pid]==Idp[cid]? pos[pid]: TDouble3(DBL_MAX));
      }
      SaveDebugCompareCsv(dt,nstep,timestep,actual,true);
      delete[] actual; actual=NULL;
    }
  }
}

#ifdef _WITHGPU
//==============================================================================
/// Updates position and normals of particles according to the nodes.
///------------------------------------------------------------------------------
/// \param periactive Indicates if periodic boundaries are enabled.
/// \param dt         Step time of the simulation [s].
/// \param ridpmot    Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param posxy      Array of particle positions [x, y].
/// \param posz       Array of particle positions [z].
/// \param dcell      Cells inside DomCells coded with DomCellCode.
/// \param velrho     Array of particle velocities.
/// \param code       Array of particle codes.
/// \param boundnor   Array of Normal (x,y,z) pointing from boundary particles to ghost nodes.
/// \param nstep      Number of step of the simulation.
/// \param timestep   The current time of the simulation [s].
//==============================================================================
void JChronoObjectFEA::RunMotionGpu(bool periactive,double dt,const unsigned* ridpmot
  ,const unsigned* idp,double2* posxy,double* posz,unsigned* dcell,float4* velrho,typecode* code
  ,float3* boundnor,unsigned nstep,double timestep)
{
  const bool normals=(PartNodNor!=NULL);
  const tdouble3* nodpos=BodyFEA->GetPosArray();
  //-Compute current space vectors of nodes.
  JBeamPoints::ComputeAllNodeVectors(NodeCount,nodpos,NodVec1,NodVec2,Simulate2D);
  //-Compute new positions and normals starting from node positions.
  const int count=int(Count);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(count>OMP_LIMIT_COMPUTEMEDIUM)
  #endif
  for(int cid=0;cid<count;cid++){
    //-Calculate the new position of the particle.
    const tfloat3 pnp=PartNodPos[cid];
    const unsigned cn=PartNodNum[cid];
    const tdouble3 pn1=nodpos[cn];
    const tdouble3 pn2=nodpos[cn+1];
    const tdouble3 pn1b=pn1+NodVec1[cn  ]*pnp.x+NodVec2[cn  ]*pnp.y;
    const tdouble3 pn2b=pn2+NodVec1[cn+1]*pnp.x+NodVec2[cn+1]*pnp.y;
    const tdouble3 ps=pn1b + (pn2b-pn1b)*pnp.z;
    CpyPosxy[cid]=TDouble2(ps.x,ps.y);
    CpyPosz [cid]=ps.z;
    //-Calculate the new normal of the particle.
    if(normals){
      const tfloat3 pnpg=PartNodNor[cid];
      //if(DG)printf("B---> Normal: dis0:%f dis1:%f\n",pnpg.z,pnpg.x);
      if(pnpg.x!=FLT_MAX){
        const tdouble3 pn1bg=pn1+NodVec1[cn  ]*pnpg.x+NodVec2[cn  ]*pnpg.y;
        const tdouble3 pn2bg=pn2+NodVec1[cn+1]*pnpg.x+NodVec2[cn+1]*pnpg.y;
        const tdouble3 psg=pn1bg + (pn2bg-pn1bg)*pnpg.z;
        CpyBoundNor[cid]=ToTFloat3(psg-ps);
      }
      else CpyBoundNor[cid]=TFloat3(0,0,0);
    }
  }
  //-Copy new data to GPU memory.
  cudaMemcpy(CpyPosxyg,CpyPosxy,sizeof(double2)*Count,cudaMemcpyHostToDevice);
  cudaMemcpy(CpyPoszg ,CpyPosz ,sizeof(double )*Count,cudaMemcpyHostToDevice);
  if(normals)cudaMemcpy(CpyBoundNorg,CpyBoundNor,sizeof(float3)*Count,cudaMemcpyHostToDevice);
  //-Updates positions and normals on GPU memory.
  cusph::MovePartsFEA(periactive,Simulate2D,Count,IdBegin-CaseNfixed,IdBegin,dt,ridpmot
    ,idp,CpyPosxyg,CpyPoszg,CpyBoundNorg,posxy,posz,dcell,velrho,code,boundnor);

  //-Save data.
  if(SvCsv){
    SaveCsv(dt,nstep,timestep);
    if(Debug){
      const unsigned fpini=unsigned(IdBegin-CaseNfixed);
      unsigned* ridpc=fcuda::ToHostUint(fpini,Count,ridpmot);
      unsigned* idpc=fcuda::ToHostUint(0,Np,idp);
      tdouble2* posxyc=fcuda::ToHostDouble2(0,Np,posxy);
      double* poszc=fcuda::ToHostDouble(0,Np,posz);
      tdouble3* actual=new tdouble3[Count];
      for(unsigned cid=0;cid<Count;cid++){
        const unsigned pid=ridpc[cid];
        actual[cid]=(pid<Np && idpc[pid]==Idp[cid]? TDouble3(posxyc[pid].x,posxyc[pid].y,poszc[pid]): TDouble3(DBL_MAX));
      }
      SaveDebugCompareCsv(dt,nstep,timestep,actual,true);
      delete[] actual; actual=NULL;
      delete[] poszc;  poszc=NULL;
      delete[] posxyc; posxyc=NULL;
      delete[] idpc;   idpc=NULL;
      delete[] ridpc;  ridpc=NULL;
    }
  }
}
#endif

//==============================================================================
/// Computes the stress along the beam.
/// Calcula el estres a lo largo de la viga
///------------------------------------------------------------------------------
/// \param np      Number of particles in the domain. 
/// \param idp     Array of particle ids.
/// \param pos     Array of particle positions.
/// \param stress  Array of particle stress.
//==============================================================================
void JChronoObjectFEA::GetStress(const unsigned np,const unsigned* idp
  ,const tdouble3* pos,double* stress){
  if(ComputeStress){
    const tdouble3* nodpos=BodyFEA->GetPosArray();
    const double young=BodyFEA->GetYoungMod();
    const bool paFix=BodyFEA->GetNodeA().GetFixed();
    const bool pbFix=BodyFEA->GetNodeB().GetFixed();
    //-Convert from global to local coordinates
    tdouble3 sizegb=BodyFEA->GetSize();
    double sx=sizegb.x,sy=sizegb.y,sz=sizegb.z;
    if(BodyFEA->GetShape()==JChBodyFEA::TpShape::Circular){
      double radius=BodyFEA->GetRadius();
      sx=BeamLen;
      sy=radius;sz=radius;
    }
    const tdouble3 size=TDouble3(sx,sy,sz);
    double* bendingm=NULL;
    tdouble3* bendingm3d=NULL;
    if(Simulate2D){
      bendingm=new double[NodeCount];
      memset(bendingm,0,sizeof(double)*NodeCount);
      //-Computes the bending for each node.
      JBeamPoints::ComputeBendingMoment(NodeCount,NodInitPos,nodpos,paFix,pbFix,size,young,bendingm,Simulate2D);
    }
    else{
      bendingm3d=new tdouble3[NodeCount];
      memset(bendingm3d,0,sizeof(tdouble3)*NodeCount);
      //-Computes the biaxial bending for each node.
      JBeamPoints::ComputeBendingMoment3D(NodeCount,NodInitPos,nodpos,paFix,pbFix,size,young,bendingm3d);
    }
    const int countp=int(np);

    #ifdef OMP_USE
      #pragma omp parallel for schedule (static) if(countp>OMP_LIMIT_COMPUTEMEDIUM)
    #endif
    for(int p=0;p<countp;p++){
      const unsigned idxp=idp[p]-IdBegin;
      double stressp=0;
      if(idxp>=0 && idxp<Count){
        if(Simulate2D)JBeamPoints::ComputeBeamStress2D(NodeCount,PartNodNum[idxp],bendingm,pos[p]
                                       ,size,PartRelPos[idxp],stressp);
        else          JBeamPoints::ComputeBeamStress3D(NodeCount,PartNodNum[idxp],bendingm3d,pos[p]
                                       ,size,PartRelPos[idxp],stressp);
      }
      stress[p]=stressp;
    }
    delete[] bendingm;   bendingm=NULL;
    delete[] bendingm3d; bendingm3d=NULL;
  }
}

//==============================================================================
/// Saves special data for each PART.
/// Guarda datos especiales para cada PART.
/// -----------------------------------------------------------------------------
/// \param part  Number of the part to save. | Numero de la parte a guardar.
//==============================================================================
void JChronoObjectFEA::SavePart(unsigned part)const{
  if(SvVtkNodes){
    SaveVtkNodes(part);
    if(Debug)SaveVtkNodeForces(part);
  }
  if(SvVtkGeometry){
    if(!part)Log->AddFileInfo(AppInfo.GetDirOut()+"FeaVtk/FeaGeo_mkbound_??_????.vtk","Saves VTK file with FEA beam geometry.");
    SaveVtkBeam(fun::PrintStr("FeaVtk/FeaGeo_mkbound_%02d",Mkbound),int(part));
    // SaveVtkParticleGeometry(part);
  }
}

//==============================================================================
/// Establishes the properties for saving data.
/// Establece las propiedades para el guardado de datos.
///------------------------------------------------------------------------------
/// \param s  Struct with information about the saving data.
//==============================================================================
void JChronoObjectFEA::SetSaveData(const StSaveData &s){
  TimeStart =s.start;
  TimeFinish=s.finish<=0?DBL_MAX:s.finish;
  DtOut     =s.dtout;
  if(Precision!=s.precision) Log->PrintfWarning("The use of variable precision for output data is disabled temporally.");
  Precision =s.precision;
}

//==============================================================================
/// Saves comparable FEA geometry data for 2D/3D debug runs.
/// Guarda datos de geometria FEA comparables para ejecuciones de depuracion 2D/3D.
/// -----------------------------------------------------------------------------
/// \param dt        Step time of the simulation [s].
/// \param nstep     Number of step of the simulation.
/// \param timestep   The current time of the simulation [s].
/// \param pos       Array of particle positions.
/// \param posbycid  Indicates if the positions are ordered by particle id or by part
//==============================================================================
void JChronoObjectFEA::SaveDebugCompareCsv(double dt,unsigned nstep,double timestep
  ,const tdouble3* pos,bool posbycid)const{
  if(!Debug || !SvCsv || !BodyFEA || !NodeCount || !Count || !PartNodNum || !PartNodPos)return;
  const double start =TimeStart;
  const double finish=TimeFinish;
  const double dtout =DtOut;
  bool savedata=(nstep==0 && timestep==0);
  if(!savedata && start<=timestep && timestep<=finish)
    savedata=!(timestep<(floor((timestep-dt)/dtout)+1.0)*dtout);
  if(!savedata)return;

  const std::string mode=(Simulate2D? "2d": "3d");
  const std::string path=AppInfo.GetDirOut()+DataDir+"/";
  if(!fun::DirExists(path))fun::MkdirPath(path);

  const tdouble3* nodpos=BodyFEA->GetPosArray();
  tdouble3* vec1=new tdouble3[NodeCount];
  tdouble3* vec2=new tdouble3[NodeCount];
  JBeamPoints::ComputeAllNodeVectors(NodeCount,nodpos,vec1,vec2,Simulate2D);

  {
    const std::string file=path+fun::PrintStr("Debug_FEA_nodes_%s_mkbound_%u.csv",mode.c_str(),Mkbound);
    jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
    if(!scsv.GetAppendMode()){
      Log->AddFileInfo("fea_data/Debug_FEA_nodes_2d_or_3d_mkbound_xx.csv","Saves FEA node geometry for 2D/3D comparison.");
      scsv.SetHead();
      scsv << "mode;mkbound;nstep;time [s];dt [s];node"
           << "pos.x;pos.y;pos.z;initpos.x;initpos.y;initpos.z"
           << "tangent.x;tangent.y;tangent.z"
           << "vec1.x;vec1.y;vec1.z;vec2.x;vec2.y;vec2.z"
           << "dot_t_vec1;dot_t_vec2;dot_vec1_vec2;mod_vec1;mod_vec2";
      scsv << jcsv::Endl();
    }
    scsv.SetData();
    for(unsigned n=0;n<NodeCount;n++){
      const tdouble3 ps=nodpos[n];
      const tdouble3 ps0=(NodInitPos? NodInitPos[n]: TDouble3(DBL_MAX));
      const tdouble3 tangent=JBeamPoints::ComputeNodeTangent(n,NodeCount,nodpos);
      scsv << mode << Mkbound << nstep << timestep << dt << n
           << ps.x << ps.y << ps.z << ps0.x << ps0.y << ps0.z
           << tangent.x << tangent.y << tangent.z
           << vec1[n].x << vec1[n].y << vec1[n].z
           << vec2[n].x << vec2[n].y << vec2[n].z
           << fgeo::ProductScalar(tangent,vec1[n])
           << fgeo::ProductScalar(tangent,vec2[n])
           << fgeo::ProductScalar(vec1[n],vec2[n])
           << fgeo::PointDist(vec1[n])
           << fgeo::PointDist(vec2[n]);
      scsv << jcsv::Endl();
    }
    scsv.SaveData();
  }

  {
    const std::string file=path+fun::PrintStr("Debug_FEA_parts_%s_mkbound_%u.csv",mode.c_str(),Mkbound);
    jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
    if(!scsv.GetAppendMode()){
      Log->AddFileInfo("fea_data/Debug_FEA_parts_2d_or_3d_mkbound_xx.csv","Saves FEA particle local geometry for 2D/3D comparison.");
      scsv.SetHead();
      scsv << "mode;mkbound;nstep;time [s];dt [s];cid;idp;node"
           << "local.x;local.y;local.z;rel.x;rel.y;rel.z"
           << "pos.x;pos.y;pos.z;initpos.x;initpos.y;initpos.z"
           << "disp.x;disp.y;disp.z;actual.x;actual.y;actual.z"
           << "err_actual.x;err_actual.y;err_actual.z;normal.x;normal.y;normal.z"
           << "localnor.x;localnor.y;localnor.z;dot_vec1_vec2";
      scsv << jcsv::Endl();
    }
    scsv.SetData();
    for(unsigned cid=0;cid<Count;cid++){
      const unsigned cn=PartNodNum[cid];
      if(cn+1>=NodeCount)continue;
      const tfloat3 pnp=PartNodPos[cid];
      const tdouble3 pn1=nodpos[cn];
      const tdouble3 pn2=nodpos[cn+1];
      const tdouble3 pn1b=pn1+vec1[cn  ]*pnp.x+vec2[cn  ]*pnp.y;
      const tdouble3 pn2b=pn2+vec1[cn+1]*pnp.x+vec2[cn+1]*pnp.y;
      const tdouble3 ps=pn1b+(pn2b-pn1b)*pnp.z;
      const tdouble3 ps0=(DebugInitPos? DebugInitPos[cid]: TDouble3(DBL_MAX));
      const tdouble3 disp=(DebugInitPos? ps-ps0: TDouble3(0));
      const tdouble3 actual=(pos? (posbycid? pos[cid]: pos[Idp[cid]]): TDouble3(DBL_MAX));
      const tdouble3 erractual=(pos? actual-ps: TDouble3(0));
      tfloat3 pnpg=TFloat3(FLT_MAX);
      tdouble3 normal=TDouble3(0);
      if(PartNodNor){
        pnpg=PartNodNor[cid];
        if(pnpg.x!=FLT_MAX){
          const tdouble3 pn1g=pn1+vec1[cn  ]*pnpg.x+vec2[cn  ]*pnpg.y;
          const tdouble3 pn2g=pn2+vec1[cn+1]*pnpg.x+vec2[cn+1]*pnpg.y;
          normal=(pn1g+(pn2g-pn1g)*pnpg.z)-ps;
        }
      }
      const tfloat3 rel=(PartRelPos? PartRelPos[cid]: TFloat3(0));
      scsv << mode << Mkbound << nstep << timestep << dt << cid << Idp[cid] << cn
           << pnp.x << pnp.y << pnp.z << rel.x << rel.y << rel.z
           << ps.x << ps.y << ps.z << ps0.x << ps0.y << ps0.z
           << disp.x << disp.y << disp.z
           << actual.x << actual.y << actual.z
           << erractual.x << erractual.y << erractual.z
           << normal.x << normal.y << normal.z
           << pnpg.x << pnpg.y << pnpg.z
           << fgeo::ProductScalar(vec1[cn],vec2[cn]);
      scsv << jcsv::Endl();
    }
    scsv.SaveData();
  }

  delete[] vec1; vec1=NULL;
  delete[] vec2; vec2=NULL;
}

//==============================================================================
/// Saves positions and forces of each node in a csv file.
/// Guarda posiciones y fuerzas de cada nodo en un fichero csv.
///------------------------------------------------------------------------------
/// \param dt        Step time of the simulation [s].
/// \param nstep     Number of step of the simulation.
/// \param timestep  The current time of the simulation [s].
//==============================================================================
void JChronoObjectFEA::SaveCsv(double dt,unsigned nstep,double timestep)const{
  const double start =TimeStart; //-Start time. | Tiempo de inicio.
  const double finish=TimeFinish;//-End time. | Tiempo de finalizacion.
  const double dtout =DtOut;     //-Save frequency. | Frecuencia de guardado.
  const unsigned prec=Precision; //-Number of digits to save. | Numero de digitos a guardar.
  bool savedata=false;
  if(start<=timestep && timestep<=finish)savedata=!(timestep<(floor((timestep-dt)/dtout)+1.0)*dtout);
  if(savedata){
    const std::string path=AppInfo.GetDirOut()+DataDir+"/";
    if(!fun::DirExists(path))fun::MkdirPath(path);
    //-Loads
    if(UseLinLoads){
      const std::string file=path+fun::PrintStr("Loads_FEA_mkbound_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      //if(prec!=6)scsv.SetPrecision(prec);
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("fea_data/Loads_FEA_mkbound_xx.csv", "Saves information of distributed linear loads along of each beam.");
        //-Saves head.
        //-Guarda cabecera.
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        for(unsigned n=0;n<NodeCount-1;n++)scsv << fun::PrintStr("load_%d.x [N/m];load_%d.y [N/m];load_%d.z [N/m]",n,n,n);  //-Forces. | Fuerzas.
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      for(unsigned n=0;n<NodeCount-1;n++)scsv << BodyFEA->GetLoad(n);//-Loads.| Cargas.
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
    //-Positions
    {
      const std::string file=path+fun::PrintStr("Pos_FEA_mkbound_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      //if(prec!=6)scsv.SetPrecision(prec);
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("fea_data/Pos_FEA_mkbound_xx.csv", "Saves information of positions of each node.");
        //-Saves head.
        //-Guarda cabecera.
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        for(unsigned n=0;n<NodeCount;n++)scsv << fun::PrintStr("pos_%d.x;pos_%d.y;pos_%d.z",n,n,n);//-Positions.| Posiciones.
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFEA->GetPos(n);//-Positions.| Posiciones.
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
    //-Forces
    {
      const std::string file=path+fun::PrintStr("Forces_FEA_mkbound_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      //if(prec!=6)scsv.SetPrecision(prec);
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("fea_data/Forces_FEA_mkbound_xx.csv", "Saves information of forces of each node.");
        //-Saves head.
        //-Guarda cabecera.
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        for(unsigned n=0;n<NodeCount;n++)scsv << fun::PrintStr("force_%d.x [N];force_%d.y [N];force_%d.z [N]",n,n,n);  //-Forces.        | Fuerzas.
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFEA->GetForce(n);//-Forces.| Fuerzas.
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
    //-Accelerations
    {
      const std::string file=path+fun::PrintStr("Acce_FEA_mkbound_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      //if(prec!=6)scsv.SetPrecision(prec);
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("fea_data/Acce_FEA_mkbound_xx.csv", "Saves information of accelerations of each node.");
        //-Saves head.
        //-Guarda cabecera.
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        for(unsigned n=0;n<NodeCount;n++)scsv << fun::PrintStr("ace_%d.x [m/s^2];ace_%d.y [m/s^2];ace_%d.z [m/s^2]",n,n,n);  //-Accelerations. | Aceleraciones.
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFEA->GetAce(n);//-Accelerations.| Aceleraciones.
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
    //-Velocities
    {
      const std::string file=path+fun::PrintStr("Vel_FEA_mkbound_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      //if(prec!=6)scsv.SetPrecision(prec);
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("fea_data/Vel_FEA_mkbound_xx.csv", "Saves information of velocities of each node.");
        //-Saves head.
        //-Guarda cabecera.
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        for(unsigned n=0;n<NodeCount;n++)scsv << fun::PrintStr("vel_%d.x [m/s];vel_%d.y [m/s];vel_%d.z [m/s]",n,n,n);  //-Accelerations. | Aceleraciones.
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFEA->GetVel(n);//-Velocities.| Velocidades.
      scsv << jcsv::Endl();
      scsv.SaveData();
    }

    //-Rotations
    {
      if(ComputeStress){
        const std::string file=path+fun::PrintStr("Rot_FEA_mkbound_%u.csv",Mkbound);
        jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
        //if(prec!=6)scsv.SetPrecision(prec);
        if(!scsv.GetAppendMode()){
          Log->AddFileInfo("fea_data/Rot_FEA_mkbound_xx.csv", "Saves information of rotations of each node.");
          //-Saves head.
          //-Guarda cabecera.
          scsv.SetHead();
          scsv << "nstep;time [s];dt [s]";
          for(unsigned n=0;n<NodeCount;n++)scsv << fun::PrintStr("rot_%d [rad]",n);  //-Rotations. | Rotaciones.
          scsv << jcsv::Endl();
        }
        tdouble3 sizegb=BodyFEA->GetSize();
        double sx=sizegb.x,sy=sizegb.y,sz=sizegb.z;
        const tdouble3 size=TDouble3(sx,sy,sz);
        double* beamrot=new double[NodeCount];
        memset(beamrot,0,sizeof(double)*NodeCount);
        JBeamPoints::ComputeBeamRot(NodeCount,NodInitPos,BodyFEA->GetPosArray(),size,beamrot,NULL,Simulate2D);
        //-Saves data.
        //-Guarda datos.
        scsv.SetData();
        scsv << nstep << timestep << dt;
        for(unsigned n=0;n<NodeCount;n++)scsv << beamrot[n];//-Rotations.| Rotaciones.
        scsv << jcsv::Endl();
        scsv.SaveData();

        delete[] beamrot;beamrot=NULL;
      }
    }
  }
}

//==============================================================================
/// Saves positions and forces of each node in a csv file.
/// Guarda posiciones y fuerzas de cada nodo en un fichero csv.
///------------------------------------------------------------------------------
/// \param dt        Step time of the simulation [s].
/// \param nstep     Number of step of the simulation.
/// \param timestep  The current time of the simulation [s].
/// \param idpc      Array of particle ids.
/// \param velrho    Array of particle velocities.
/// \param codec     Array of particle codes.
/// \param acec      Array of particle accelerations (optional).
//==============================================================================
void JChronoObjectFEA::SaveDebugCsv(const double dt,const unsigned nstep
  ,const double timestep,const unsigned* idpc,const tfloat4* velrho
  ,const typecode* codec,const tfloat3* acec)const{
  //-Only for debug.
  //-Solo para debug.
  const double start =TimeStart; //-Start time. | Tiempo de inicio.
  const double finish=TimeFinish;//-End time. | Tiempo de finalizacion.
  const double dtout =DtOut;     //-Save frequency. | Frecuencia de guardado.
  const unsigned prec=Precision; //-Number of digits to save. | Numero de digitos a guardar.

  bool savedata=false;
  if(start<=timestep && timestep<=finish) savedata=!(timestep<(floor((timestep-dt)/dtout)+1.0)*dtout);
  
  if(savedata && Debug){
    std::string path=AppInfo.GetDirOut()+DataDir+"/";
    if(!fun::DirExists(path))fun::MkdirPath(path);

    //-Velocities of each particle.
    //-Velocidades  de cada particula.
    {
      const std::string file=path+fun::PrintStr("Debug_FEA_vel_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("Debug_FEA_vel_XX.csv", "Saves information of velocities FOR DEBUG.");  
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        int npc=int(Np);
        for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code)scsv << fun::PrintStr("vel_%d.x",idpc[p]) << fun::PrintStr("vel_%d.y",idpc[p]) << fun::PrintStr("vel_%d.z",idpc[p]);
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      int npc=int(Np);
      for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code)scsv << velrho[p].x << velrho[p].y << velrho[p].z ;
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
    //-Densities of each particle.
    //-Densidades  de cada particula.
    {
      const std::string file=path+fun::PrintStr("Debug_FEA_rhop_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("Debug_FEA_rhop_XX.csv", "Saves information of rhop FOR DEBUG.");  
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        int npc=int(Np);
        for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code)scsv << fun::PrintStr("rhop_%d",idpc[p]);
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      int npc=int(Np);
      for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code)scsv << velrho[p].w;
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
    //-Accelerations of each particle.
    //-Aceleraciones de cada particula.
    if(acec){
      const std::string file=path+fun::PrintStr("Debug_FEA_ace_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("Debug_FEA_ace_XX.csv", "Saves information of accelerations FOR DEBUG.");  
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        int npc=int(Np);
        for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code)scsv << fun::PrintStr("ace_%d.x",idpc[p]) << fun::PrintStr("ace_%d.y",idpc[p]) << fun::PrintStr("ace_%d.z",idpc[p]);
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      int npc=int(Np);
      for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code){
        const tfloat3 ace=acec[p];
        scsv << ace.x << ace.y << ace.z;
      }
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
    //-Forces of each particle.
    //-Fuerzas de cada particula.
    if(acec){
      const std::string file=path+fun::PrintStr("Debug_FEA_face_%u.csv",Mkbound);
      jcsv::JSaveCsv2 scsv(file,true,AppInfo.GetCsvSepComa());
      if(!scsv.GetAppendMode()){
        Log->AddFileInfo("Debug_FEA_face_XX.csv", "Saves information of forces FOR DEBUG.");  
        scsv.SetHead();
        scsv << "nstep;time [s];dt [s]";
        int npc=int(Np);
        for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code)scsv << fun::PrintStr("face_%d.x",idpc[p]) << fun::PrintStr("face_%d.y",idpc[p]) << fun::PrintStr("face_%d.z",idpc[p]);
        scsv << jcsv::Endl();
      }
      //-Saves data.
      //-Guarda datos.
      scsv.SetData();
      scsv << nstep << timestep << dt;
      int npc=int(Np);
      for(int p=0;p<npc;p++)if(CODE_GetTypeAndValue(codec[p])==Code){
        const tfloat3 face=acec[p]*Massp;
        scsv << face.x << face.y << face.z;
      }
      scsv << jcsv::Endl();
      scsv.SaveData();
    }
  }
}

//==============================================================================
/// Saves VTK with nodes and blocks of beam.
/// Guarda VTK con nodos y bloques de la viga.
///------------------------------------------------------------------------------
/// \param fname     Name of the file to save. | Nombre del fichero a guardar.
/// \param fnum      Number of the file to save. | Numero del fichero a guardar
//==============================================================================
void JChronoObjectFEA::SaveVtkBeam(std::string fname,int fnum)const{
  const std::string fnamevtk=fname+".vtk";
  const std::string file=AppInfo.GetDirOut()+(fnum<0? fnamevtk: fun::FileNameSec(fnamevtk,fnum));
  if(NodeCount){
    const tdouble3* nodpos=BodyFEA->GetPosArray();
    JSpVtkShape ss;
    ss.AddPoints(NodeCount,nodpos,0);
    ss.AddLines(NodeCount,nodpos,1);
    if(Simulate2D){
      //-Draw 2D beam width as a flat band.
      const double hwidth=BeamWidth/2.f;
      tdouble3 psa0,psb0;
      for(unsigned cn=0;cn<NodeCount;cn++){
        const tdouble3 ps=nodpos[cn];
        tdouble3 vec1,vec2;
        JBeamPoints::ComputeNodeVectors2D(cn,NodeCount,nodpos,UniVec,vec1,vec2);
        const tdouble3 psa=ps-(vec1*hwidth);
        const tdouble3 psb=ps+(vec1*hwidth);
        if(cn>0)ss.AddQuad(psa0,psb0,psb,psa,3);
        psa0=psa; psb0=psb;
      }
    }
    else if(BodyFEA->GetShape()==JChBodyFEA::TpShape::Circular){
      //-Draw circular 3D beam section using VTK shape tools.
      const double radius=BodyFEA->GetRadius();
      for(unsigned cn=0;cn+1<NodeCount;cn++)ss.AddCylinder(nodpos[cn],nodpos[cn+1],radius,4);
    }
    else{
      //-Draw rectangular 3D beam section using VTK shape tools.
      const tdouble3 size=BodyFEA->GetSize();
      const double hwidth=size.y/2.;
      const double hthick=size.z/2.;
      tdouble3* vec1n=new tdouble3[NodeCount];
      tdouble3* vec2n=new tdouble3[NodeCount];
      JBeamPoints::ComputeAllNodeVectors3D(NodeCount,nodpos,vec1n,vec2n);
      for(unsigned cn=0;cn+1<NodeCount;cn++){
        tdouble3 vec1=fgeo::VecUnitary(vec1n[cn]+vec1n[cn+1]);
        tdouble3 vec2=fgeo::VecUnitary(vec2n[cn]+vec2n[cn+1]);
        if(fun::IsEqual(vec1,TDouble3(0),DBL_EPSILON))vec1=vec1n[cn];
        if(fun::IsEqual(vec2,TDouble3(0),DBL_EPSILON))vec2=vec2n[cn];
        const tdouble3 p0=nodpos[cn]-vec1*hwidth-vec2*hthick;
        ss.AddBoxSizeVec(p0,nodpos[cn+1]-nodpos[cn],vec1*(2.*hwidth),vec2*(2.*hthick),4);
      }
      delete[] vec1n; vec1n=NULL;
      delete[] vec2n; vec2n=NULL;
    }
    ss.SaveVtk(file,"tag");
  }
}

//==============================================================================
/// Experimental feature; not fully implemented yet!!
//------------------------------------------------------------------------------
/// Saves VTK with the external surface occupied by FEA particles.
/// Guarda VTK con la superficie externa ocupada por las particulas FEA.
//------------------------------------------------------------------------------
// \param part  Next part to save.
//==============================================================================
void JChronoObjectFEA::SaveVtkParticleGeometry(unsigned part)const{
  if(!BodyFEA || !Count || !NodeCount || !PartNodNum || !PartNodPos)return;
  const tdouble3* nodpos=BodyFEA->GetPosArray();
  if(!nodpos)return;

  const double radius=Dp/2.;
  const unsigned slicecount=max(1,unsigned(ceil(BeamLen/Dp))+2);
  double* sumz =new double  [slicecount];
  unsigned* nslice=new unsigned[slicecount];
  for(unsigned cs=0;cs<slicecount;cs++){
    sumz[cs]=0;
    nslice[cs]=0;
  }
  double georadius=radius;
  for(unsigned cid=0;cid<Count;cid++){
    const unsigned cn=PartNodNum[cid];
    if(cn+1>=NodeCount)continue;
    const tfloat3 pnp=PartNodPos[cid];
    unsigned cs=unsigned(floor(((double(cn)+double(pnp.z))*SegLen)/Dp+0.5));
    if(cs>=slicecount)cs=slicecount-1;
    const double px=double(pnp.x);
    const double py=double(pnp.y);
    const double pr=sqrt(px*px+py*py);
    sumz[cs]+=double(cn)+double(pnp.z);
    georadius=max(georadius,pr+radius);
    nslice[cs]++;
  }

  JSpVtkShape ss;
  for(unsigned cs=0;cs<slicecount;cs++)if(nslice[cs]){
    const double invn=1./double(nslice[cs]);
    double nodepos=sumz[cs]*invn;
    if(nodepos<0)nodepos=0;
    if(nodepos>double(NodeCount-1))nodepos=double(NodeCount-1);
    unsigned cn=unsigned(floor(nodepos));
    if(cn+1>=NodeCount)cn=NodeCount-2;
    const double f=nodepos-double(cn);
    const tdouble3 ps=nodpos[cn]+(nodpos[cn+1]-nodpos[cn])*f;
    ss.AddSphere(ps,georadius,Mkbound);
  }

  if(!part)Log->AddFileInfo(AppInfo.GetDirOut()+"FeaVtk/FeaPartGeo_mkbound_??_????.vtk","Saves VTK file with the external geometry occupied by FEA particles.");
  const std::string file=AppInfo.GetDirOut()+fun::FileNameSec(fun::PrintStr("FeaVtk/FeaPartGeo_mkbound_%u.vtk",Mkbound),part);
  ss.SaveVtk(file,"mkbound");

  delete[] sumz;   sumz=NULL;
  delete[] nslice; nslice=NULL;
}

//==============================================================================
/// Saves VTK with force in nodes.
//==============================================================================
void JChronoObjectFEA::SaveVtkNodeForces(unsigned part)const{
  const unsigned n=NodeCount;
  JDataArrays arrays;
  arrays.AddArray("Pos"  ,n,BodyFEA->GetPosArray()  ,false);
  arrays.AddArray("Force",n,BodyFEA->GetForceArray(),false);
  unsigned* vid=arrays.CreateArrayPtrUint("Idn",n,false);
  for(unsigned cn=0;cn<n;cn++)vid[cn]=cn;
  //-Generates vtk file.
  if(!part)Log->AddFileInfo("FeaVtk/FeaNodeForces_mkbound_??_????.vtk","Saves VTK file with FEA node forces.");
  const std::string file=AppInfo.GetDirOut()+fun::FileNameSec(fun::PrintStr("FeaVtk/FeaNodeForces_mkbound_%u.vtk",Mkbound),part);
  JSpVtkData::Save(file,arrays,"Pos");
}

//==============================================================================
/// Saves the particle assigment to blocks.
/// Guarda la asignacion de particulas a los bloques.
//==============================================================================
void JChronoObjectFEA::SaveVtkBlock()const{
  //-Represents the blocks.
  //-Representa los bloques.
  if(InitPos && Blockp){
    JDataArrays arrays;
    arrays.AddArray("Pos",Count,InitPos,false);
    arrays.AddArray("Block",Count,Blockp,false);
    Log->AddFileInfo(AppInfo.GetDirOut()+"FeaVtk/CfgFeaBlocks_mkbound_xx_All.vtk","Saves VTK file with FEA blocks.");
    //-Generates vtk file.
    //-Genera fichero VTK.
    const std::string file=AppInfo.GetDirOut()+fun::PrintStr("FeaVtk/CfgFeaBlocks_mkbound_%u_All.vtk",Mkbound);
    JSpVtkData::Save(file,arrays,"Pos");
  }
}

//==============================================================================
/// Saves node data for each PART.
/// Guarda datos de los nodos para cada PART.
///------------------------------------------------------------------------------
/// \param part  Next part to save.
//==============================================================================
void JChronoObjectFEA::SaveVtkNodes(unsigned part)const{
  unsigned vpossize=0;
  tfloat3*  vpos=NULL;  //-Node positions.   | Posiciones de nodos.
  const unsigned ncount=NodeCount;  //-Number of nodes. | Numero de nodos.
  
  //-Allocate memory for auxiliary arrays.
  //-Reserva memoria para los arrays auxiliares.
  if(ncount>vpossize){
    vpossize=ncount;
    vpos=fun::ResizeAlloc(vpos,0,vpossize);
  }

  //-Represents nodes as sphere shape connected by lines.
  //-Representa nodos como forma de esfera conectada por lineas.
  {
    JSpVtkShape ss;
    for(unsigned cn=0;cn<ncount;cn++)vpos[cn]=ToTFloat3(BodyFEA->GetPos(cn));
    ss.AddLines(ncount,vpos,int(Mkbound));
    const float dist=(ncount>=2? fgeo::PointsDist(vpos[0],vpos[1])/10: 1);
    for(unsigned cn=0;cn<ncount;cn++)ss.AddSphere(vpos[cn],dist,int(Mkbound));
    //for(unsigned cn=0;cn<ncount;cn++)ss.AddPoints(vpos[cn],int(Mkbound));
    //-Generates vtk file.
    //-Genera fichero VTK.
    if(!part)Log->AddFileInfo(AppInfo.GetDirOut()+"FeaVtk/FeaNodes_mkbound_xx_????.vtk","Saves VTK file with FEA node spheres.");
    const std::string file=AppInfo.GetDirOut()+fun::FileNameSec(fun::PrintStr("FeaVtk/FeaNodes_mkbound_%u.vtk",Mkbound),part);
    ss.SaveVtk(file,"Beam");
  }
  //-Deletes temporal arrays.
  //-Elimina arrays temporales.
  delete[] vpos;   vpos=NULL;
}
//<vs_chronofea_end>
#endif //DISABLE_CHRONO
