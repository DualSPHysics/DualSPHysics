/*
 <DUALSPHYSICS> Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JChronoObjectsFea.cpp \brief Implements the class \ref JChronoObjectsFea.

#ifndef DISABLE_CHRONO

//<vs_chronofea_ini>
#include "JChronoObjectsFea.h"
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
  #include "JChronoObjectsFea_ker.h"
  #include "FunctionsCuda.h"
  #include "JSphGpu_ker.h"
#endif //_WITHGPU

#include <algorithm>
#include <cmath>
#include <vector>

//==============================================================================
/// Calculates and returns the inertia from size and shape
/// Calcula y devuelve la inercia a partir del tamaño y forma
/// ----------------------------------------------------------------------------
/// \param size     Size of the beam
/// \param tshape   Shape of the beam
/// \return inertia 3-D inertia
//==============================================================================
inline tdouble3 GetInertia(const tdouble3 size,const double r=0
  ,JChBodyFea::TpShape tshape=JChBodyFea::TpShape::Rectangular){
  const double sx=size.x;
  const double sy=size.y;
  const double sz=size.z;

  tdouble3 inertia=TDouble3(0);
  inertia.y=sy*(sz*sz*sz)/12.0;
  inertia.z=sz*(sy*sy*sy)/12.0;

  if(tshape==JChBodyFea::TpShape::Circular){
    const double pi=std::acos(-1.0);
    inertia.y=inertia.z=pi*r*r*r*r/4.0;
  }
  return inertia;
}

//==============================================================================
/// Calculates and returns the inertia from size and shape
/// Calcula y devuelve la inercia a partir del tamaño y forma
/// ----------------------------------------------------------------------------
/// \param size     Size of the beam
/// \param tshape   Shape of the beam
/// \return inertia 3-D inertia
//==============================================================================
inline tdouble3 GetInertia(const JChBodyFea* body){
  if(!body)fun::Run_ExceptioonFun(fun::PrintStr("Body is missing."));
  const tdouble3 size=body->GetSize();
  const double r=body->GetRadius();
  const JChBodyFea::TpShape tshape=body->GetShape();
  return GetInertia(size,r,tshape);
}
//==============================================================================
/// Returns the index where the given mkbound is allocated.
/// Devuelve el indice donde esta asignado el mkbound dado.
/// ----------------------------------------------------------------------------
/// \param ftobjs   Array of floating data structure.
/// \param ftcount  Number of floating objects.
/// \param mkbound  Identifier of the required floating object.
/// \return ftidx   Index of the array where the given mkbound is allocated.
//==============================================================================
int GetFtDataByMkbound(const StFloatingData* ftobjs,const unsigned ftcount
  ,const unsigned mkbound){
  int ftidx=-1;
  if(ftobjs && ftcount)for(unsigned f=0;f<ftcount && ftidx<0;f++)if(mkbound==ftobjs[f].mkbound)ftidx=f;
  return(ftidx);
}

#ifdef _WITHGPU
//==============================================================================
/// Checks the error of a CUDA function and throws an exception with the given 
/// message if it is not successful.
//==============================================================================
void CheckCuda(cudaError_t err, const char* msg){
  if(err != cudaSuccess) 
    fun::Run_ExceptioonFun(fun::PrintStr("%s: %s",msg,cudaGetErrorString(err)));
}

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
    err=cudaMemcpy(dst,src,sizeof(double3)*size,cudaMemcpyHostToDevice);
    CheckCuda(err,"DataUp(double3)");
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
    err=cudaMemcpy(dst,src,sizeof(unsigned)*size,cudaMemcpyHostToDevice);
    CheckCuda(err,"DataUp(unsigned)");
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
void DataUp(double* dst,const double* src,const unsigned size){
  if(size){
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(double)*size,cudaMemcpyHostToDevice);
    CheckCuda(err,"DataUp(double)");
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
void DataUp(double2* dst,const tdouble2* src,const unsigned size){
  if(size){
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(double2)*size,cudaMemcpyHostToDevice);
    CheckCuda(err,"DataUp(double2)");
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
void DataUp(float3* dst,const tfloat3* src,const unsigned size){
  if(size){
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(float3)*size,cudaMemcpyHostToDevice);
    CheckCuda(err,"DataUp(float3)");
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
    err=cudaMemcpy(dst,src,sizeof(float3)*size,cudaMemcpyDeviceToHost);
    CheckCuda(err,"DataDown(float3)");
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
void DataDown(tdouble3* dst,const double3* src,const unsigned size){
  if(size){
    if(sizeof(tdouble3)!=sizeof(double3))
      fun::Run_ExceptioonFun("DataDown(tdouble3): tdouble3 and double3 size mismatch.");
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(tdouble3)*size,cudaMemcpyDeviceToHost);
    CheckCuda(err,"DataDown(tdouble3)");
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
void DataDown(tfloat4* dst,const float4* src,const unsigned size){
  if(size){
    if(sizeof(tfloat4)!=sizeof(float4))
      fun::Run_ExceptioonFun("DataDown(tfloat4): tfloat4 and float4 size mismatch.");
    cudaError_t err;
    err=cudaMemcpy(dst,src,sizeof(tfloat4)*size,cudaMemcpyDeviceToHost);
    CheckCuda(err,"DataDown(tfloat4)");
  }
}
#endif //_WITHGPU

JChronoData* JChronoObjectsFea::ChronoDataXml;

//##############################################################################
//# JChronoObjectsFea
//##############################################################################
/// \brief Manages a set of JChronoObjectFea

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
JChronoObjectsFea::JChronoObjectsFea(const JXml* sxml,const std::string& place
  ,bool cpu,bool simulate2D,double dp,unsigned casenfixed,const JSphMk* mkinfo
  ,JChronoData* chronodataxml,tfloat3 g)
  :Log(AppInfo.LogPtr()),Cpu(cpu),Simulate2D(simulate2D),Dp(dp),CaseNfixed(casenfixed)
  ,MkInfo(mkinfo),Gravity(g)
{
  //if(!simulate2D)Run_Exceptioon("3D-Simulations are disabled using FEA since it does not work properly.");
  ClassName="JChronoObjectsFea";
  Reset();
  ChronoDataXml=chronodataxml;
  LoadXml(sxml,place);
}

//==============================================================================
/// Destructor
//==============================================================================
JChronoObjectsFea::~JChronoObjectsFea(){
  for(unsigned c=0;c<ChObjFeaCount;c++)delete ChFeaList[c];
  Reset();
}

//==============================================================================
/// Initialisation of variables.
/// Inicializacion de variables.
//==============================================================================
void JChronoObjectsFea::Reset(){
  ChObjFeaCount=0;
  ChFeaList.clear();
}

//==============================================================================
/// Loads data from XML file.
/// Carga datos del fichero XML.
///-------------------------------------------------------------------------------
/// \param sxml   Manage the XML document using library TinyXML.
/// \param place  Starting tag to read the configuration in the XML.
//==============================================================================
void JChronoObjectsFea::LoadXml(const JXml* sxml,const std::string& place){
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
void JChronoObjectsFea::ReadXml(const JXml* sxml,TiXmlElement* lis){
  if(!ChronoDataXml)  Run_Exceptioon("Chrono data is missing while reading FEA configuration.");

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
    bool userot=(sxml->GetAttributeBool(ele,"userot",true,true));
    //-Read the mkbound values. | Lee los valores de mkbound.
    std::vector<unsigned> mkbounds;
    JRangeFilter rg(sxml->GetAttributeStr(ele,"mkbound"));
    rg.GetValues(mkbounds);
    const unsigned nmkbounds=unsigned(mkbounds.size());
    for(unsigned cmk=0;cmk<nmkbounds;cmk++){
      const word mkbound=word(mkbounds[cmk]);
      //-Check if exists. | Comprueba si existe.
      const JChBody* body=ChronoDataXml->GetBodyByMk(mkbound);
      if(!body || !body->GetUseFea())Run_Exceptioon(fun::PrintStr("The FEA body (mkbound=%u) is missing. Check if it was created using <feafloating>.",mkbound));
      //-Creates each FEA object. |Crea cada objeto FEA.
      JChronoObjectFea* chronofea=new JChronoObjectFea(sxml,ele,mkbound,Cpu,Simulate2D
       ,Dp,CaseNfixed,Gravity,savedata,savevtknodes,savevtkgeo,sdata,"fea_data",usech,userot,dg);	//-Create the object to manage the particles. | Crea el objeto para gestionar las particulas.
      ChFeaList.push_back(chronofea);	//-Add to the vector. | Agrega al vector.
    }
    ele=ele->NextSiblingElement();
  }
  ChObjFeaCount=(unsigned)ChFeaList.size();
  if(!ChObjFeaCount)Run_Exceptioon("There are no \'configfea\'");
}

//==============================================================================
/// Configures the particles of each JChronoObjectFea object. 
/// Configura las particulas de cada objeto JChronoObjectFea.
///------------------------------------------------------------------------------
/// \param np       Number of particles in the domain. 
/// \param idp      Array of particle ids.
/// \param code     Array of particle codes.
/// \param pos      Array of particle positions.
/// \param boundnor Array of Normal (x,y,z) pointing from boundary particles to ghost nodes.
//==============================================================================
void JChronoObjectsFea::ConfigDomain(const unsigned np,const unsigned* idp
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
/// Initialisation of parametres of each JChronoObjectFea object.
/// Inicializacion de los parametrosde cada objeto JChronoObjectFea.
///------------------------------------------------------------------------------
/// \param ftobjs     Array of structures with the floating object information.
/// \param ftcount    Number of floating bodies. 
/// \param casnpb     Number of particles of the boundary block.
/// \param chronolib  Pointer to the interface between DualSPHysics and Chrono.
/// \param timemax    Time of simulation.
//==============================================================================
void JChronoObjectsFea::Init(const StFloatingData* ftobjs,const unsigned ftcount
  ,const unsigned casnpb,DSPHChronoLib* chronolib,const double timemax){
  for(unsigned c=0;c<ChObjFeaCount;c++){
    JChronoObjectFea* objfea=ChFeaList[c];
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
/// Stores the stress of each each JChronoObjectFea object.
/// Almacena el estres de cada objeto JChronoObjectFea.
///------------------------------------------------------------------------------
/// \param np      Number of particles in the domain. 
/// \param idp     Array of particle ids.
/// \param pos     Array of particle positions.
/// \param stress  Array of particle stress.
//==============================================================================
void JChronoObjectsFea::GetStress(const unsigned np,const unsigned* idp
  ,const tdouble3* pos,double* stress){
  std::fill(stress,stress+np,0.0);
  for(unsigned c=0;c<ChObjFeaCount;c++)
    ChFeaList[c]->GetStress(np,idp,pos,stress);
}

//==============================================================================
/// Applies forces to each JChronoObjectFea object. 
/// Aplica fuerzas a cada objeto JChronoObjectsFea.
///------------------------------------------------------------------------------
/// \param acec      Array of accelerations.
/// \param ridpmot   Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param timestep  The current time of the simulation.
//==============================================================================
void JChronoObjectsFea::ComputeForcesCpu(const tfloat3* acec,const unsigned* ridpmot
  ,JDsFtForcePoints* ftpoints,const double timestep){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->ComputeForcesCpu(acec,ridpmot,ftpoints,timestep);
}

//==============================================================================
/// Assigns mooring force points to FEA nodes.
/// Asigna los puntos de fuerza de amarre a nodos FEA.
//==============================================================================
void JChronoObjectsFea::ConfigMooringForcePoints(JDsFtForcePoints* ftpoints){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->ConfigMooringForcePoints(ftpoints);
}

//==============================================================================
/// Updates mooring force points with their assigned FEA node position and velocity.
/// Actualiza los puntos de amarre con posicion y velocidad del nodo FEA asignado.
//==============================================================================
void JChronoObjectsFea::SyncMooringForcePoints(JDsFtForcePoints* ftpoints){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->SyncMooringForcePoints(ftpoints);
}

#ifdef _WITHGPU
//==============================================================================
/// Applies forces to each JChronoObjectFea object. 
/// Aplica fuerzas a cada objeto JChronoObjectsFea.
///------------------------------------------------------------------------------
/// \param aceg        Array of accelerations.
/// \param ridpmotg    Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param timestep    The current time of the simulation.
//==============================================================================
void JChronoObjectsFea::ComputeForcesGpu(const float3* aceg,const unsigned* ridpmotg
  ,JDsFtForcePoints* ftpoints,const double timestep){
  //-Apply forces to each beam.
  //-Aplica fuerzas a cada viga.
  for(unsigned c=0;c<ChObjFeaCount;c++){
    JChronoObjectFea* objfea=ChFeaList[c];
    objfea->ComputeForcesGpu(aceg,ridpmotg,ftpoints,timestep);
  }
}
#endif //_WITHGPU

//==============================================================================
/// Computes the motion for each JChronoObjectFea object on CPU.
//==============================================================================
void JChronoObjectsFea::RunMotionCpu(double dt,const JSphCpu* sphcpu
  ,const unsigned* ridpmot,const unsigned* idp,tdouble3* pos
  ,unsigned* dcell,tfloat4* velrho,typecode* code
  ,tfloat3* boundnor,unsigned nstep,double timestep)
{
  for(unsigned c=0;c<ChObjFeaCount;c++)
    ChFeaList[c]->RunMotionCpu(dt,sphcpu,ridpmot,idp,pos,dcell,velrho,code,boundnor,nstep,timestep);
}

#ifdef _WITHGPU
//==============================================================================
/// Computes the motion for each JChronoObjectFea object on GPU.
//==============================================================================
void JChronoObjectsFea::RunMotionGpu(bool periactive,double dt,const unsigned* ridpmot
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
void JChronoObjectsFea::SavePart(unsigned part){
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->SavePart(part);
}

//==============================================================================
/// Returns true if there is some FEA object with the given mkbound. 
/// Retorna true si hay algun objeto FEA con el mkbound dado.
///------------------------------------------------------------------------------
/// \param mkbound  The mkbound to search.
/// \return usefea  True if the required mkbound uses FEA.
//==============================================================================
bool JChronoObjectsFea::UseFea(const word mkbound)const{
  bool usefea=false;
  for(unsigned c=0;c<ChObjFeaCount && !usefea;c++)if(mkbound==ChFeaList[c]->GetMkBound())usefea=true;
  return (usefea);
}

//==============================================================================
/// Shows FEA configuration using Log.
/// Muestra la configuracion FEA usando Log.
//==============================================================================
void JChronoObjectsFea::VisuConfig(std::string txhead,std::string txfoot)const{
  if(!txhead.empty())Log->Print(txhead);
  Log->Printf("  FEA objects...: %u",ChObjFeaCount);
  for(unsigned c=0;c<ChObjFeaCount;c++)ChFeaList[c]->VisuConfig();
  if(!txfoot.empty())Log->Print(txfoot);
}

//##############################################################################
//# JChronoObjectFea
//##############################################################################
/// \brief Manages the particles of a Chrono FEA Object  

//==============================================================================
/// Constructor
/// ----------------------------------------------------------------------------
/// \param sxml            Manage the XML document using library TinyXML.
/// \param lis             Starting tag to read the configuration in the XML.
/// \param mkbound         Initial distance between particles.
/// \param dp              Manages the info of particles according Mk.
/// \param simulate2d      Indicates if the simulation is in 2-Dimension.
/// \param savecsv         Indicates if the data is saved in a CSV file.
/// \param savevtknodes    Indicates if the node VTK files are generated.
/// \param savevtkgeometry Indicates if the geometry VTK files are generated.
/// \param cpu             Indicates if the simulation is executed only on CPU.
/// \param debug           Indicates if the debug mode is enabled to show extra info.
//==============================================================================
JChronoObjectFea::JChronoObjectFea(const JXml* sxml,TiXmlElement* lis
  ,word mkbound,bool cpu,bool simulate2d,double dp,unsigned casenfixed
  ,tfloat3 g,bool savecsv,bool savevtknodes,bool savevtkgeometry,const StSaveData &sdata
  ,std::string path,bool usechrono,bool userot,bool debug)
  :Log(AppInfo.LogPtr()),Mkbound(mkbound),Cpu(cpu),Dp(dp),Simulate2D(simulate2d)
  ,CaseNfixed(casenfixed),Gravity(g),SvCsv(savecsv),SvVtkNodes(savevtknodes)
  ,SvVtkGeometry(savevtkgeometry),UseChrono(usechrono)
  ,UseRot(userot),DataDir(path),Debug(debug)
{
  BodyFea=NULL;  
  LinearForce=NULL;  LinearLoad=NULL;

  InitPos=NULL;     InitBoundNor=NULL; DebugInitPos=NULL;
  PartNodNum=NULL;  PartNodPos=NULL;   PartNodNor=NULL; PartRelPos=NULL;
#ifdef _WITHGPU
  PartNodNumg=NULL; PartNodPosg=NULL;  PartNodNorg=NULL;
#endif
  NodVec1=NULL;     NodVec2=NULL; NodInitPos=NULL; NodInitVec1=NULL; NodInitVec2=NULL; NodInitRot=NULL;
  SegTan0=NULL;     SegTan1=NULL; SegFrameLen=NULL;
#ifdef _WITHGPU
  CpyPosxy=NULL;    CpyPosz=NULL;     CpyBoundNor=NULL;
  CpyPosxyg=NULL;   CpyPoszg=NULL;    CpyBoundNorg=NULL;
  NodPosg=NULL;     NodVec1g=NULL;    NodVec2g=NULL;
  SegTan0g=NULL;    SegTan1g=NULL;    SegFrameLeng=NULL;
  SphForce=NULL;    SphForceg=NULL;   SphForceCount=0;
#endif

  Idp=NULL;         //-Arrays for particles.
  BlockPos=NULL;    Blockp=NULL; //-Arrays for Blocks.
  MooringPtNode=NULL; MooringPtOffset=NULL;

  Reset();
  ClassName="JChronoObjectFea";
  Mkbtxt=fun::PrintStr("(mkbound=%u)",Mkbound);
  if(SvCsv)SetSaveData(sdata);
  ReadXml(sxml,lis);
}

//==============================================================================
/// Destructor
//==============================================================================
JChronoObjectFea::~JChronoObjectFea(){
  FreeMemory();
}

//==============================================================================
/// Initialisation of variables.
/// Inicializacion de variables.
//==============================================================================
void JChronoObjectFea::Reset(){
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

  ForceFileName=LoadFileName="";
  LinearVelini=AngularVelini=UniVec=TDouble3(0);
  DtOut=0;   Precision=6;
  Length=0;  SegLen=0; BeamLen=0;
  Code=0;    FtIdx=-1;  //ForceCount=0;
  Massp=0;

  MooringPtCount=0;

  Pa0=Pb0=TDouble3(DBL_MAX);
}

//==============================================================================
/// Frees array and pointer memory.
/// Libera la memoria de arrays y punteros.
//==============================================================================
void JChronoObjectFea::FreeMemory(){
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
  delete[] NodVec1;     NodVec1=NULL;
  delete[] NodVec2;     NodVec2=NULL;
  delete[] NodInitPos;  NodInitPos=NULL;
  delete[] NodInitVec1; NodInitVec1=NULL;
  delete[] NodInitVec2; NodInitVec2=NULL;
  delete[] NodInitRot;  NodInitRot=NULL;
  delete[] SegTan0;     SegTan0=NULL;
  delete[] SegTan1;     SegTan1=NULL;
  delete[] SegFrameLen; SegFrameLen=NULL;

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
    if(NodPosg     )cudaFree(NodPosg);      NodPosg=NULL;
    if(NodVec1g    )cudaFree(NodVec1g);     NodVec1g=NULL;
    if(NodVec2g    )cudaFree(NodVec2g);     NodVec2g=NULL;
    if(SegTan0g    )cudaFree(SegTan0g);     SegTan0g=NULL;
    if(SegTan1g    )cudaFree(SegTan1g);     SegTan1g=NULL;
    if(SegFrameLeng)cudaFree(SegFrameLeng); SegFrameLeng=NULL;
  }
  FreeGpuForceBuffer();
#endif

  //-Arrays for particles
  delete[] Idp; Idp=NULL;

  //-Arrays for blocks
  if(BlockPos)delete[] BlockPos;  
  if(Blockp)  delete[] Blockp;    
  BlockPos=NULL; Blockp  =NULL;
 
  //-Arrays for mooring points.
  FreeMooringForcePoints();
}


//==============================================================================
/// Allocate memory for particle arrays. 
/// Reserva memoria para los arrays de particulas.
/// ----------------------------------------------------------------------------
/// \param usenormals    Indicates if it is using normals.
//==============================================================================
void JChronoObjectFea::AllocateParticleArray(bool usenormals){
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

      Idp=new unsigned[Count];
      if(Debug)Blockp=new unsigned[Count];
    }
    catch(const std::bad_alloc){ 
      FreeMemory();
      Run_Exceptioon(fun::PrintStr("Could not allocate the requested memory beam particles.")); 
    }
    memset(Idp,0,sizeof(unsigned)*Count);
    if(Blockp)memset(Blockp,0,sizeof(unsigned)*Count);
  }
}

//==============================================================================
/// Frees arrays for mooring force points.
/// Libera arrays de puntos de fuerza de amarre.
//==============================================================================
void JChronoObjectFea::FreeMooringForcePoints(){
  delete[] MooringPtNode;   MooringPtNode=NULL;
  delete[] MooringPtOffset; MooringPtOffset=NULL;
  MooringPtCount=0;
}

#ifdef _WITHGPU
//==============================================================================
/// Frees reusable GPU/CPU buffers for SPH force transfer.
/// Libera buffers reutilizables GPU/CPU para transferir fuerzas SPH.
//==============================================================================
void JChronoObjectFea::FreeGpuForceBuffer(){
  delete[] SphForce; SphForce=NULL;
  if(SphForceg)cudaFree(SphForceg); SphForceg=NULL;
  SphForceCount=0;
}
#endif

//==============================================================================
/// Reads list of initial conditions in the XML node.
/// Lee la lista de condiciones iniciales en el XML.
///------------------------------------------------------------------------------
/// \param sxml  Manage the XML document using library TinyXML.
/// \param lis   Element from library TinyXML which contains information about a XML tag.
//==============================================================================
void JChronoObjectFea::ReadXml(const JXml* sxml,TiXmlElement* lis){
  sxml->CheckElementNames(lis,true,"loadforces loadloads linearloads linearvelini angularvelini angularini velini omegaini");
  bool onlyfile=false;
  //-Forces from file.
  //-Fuerzas desde fichero.
  if(sxml->ExistsElement(lis,"loadforces")){
    TiXmlElement* ele=lis->FirstChildElement("loadforces");
    UseExtForce=true;
    ForceFileName=sxml->GetAttributeStr(ele,"file");
    onlyfile|=sxml->GetAttributeBool(ele,"onlyfile",true,false);
    if(ForceFileName.empty()) Run_ExceptioonFile(fun::PrintStr("File name cannot be empty."),sxml->ErrGetFileRow(ele)); 
  }
  if(sxml->ExistsElement(lis,"loadloads")){
    TiXmlElement* ele=lis->FirstChildElement("loadloads");
    UseExtLoad=true;
    LoadFileName=sxml->GetAttributeStr(ele,"file");
    onlyfile|=sxml->GetAttributeBool(ele,"onlyfile",true,false);
    if(LoadFileName.empty()) Run_ExceptioonFile(fun::PrintStr("File name cannot be empty."),sxml->ErrGetFileRow(ele)); 
  }
  FromSph=!onlyfile;
  //-Linear loads.
  //-Cargas lineales.
  {
    UseLinLoads=sxml->ReadElementBool(lis,"linearloads" ,"value",true,false);
    if(UseExtLoad)UseLinLoads=true;
  }

  //-Initial linear and angular velocities.
  //-Velocidades lineales y angulares iniciales.
  {
    const std::string linivel=(sxml->ExistsElement(lis,"linearvelini")? "linearvelini": "velini");
    const std::string angivel=(sxml->ExistsElement(lis,"angularvelini")? "angularvelini":
      (sxml->ExistsElement(lis,"angularini")? "angularini": "omegaini"));
    LinearVelini =sxml->ReadElementDouble3(lis,linivel,true);
    AngularVelini=sxml->ReadElementDouble3(lis,angivel,true);
  }
  //-Configures DPSHChronoLib with the initial data.
  //-Configura DPSHChronoLib con los datos iniciales.
  ConfigChronoLib();
}


//==============================================================================
/// Sets initial data for FEA objects in DSPHChronoLib.
/// Establece datos iniciales para los objetos FEA en DSPHChronoLib.
//==============================================================================
void JChronoObjectFea::ConfigChronoLib(){
  JChronoData* chronodataxml=JChronoObjectsFea::GetChronoData();
  if(!chronodataxml)Run_Exceptioon(fun::PrintStr("Chrono data is missing %s.",Mkbtxt.c_str()));
  JChBodyFea* body=(JChBodyFea* )chronodataxml->GetBodyByMk(Mkbound);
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
void JChronoObjectFea::AllocateBlockArray(){
  if(BlockCount){
    try{
      BlockPos=new tdouble3[BlockCount];
    }
    catch(const std::bad_alloc){ Run_Exceptioon(fun::PrintStr("Could not allocate the requested memory.")); }
    memset(BlockPos,0,sizeof(tdouble3)*BlockCount);
  }
}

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
void JChronoObjectFea::ConfigDomain(const JSphMkBlock* mkblock,const unsigned np
  ,const unsigned* idp,const typecode* code,const tdouble3* pos
  ,const tfloat3* boundnor)
{
  if(!mkblock || !idp || !pos)
    Run_Exceptioon(fun::PrintStr("Invalid input arrays in ConfigDomain %s.",Mkbtxt.c_str()));
  const bool usenormals=(boundnor!=NULL);
  //-Initialisation of variables.
  Mk=mkblock->Mk;
  Code=mkblock->Code;
  Count=mkblock->Count;
  IdBegin=mkblock->Begin;
  Np=np;
  if(!Count) Run_Exceptioon(fun::PrintStr("FEA object has no particles %s.", Mkbtxt.c_str()));
  if(IdBegin>Np || Count>Np-IdBegin)
    Run_Exceptioon(fun::PrintStr("FEA object particle range exceeds domain size %s.",Mkbtxt.c_str()));

  //-Allocate memory. Needed after Count initialisation.
  //-Reserva memoria. Necesario despues de la inicializacion de Count.
  AllocateParticleArray(usenormals); 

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
void JChronoObjectFea::Init(DSPHChronoLib* chronolib,const double timemax
  ,const JSphMk* mkinfo,const StFloatingData ftobj,const unsigned ftidx
  ,const unsigned casnpb){
  //-Reads the floating data. 
  //-Lee los datos del floating.
  Massp=ftobj.massp;
  FtIdx=ftidx;
  //-Reads the input data. 
  //-Lee los datos de entrada.
  if(!chronolib)Run_Exceptioon(fun::PrintStr("Chrono library is missing %s.",Mkbtxt.c_str()));
  const JChronoData* chdata=chronolib->GetChronoData();
  if(!chdata)Run_Exceptioon(fun::PrintStr("Chrono data is missing %s.",Mkbtxt.c_str()));
  BodyFea=(JChBodyFea*)chdata->GetBodyByMk(Mkbound);
  if(!BodyFea)Run_Exceptioon(fun::PrintStr("BodyFea is missing %s.",Mkbtxt.c_str()));
  BodyFea->SetFixed(!UseChrono);
  //UseGravity=BodyFea->GetUseGravity();

  //-Enables the stress calculation for 2D and 3D beams.
  ComputeStress=true;

  Pa0=BodyFea->GetNodeA().GetPos();
  Pb0=BodyFea->GetNodeB().GetPos();
  UniVec=fgeo::VecUnitary(Pb0-Pa0); //-Vector of direction normalized. | Vector de direccion normalizado.
  if(Simulate2D && fun::IsEqual(Pa0.y,Pb0.y,DBL_EPSILON))Yref=Pa0.y; //- Y reference for 2D cases

  //const tdouble3 fp=BodyFea->GetFirstPos()*UniVec;
  //const tdouble3 lp=BodyFea->GetLastPos ()*UniVec;
  //Backward=(fp>=lp);
  
  //-Gets the parameters of the beam. 
  //-Obtiene los parametros de la viga.
  NodeCount=BodyFea->GetNodeCount();

  if(NodeCount<2)Run_Exceptioon(fun::PrintStr("BodyFea must have at least 2 nodes %s.", Mkbtxt.c_str()));
  const double dist=fgeo::PointsDist(Pa0, Pb0);
  if(dist<=DBL_EPSILON) Run_Exceptioon(fun::PrintStr("The beam length cannot be 0 [m] %s.", Mkbtxt.c_str()));
  
  BlockCount=UseLinLoads?NodeCount:NodeCount+1;
  SegLen=std::abs(dist/(NodeCount-1));
  BeamLen=std::abs(dist);

  //-Checks data. 
  //-Comprueba datos.
  if(Simulate2D && fun::IsEqual(UniVec,TDouble3(0,1,0),DBL_EPSILON))
    Run_Exceptioon(fun::PrintStr("The axial direction of the beam in Y-direction is not allowed in 2D simulations."));
  if(!NodeCount) Run_Exceptioon(fun::PrintStr("Number of nodes of the BodyFea cannot be 0 %s." ,Mkbtxt.c_str()));
  if(!BlockCount)Run_Exceptioon(fun::PrintStr("Number of blocks of the BodyFea cannot be 0 %s.",Mkbtxt.c_str()));
  if(!SegLen)    Run_Exceptioon(fun::PrintStr("The length of each segment cannot be 0 [m] %s." ,Mkbtxt.c_str()));
  if(!BeamLen)   Run_Exceptioon(fun::PrintStr("The length of the beam cannot be 0 [m] %s." ,Mkbtxt.c_str()));
  if(!UseChrono) Log->PrintfWarning("This message is a notice: The use of Chrono is disabled for %s",Mkbtxt.c_str());
  
  //-Creates and configures the blocks to calculate forces and assign particle to each them. 
  //-Crea y configura los bloques para calcular fuerzas y asigna particulas a cada uno de ellos.
  // NOTE:
  // Blockp is only used for debug/VTK block visualisation.
  // The actual SPH-to-FEA force assignment uses PartNodNum and PartNodPos
  // computed by JBeamPoints::ComputePartDataNode().
  if(Debug)ConfigBlocks();

  //-Initial configutration starting from initial particle data.
  const bool usenormals=(PartNodNor!=NULL);
  //-Defines position and normals of particles according to the beam.
  const tdouble3* nodpos=BodyFea->GetPosArray();
  JBeamPoints::ComputePartDataNode(NodeCount,nodpos
    ,Count,InitPos,InitBoundNor,PartNodNum,PartNodPos,PartNodNor,Simulate2D);
  if(ComputeStress)JBeamPoints::ComputePartRelPos(NodeCount,nodpos,Count,PartNodNum,InitPos,PartRelPos,Simulate2D);
  //-Free memory for initial particle data.
  delete[] InitPos;      InitPos=NULL;
  delete[] InitBoundNor; InitBoundNor=NULL;

  //-Copy particle data on GPU memory.
  #ifdef _WITHGPU
  if(!Cpu){
    DataUp(PartNodNumg,PartNodNum,Count);
    DataUp(PartNodPosg,PartNodPos,Count);
    if(PartNodNor)DataUp(PartNodNorg,PartNodNor,Count);
  }
  #endif
  //-Computes width of beam for visualisation.
  float pmin=PartNodPos[0].x,pmax=PartNodPos[0].x;
  for(unsigned p=0;p<Count;p++){
    const tfloat3 ps=PartNodPos[p];
    pmin=(std::min)(pmin,ps.x);
    pmax=(std::max)(pmax,ps.x);
  }
  BeamWidth=pmax-pmin;
  //-Allocates auxiliary memory for nodes.
  NodVec1=new tdouble3[NodeCount];
  NodVec2=new tdouble3[NodeCount];
  NodInitPos=new tdouble3[NodeCount];
  NodInitVec1=new tdouble3[NodeCount];
  NodInitVec2=new tdouble3[NodeCount];
  NodInitRot=new tdouble4[NodeCount];
  SegTan0=new tdouble3[NodeCount-1];
  SegTan1=new tdouble3[NodeCount-1];
  SegFrameLen=new double[NodeCount-1];
  memcpy(NodInitPos,nodpos,sizeof(tdouble3)*NodeCount);
  JBeamPoints::ComputeAllNodeVectors(NodeCount,NodInitPos,NodInitVec1,NodInitVec2,Simulate2D);
  const tdouble4* nodrot=BodyFea->GetRotArray();
  if(nodrot)memcpy(NodInitRot,nodrot,sizeof(tdouble4)*NodeCount);
  else for(unsigned n=0;n<NodeCount;n++)NodInitRot[n]=TDouble4(1,0,0,0);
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
    fcuda::Malloc(&NodPosg,NodeCount);
    fcuda::Malloc(&NodVec1g,NodeCount);
    fcuda::Malloc(&NodVec2g,NodeCount);
    fcuda::Malloc(&SegTan0g,NodeCount-1);
    fcuda::Malloc(&SegTan1g,NodeCount-1);
    fcuda::Malloc(&SegFrameLeng,NodeCount-1);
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
    LinearForce=new JLinearValue(ForceFileName,NodeCount*3); 
    LinearForce->LoadFile(ForceFileName);
  }
  if(UseExtLoad){
    LinearLoad=new JLinearValue(LoadFileName,(NodeCount-1)*3); 
    LinearLoad->LoadFile(LoadFileName);
  }
   if(!UseExtForce  && !UseExtLoad && !FromSph) Run_Exceptioon(fun::PrintStr("No method was found to apply forces %s.",Mkbtxt.c_str()));

}

//==============================================================================
/// Establishes the blocks to calculate forces for each node.
/// Establece los limites para calcular fuerzas para cada nodo.
//==============================================================================
void JChronoObjectFea::ConfigBlocks(){
  //-Reserves memory for the array of blocks.
  //-Reserva memoria para el array de bloques.
  AllocateBlockArray();
  if(!BlockPos) Run_Exceptioon(fun::PrintStr("Cannot configure the blocks to calculate forces for ChronoFEA object %s. The memory was not allocated.",Mkbtxt.c_str()));
  unsigned blcount=0;
  const tdouble3* pos=BodyFea->GetPosArray();
  if(UseLinLoads){
    memcpy(BlockPos,pos,sizeof(tdouble3)*NodeCount);
  }
  else{
    //-Store the start of the beam.
    //-Almacena el comienzo de la viga.
    const tdouble3 pos0=BodyFea->GetFirstPos();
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
    const tdouble3 posl=BodyFea->GetLastPos();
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
unsigned JChronoObjectFea::GetBlockByPos(const tdouble3 pos) const{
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
      fun::Double3gStr(BodyFea->GetFirstPos()).c_str(),
      fun::Double3gStr(BodyFea->GetLastPos()).c_str(),
      Mkbtxt.c_str()));

  //-Bounds check against number of blocks (BlockCount-1), not NodeCount
  //-Comprobacion de limites contra el numero de bloques (BlockCount-1), no NodeCount
  if (index>=static_cast<int>(BlockCount-1)) 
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
unsigned JChronoObjectFea::GetNodeByPos(const tdouble3 pos) const{
  if(NodeCount==0)return UINT_MAX;
  const tdouble3* nodepos=(BodyFea? BodyFea->GetPosArray():NodInitPos);
  if(!nodepos)return UINT_MAX;
  unsigned nearest=0u;
  double dist1=fgeo::PointsDist2(nodepos[0],pos);
  for(unsigned i=1;i<NodeCount;i++){
    const double dist2=fgeo::PointsDist2(nodepos[i], pos);
    if(dist2<dist1){dist1=dist2;nearest=i;}
  }
  return nearest;
}

//==============================================================================
/// Applies forces to each node to compute them with Chrono. 
/// Aplica fuerzas a cada nodo para computarlas con Chrono.
///------------------------------------------------------------------------------
/// \param acec      Array of accelerations.
/// \param ridpmot   Identifier to access to floating and moving particles [CaseNmoving+CaseNfloat].
/// \param ftpoints  Structure with the information of the forces to apply to mooring points.
/// \param timestep  The current time of the simulation [s].
//==============================================================================
void JChronoObjectFea::ComputeForcesCpu(const tfloat3* acec,const unsigned* ridpmot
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
void JChronoObjectFea::ConfigMooringForcePoints(JDsFtForcePoints* ftpoints){
  FreeMooringForcePoints();
  if(!UseChrono || !BodyFea || !ftpoints)return;
  const word ptcount=ftpoints->GetPtCount();
  if(!ptcount)return;

  unsigned* node=NULL;
  tdouble3* offset=NULL;
  try{
    node=new unsigned[ptcount];
    offset=new tdouble3[ptcount];
  }
  catch(const std::bad_alloc&){
    delete[] node;
    delete[] offset;
    Run_Exceptioon("Could not allocate the requested memory for mooring force points.");
  }
  MooringPtNode=node;
  MooringPtOffset=offset;
  MooringPtCount=ptcount;
  for(word pt=0;pt<MooringPtCount;pt++){
    MooringPtNode[pt]=UINT_MAX;
    MooringPtOffset[pt]=TDouble3(0);
  }

  const word* ptmkbound=ftpoints->GetPtMkBound();
  const tdouble3* ptpos=ftpoints->GetPtPos();
  const tdouble3* nodepos=BodyFea->GetPosArray();
  const tdouble3* nodevel=BodyFea->GetVelArray();

  // MooringPtOffset is intentionally stored in global coordinates.
  // This makes the mooring point follow node translation only, not node rotation yet.
  for(word pt=0;pt<MooringPtCount;pt++)if(ptmkbound[pt]==Mkbound){
    const unsigned node=GetNodeByPos(ptpos[pt]);
    MooringPtNode[pt]=node;
    if(node!=UINT_MAX && nodepos && nodevel){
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
void JChronoObjectFea::SyncMooringForcePoints(JDsFtForcePoints* ftpoints){
  if(!UseChrono || !BodyFea || !ftpoints)return;
  if(!MooringPtNode || !MooringPtOffset || MooringPtCount!=ftpoints->GetPtCount())ConfigMooringForcePoints(ftpoints);
  if(!MooringPtNode || !MooringPtOffset)return;
  const tdouble3* nodepos=BodyFea->GetPosArray();
  const tdouble3* nodevel=BodyFea->GetVelArray();
  if(!nodepos || !nodevel)return;
  for(word pt=0;pt<MooringPtCount;pt++){
    const unsigned node=MooringPtNode[pt];
    if(node!=UINT_MAX && node<NodeCount)ftpoints->SetPointPosVel(pt,nodepos[node]+MooringPtOffset[pt],ToTFloat3(nodevel[node]));
  }
}

//==============================================================================
/// Applies forces to each node to compute them with Chrono for mooring points.
/// Aplica fuerzas a cada nodo para computarlas con Chrono para puntos de amarre.
//------------------------------------------------------------------------------
/// \param ftpoints   Structure with the information of the forces to apply to mooring points.
//==============================================================================
void JChronoObjectFea::ComputeExtForceMoorings(JDsFtForcePoints* ftpoints){
  if(!UseChrono || !BodyFea || !ftpoints)return;
  SyncMooringForcePoints(ftpoints);
  if(!MooringPtNode)return;

  tdouble3* force=new tdouble3[NodeCount];
  memset(force,0,sizeof(tdouble3)*NodeCount);
  if(BodyFea->GetForceArray())memcpy(force,BodyFea->GetForceArray(),sizeof(tdouble3)*NodeCount);

  bool found=false;
  const tfloat3* ptforce=ftpoints->GetPtForce();
  for(word pt=0;pt<MooringPtCount;pt++){
    const unsigned node=MooringPtNode[pt];
    if(node==UINT_MAX || node>=NodeCount)continue;
    const tdouble3 fpt=ToTDouble3(ptforce[pt]);
    force[node]=force[node]+fpt;
    found=true;
  }
  if(found) BodyFea->UpdateForce(force);
  delete[] force;  force=NULL;
}

//==============================================================================
/// Shows FEA object configuration using Log.
/// Muestra la configuracion del objeto FEA usando Log.
//==============================================================================
void JChronoObjectFea::VisuConfig()const{
  Log->Printf("  FEA mkbound=%u:",Mkbound);
  Log->Printf("    Chrono.......: %s",UseChrono?"Yes":"No");
  Log->Printf("    Node rotations: %s",UseRot?"Yes":"No");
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
void JChronoObjectFea::ComputeForcesGpu(const float3* aceg,const unsigned* ridpmotg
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
void JChronoObjectFea::ReadExtForcesFile(double timestep){
  //-Get forces from external file.
  //-Coge las fuerzas de fichero externo.
  tdouble3* force=LinearForce->GetValue3dArray(timestep,NodeCount);
  
  //-The forces must be reversed for backward crossed.
  //-Las fuerzas deben estar revertidas para recorridos hacia atras.
  //if(Backward) std::reverse(force,force+NodeCount);
  
  //-Update the resulting forces in Chrono.
  //-Actualiza las fuerzas resultantes en Chrono.
  BodyFea->UpdateForce(force);
  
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
void JChronoObjectFea::ReadExtLoadsFile(double timestep){
  //-Get forces from external f ile.
  //-Coge las fuerzas de fichero externo.
  tdouble3* load=LinearLoad->GetValue3dArray(timestep,NodeCount-1);
  
  //-The loads must be reversed for backward crossed.
  //-Las cargas deben estar revertidas para recorridos hacia atras.
  //if(Backward) std::reverse(force,force+NodeCount);
  
  //-Update the resulting loads in Chrono.
  //-Actualiza las cargas resultantes en Chrono.
  BodyFea->UpdateLoad(load);
  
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
void JChronoObjectFea::ApplyForcesLoads(tdouble3* values,unsigned vcount,const tdouble3* nodpos){
  if(UseLinLoads){
    for(unsigned n=0; n<vcount; n++){
      double seglen=(nodpos && n+1<NodeCount? fgeo::PointsDist(nodpos[n],nodpos[n+1]): SegLen);
      if(!std::isfinite(seglen) || seglen<=DBL_EPSILON)seglen=SegLen;
      values[n]=values[n]/seglen;   // SPH N -> N/m
    }
    if(UseExtLoad && BodyFea->GetLoadArray()){
      const tdouble3* extload = BodyFea->GetLoadArray();
      for(unsigned n=0; n<vcount; n++)values[n]=values[n]+extload[n]; // N/m + N/m
    }
    BodyFea->UpdateLoad(values);
  }
  else{
    if(UseExtForce && BodyFea->GetForceArray()){
      const tdouble3* extforce=BodyFea->GetForceArray();
      for(unsigned n=0;n<vcount;n++)values[n]=values[n]+extforce[n];
    }
    //-Add the contribution of forces for beam elements.
    //-Agrega la contribucion de fuerzas para elementos de viga.
    BodyFea->UpdateForce(values);
  }
}

/// Applies SPH particle interaction as nodal forces or distributed beam loads.
/// Aplica la interaccion SPH como fuerzas nodales o cargas distribuidas.
//==============================================================================
void JChronoObjectFea::ComputeSphCpu(const tfloat3* acec,const unsigned* ridpmot){
  //-Calculate the contribution of SPH interaction for each node.
  //-Calcula la contribucion de la interaccion SPH para cada nodo.
  const unsigned vcount=UseLinLoads? NodeCount-1: NodeCount; //-Number of segments (nodes-1) or nodes. | Numero de segmentos (nodos-1) o nodos.
  tdouble3* force=new tdouble3[vcount];
  memset(force,0,sizeof(tdouble3)*vcount);

  const tdouble3* nodpos=BodyFea->GetPosArray();
  const int count=int(Count);
  if(IdBegin<CaseNfixed)Run_Exceptioon(fun::PrintStr("Invalid IdBegin/CaseNfixed for %s.", Mkbtxt.c_str()));
  const unsigned fpini=IdBegin-CaseNfixed;
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(count>OMP_LIMIT_COMPUTEMEDIUM)
  #endif
  for(int cid=0;cid<count;cid++){
    const unsigned pid =ridpmot[fpini+cid];
    if(pid!=UINT_MAX && pid<Np){
      const unsigned cn=PartNodNum[cid];
      if(cn+1>=NodeCount)continue;
      const tfloat3 pnp=PartNodPos[cid];
      const double w1=fun::Clamp01(double(pnp.z));
      const double w0=1.-w1;
      const tdouble3 face=ToTDouble3(acec[pid])*double(Massp);
      if(UseLinLoads){
        #pragma omp atomic
        force[cn].x+=face.x;
        #pragma omp atomic
        force[cn].y+=face.y;
        #pragma omp atomic
        force[cn].z+=face.z;
      }
      else{
        //- Computes the force according to the position of the particle relative to the node
        const tdouble3 f0=face*w0;
        const tdouble3 f1=face*w1;
        #pragma omp atomic
        force[cn].x+=f0.x;
        #pragma omp atomic
        force[cn].y+=f0.y;
        #pragma omp atomic
        force[cn].z+=f0.z;
        #pragma omp atomic
        force[cn+1].x+=f1.x;
        #pragma omp atomic
        force[cn+1].y+=f1.y;
        #pragma omp atomic
        force[cn+1].z+=f1.z;
      }
    }
  }

  //-Update the resulting forces/loads in Chrono.
  //-Actualiza las fuerzas/cargas resultantes en Chrono.
  ApplyForcesLoads(force,vcount,nodpos);
  delete[] force;  force=NULL;
}

#ifdef _WITHGPU
//==============================================================================
/// Applies SPH particle interaction as nodal forces or distributed beam loads on GPU.
/// Aplica la interaccion SPH como fuerzas nodales o cargas distribuidas en GPU.
//==============================================================================
void JChronoObjectFea::ComputeSphGpu(const float3* aceg,const unsigned* ridpmotg){
  //-Update forces/loads on GPU.
  //-Actualiza fuerzas/cargas en GPU.
  const unsigned vcount=UseLinLoads? NodeCount-1: NodeCount; //-Number of segments (nodes-1) or nodes. | Numero de segmentos (nodos-1) o nodos.
  const tdouble3* nodpos=BodyFea->GetPosArray();

  try{
    if(SphForceCount!=vcount){
      FreeGpuForceBuffer();
      SphForce=new tdouble3[vcount];
      CheckCuda(cudaMalloc((void**)&SphForceg,sizeof(double3)*vcount),"cudaMalloc(SphForceg)");
      SphForceCount=vcount;
    }
    CheckCuda(cudaMemset(SphForceg,0,sizeof(double3)*vcount),"cudaMemset(SphForceg)");

    if(IdBegin<CaseNfixed)Run_Exceptioon(fun::PrintStr("Invalid IdBegin/CaseNfixed for %s.", Mkbtxt.c_str()));
    const unsigned fpini=IdBegin-CaseNfixed;
    cuchfea::ComputeForcesSph(Count,fpini,Np,Massp,UseLinLoads,NodeCount
                              ,ridpmotg,PartNodNumg,PartNodPosg,aceg,SphForceg);
    CheckCuda(cudaGetLastError(),"ComputeForcesSph launch");

    //-Copies the resulting forces/loads from GPU to CPU.
    //-Copia las fuerzas/cargas resultantes de GPU a CPU.
    DataDown(SphForce,SphForceg,vcount);

    //-Update the resulting forces/loads in Chrono.
    //-Actualiza las fuerzas/cargas resultantes en Chrono.
    ApplyForcesLoads(SphForce,vcount,nodpos);
  }
  catch(...){
    if(!SphForceCount)FreeGpuForceBuffer();
    throw;
  }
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
void JChronoObjectFea::RunMotionCpu(double dt,const JSphCpu* sphcpu
  ,const unsigned* ridpmot,const unsigned* idp,tdouble3* pos
  ,unsigned* dcell,tfloat4* velrho,typecode* code
  ,tfloat3* boundnor,unsigned nstep,double timestep)
{ 
  const bool normals=(PartNodNor!=NULL);
  const tdouble3* nodpos=BodyFea->GetPosArray();
  const tdouble4* nodrot=(UseRot? BodyFea->GetRotArray(): NULL);
  //-Compute current space vectors of nodes.
  JBeamPoints::ComputeCurrentNodeVectors(NodeCount,nodpos,nodrot,NodInitVec1,NodInitVec2,NodInitRot,NodVec1,NodVec2,Simulate2D,UseRot);
  JBeamPoints::ComputeSegmentFrameData(NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,UseRot,SegTan0,SegTan1,SegFrameLen);
  //-Update position, velocity and normals starting from node positions.
  if(IdBegin<CaseNfixed)Run_Exceptioon(fun::PrintStr("Invalid IdBegin/CaseNfixed for %s.",Mkbtxt.c_str()));
  const int ini=int(IdBegin-CaseNfixed);
  const int count=int(Count);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(count>OMP_LIMIT_COMPUTEMEDIUM)
  #endif
  for(int cid=0;cid<count;cid++){
    const unsigned p=ridpmot[cid+ini];
    if(p!=UINT_MAX && p<Np){
      //-If the particle does not belong to the body, it is an error.
      if(idp[p]!=IdBegin+cid) 
        Run_Exceptioon(fun::PrintStr("The idp[%d]=%d of the particle does not belong to the body (mkbound=%u)",p,idp[p],Mkbound));
      //-Calculate the new position of the particle.
      const tfloat3 pnp=PartNodPos[cid];
      const unsigned cn=PartNodNum[cid];
      const tdouble3 ps=JBeamPoints::ComputeBeamFramePoint(cn,pnp,NodeCount,nodpos,SegTan0,SegTan1,SegFrameLen,NodVec1,NodVec2,Simulate2D,UseRot);
      const tdouble3 ps0=pos[p];
      const double dx=ps.x-ps0.x;
      const double dy=(Simulate2D? 0: ps.y-ps0.y);
      const double dz=ps.z-ps0.z;
      //-Update position and velocity of the particle.
      sphcpu->UpdatePos(ps0,dx,dy,dz,false,p,pos,dcell,code);
      //-Computes velocity.
      velrho[p].x=float(dx/dt);
      velrho[p].y=float(dy/dt);
      velrho[p].z=float(dz/dt);
      //-Calculate the new normal of the particle.
      if(normals){
        const tfloat3 pnpg=PartNodNor[cid];
        if(pnpg.x!=FLT_MAX){
          const tdouble3 psg=JBeamPoints::ComputeBeamFramePoint(cn,pnpg,NodeCount,nodpos,SegTan0,SegTan1,SegFrameLen,NodVec1,NodVec2,Simulate2D,UseRot);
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
void JChronoObjectFea::RunMotionGpu(bool periactive,double dt,const unsigned* ridpmot
  ,const unsigned* idp,double2* posxy,double* posz,unsigned* dcell,float4* velrho,typecode* code
  ,float3* boundnor,unsigned nstep,double timestep)
{
  const bool normals=(PartNodNor!=NULL);
  const tdouble3* nodpos=BodyFea->GetPosArray();
  const tdouble4* nodrot=(UseRot? BodyFea->GetRotArray(): NULL);
  //-Compute current space vectors of nodes.
  JBeamPoints::ComputeCurrentNodeVectors(NodeCount,nodpos,nodrot,NodInitVec1,NodInitVec2,NodInitRot,NodVec1,NodVec2,Simulate2D,UseRot);
  JBeamPoints::ComputeSegmentFrameData(NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,UseRot,SegTan0,SegTan1,SegFrameLen);
  if(IdBegin<CaseNfixed)Run_Exceptioon(fun::PrintStr("Invalid IdBegin/CaseNfixed for %s.",Mkbtxt.c_str()));
  const unsigned fpini=IdBegin-CaseNfixed;
  //-Copy node/segment frame data to GPU memory and update FEA particles on GPU.
  DataUp(NodPosg,nodpos,NodeCount);
  DataUp(NodVec1g,NodVec1,NodeCount);
  DataUp(NodVec2g,NodVec2,NodeCount);
  DataUp(SegTan0g,SegTan0,NodeCount-1);
  DataUp(SegTan1g,SegTan1,NodeCount-1);
  DataUp(SegFrameLeng,SegFrameLen,NodeCount-1);
  cusph::MovePartsFeaBeam(periactive,Simulate2D,UseRot,Count,fpini,IdBegin,dt,NodeCount
    ,ridpmot,idp,PartNodNumg,PartNodPosg,(normals?PartNodNorg:NULL)
    ,NodPosg,NodVec1g,NodVec2g,SegTan0g,SegTan1g,SegFrameLeng
    ,posxy,posz,dcell,velrho,code,boundnor);
  CheckCuda(cudaGetLastError(),"MovePartsFeaBeam launch");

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
void JChronoObjectFea::GetStress(const unsigned np,const unsigned* idp
  ,const tdouble3* pos,double* stress){
  if(ComputeStress){
    if(!BodyFea || !PartNodNum || !PartRelPos)Run_Exceptioon("Invalid FEA stress input arrays.");
    const tdouble3* nodpos=BodyFea->GetPosArray();
    const tdouble4* nodrot=(UseRot? BodyFea->GetRotArray(): NULL);
    const bool useRotBending=(UseRot && nodrot && NodInitRot);
    const double young=BodyFea->GetYoungMod();
    const bool nodeAFix=BodyFea->GetNodeA().GetFixed();
    const bool nodeBFix=BodyFea->GetNodeB().GetFixed();
    const tdouble3 nodeApos=BodyFea->GetNodeA().GetPos();
    const tdouble3 nodeBpos=BodyFea->GetNodeB().GetPos();
    const tdouble3 nodefpos=(NodInitPos? NodInitPos[0]: Pa0); // first
    const tdouble3 nodelpos=(NodInitPos? NodInitPos[NodeCount-1]: Pb0); // last
    const double daf=fgeo::PointsDist(nodeApos,nodefpos);
    const double dal=fgeo::PointsDist(nodeApos,nodelpos);
    const double dbf=fgeo::PointsDist(nodeBpos,nodefpos);
    const double dbl=fgeo::PointsDist(nodeBpos,nodelpos);
    const double mapTol=(std::max)(1e-9,BeamLen*1e-8);
    const bool nodeAis0=(daf<=dal+mapTol);
    const bool nodeBisLast=(dbl<=dbf+mapTol);
    const bool nodeAisLast=(dal<daf-mapTol);
    const bool nodeBis0=(dbf<dbl-mapTol);
    const bool inverted=nodeAisLast && nodeBis0;
    //-Check wich is the node A or B
    bool paFix=inverted?nodeBFix:nodeAFix;
    bool pbFix=inverted?nodeAFix:nodeBFix;

    //-Convert from global to local coordinates
    tdouble3 inertia=GetInertia(BodyFea);
    std::vector<double> bendingm2d;
    std::vector<tdouble3> bendingm3d;
    if(Simulate2D){
      bendingm2d.assign(NodeCount,0.);
      //-Computes the bending for each node.
      if(useRotBending)JBeamPoints::ComputeBendingMoment2DFromNodeRot(NodeCount,NodInitPos,NodInitRot,nodrot,paFix,pbFix,inertia,young,bendingm2d.data());
      else             JBeamPoints::ComputeBendingMoment2D(NodeCount,NodInitPos,nodpos,paFix,pbFix,inertia,young,bendingm2d.data());
    }
    else{
      bendingm3d.assign(NodeCount,TDouble3(0));
      //-Computes the biaxial bending for each node.
      if(useRotBending)JBeamPoints::ComputeBendingMoment3DFromNodeRot(NodeCount,NodInitPos,NodInitRot,nodrot,paFix,pbFix,inertia,young,bendingm3d.data());
      else             JBeamPoints::ComputeBendingMoment3D(NodeCount,NodInitPos,nodpos,paFix,pbFix,inertia,young,bendingm3d.data());
    }
    const int countp=int(np);

    #ifdef OMP_USE
      #pragma omp parallel for schedule (static) if(countp>OMP_LIMIT_COMPUTEMEDIUM)
    #endif
    for(int p=0;p<countp;p++){
      if(idp[p]>=IdBegin && idp[p]<IdBegin+Count){
        const unsigned idxp=idp[p]-IdBegin;
        double stressp=0;
        if(idxp<Count){
          //-ComputeBeamStress expects PartRelPos format: x=s, y=local y, z=local z.
          // pos[p] is passed only for API compatibility and is not used in the formula.
          if(Simulate2D) JBeamPoints::ComputeBeamStress2D(NodeCount,PartNodNum[idxp],bendingm2d.data(),pos[p],inertia,PartRelPos[idxp],stressp);
          else           JBeamPoints::ComputeBeamStress3D(NodeCount,PartNodNum[idxp],bendingm3d.data(),pos[p],inertia,PartRelPos[idxp],stressp);
        }
        stress[p]=stressp;
      }
    }
  }
}

//==============================================================================
/// Saves special data for each PART.
/// Guarda datos especiales para cada PART.
/// -----------------------------------------------------------------------------
/// \param part  Number of the part to save. | Numero de la parte a guardar.
//==============================================================================
void JChronoObjectFea::SavePart(unsigned part)const{
  if(SvVtkNodes){
    SaveVtkNodes(part);
    if(Debug)SaveVtkNodeForces(part);
  }
  if(SvVtkGeometry){
    if(!part)Log->AddFileInfo(AppInfo.GetDirOut()+"FeaVtk/FeaGeo_mkbound_??_????.vtk","Saves VTK file with FEA beam geometry.");
    SaveVtkBeam(fun::PrintStr("FeaVtk/FeaGeo_mkbound_%02d",Mkbound),int(part));
  }
}

//==============================================================================
/// Establishes the properties for saving data.
/// Establece las propiedades para el guardado de datos.
///------------------------------------------------------------------------------
/// \param s  Struct with information about the saving data.
//==============================================================================
void JChronoObjectFea::SetSaveData(const StSaveData &s){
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
void JChronoObjectFea::SaveDebugCompareCsv(double dt,unsigned nstep,double timestep
  ,const tdouble3* pos,bool posbycid)const{
  if(!Debug || !SvCsv || !BodyFea || !NodeCount || !Count || !PartNodNum || !PartNodPos)return;
  const double start =TimeStart;
  const double finish=TimeFinish;
  const double dtout =DtOut;
  bool savedata=((nstep==0 && timestep==0) || dtout==0);
  if(!savedata && start<=timestep && timestep<=finish)
    savedata=!(timestep<(floor((timestep-dt)/dtout)+1.0)*dtout);
  if(!savedata)return;

  const std::string mode=(Simulate2D? "2d": "3d");
  const std::string path=AppInfo.GetDirOut()+DataDir+"/";
  if(!fun::DirExists(path))fun::MkdirPath(path);

  const tdouble3* nodpos=BodyFea->GetPosArray();
  const tdouble4* nodrot=(UseRot? BodyFea->GetRotArray(): NULL);
  tdouble3* vec1=new tdouble3[NodeCount];
  tdouble3* vec2=new tdouble3[NodeCount];
  JBeamPoints::ComputeCurrentNodeVectors(NodeCount,nodpos,nodrot,NodInitVec1,NodInitVec2,NodInitRot,vec1,vec2,Simulate2D,UseRot);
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
      const tdouble3 ps=JBeamPoints::ComputeBeamFramePoint(cn,pnp,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1,vec2,Simulate2D,UseRot);
      const tdouble3 ps0=(DebugInitPos? DebugInitPos[cid]: TDouble3(DBL_MAX));
      const tdouble3 disp=(DebugInitPos? ps-ps0: TDouble3(0));
      const tdouble3 actual=(pos? (posbycid? pos[cid]: pos[Idp[cid]]): TDouble3(DBL_MAX));
      const tdouble3 erractual=(pos? actual-ps: TDouble3(0));
      tfloat3 pnpg=TFloat3(FLT_MAX);
      tdouble3 normal=TDouble3(0);
      if(PartNodNor){
        pnpg=PartNodNor[cid];
        if(pnpg.x!=FLT_MAX){
          normal=JBeamPoints::ComputeBeamFramePoint(cn,pnpg,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1,vec2,Simulate2D,UseRot)-ps;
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
void JChronoObjectFea::SaveCsv(double dt,unsigned nstep,double timestep)const{
  const double start =TimeStart; //-Start time. | Tiempo de inicio.
  const double finish=TimeFinish;//-End time. | Tiempo de finalizacion.
  const double dtout =DtOut;     //-Save frequency. | Frecuencia de guardado.
  const unsigned prec=Precision; //-Number of digits to save. | Numero de digitos a guardar.
  bool savedata=((nstep==0 && timestep==0) || dtout==0);
  if(!savedata && start<=timestep && timestep<=finish)
    savedata=!(timestep<(floor((timestep-dt)/dtout)+1.0)*dtout);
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
      for(unsigned n=0;n<NodeCount-1;n++)scsv << BodyFea->GetLoad(n);//-Loads.| Cargas.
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
      
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFea->GetPos(n);//-Positions.| Posiciones.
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
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFea->GetForce(n);//-Forces.| Fuerzas.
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
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFea->GetAce(n);//-Accelerations.| Aceleraciones.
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
      for(unsigned n=0;n<NodeCount;n++)scsv << BodyFea->GetVel(n);//-Velocities.| Velocidades.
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

        double* beamrot=new double[NodeCount];
        memset(beamrot,0,sizeof(double)*NodeCount);
        if(Simulate2D)JBeamPoints::ComputeBeamRot2D(NodeCount,NodInitPos,BodyFea->GetPosArray(),beamrot,NULL);
        else{
          tdouble3* beamrot3d=new tdouble3[NodeCount];
          memset(beamrot3d,0,sizeof(tdouble3)*NodeCount);
          JBeamPoints::ComputeBeamRot3D(NodeCount,NodInitPos,BodyFea->GetPosArray(),beamrot3d,NULL);
          for(unsigned n=0;n<NodeCount;n++)
            beamrot[n]=sqrt(beamrot3d[n].y*beamrot3d[n].y+beamrot3d[n].z*beamrot3d[n].z);
          delete[] beamrot3d; beamrot3d=NULL;
        }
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
void JChronoObjectFea::SaveDebugCsv(const double dt,const unsigned nstep
  ,const double timestep,const unsigned* idpc,const tfloat4* velrho
  ,const typecode* codec,const tfloat3* acec)const{
  //-Only for debug.
  //-Solo para debug.
  const double start =TimeStart; //-Start time. | Tiempo de inicio.
  const double finish=TimeFinish;//-End time. | Tiempo de finalizacion.
  const double dtout =DtOut;     //-Save frequency. | Frecuencia de guardado.
  const unsigned prec=Precision; //-Number of digits to save. | Numero de digitos a guardar.

  bool savedata=((nstep==0 && timestep==0) || dtout==0);
  if(!savedata && start<=timestep && timestep<=finish) savedata=!(timestep<(floor((timestep-dt)/dtout)+1.0)*dtout);
  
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
void JChronoObjectFea::SaveVtkBeam(std::string fname,int fnum)const{
  const std::string fnamevtk=fname+".vtk";
  const std::string file=AppInfo.GetDirOut()+(fnum<0? fnamevtk: fun::FileNameSec(fnamevtk,fnum));
  if(NodeCount){
    const tdouble3* nodpos=BodyFea->GetPosArray();
    const tdouble4* nodrot=(UseRot? BodyFea->GetRotArray(): NULL);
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
    else if(BodyFea->GetShape()==JChBodyFea::TpShape::Circular){
      //-Draw circular 3D beam section using VTK shape tools.
      const double radius=BodyFea->GetRadius();
      for(unsigned cn=0;cn+1<NodeCount;cn++)ss.AddCylinder(nodpos[cn],nodpos[cn+1],radius,4);
    }
    else{
      //-Draw rectangular 3D beam section using VTK shape tools.
      const tdouble3 size=BodyFea->GetSize();
      const double hthick=size.z/2.;
      const double hwidth=size.y/2.;
      tdouble3* vec1n=new tdouble3[NodeCount];
      tdouble3* vec2n=new tdouble3[NodeCount];
      JBeamPoints::ComputeCurrentNodeVectors(NodeCount,nodpos,nodrot,NodInitVec1,NodInitVec2,NodInitRot,vec1n,vec2n,false,UseRot);
      for(unsigned cn=0;cn+1<NodeCount;cn++){
        const tfloat3 l00=TFloat3(float(-hthick),float(-hwidth),0);
        const tfloat3 l10=TFloat3(float( hthick),float(-hwidth),0);
        const tfloat3 l11=TFloat3(float( hthick),float( hwidth),0);
        const tfloat3 l01=TFloat3(float(-hthick),float( hwidth),0);
        const tfloat3 r00=TFloat3(float(-hthick),float(-hwidth),1);
        const tfloat3 r10=TFloat3(float( hthick),float(-hwidth),1);
        const tfloat3 r11=TFloat3(float( hthick),float( hwidth),1);
        const tfloat3 r01=TFloat3(float(-hthick),float( hwidth),1);
        const tdouble3 p00=JBeamPoints::ComputeBeamFramePoint3D(cn,l00,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        const tdouble3 p10=JBeamPoints::ComputeBeamFramePoint3D(cn,l10,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        const tdouble3 p11=JBeamPoints::ComputeBeamFramePoint3D(cn,l11,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        const tdouble3 p01=JBeamPoints::ComputeBeamFramePoint3D(cn,l01,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        const tdouble3 q00=JBeamPoints::ComputeBeamFramePoint3D(cn,r00,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        const tdouble3 q10=JBeamPoints::ComputeBeamFramePoint3D(cn,r10,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        const tdouble3 q11=JBeamPoints::ComputeBeamFramePoint3D(cn,r11,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        const tdouble3 q01=JBeamPoints::ComputeBeamFramePoint3D(cn,r01,NodeCount,nodpos,nodrot,NodInitPos,NodInitRot,vec1n,vec2n,UseRot);
        ss.AddQuad(p00,p10,q10,q00,4);
        ss.AddQuad(p10,p11,q11,q10,4);
        ss.AddQuad(p11,p01,q01,q11,4);
        ss.AddQuad(p01,p00,q00,q01,4);
        if(!cn)ss.AddQuad(p00,p01,p11,p10,4);
        if(cn+2==NodeCount)ss.AddQuad(q00,q10,q11,q01,4);
      }
      delete[] vec1n; vec1n=NULL;
      delete[] vec2n; vec2n=NULL;
    }
    ss.SaveVtk(file,"tag");
  }
}

//==============================================================================
/// Saves VTK with force in nodes.
//==============================================================================
void JChronoObjectFea::SaveVtkNodeForces(unsigned part)const{
  const unsigned n=NodeCount;
  JDataArrays arrays;
  arrays.AddArray("Pos"  ,n,BodyFea->GetPosArray()  ,false);
  arrays.AddArray("Force",n,BodyFea->GetForceArray(),false);
  //arrays.AddArray("Torque",n,BodyFea->GetTorqueArray(),false);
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
void JChronoObjectFea::SaveVtkBlock()const{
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
void JChronoObjectFea::SaveVtkNodes(unsigned part)const{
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
    for(unsigned cn=0;cn<ncount;cn++)vpos[cn]=ToTFloat3(BodyFea->GetPos(cn));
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

