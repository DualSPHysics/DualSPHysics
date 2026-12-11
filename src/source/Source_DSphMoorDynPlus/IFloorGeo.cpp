/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by I. Martinez-Estevez

Ivan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)
Matt Hall (github.com/mattEhall)

This file is part of MoorDynPlus. MoorDynPlus is free software: you can 
redistribute it and/or modify it under the terms of the GNU General Public 
License as published by the Free Software Foundation, either version 3 of 
the License, or (at your option) any later version.

Linking the MoorDynPlus library statically or dynamically with other modules is
making a combined work based on this library. Thus, the terms and conditions
of the GNU General Public License cover the whole combination. As a special
exception, the copyright holders of MoorDynPlus give you permission to dynamically
link this library with the program DualSPHysics to produce a combined model
featuring the capabilities of both DualSPHysics and MoorDynPlus. This exception
is strictly limited to linking between the compiled MoorDynPlus library and
DualSPHysics. It does not extend to other programs or the use of the MoorDynPlus
source code beyond the stipulations of the GPL. When the exception is used,
this paragraph must be included in the copyright notice.

MoorDynPlus is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.

You should have received a copy of the GNU General Public License along with
MoorDynPlus. If not, see <http://www.gnu.org/licenses/>.
===================================================================================*/

/// \file IFloorGeo.cpp \brief Implements the class \ref IFloorGeo.

#include "IFloorGeo.h"
#include "IBathymetryContact.h"

//-Tools from DualSPHysics
#include "Functions.h"
#include "JXml.h"

//-Standard libraries
#include <cmath>

//==============================================================================
/// Constructor.
//==============================================================================
IFloorGeo::IFloorGeo(JLog2* log):Log(log),BathyContact(NULL){
  ClassName="IFloorGeo";
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
IFloorGeo::~IFloorGeo(){
  DestructorActive=true;
  Reset();
  Log=NULL;
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void IFloorGeo::Reset(){
  FileName="";
  MkFilter="";
  VtkName="FloorGeo";
  VtkPointsFile=VtkName+"_Points.vtk";
  VtkShapeFile=VtkName+"_Shape.vtk";
  Scell=DBL_MAX;
  ZminDef=DBL_MAX;
  FreeSurface=0.0;
  WaterDepth=DBL_MAX;
  Enabled=false;
  Interpolate=true;
  SaveVtk=true;
  if(BathyContact) delete BathyContact; BathyContact=NULL;
}

//==============================================================================
/// Loads sea floor geometry configuration from solverOptions.
//==============================================================================
void IFloorGeo::LoadXml(JXml* sxml,TiXmlElement* eleSolverOptions,double freesurface,double waterdepth){
  Reset();
  FreeSurface=freesurface;
  WaterDepth=waterdepth;
  if(!sxml->ExistsElement(eleSolverOptions,"floorgeo"))return;

  TiXmlElement* eleg=eleSolverOptions->FirstChildElement("floorgeo");
  FileName=sxml->GetAttributeStr(eleg,"file",true,"");
  if(FileName.empty())FileName=sxml->GetAttributeStr(eleg,"value",true,"");
  if(FileName.empty())FileName=sxml->ReadElementStr(eleg,"file","value",true,"");
  if(FileName.empty())FileName=sxml->ReadElementStr(eleg,"value","value",true,"");
  if(FileName.empty())Run_Exceptioon("The attribute 'file' in <floorgeo> must be defined.");

  MkFilter=sxml->GetAttributeStr(eleg,"mkbound",true,"");
  if(MkFilter.empty())MkFilter=sxml->ReadElementStr(eleg,"mkbound","value",true,"");

  Scell=sxml->GetAttributeDouble(eleg,"scell",true,DBL_MAX);
  if(Scell==DBL_MAX)Scell=sxml->ReadElementDouble(eleg,"scell","value",true,DBL_MAX);

  ZminDef=sxml->GetAttributeDouble(eleg,"zmindef",true,DBL_MAX);
  if(ZminDef==DBL_MAX)ZminDef=sxml->ReadElementDouble(eleg,"zmindef","value",true,DBL_MAX);

  Interpolate=sxml->GetAttributeBool(eleg,"interpolate",true,true);
  if(!eleg->Attribute("interpolate"))Interpolate=sxml->ReadElementBool(eleg,"interpolate","value",true,true);

  SaveVtk=sxml->GetAttributeBool(eleg,"savevtk",true,true);
  TiXmlElement* elesavevtk=eleg->FirstChildElement("savevtk");
  if(SaveVtk && elesavevtk){
    VtkName=sxml->GetAttributeStr(elesavevtk,"vtkfile",true,VtkName);
    if(!VtkName.empty()){
      VtkShapeFile=VtkName+"_Shape.vtk";
      VtkPointsFile=VtkName+"_Points.vtk";
    }
  }
  if(Scell==DBL_MAX || Scell<=0)Run_Exceptioon("The attribute 'scell' in <floorgeo> must be greater than zero.");
  if(ZminDef==DBL_MAX)ZminDef=(WaterDepth!=DBL_MAX? FreeSurface-WaterDepth: -DBL_MAX);

  BathyContact=new IBathymetryContact;
  BathyContact->Config(FileName,Scell,ZminDef,Interpolate,MkFilter);
  Enabled=true;
}

//==============================================================================
/// Returns XML format options handled by IFloorGeo.
//==============================================================================
std::string IFloorGeo::GetXmlFormat(){
  std::string fmt=R"xml(		
    <!-- Irregular sea floor geometry. Use this when anchors use z="auto" or when line contact needs bathymetry.-->
    <solver>
        <floorgeo file="CaseChains_FloorGeo.vtk" scell="0.1" mkbound="" zmindef="-0.5" interpolate="true" savevtk="true" comment="Compact form. Legacy VTK POLYDATA; optional mkbound filters CELL_DATA Mk values." units_comment="scell:m, zmindef:m"/>
    </solver>
    <!-- Alternative (use instead of the compact form) -->
    <solver>
        <floorgeo file="CaseFloorGeo.vtk" comment="External sea floor geometry in legacy VTK POLYDATA.">
            <scell value="0.1" comment="XY sampling size. Required and greater than zero." units_comment="m"/>
            <mkbound value="0-10" comment="Optional Mkbound filter. (default=no filter)"/>
            <zmindef value="-0.5" comment="Z position for points outside the geometry domain. (default=freesurface minus depth when available)" units_comment="m"/>
            <interpolate value="true" comment="Interpolate values within the geometry. (default=true)"/>
            <savevtk value="true" vtkfile="SeaFloorGeo_Contact" comment="Save VTK contact geometry (default=true) with optional file name."/>
        </floorgeo>
    </solver>
)xml";
  return fmt;
}

//==============================================================================
/// Saves VTK with the contact geometry used by MoorDynPlus.
//==============================================================================
void IFloorGeo::SaveVtkContactGeometry(const std::string& dirout)const{
  if(!Enabled || !SaveVtk || !BathyContact || !BathyContact->IsConfigured())return;
  const std::string dirvtk=dirout;
  
  const std::string fileshape=fun::GetCanonicalPath(dirvtk,VtkShapeFile);
  BathyContact->SaveVtkSurface(fileshape);
  const std::string filepoints=fun::GetCanonicalPath(dirvtk,VtkPointsFile);
  BathyContact->SaveVtkPoints(filepoints);
 
  if(Log){
    Log->Printf("  Sea Floor Geometry Shape VTK: %s",fileshape.c_str());
    Log->AddFileInfo(fileshape,"VTK with the sea floor contact geometry used by MoorDynPlus.");
    if(!filepoints.empty()){
      Log->Printf("  Sea Floor Geometry Points VTK: %s",filepoints.c_str());
      Log->AddFileInfo(filepoints,"VTK with the sea floor contact geometry points used by MoorDynPlus.");
    }
  }
}

//==============================================================================
/// Returns seabed Z according to external geometry.
//==============================================================================
double IFloorGeo::GetBottomZ(double x,double y)const{
  if(Enabled && BathyContact && BathyContact->IsConfigured())return BathyContact->GetBottomZ(x,y);
  return(WaterDepth!=DBL_MAX? FreeSurface-WaterDepth: -DBL_MAX);
}

//==============================================================================
/// Returns local water depth according to external geometry.
//==============================================================================
double IFloorGeo::GetDepth(const tdouble3& p)const{
  return std::abs(FreeSurface-GetBottomZ(p.x,p.y));
}

//==============================================================================
/// Returns true if point is above or touching seabed.
//==============================================================================
bool IFloorGeo::IsPointAboveOrTouching(const tdouble3& p)const{
  const double zfloor=GetBottomZ(p.x,p.y);
  const double tolerance=1e-6;
  return p.z+tolerance>=zfloor;
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void IFloorGeo::VisuConfig()const{
  if(!Enabled)return;
  Log->Printf("  Sea Floor Geo: %s",FileName.c_str());
  if(!MkFilter.empty())Log->Printf("    Mk filter..: %s",MkFilter.c_str());
  Log->Printf("    Cell size..: %g [m]",Scell);
  Log->Printf("    Cells......: %u",BathyContact? BathyContact->GetCellCount(): 0);
  Log->Printf("    Interpolate: %s",Interpolate? "true": "false");
  Log->Printf("    Save VTK...: %s",SaveVtk? fun::PrintStr("%s%s",VtkName.c_str(),"_[Shape|Points].vtk").c_str(): "false");
}
