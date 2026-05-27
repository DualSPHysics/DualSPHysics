/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2025 by Ivan Martinez-Estevez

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

/// \file IBathymetryContact.cpp \brief Implements the class \ref IBathymetryContact.

#include "IBathymetryContact.h"

//-Tools from DualSPHysics
#include "Functions.h"
#include "JRangeFilter.h"
#include "JSpVtkShape.h"
#include "JTrianglesMesh.h"

//-Standard library
#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <vector>

namespace{
  typedef struct{
    std::vector<unsigned> ids;
    unsigned mk;
    bool hasmk;
  }StVtkCell;

  inline std::string StrLower(std::string tx){
    std::transform(tx.begin(),tx.end(),tx.begin(),::tolower);
    return tx;
  }

  void IgnoreLineBreak(std::istream& in){
    char ch=0;
    while(in.get(ch)){
      if(ch=='\n')break;
      if(ch!='\r' && ch!=' ' && ch!='\t'){
        in.unget();
        break;
      }
    }
  }

  uint32_t ReadUInt32BE(std::istream& in){
    unsigned char b[4]={0,0,0,0};
    in.read(reinterpret_cast<char*>(b),4);
    return (uint32_t(b[0])<<24)|(uint32_t(b[1])<<16)|(uint32_t(b[2])<<8)|uint32_t(b[3]);
  }

  float ReadFloatBE(std::istream& in){
    const uint32_t u=ReadUInt32BE(in);
    float v=0;
    std::memcpy(&v,&u,sizeof(float));
    return v;
  }

  double ReadDoubleBE(std::istream& in){
    unsigned char b[8]={0,0,0,0,0,0,0,0};
    in.read(reinterpret_cast<char*>(b),8);
    const uint64_t u=(uint64_t(b[0])<<56)|(uint64_t(b[1])<<48)|(uint64_t(b[2])<<40)|(uint64_t(b[3])<<32)
      |(uint64_t(b[4])<<24)|(uint64_t(b[5])<<16)|(uint64_t(b[6])<<8)|uint64_t(b[7]);
    double v=0;
    std::memcpy(&v,&u,sizeof(double));
    return v;
  }

  void AddPolygonTriangles(const std::vector<unsigned>& ids,std::vector<tuint3>& tris){
    if(ids.size()<3)return;
    for(unsigned c=1;c+1<unsigned(ids.size());c++)tris.push_back(TUint3(ids[0],ids[c],ids[c+1]));
  }

  void LoadVtkTrianglesMesh(const std::string& file,JTrianglesMesh* mesh,const std::string& mkfilter){
    std::ifstream in(file.c_str(),std::ios::binary);
    if(!in)fun::RunExceptioonFun(__FILE__,__LINE__,__func__,"VTK file was not found.",file);

    std::string line,format,dataset;
    std::getline(in,line);
    std::getline(in,line);
    std::getline(in,format);
    std::getline(in,dataset);
    const bool binary=(StrLower(format).find("binary")!=std::string::npos);

    std::vector<tfloat3> verts;
    std::vector<StVtkCell> cells;
    std::string token;
    while(in>>token){
      token=StrLower(token);
      if(token=="points"){
        unsigned npoints=0;
        std::string type;
        in>>npoints>>type;
        type=StrLower(type);
        verts.resize(npoints);
        if(binary){
          IgnoreLineBreak(in);
          for(unsigned c=0;c<npoints;c++){
            const float x=(type=="double"? float(ReadDoubleBE(in)): ReadFloatBE(in));
            const float y=(type=="double"? float(ReadDoubleBE(in)): ReadFloatBE(in));
            const float z=(type=="double"? float(ReadDoubleBE(in)): ReadFloatBE(in));
            verts[c]=TFloat3(x,y,z);
          }
        }
        else for(unsigned c=0;c<npoints;c++)in>>verts[c].x>>verts[c].y>>verts[c].z;
      }
      else if(token=="polygons" || token=="cells"){
        unsigned ncells=0,size=0;
        in>>ncells>>size;
        cells.resize(ncells);
        if(binary){
          IgnoreLineBreak(in);
          for(unsigned c=0;c<ncells;c++){
            const unsigned nids=ReadUInt32BE(in);
            cells[c].ids.resize(nids);
            cells[c].mk=UINT_MAX;
            cells[c].hasmk=false;
            for(unsigned p=0;p<nids;p++)cells[c].ids[p]=ReadUInt32BE(in);
          }
        }
        else{
          for(unsigned c=0;c<ncells;c++){
            unsigned nids=0;
            in>>nids;
            cells[c].ids.resize(nids);
            cells[c].mk=UINT_MAX;
            cells[c].hasmk=false;
            for(unsigned p=0;p<nids;p++)in>>cells[c].ids[p];
          }
        }
      }
      else if(token=="cell_data"){
        unsigned ncelldata=0;
        in>>ncelldata;
        while(in>>token){
          token=StrLower(token);
          if(token=="scalars"){
            std::string name,type;
            in>>name>>type;
            name=StrLower(name);
            type=StrLower(type);
            std::string lookup;
            in>>lookup;
            lookup=StrLower(lookup);
            if(lookup!="lookup_table"){
              std::string dummy;
              in>>lookup>>dummy;
            }
            else{
              std::string dummy;
              in>>dummy;
            }
            if(name=="mk"){
              if(binary){
                IgnoreLineBreak(in);
                for(unsigned c=0;c<ncelldata && c<cells.size();c++){
                  cells[c].mk=ReadUInt32BE(in);
                  cells[c].hasmk=true;
                }
              }
              else{
                for(unsigned c=0;c<ncelldata && c<cells.size();c++){
                  in>>cells[c].mk;
                  cells[c].hasmk=true;
                }
              }
            }
            else{
              if(binary){
                IgnoreLineBreak(in);
                const unsigned nbytes=(type=="double"? 8: 4);
                in.ignore(std::streamsize(ncelldata*nbytes));
              }
              else{
                std::string dummy;
                for(unsigned c=0;c<ncelldata;c++)in>>dummy;
              }
            }
          }
          else if(token=="point_data" || token=="field")break;
        }
        break;
      }
      else if(token=="point_data")break;
    }

    std::vector<tuint3> tris;
    JRangeFilter mkfilterrg(mkfilter);
    for(unsigned c=0;c<unsigned(cells.size());c++){
      const bool usecell=(mkfilterrg.Empty()? true: (cells[c].hasmk && mkfilterrg.CheckValue(cells[c].mk)));
      if(usecell)AddPolygonTriangles(cells[c].ids,tris);
    }
    if(verts.empty())fun::RunExceptioonFun(__FILE__,__LINE__,__func__,"VTK file does not contain POINTS.",file);
    if(cells.empty())fun::RunExceptioonFun(__FILE__,__LINE__,__func__,"VTK file does not contain POLYGONS/CELLS.",file);
    if(tris.empty())fun::RunExceptioonFun(__FILE__,__LINE__,__func__,"VTK file does not contain triangles matching the requested Mk filter.",file);
    mesh->LoadData(tris,verts);
  }
}

//##############################################################################
//# IBathymetryContact
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
IBathymetryContact::IBathymetryContact(){
  ClassName="IBathymetryContact";
  Interpolate=true;
}

//==============================================================================
/// Destructor.
//==============================================================================
IBathymetryContact::~IBathymetryContact(){
  DestructorActive=true;
}

//==============================================================================
/// Configures bathymetry from external VTK geometry.
//==============================================================================
void IBathymetryContact::Config(std::string file,double scell,double zmindef
  ,bool interpolate,std::string mkfilter)
{
  Interpolate=interpolate;
  JTrianglesMesh tmesh;
  LoadVtkTrianglesMesh(file,&tmesh,mkfilter);
  tmesh.ComputeDomain();
  JBathymetryPos::Config(tmesh,scell,zmindef);
}

//==============================================================================
/// Saves VTK with the contact surface used by MoorDynPlus.
//==============================================================================
void IBathymetryContact::SaveVtkSurface(std::string file)const{
  if(!PosZ)Run_ExceptioonFile("Points data is not available.",file);
  if(Ncx<2 || Ncy<2){
    SaveVtkPoints(file);
    return;
  }
  JSpVtkShape shape;
  for(unsigned cy=0;cy+1<Ncy;cy++)for(unsigned cx=0;cx+1<Ncx;cx++){
    const double x1=PosMin.x+Scell*cx;
    const double x2=PosMin.x+Scell*(cx+1);
    const double y1=PosMin.y+Scell*cy;
    const double y2=PosMin.y+Scell*(cy+1);
    const tdouble3 p1=TDouble3(x1,y1,GetPosz(cx  ,cy  ));
    const tdouble3 p2=TDouble3(x2,y1,GetPosz(cx+1,cy  ));
    const tdouble3 p3=TDouble3(x2,y2,GetPosz(cx+1,cy+1));
    const tdouble3 p4=TDouble3(x1,y2,GetPosz(cx  ,cy+1));
    shape.AddQuad(p1,p2,p3,p4,1);
  }
  shape.SaveVtk(file,"ContactGeo");
}
