//HEAD_DSPH
/*
 <DUALSPHYSICS>  Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.joes.2025.12.001).

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics.

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>.
*/

/// \file DSphMoorDynPlusUndef.h \brief Declares empty interface functions between MoorDynPlus and DualSPHysics.

#ifndef _DSphMoorDynPlusUndef_
#define _DSphMoorDynPlusUndef_

class JBinaryData;

#ifdef DISABLE_MOORDYNPLUS
inline bool MoorDynPlus_LinesInit(const std::string filexml,const std::string nodexml
  ,const std::string dirout,const unsigned numFts,const unsigned ftmkbound[]
  ,const tdouble3 vellin[],const tdouble3 velang[],const tfloat3 gravity
  ,const double tmax,const double dtout,const bool usesphfluidvel
  ,const tdouble3 ftcenter[]=NULL,const tfloat3 ftangles[]=NULL){ return(true); }
inline bool MoorDynPlus_LinesInitRestart(const std::string filexml,const std::string nodexml
  ,const std::string dirout,const unsigned numFts,const unsigned ftmkbound[]
  ,const tfloat3 gravity,const double tmax,const double dtout,JBinaryData* data){ return(true); }
inline bool MoorDynPlus_SaveRestartState(JBinaryData* data){ return(true); }
inline bool MoorDynPlus_LinesClose(){ return(true); }
inline bool MoorDynPlus_FairleadsCalc(const unsigned numFts,double*** fairpos,double*** fairvel,double*** fairforce,double t,double dt){ return(true); }
inline bool MoorDynPlus_FairleadsInit(const unsigned numFts,double*** fairpos,double*** fairvel){ return(true); }
inline double MoorDynPlus_GetFairTen(const unsigned line){ return(0); }
inline unsigned MoorDynPlus_FairsCount(const unsigned ftid){ return(0); }
inline unsigned MoorDynPlus_LinesCount(){ return(0); }
inline unsigned MoorDynPlus_SegsCount(const unsigned line){ return(0); }
inline unsigned MoorDynPlus_SegsCount(const unsigned ftid, const unsigned line){ return(0); }
inline unsigned MoorDynPlus_SegsCount(){ return(0); }
inline bool MoorDynPlus_IsSegmentBroken(const unsigned line,const unsigned seg){ return(false); }
inline tdouble3 MoorDynPlus_GetNodePosLink(const unsigned ftid,const unsigned line){ return(TDouble3(0)); }
inline tdouble3 MoorDynPlus_GetNodePos(const unsigned line,const unsigned node){ return(TDouble3(0)); }
inline tdouble3 MoorDynPlus_GetNodeVel(const unsigned line,const unsigned node){ return(TDouble3(0)); }
inline tdouble3 MoorDynPlus_GetNodeForce(const unsigned line,const unsigned node){ return(TDouble3(0)); }
inline tdouble3 MoorDynPlus_GetNodeBendingForce(const unsigned line,const unsigned node){ return(TDouble3(0)); }
inline double MoorDynPlus_GetNodeTen(const unsigned line,const unsigned node){ return(0); }
inline double MoorDynPlus_GetNodeStrain(const unsigned line,const unsigned node){ return(0); }
inline tdouble3 MoorDynPlus_GetNodeFluidVel(const unsigned line,const unsigned node){ return(TDouble3(0)); }
inline std::vector<tdouble3> MoorDynPlus_GetNodeVel(const unsigned line) { std::vector<tdouble3> v; return(v); }
inline std::vector<tdouble3> MoorDynPlus_GetNodePos(const unsigned line){ std::vector<tdouble3> v; return(v); }
inline std::vector<tdouble3> MoorDynPlus_GetNodeForce(const unsigned line){ std::vector<tdouble3> v; return(v); }
inline std::vector<tdouble3> MoorDynPlus_GetNodeBendingForce(const unsigned line){ std::vector<tdouble3> v; return(v); }
inline std::vector<tdouble3> MoorDynPlus_GetNodeFluidVel(const unsigned line){ std::vector<tdouble3> v; return(v); }
inline void MoorDynPlus_SetFluidVel(const unsigned line,const unsigned node,tdouble3 vel){};
inline void MoorDynPlus_SetFluidVel(const unsigned line,std::vector<tdouble3> vvel){};
inline unsigned MoorDynPlus_MooringsCount(){ return(0); }
inline unsigned MoorDynPlus_GetMooringReference(const unsigned ftid){ return(0); }
inline void MoorDynPlus_LogInit(JLog2* log){}
#endif
#endif


