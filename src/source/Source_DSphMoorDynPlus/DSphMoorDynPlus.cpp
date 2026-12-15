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

/// \file DSphMoorDynPlus.cpp \brief Implements basic interface functions between MoorDynPlus and DualSPHysics.

#include "DSphMoorDynPlus.h"
#include "MoorDynPlus.h"

MoorDynPlus moordynplus;

//==============================================================================
/// Initializes MoorDynPlus (returns true in case of error).
//==============================================================================
bool MoorDynPlus_LinesInit(const std::string filexml,const std::string nodexml
                      ,const std::string dirout,const unsigned numFt
                      ,const unsigned ftmkbound[],const tdouble3 vellin[]
                      ,const tdouble3 velang[],const tfloat3 gravity
                      ,const double tmax,const double dtout,const bool usesphfluidvel
                      ,const tdouble3 ftcenter[],const tfloat3 ftangles[]) {
  // double pos[6]={center.x,center.y,center.z,angles.x,angles.y,angles.z};
  // double vel[6]={vellin.x,vellin.y,vellin.z,velang.x,velang.y,velang.z};
  double pos[6]={ 0,0,0,0,0,0 };
  double vel[6]={ 0,0,0,0,0,0 };
  return (moordynplus.LinesInit(pos,vel,filexml,nodexml,dirout.c_str(),gravity,tmax
                                ,dtout,usesphfluidvel,ftmkbound,numFt,ftcenter
                                ,ftangles) != 0);
}

//==============================================================================
/// Initializes MoorDynPlus from restart data (returns true in case of error).
//==============================================================================
bool MoorDynPlus_LinesInitRestart(const std::string filexml
                      ,const std::string nodexml,const std::string dirout
                      ,const unsigned numFt,const unsigned ftmkbound[]
                      ,const tfloat3 gravity,const double tmax
                      ,const double dtout,JBinaryData* data) {
  return (moordynplus.LinesInitRestart(filexml,nodexml,dirout.c_str(),gravity
                                       ,tmax,dtout,ftmkbound,numFt,data)!=0);
}

//==============================================================================
/// Saves MoorDynPlus state for restart (returns true in case of error).
//==============================================================================
bool MoorDynPlus_SaveRestartState(JBinaryData* data) {
  moordynplus.SaveRestartState(data);
  return false;
}

//==============================================================================
/// Deallocates the variables used by MoorDynPlus (returns true in case of error).
//==============================================================================
bool MoorDynPlus_LinesClose() {
  return (moordynplus.LinesClose() != 0);
}

//==============================================================================
/// Force calculation of moorings by MoorDynPlus (returns true in case of error).
//==============================================================================
bool MoorDynPlus_FairleadsCalc(const unsigned numFts,double*** fairpos
  ,double*** fairvel,double*** fairforce,double t,double dt) {
  return (moordynplus.FairleadsCalc(numFts,fairpos,fairvel,fairforce,&t,&dt)!=0);
}

//==============================================================================
/// Initializes fairlead positions without advancing MoorDynPlus
/// (returns true in case of error).
//==============================================================================
bool MoorDynPlus_FairleadsInit(const unsigned numFts,double*** fairpos
  ,double*** fairvel) {
  return (moordynplus.FairleadsInit(numFts,fairpos,fairvel)!=0);
}

//==============================================================================
/// Returns the tension at the fairlead of a given line. (line=0...)
//==============================================================================
double MoorDynPlus_GetFairTen(unsigned line) {
  return (moordynplus.GetFairTen(line));
}

//==============================================================================
/// Returns number of fairlead connections.
//==============================================================================
unsigned MoorDynPlus_FairsCount(const unsigned ftid) {
  return (moordynplus.GetNFairs(ftid));
}

//==============================================================================
/// Returns number of lines.
//==============================================================================
unsigned MoorDynPlus_LinesCount() {
  return (moordynplus.GetNLines());
}

//==============================================================================
/// Returns number of segments in indicated line. (line=0...)
//==============================================================================
unsigned MoorDynPlus_SegsCount(const unsigned line) {
  return (static_cast<unsigned>(moordynplus.GetSegsCount(line)));
}

//==============================================================================
/// Returns number of segments in indicated line. (line=0...)
//==============================================================================
unsigned MoorDynPlus_SegsCount(const unsigned ftid,const unsigned line) {
  return (moordynplus.GetSegsCount(ftid,line));
}

//==============================================================================
/// Returns number of segments.
//==============================================================================
unsigned MoorDynPlus_SegsCount() {
  return (static_cast<unsigned>(moordynplus.GetSegsCount()));
}

//==============================================================================
/// Returns true when the segment is broken. (line=0... seg=0...)
//==============================================================================
bool MoorDynPlus_IsSegmentBroken(const unsigned line,const unsigned seg) {
  return moordynplus.IsSegmentBroken(line,seg);
}

//==============================================================================
/// Returns position of node. (line=0... node=0...)
//==============================================================================
tdouble3 MoorDynPlus_GetNodePos(const unsigned line,const unsigned node) {
  return (moordynplus.GetNodePos(line,node));
}

//==============================================================================
/// Returns velocity of node. (line=0... node=0...)
//==============================================================================
tdouble3 MoorDynPlus_GetNodeVel(const unsigned line,const unsigned node){
  return (moordynplus.GetNodeVel(line,node));
}

//==============================================================================
/// Returns force of node. (line=0... node=0...)
//==============================================================================
tdouble3 MoorDynPlus_GetNodeForce(const unsigned line,const unsigned node){
  return (moordynplus.GetNodeForce(line,node));
}

//==============================================================================
/// Returns bending force of node. (line=0... node=0...)
//==============================================================================
tdouble3 MoorDynPlus_GetNodeBendingForce(const unsigned line,const unsigned node){
  return (moordynplus.GetNodeBendingForce(line,node));
}

//==============================================================================
/// Returns tension of node. (line=0... node=0...)
//==============================================================================
double MoorDynPlus_GetNodeTen(const unsigned line,const unsigned node){
  return (moordynplus.GetNodeTen(line,node));
}

//==============================================================================
/// Returns strain of node. (line=0... node=0...)
//==============================================================================
double MoorDynPlus_GetNodeStrain(const unsigned line,const unsigned node){
  return (moordynplus.GetNodeStrain(line,node));
}

//==============================================================================
/// Returns position of node. (line=0... node=0...)
//==============================================================================
tdouble3 MoorDynPlus_GetNodePosLink(const unsigned ftid,const unsigned line) {
  return (moordynplus.GetNodePosLink(ftid,line));
}

//==============================================================================
/// Returns fluid velocity of node. (line=0... node=0...)
//==============================================================================
tdouble3 MoorDynPlus_GetNodeFluidVel(const unsigned line,const unsigned node){
  return (moordynplus.GetNodeFluidVel(line,node));
}

//==============================================================================
/// Returns position of nodes. (line=0... )
//==============================================================================
std::vector<tdouble3> MoorDynPlus_GetNodePos(const unsigned line) {
  return (moordynplus.GetNodePos(line));
}

//==============================================================================
/// Returns velocity of nodes. (line=0... )
//==============================================================================
std::vector<tdouble3> MoorDynPlus_GetNodeVel(const unsigned line) {
  return (moordynplus.GetNodeVel(line));
}

//==============================================================================
/// Returns force of nodes. (line=0... )
//==============================================================================
std::vector<tdouble3> MoorDynPlus_GetNodeForce(const unsigned line) {
  return (moordynplus.GetNodeForce(line));
}

//==============================================================================
/// Returns bending forces of nodes. (line=0... )
//==============================================================================
std::vector<tdouble3> MoorDynPlus_GetNodeBendingForce(const unsigned line) {
  return (moordynplus.GetNodeBendingForce(line));
}

//==============================================================================
/// Returns fluid velocities of nodes. (line=0... )
//==============================================================================
std::vector<tdouble3> MoorDynPlus_GetNodeFluidVel(const unsigned line) {
  return (moordynplus.GetNodeFluidVel(line));
}

//==============================================================================
/// Sets velocity from fluid. (line=0... node=0...)
//==============================================================================
void MoorDynPlus_SetFluidVel(const unsigned line,const unsigned node,tdouble3 vel){
  moordynplus.SetFluidVel(line,node,vel);
}

//==============================================================================
/// Sets velocity from fluid. (line=0... )
//==============================================================================
void MoorDynPlus_SetFluidVel(const unsigned line,std::vector<tdouble3> vvel){
  moordynplus.SetFluidVel(line,vvel);
}

//==============================================================================
/// Returns number of Moorings created
//==============================================================================
unsigned MoorDynPlus_MooringsCount() {
  return (moordynplus.GetNBodies());
}

//==============================================================================
/// Returns the mkbound of the Mooring
//==============================================================================
unsigned MoorDynPlus_GetMooringReference(const unsigned ftid) {
  return (moordynplus.GetBodyReference(ftid));
}

//==============================================================================
/// Sends to MoorDynPlus the object to manage Logs from DualSPHysics
//==============================================================================
void MoorDynPlus_LogInit(JLog2* log) {
  moordynplus.LogInit(log);
}
