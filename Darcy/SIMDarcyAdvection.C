// $Id$
//==============================================================================
//!
//! \file SIMDarcyAdvection.C
//!
//! \date Aug 22 2022
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Simulation driver for Isogeometric FE analysis of Darcy advection.
//!
//==============================================================================

#include "SIMDarcyAdvection.h"
#include "DarcyAdvection.h"

#include "DataExporter.h"
#include "IFEM.h"
#include "Profiler.h"
#include "SIM1D.h"
#include "SIM2D.h"
#include "SIM3D.h"
#include "SIMenums.h"
#include "TimeStep.h"
#include "Utilities.h"

#include <strings.h>
#include "tinyxml2.h"


template<class Dim>
SIMDarcyAdvection<Dim>::SIMDarcyAdvection (DarcyAdvection* itg) :
  Dim(1), drc(*itg)
{
  drc.setOwnerSim(this);
  Dim::myProblem = itg;
  Dim::myHeading = "Darcy advection solver";
  Dim::msgLevel  = 1;
}


template<class Dim>
bool SIMDarcyAdvection<Dim>::parse (const tinyxml2::XMLElement* elem)
{
  bool darcyContext = !strcasecmp(elem->Value(),"darcy");
  if (!darcyContext && strcasecmp(elem->Value(),"darcyadvection"))
    return this->Dim::parse(elem);

  if (bool useCache = false; utl::getAttribute(elem,"cache",useCache)) {
    IFEM::cout << (useCache ? "\tEnabling" : "\tDisabling")
               <<" caching of element matrices."<< std::endl;
    drc.lCache(useCache);
  }

  bool ok = true;
  bool gotMaterialData = false;
  DarcyMaterial defaultMaterial;
  if (mVec.empty()) mVec.reserve(1);

  // Need to parse the geometry tag first,
  // if specified within the <darcyadvection> context
  const tinyxml2::XMLElement* child = elem->FirstChildElement("geometry");
  if (!darcyContext && child)
    ok = this->Dim::parse(child);

  for (child = elem->FirstChildElement(); child;
       child = child->NextSiblingElement())
    if (!strcasecmp(child->Value(),"geometry"))
      continue;

    else if (!strcasecmp(child->Value(),"materialdata")) {
      IFEM::cout <<"\tMaterial data with code "
                 << this->parseMaterialSet(child,mVec.size()) <<":\n";
      mVec.emplace_back(child);
    }
    else if (defaultMaterial.parse(child))
      gotMaterialData = true;

    else if (!strcasecmp(child->Value(),"gravity") ||
             !strcasecmp(child->Value(),"bodyforce") || !darcyContext)
    {
      // Gravity, body force and material properties may also be parsed
      // from the <darcy> context, but nothing else
      if (!Dim::myProblem->parse(child))
        ok &= this->Dim::parse(child);
    }

  if (gotMaterialData && mVec.empty())
    mVec.push_back(std::move(defaultMaterial));

  for (const DarcyMaterial& mat : mVec)
    if (mat.getViscosity() < 0.0)
      ok = false;
    else if (Matrix K; mat.getPermeability(&K))
      if (K.rows() != Dim::dimension || K.cols() != Dim::dimension)
      {
        std::cerr <<" *** SIMDarcyAdvection::parse(): Invalid permeability"
                  <<" matrix dimension ("<< K.rows() <<"x"<< K.cols() <<"),"
                  <<" should be ("<< Dim::dimension <<"x"<< Dim::dimension
                  <<")."<< std::endl;
        ok = false;
      }

  return ok;
}


template<class Dim>
void SIMDarcyAdvection<Dim>::registerFields (DataExporter& exporter)
{
  int results = DataExporter::PRIMARY;

  if (!Dim::opt.pSolOnly && Dim::myProblem->getNoFields(2) > 0)
    results |= DataExporter::SECONDARY;

  if (Dim::opt.saveNorms)
    results |= DataExporter::NORMS;

  exporter.registerField("c", "primary", DataExporter::SIM, results);
  exporter.setFieldValue("c", this, &solution.front());
}


template<class Dim>
bool SIMDarcyAdvection<Dim>::saveStep (const TimeStep& tp, int& nBlock)
{
  if (Dim::opt.format < 0 || (tp.step % Dim::opt.saveInc) > 0)
    return true;

  int iDump = tp.step/Dim::opt.saveInc;

  // Write solution fields, step info is written by SIMDarcy
  return this->writeGlvS(solution.front(),iDump,nBlock,tp.time.t,"c",79);
}


template<class Dim>
bool SIMDarcyAdvection<Dim>::init ()
{
  this->initSolution(this->getNoDOFs(), 1 + drc.getOrder());
  this->registerField("tracer", solution.front());

  this->initSystem(Dim::opt.solver);
  this->setQuadratureRule(Dim::opt.nGauss[0],true);

  if (mVec.empty())
    mVec.emplace_back();
  if (mVec.size() == 1)
    drc.setMaterial(mVec.front());

  return drc.getOrder() > 0;
}


template<class Dim>
bool SIMDarcyAdvection<Dim>::solveStep (const TimeStep& tp, bool forceNewTan)
{
  // Schedule change, reinit buffers
  if (!this->setMode(SIM::DYNAMIC))
    return false;

  if (tp.step == drc.getOrder() && drc.lCache())
    this->initLHSbuffers();

  Vector dummy;
  this->updateDirichlet(tp.time.t,&dummy);
  if (!this->assembleSystem(tp.time, solution, newTangent || forceNewTan))
    return false;

  if (!this->solveSystem(solution.front()))
    return false;

  this->printSolutionSummary(solution.front(), 0, "concentration");

  newTangent = tp.step < drc.getOrder() || !drc.lCache();

  return true;
}


template<class Dim>
bool SIMDarcyAdvection<Dim>::advanceStep (TimeStep&)
{
  if (drc.advanceStep())
    this->pushSolution();

  return true;
}


template<class Dim>
bool SIMDarcyAdvection<Dim>::initMaterial (size_t propInd)
{
  if (propInd >= mVec.size())
    return false;

  drc.setMaterial(mVec[propInd]);

  return true;
}


template class SIMDarcyAdvection<SIM1D>;
template class SIMDarcyAdvection<SIM2D>;
template class SIMDarcyAdvection<SIM3D>;
