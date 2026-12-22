// $Id$
//==============================================================================
//!
//! \file DarcyAdvection.C
//!
//! \date Aug 26 2022
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Integrand implementations for Darcy advection problems.
//!
//==============================================================================

#include "DarcyAdvection.h"
#include "DarcyMaterial.h"

#include "ElementSteps.h"
#include "ElmMats.h"
#include "ElmNorm.h"
#include "EqualOrderOperators.h"
#include "Functions.h"
#include "Fields.h"
#include "Field.h"
#include "FiniteElement.h"
#include "IFEM.h"
#include "SIMbase.h"
#include "TimeDomain.h"
#include "Utilities.h"
#include "Vec3.h"
#include "Vec3Oper.h"
#include "tinyxml2.h"


DarcyAdvection::DarcyAdvection (unsigned short int n, int torder)
  : DarcyBase(n), bdf(torder)
{
  symmAlgDiffusion = robinConditions = no2ndarySol = false;

  this->registerVector("solution",&sVec);
  this->registerVector("pressure",&pVec);
}


DarcyAdvection::~DarcyAdvection ()
{
}


bool DarcyAdvection::parse (const tinyxml2::XMLElement* elem)
{
  if (const char* input = utl::getValue(elem,"source"); input)
  {
    std::string type;
    utl::getAttribute(elem,"type",type);
    IFEM::cout <<"\tSource function";

    RealFunc* src = nullptr;
    if (type == "diracsum")
    {
      double tol = 1e-2;
      utl::getAttribute(elem,"pointTol",tol);
      src = new DiracSum(input,tol,nsd);
    }
    else if (type == "elementsum" && ownerSim->createFEMmodel('y'))
      src = new ElementSteps(input,*ownerSim,nsd);
    else
    {
      IFEM::cout <<" ("<< type <<")";
      src = utl::parseRealFunc(input,type,true);
      IFEM::cout << std::endl;
    }

    if (src)
      source.reset(src);
  }
  else if (!strcasecmp(elem->Value(),"symmalgdiffusion"))
  {
    symmAlgDiffusion = true;
    IFEM::cout <<"\tUsing symmetric algebraic diffusion"<< std::endl;
  }
  else if (!strncasecmp(elem->Value(),"skip2ndary",10))
  {
    no2ndarySol = true;
    IFEM::cout <<"\tSuppress output of secondary variables"<< std::endl;
  }
  else if (!strcasecmp(elem->Value(),"boundaryconditions"))
  {
    for (const tinyxml2::XMLElement* child = elem->FirstChildElement();
         child; child = child->NextSiblingElement())
      if (!strcasecmp(child->Value(),"robin"))
        robinConditions = true;
    return false;
  }
  else
    return this->DarcyBase::parse(elem);

  return true;
}


LocalIntegral* DarcyAdvection::getLocalIntegral (size_t nen, size_t,
                                                 bool neumann) const
{
  ElmMats* result = new ElmMats(robinConditions || !neumann);

  result->rhsOnly = !calcMats || m_mode >= SIM::RHS_ONLY;
  if (neumann && !robinConditions)
    result->rhsOnly = true;

  size_t nLHS = symmAlgDiffusion && !neumann ? 2 : 1;
  result->resize(neumann && !robinConditions ? 0 : nLHS,
                 neumann &&  robinConditions ? 0 : 1);
  result->redim(nen);

  return result;
}


bool DarcyAdvection::evalInt (LocalIntegral& elmInt, const FiniteElement& fe,
                              const TimeDomain& time, const Vec3& X) const
{
  using Weak = EqualOrderOperators::Weak;

#if INT_DEBUG > 3
  std::cout <<"DarcyAdvection::evalInt("<< fe.iel <<", "<< X <<"):";
#endif

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);

  if (!elMat.A.empty() && calcMats)
  {
    Vector qVec(nsd);
    if (!this->darcyFlux(qVec,elmInt.vec.front(),fe,X))
      return false;

    const Vec3 q(qVec);
#if INT_DEBUG > 3
    std::cout <<" q = "<< q;
#endif
    Matrix Dmat;
    if (mat->getDispersivity(Dmat,nsd,X,q))
      Weak::LaplacianCoeff(elMat.A.back(), Dmat, fe);
    else if (double D = mat->getDispersivity(X); D > 0.0)
      Weak::Laplacian(elMat.A.back(), fe, D);
    else
      Weak::LaplacianCoeff(elMat.A.back(), mat->getDispersivity(), fe);

    Weak::Advection(elMat.A.back(), fe, q, 1.0, WeakOperators::CONSERVATIVE);
  }

  if (source)
  {
    const double src = (*source)(X);
#if INT_DEBUG > 3
    std::cout <<" src = "<< src;
#endif
    Weak::Source(elMat.b.front(), fe, src);
  }

  if (bdf.getActualOrder() > 0)
  {
    const double phidt = mat->getPorosity(X) / time.dt;

    double c = 0.0;
    for (int t = 1; t <= bdf.getOrder(); t++)
      c -= elmInt.vec[t].dot(fe.N) * phidt*bdf[t];
#if INT_DEBUG > 3
    std::cout <<" c = "<< c <<" c0 = phi*bdf0/dt = "<< phidt*bdf[0];
#endif

    Weak::Source(elMat.b.front(), fe, c, 1);
    if (!elMat.A.empty() && calcMats)
      Weak::Mass(elMat.A.front(), fe, phidt*bdf[0]);
  }
#if INT_DEBUG > 3
  std::cout << std::endl;
#endif

  return true;
}


bool DarcyAdvection::evalIntMx (LocalIntegral& A, const MxFiniteElement& fe,
                                const TimeDomain& time, const Vec3& X) const
{
  return this->evalInt(A,fe,time,X);
}


bool DarcyAdvection::evalBou (LocalIntegral& elmInt, const FiniteElement& fe,
                              const Vec3& X, const Vec3& normal) const
{
  if (!robinConditions) return false;

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);

  if (!elMat.A.empty() && calcMats)
  {
    Vector qVec(nsd);
    if (!this->darcyFlux(qVec,elmInt.vec.front(),fe,X))
      return false;

    if (const double splus = qVec.dot(normal.ptr(),nsd); splus > 0.0)
    {
#if INT_DEBUG > 3
      std::cout <<"DarcyAdvection::evalBou("<< X <<", "<< normal <<"):"
                <<" Normal flux = "<< splus << std::endl;
#endif
      EqualOrderOperators::Weak::Mass(elMat.A.front(), fe, splus);
    }
  }

  return true;
}


bool DarcyAdvection::evalBouMx (LocalIntegral& elmInt, const MxFiniteElement& fe,
                                const Vec3& X, const Vec3& normal) const
{
  return this->evalBou(elmInt,fe,X,normal);
}


namespace
{
  //! \brief Remove off-diagonal entries in T by symmetric algebraic diffusion.
  Matrix& algDiffSymmetrize (Matrix& T)
  {
    Matrix D(T.rows(),T.cols());
    for (size_t i = 1; i <= T.rows(); i++)
      for (size_t j = 1; j <= T.cols(); j++)
        if (j != i)
          if (const double wij = std::max(T(i,j),T(j,i)); wij > 0.0)
          {
            D(i,i) += wij;
            D(i,j) = -wij;
          }

    return T.add(D);
  }
}


bool DarcyAdvection::finalizeElement (LocalIntegral& elmInt,
                                      const FiniteElement& fe,
                                      const TimeDomain& time, size_t iGP)
{
  if (symmAlgDiffusion && calcMats)
    if (ElmMats& elMat = static_cast<ElmMats&>(elmInt); !elMat.A.empty())
      elMat.A.front().add(algDiffSymmetrize(elMat.A.back()));

  return this->DarcyBase::finalizeElement(elmInt,fe,time,iGP);
}


bool DarcyAdvection::finalizeElementBou (LocalIntegral& elmInt,
                                         const FiniteElement& fe,
                                         const TimeDomain& time)
{
  if (symmAlgDiffusion && robinConditions && calcMats)
    if (ElmMats& elMat = static_cast<ElmMats&>(elmInt); !elMat.A.empty())
      algDiffSymmetrize(elMat.A.front());

  return true;
}


bool DarcyAdvection::darcyFlux (Vector& qVec, const Vector& eV,
                                const FiniteElement& fe, const Vec3& X) const
{
  if (pField)
  {
    Matrix Kmat;
    const bool hasKmat = mat->getPermeability(&Kmat);
    const Vec3 Kvec = mat->getPermeability(X);
    const double mu = mat->getViscosity();
    if (mu <= 1.0e-16) return false;

    // Evaluate the Darcy velocity, q = -K/mu * (grad(p) - rho*(g + bf))
    Vector dP;
    pField->gradFE(fe,dP);
    Vec3 q(gravity);
    if (bodyforce)
      q += (*bodyforce)(X);
    if (!q.isZero())
      dP.add(q.vec(nsd),-mat->getDensity(eV.dot(fe.N)));
    if (hasKmat)
      return Kmat.multiply(dP,qVec,-1.0/mu);

    qVec = dP;
    for (size_t i = 0; i < nsd; i++)
      qVec[i] *= -Kvec[i]/mu;
  }
  else if (fField)
    fField->valueFE(fe,qVec);
  else
  {
    std::cerr <<" *** DarcyAdvection::darcyFlux: Neither a pressure nor\n"
              <<"     a flux field has been assigned."<< std::endl;
    return false;
  }

  return true;
}


double DarcyAdvection::energy (const Vector& eV,
                               const FiniteElement& fe, const Vec3& X) const
{
  Vector qVec(nsd), dCh(nsd);

  // Evaluate the Darcy flux vector
  if (!this->darcyFlux(qVec,eV,fe,X))
    return false;

  // Evaluate the concentration field gradient
  if (!fe.dNdX.multiply(eV,dCh,true))
    return false;

  Matrix Dmat;
  if (mat->getDispersivity(Dmat,nsd,X,Vec3(qVec.ptr(),nsd)))
    return dCh*(Dmat*dCh);
  else if (double D = mat->getDispersivity(X); D > 0.0)
    return D*dCh.dot(dCh);

  const Vec3& D = mat->getDispersivity();
  double energy = 0.0;
  for (size_t i = 0; i < dCh.size() && i < 3; i++)
    energy += dCh[i]*D[i]*dCh[i];

  return energy;
}


size_t DarcyAdvection::getNoFields (int fld) const
{
  if (fld < 2)
    return 1;
  else if (no2ndarySol)
    return 0;

  return source ? nsd+1 : nsd;
}


std::string DarcyAdvection::getField1Name (size_t i, const char* prefix) const
{
  if (i == 11)
    return "c";

  if (!prefix) return "c";

  return prefix + std::string(" c");
}


std::string DarcyAdvection::getField2Name (size_t i, const char* prefix) const
{
  if (i >= this->getNoFields(2)) return "";

  if (!source)
    ++i;

  static const char* s[4] = {"source_c", "c,x", "c,y", "c,z"};

  if (!prefix) return s[i];

  return prefix + std::string(" ") + s[i];
}


bool DarcyAdvection::evalSol2 (Vector& s, const Vectors& eV,
                               const FiniteElement& fe, const Vec3& X) const
{
  s.clear();
  if (no2ndarySol)
    return true;

  s.reserve(1+nsd);
  if (source)
    s.push_back((*source)(X));

  Vector dCh(nsd);
  fe.dNdX.multiply(eV.front(),dCh,true);
  s.push_back(dCh.begin(),dCh.end());

  return true;
}


void DarcyAdvection::setNamedFields (const std::string& name, Fields* field)
{
  if (name == "flux" || name == "solution")
    fField.reset(field);
  else
    delete field;
}


void DarcyAdvection::setNamedField (const std::string& name, Field* field)
{
  if (name == "pressure")
    pField.reset(field);
  else
    delete field;
}


NormBase* DarcyAdvection::getNormIntegrand (AnaSol*) const
{
  return new DarcyAdvectionNorm(*const_cast<DarcyAdvection*>(this));
}


bool DarcyAdvectionNorm::evalInt (LocalIntegral& elmInt,
                                  const FiniteElement& fe,
                                  const TimeDomain& time, const Vec3& X) const
{
  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);
  const DarcyAdvection& problem = static_cast<const DarcyAdvection&>(myProblem);

  pnorm[0] += problem.energy(elmInt.vec.front(),fe,X)*fe.detJxW;

  return true;
}


size_t DarcyAdvectionNorm::getNoFields (int group) const
{
  return group < 1 ? 1 : (group > 1 ? 0 : 1);
}


std::string DarcyAdvectionNorm::getName (size_t, size_t,
                                         const char* prefix) const
{
  static const char* name = "concentration gradient norm";

  return prefix ? prefix + std::string(" ") + name : name;
}
