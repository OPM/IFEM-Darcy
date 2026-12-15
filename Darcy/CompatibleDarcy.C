// $Id$
//==============================================================================
//!
//! \file CompatibleDarcy.C
//!
//! \date Sep 21 2026
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Integrand for Darcy flow with a div-compatible basis.
//!
//==============================================================================

#include "CompatibleDarcy.h"
#include "DarcyMaterial.h"

#include "AnaSol.h"
#include "BlockElmMats.h"
#include "CompatibleOperators.h"
#include "ElmNorm.h"
#include "EqualOrderOperators.h"
#include "Fields.h"
#include "FiniteElement.h"
#include "Function.h"
#include "PiolaOperators.h"
#include "TimeDomain.h"
#include "Utilities.h"
#include "Vec3Oper.h"


CompatibleDarcy::CompatibleDarcy (unsigned short int n, bool piola) : Darcy(n)
{
  npv = n+1;
  Darcy::pp = pp;
  scalarBasis = n+1;
  usePiola = piola;
  fluxScale = 1.0;
}


int CompatibleDarcy::getIntegrandType () const
{
  return usePiola ? Integrand::CONTRAVARIANT : Integrand::STANDARD;
}


LocalIntegral* CompatibleDarcy::getLocalIntegral (const UintVec& nen,
                                                  size_t, bool neumann) const
{
  const size_t nBlock = 4;
  const size_t nBasis = 4;
  BlockElmMats* result = new BlockElmMats(nBlock,nBasis);

  const bool hasKmat = mat && mat->getPermeability();

  size_t i = 0;
  result->resize(NMAT, NVEC, 1);
  result->redim(qxqx, nen[i++], 1, 1);
  result->redim(qyqy, nen[i++], 1, 2);
  result->redim(qzqz, nsd == 3 ? nen[i++] : 0, 1, 3);

  result->redim(pp, nen[i], 1, -4);
  if (usePiola || hasKmat)
  {
    result->redimOffDiag(qxqy, 0);
    result->redimOffDiag(qyqx, 0);
  }
  result->redimOffDiag(qxp, -1);
  result->redimOffDiag(qyp, -1);
  if (nsd == 3)
  {
    if (usePiola || hasKmat)
    {
      result->redimOffDiag(qxqz, 0);
      result->redimOffDiag(qyqz, 0);
      result->redimOffDiag(qzqx, 0);
      result->redimOffDiag(qzqy, 0);
    }
    result->redimOffDiag(qzp, -1);
  }

  result->finalize();
  result->withLHS = true;
  result->rhsOnly = neumann || !calcMats || m_mode >= SIM::RHS_ONLY;
  return result;
}


bool CompatibleDarcy::initElement (const IntVec& MNPC,
                                   const UintVec& elem_sizes,
                                   const UintVec& basis_sizes,
                                   LocalIntegral& elmInt)
{
  return this->getElementSol(MNPC, elem_sizes, basis_sizes,
                             elmInt.vec, this->getNoSolutions());
}


bool CompatibleDarcy::getElementSol (const IntVec& MNPC,
                                     const UintVec& elem_sizes,
                                     const UintVec& basis_sizes,
                                     Vectors& eV, size_t nLevels) const
{
  int ierr = 0;
  if (primsol.empty() || primsol.front().empty())
    nLevels = 0;

  eV.resize(npv*nLevels);

  size_t j = 0;
  for (size_t level = 0; level < nLevels; ++level)
  {
    size_t ofs = 0;
    IntVec::const_iterator first = MNPC.begin();
    for (unsigned short int i = 0; i < nsd; ++i)
    {
      IntVec::const_iterator last = first + elem_sizes[i];
      ierr += utl::gather(IntVec(first,last), 0,1, primsol[level],
                          eV[j++], ofs,ofs);
      first = last;
      ofs += basis_sizes[i];
    }

    IntVec MNPC2(first,first+elem_sizes[nsd]);
    ierr += utl::gather(MNPC2, 0,1, primsol[level],
                        eV[j++], ofs,ofs);
  }

  if (ierr > 0)
    std::cerr <<" *** CompatibleDarcy::getElementSol: Detected "
              << ierr <<" node numbers out of range."<< std::endl;

  return ierr == 0;
}


bool CompatibleDarcy::initElementBou (const IntVec& MNPC,
                                      const UintVec& elem_sizes,
                                      const UintVec& basis_sizes,
                                      LocalIntegral& elmInt)
{
  return this->initElement(MNPC,elem_sizes,basis_sizes,elmInt);
}


bool CompatibleDarcy::evalIntMx (LocalIntegral& elmInt,
                                 const MxFiniteElement& fe,
                                 const Vec3& X) const
{
  using IdxVec = std::array<int,3>;
  using IdxMat = std::array<IdxVec,3>;

  static constexpr IdxVec fluxDiagIdx{ qxqx, qyqy, qzqz };

  static constexpr IdxMat fluxMatIdx{{
      { qxqx, qxqy, qxqz },
      { qyqx, qyqy, qyqz },
      { qzqx, qzqy, qzqz }
    }};

  using CompatibleOps = CompatibleOperators::Weak;
  using PiolaOps      = PiolaOperators::Weak;
  using ScalarOps     = EqualOrderOperators::Weak;

#if INT_DEBUG > 3
  std::cout <<"CompatibleDarcy::evalIntMx("<< fe.iel <<", "<< X <<"):";
#endif

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);

  if (!elMat.A.empty() && calcMats)
  {
    Matrix Kinv;
    if (usePiola)
    {
      if (!this->getInvPermeability(X,Kinv))
        return false;
#if INT_DEBUG > 3
      std::cout <<"\n  Inverse K-matrix:"<< Kinv;
#endif
      if (!PiolaOps::MassCoeff(elMat.A, Kinv, fe, fluxMatIdx))
        return false;
    }
    else if (mat->getPermeability(&Kinv))
    {
      // The flux mass term is (mu K^-1 q, v), coupling the flux components
      if (Kinv.inverse() <= 0.0)
        return false;
      const double mu = mat->getViscosity();
#if INT_DEBUG > 3
      std::cout <<" mu = "<< mu <<"\n  Inverse K-matrix:"<< Kinv;
#endif
      CompatibleOps::MassCoeff(elMat.A, Kinv, fe, fluxMatIdx, mu);
    }
    else
    {
      const double mu = mat->getViscosity();
      const Vec3 K = mat->getPermeability(X);
#if INT_DEBUG > 3
      std::cout <<" mu = "<< mu <<" K = "<< K;
#endif
      for (unsigned short int i = 0; i < nsd; ++i)
        if (K[i] > 0.0)
          ScalarOps::Mass(elMat.A[fluxDiagIdx[i]], fe, mu/K[i], 1+i);
        else
        {
          std::cerr <<" *** CompatibleDarcy::evalIntMx:"
                    <<" Non-positive permeability K_"<< char('x'+i) <<"="<< K[i]
                    <<" detected at point "<< X << std::endl;
          return false;
        }
    }

    if (usePiola)
      PiolaOps::Gradient(elMat.A, fe, { qxp, qyp, qzp });
    else
      CompatibleOps::Gradient(elMat.A, fe, { qxp, qyp, qzp });
  }

  Vec3 body(gravity);
  if (bodyforce)
    body += (*bodyforce)(X);
  if (!body.isZero())
  {
    body *= this->getDensity(fe);
#if INT_DEBUG > 3
    std::cout <<"  bf = "<< body;
#endif
    if (usePiola)
      PiolaOps::Source(elMat.b, fe, body, { Fqx, Fqy, Fqz }, 1.0);
    else
      CompatibleOps::Source(elMat.b, fe, body, { Fqx, Fqy, Fqz });
  }

  if (source)
  {
    const double f = (*source)(X);
#if INT_DEBUG > 3
    std::cout <<"  source = "<< f;
#endif
    ScalarOps::Source(elMat.b[Fp], fe, f, 1, scalarBasis);
    if (!elMat.c.empty())
      elMat.c.front() += f*fe.detJxW;
  }

#if INT_DEBUG > 3
  std::cout << std::endl;
#endif
  return true;
}


bool CompatibleDarcy::evalBouMx (LocalIntegral& elmInt,
                                 const MxFiniteElement& fe,
                                 const Vec3& X, const Vec3& normal) const
{
  Vec3 fluxVec;
  if (flux)
    fluxVec = (*flux)(X)*normal;
  else if (vflux)
    fluxVec = (*vflux)(X);
  else if (tflux)
    fluxVec = (*tflux)(X,normal);
  else
  {
    std::cerr <<" *** CompatibleDarcy::evalBouMx: No fluxes."<< std::endl;
    return false;
  }
#if INT_DEBUG > 3
  std::cout <<"CompatibleDarcy::evalBouMx("<< fe.iel <<", "<< X <<", "<< normal
            <<"): flux = "<< fluxVec << std::endl;
#endif

  if (usePiola)
    PiolaOperators::Weak::Source(static_cast<ElmMats&>(elmInt).b,
                                 fe,fluxVec,{ Fqx, Fqy, Fqz },1.0);
  else
    CompatibleOperators::Weak::Source(static_cast<ElmMats&>(elmInt).b,
                                      fe,fluxVec,{ Fqx, Fqy, Fqz });
  return true;
}


bool CompatibleDarcy::finalizeElement (LocalIntegral& elmInt,
                                       const FiniteElement& fe,
                                       const TimeDomain& time, size_t iGP)
{
  if (fluxScale > 0.0 && fluxScale < 1.0)
  {
    ElmMats& elMat = static_cast<ElmMats&>(elmInt);
    if (calcMats)
      for (int idx : { qxqx, qxqy, qxqz, qyqx, qyqy, qyqz, qzqx, qzqy, qzqz })
        if (!elMat.A[idx].empty())
          elMat.A[idx].multiply(fluxScale);
    elMat.b[Fp] /= fluxScale;
  }

  return this->Darcy::finalizeElement(elmInt,fe,time,iGP);
}


bool CompatibleDarcy::evalSol (Vector& s, const MxFiniteElement& fe,
                               const Vec3& X, const IntVec& MNPC,
                               const UintVec& elem_sizes,
                               const UintVec& basis_sizes) const
{
  s.clear();
  if (no2ndarySol && !fluxOnly)
    return true;

  Vectors eV;
  if (fluxOnly || patm > 0.0 || rho0 > 0.0)
    if (!this->getElementSol(MNPC,elem_sizes,basis_sizes,eV))
      return false;

  if (fluxOnly)
    return this->darcyFlux(s,eV,fe);
  else
    s.reserve(2+nsd);

  if (source)
    s.push_back((*source)(X));
  if (mat->isPorosityFunc())
    s.push_back(mat->getPorosity(X));

  if (mat->isPermeabilityFunc())
  {
    const Vec3 K = mat->getPermeability(X);
    s.push_back(K.ptr(), K.ptr()+nsd);
  }

  if (patm > 0.0 || rho0 > 0.0)
  {
    double pi = eV[nsd].dot(fe.basis(nsd+1)) - patm;
    if (rho0 > 0)
      pi -= rho0*(gravity.length()*zs + (gravity*X));
    s.push_back(pi);
  }

  return true;
}


RealArray CompatibleDarcy::darcyFlux (const MxFiniteElement& fe,
                                      const Vectors& eV, size_t level) const
{
  Vector result;
  this->darcyFlux(result,eV,fe,Vec3(),level);
  return result;
}


bool CompatibleDarcy::darcyFlux (Vector& q, const Vectors& eV,
                                 const FiniteElement& fe, const Vec3&,
                                 size_t level) const
{
  size_t j = level*npv;
  if (usePiola)
  {
    RealArray coefs;
    for (unsigned short int i = 0; i < nsd; ++i, ++j)
      coefs.insert(coefs.end(),eV[j].begin(),eV[j].end());
    return fe.P_contra.N.multiply(coefs,q);
  }

  q.resize(nsd);
  for (unsigned short int i = 0; i < nsd; ++i, ++j)
    q[i] = eV[j].dot(fe.basis(1+i));

  return true;
}


RealArray CompatibleDarcy::darcyGrad (const MxFiniteElement& fe,
                                      const Vectors& eV, size_t level) const
{
  RealArray result;
  result.reserve(nsd*nsd);
  size_t k = level*npv;
  if (usePiola)
  {
    RealArray coefs;
    for (unsigned short i = 0; i < nsd; ++i)
      coefs.insert(coefs.end(),eV[k+i].begin(),eV[k+i].end());
    Matrix dqdX;
    dqdX.multiplyMat(fe.P_contra.dNdX,coefs);
    result.swap(dqdX);
  }
  else
    for (unsigned short int j = 0; j < nsd; ++j)
      for (unsigned short int i = 0; i < nsd; ++i)
        result.push_back(eV[k+i].dot(fe.grad(1+i).getColumn(1+j)));

  return result;
}


size_t CompatibleDarcy::getNoFields (int fld) const
{
  if (fld < 2)
    return npv;
  else if (fluxOnly)
    return nsd;
  else if (no2ndarySol)
    return 0;

  if (size_t nfl = this->Darcy::getNoFields(fld); nfl > nsd)
    return nfl-nsd;

  return 0;
}


std::string CompatibleDarcy::getField1Name (size_t i, const char* pfx) const
{
  if (i > 10)
    i -= 11;
  if (i >= npv)
    return "";

  static const char* names[4] = {"q_x", "q_y", "q_z", "p"};
  const size_t index = i < nsd ? i : 3;
  return pfx ? pfx + std::string(" ") + names[index] : names[index];
}


std::string CompatibleDarcy::getField2Name (size_t i, const char* prefix) const
{
  return this->Darcy::getField2Name(fluxOnly ? i : nsd+i, prefix);
}


NormBase* CompatibleDarcy::getNormIntegrand (AnaSol* asol) const
{
  return new CompatibleDarcyNorm(*const_cast<CompatibleDarcy*>(this),asol);
}


CompatibleDarcyNorm::CompatibleDarcyNorm (CompatibleDarcy& p, AnaSol* a)
  : NormBase(p), flux(a ? a->getVectorSol() : nullptr),
    pressure(a ? a->getScalarSol() : nullptr)
{
  // Currently no secondary solution to recover for the mixed integrand,
  // and therefore no error estimates
}


int CompatibleDarcyNorm::getIntegrandType () const
{
  return myProblem.getIntegrandType();
}


bool CompatibleDarcyNorm::evalIntMx (LocalIntegral& elmInt,
                                     const MxFiniteElement& fe,
                                     const Vec3& X) const
{
  constexpr int H1_Ph   = DarcyNorm::H1_Ph;
  constexpr int H1_P    = DarcyNorm::H1_P;
  constexpr int H1_E_Ph = DarcyNorm::H1_E_Ph;
  constexpr int EXTENER = DarcyNorm::EXT_ENERGY;

  CompatibleDarcy& problem = static_cast<CompatibleDarcy&>(myProblem);
  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);
  const size_t nsd = problem.getNoSpaceDim();

  // Evaluate the inverse constitutive matrix at this point
  Matrix Kinv;
  if (!problem.getInvPermeability(X,Kinv))
    return false;

  // Evaluate the finite element Darcy velocity field and the pressure field
  const Vector qh = problem.darcyFlux(fe,pnorm.vec);
  const double ph = pnorm.vec[nsd].dot(fe.basis(nsd+1));

  // Evaluate the divergence of the Darcy velocity field (should be zero)
  const Vector dqh = problem.darcyGrad(fe,pnorm.vec);
  const double src = problem.getPotential(X);
  const double div = dqh.sum(0,nsd+1) - src;

  // Integrate the energy norm a(q^h,q^h)
  pnorm[H1_Qh] += qh.dot(Kinv*qh)*fe.detJxW;
  // Integrate the pressure L2-norm (p^h,p^h)
  pnorm[H1_Ph] += ph*ph*fe.detJxW;

  // Integrate the L2-norm of the velocity divergence (div q^h,div q^h)
  pnorm[L2_divQh] += div*div*fe.detJxW;
  pnorm[L2_F]     += src*src*fe.detJxW;

  // Integrate the external energy (h,p^h)
  if (problem.extEner)
    pnorm[EXTENER] += problem.getPotential(X)*ph*fe.detJxW;

  if (flux)
  {
    // Evaluate the analytical Darcy velocity
    Vector q((*flux)(X).ptr(),nsd);
    // Integrate the energy norm a(q,q)
    pnorm[H1_Q] += q.dot(Kinv*q)*fe.detJxW;
    // Integrate the error in energy norm a(q-q^h,q-q^h)
    Vector error = q - qh;
    pnorm[H1_E_Qh] += error.dot(Kinv*error)*fe.detJxW;
  }

  if (pressure)
  {
    // Evaluate the analytical pressure
    const double p = (*pressure)(X);
    // Integrate the L2-norm (p,p)
    pnorm[H1_P] += p*p*fe.detJxW;
    // Integrate the pressure error in L2-norm (p-p^h,p-p^h)
    pnorm[H1_E_Ph] += (p-ph)*(p-ph)*fe.detJxW;
  }

  return true;
}


bool CompatibleDarcyNorm::evalBouMx (LocalIntegral& elmInt,
                                     const MxFiniteElement& fe,
                                     const Vec3& X, const Vec3& normal) const
{
  const Darcy& problem = static_cast<const Darcy&>(myProblem);
  if (!problem.extEner) return true;

  const size_t nsd = problem.getNoSpaceDim();
  const double flux = problem.getFlux(X,normal);
  const double ph = elmInt.vec[nsd].dot(fe.basis(nsd+1));
#if INT_DEBUG > 3
  std::cout <<"CompatibleDarcyNorm::evalBouMx("<< fe.iel <<", "<< X
            <<", "<< normal <<"): flux = "<< flux <<" ph = "<< ph << std::endl;
#endif

  // Integrate the external energy (h,p^h)
  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);
  pnorm[DarcyNorm::EXT_ENERGY] += flux*ph*fe.detJxW;
  return true;
}


size_t CompatibleDarcyNorm::getNoFields (int group) const
{
  if (group < 1)
    return this->NormBase::getNoFields();
  else
    return group == 1 ? NUM_NORM : 0;
}


std::string CompatibleDarcyNorm::getName (size_t, size_t j,
                                          const char* prefix) const
{
  static const char* n[NUM_NORM] = {
    "(p^h,p^h)^0.5",
    "(h,p^h)^0.5",
    "(c^h,c^h)^0.5",
    "(p,p)^0.5",
    "(e,e)^0.5, e=p-p^h",
    "(c,c)^0.5",
    "(e,e)^0.5, e=c-c^h",
    "(e,e)^0.5, e=(p,c)-(p,c)^h",
    "a(q^h,q^h)^0.5",
    "a(q,q)^0.5",
    "a(e,e)^0.5, e=q-q^h",
    "(e,e)^0.5, e=div(q^h)-f",
    "(f,f)^0.5"
  };

  if (!prefix)
    return n[j-1];

  return prefix + std::string(" ") + n[j-1];
}


bool CompatibleDarcyNorm::hasElementContributions (size_t i, size_t j) const
{
  if (i != 1)
    return false;

  if (j == 4 || j == 5)
    return pressure != nullptr;
  else if (j >= 2 && j <= 8)
    return false;
  else if (j == 10 || j == 11)
    return flux != nullptr;

  return true;
}
