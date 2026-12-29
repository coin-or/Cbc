// Copyright (C) 2026 Lucas Assuncao and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).
//
// Kernel Pump primal heuristic.
//
// Author: Lucas Assuncao <lucas.suncao88@gmail.com> (github: assuncao-lucas),
// original implementation written for MIPster, ported to CBC.
//
// Reference: L. Assuncao, S. Urrutia, A. C. Santos (2026), "Kernel pump:
//   Boosting the convergence of the feasibility pump through a kernel
//   search-based decomposition", Mathematical Programming Computation.
//   https://doi.org/10.1007/s12532-026-00333-2

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "CbcHeuristicFPump.hpp"
#include "CbcHeuristicKernelPump.hpp"
#include "CbcMessage.hpp"
#include "CbcModel.hpp"
#include "CbcSOS.hpp"
#include "CbcSimpleInteger.hpp"
#include "CoinPackedMatrix.hpp"
#include "OsiClpSolverInterface.hpp"
#include "OsiSolverInterface.hpp"

namespace {

// Tolerance used to compare LP values, distances and reduced costs.  It is
// the one the reference implementation uses for the same comparisons.
const double kpEps = 1.0e-6;

inline int signWithTolerance(double value)
{
  return (value > kpEps) - (value < -kpEps);
}

// Simplex variant used by the next resolve().  After an objective change the
// current basis stays primal feasible but loses dual feasibility, so primal
// simplex is the right restart; after a bound change it is the other way.
void setResolveWithPrimal(OsiSolverInterface *solver, bool primal)
{
  solver->setHintParam(OsiDoDualInResolve, !primal, OsiHintDo);
}

struct BinaryInfo {
  int column;
  double distance; // |x - round(x)| in the kernel LP
  double reducedCost;
};

} // namespace

// ---------------------------------------------------------------------------
// Constructors / destructor / clone
// ---------------------------------------------------------------------------

CbcHeuristicKernelPump::CbcHeuristicKernelPump()
  : CbcHeuristic()
{
  setHeuristicName("KernelPump");
  setRootHooks("L");
}

CbcHeuristicKernelPump::CbcHeuristicKernelPump(CbcModel &model)
  : CbcHeuristic(model)
{
  setHeuristicName("KernelPump");
  setRootHooks("L");
}

CbcHeuristicKernelPump::CbcHeuristicKernelPump(const CbcHeuristicKernelPump &rhs)
  : CbcHeuristic(rhs)
  , kernelObjective_(rhs.kernelObjective_)
  , innerHeuristic_(rhs.innerHeuristic_)
  , numberLayers_(rhs.numberLayers_)
  , maximumTime_(rhs.maximumTime_)
  , maximumPasses_(rhs.maximumPasses_)
  , refineKernel_(rhs.refineKernel_)
  , skipIfHasIncumbent_(rhs.skipIfHasIncumbent_)
  , deadline_(rhs.deadline_)
  , hooksDone_(rhs.hooksDone_)
{
}

CbcHeuristicKernelPump::~CbcHeuristicKernelPump() {}

CbcHeuristic *CbcHeuristicKernelPump::clone() const
{
  return new CbcHeuristicKernelPump(*this);
}

CbcHeuristicKernelPump &CbcHeuristicKernelPump::operator=(const CbcHeuristicKernelPump &rhs)
{
  if (this != &rhs) {
    CbcHeuristic::operator=(rhs);
    kernelObjective_ = rhs.kernelObjective_;
    innerHeuristic_ = rhs.innerHeuristic_;
    numberLayers_ = rhs.numberLayers_;
    maximumTime_ = rhs.maximumTime_;
    maximumPasses_ = rhs.maximumPasses_;
    refineKernel_ = rhs.refineKernel_;
    skipIfHasIncumbent_ = rhs.skipIfHasIncumbent_;
    deadline_ = rhs.deadline_;
    hooksDone_ = rhs.hooksDone_;
  }
  return *this;
}

void CbcHeuristicKernelPump::resetModel(CbcModel *model)
{
  setModel(model);
}

void CbcHeuristicKernelPump::setModel(CbcModel *model)
{
  model_ = model;
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

double CbcHeuristicKernelPump::secondsLeft() const
{
  double deadline = std::min(deadline_, model_->getMaximumSeconds());
  return deadline - model_->getCurrentSeconds();
}

bool CbcHeuristicKernelPump::mustStop() const
{
  return secondsLeft() <= 0.0 || model_->maximumSecondsReached()
    || model_->eventHappened();
}

void CbcHeuristicKernelPump::setLpTimeLimit(OsiSolverInterface *solver) const
{
  OsiClpSolverInterface *clp = dynamic_cast< OsiClpSolverInterface * >(solver);
  if (!clp)
    return;
  const double seconds = std::max(secondsLeft(), 0.0);
  if (model_->useElapsedTime())
    clp->getModelPtr()->setMaximumWallSeconds(seconds);
  else
    clp->getModelPtr()->setMaximumSeconds(seconds);
}

void CbcHeuristicKernelPump::applyKernelObjective(OsiSolverInterface *solver,
  const std::vector< int > &binaries) const
{
  if (kernelObjective_ == KernelObjOriginal)
    return;
  // Maximising the sum of the binaries is written as a minimisation, so the
  // inner heuristic always sees a minimisation problem.
  const double coefficient = (kernelObjective_ == KernelObjMinBinaries) ? 1.0 : -1.0;
  const int numberColumns = solver->getNumCols();
  std::vector< double > objective(numberColumns, 0.0);
  for (size_t i = 0; i < binaries.size(); i++)
    objective[binaries[i]] = coefficient;
  solver->setObjective(objective.data());
  solver->setObjSense(1.0);
  solver->setDblParam(OsiObjOffset, 0.0);
}

bool CbcHeuristicKernelPump::isFeasible(const double *solution) const
{
  const OsiSolverInterface *solver = model_->solver();
  const int numberColumns = solver->getNumCols();
  const int numberRows = solver->getNumRows();
  const double *colLower = solver->getColLower();
  const double *colUpper = solver->getColUpper();
  const double *rowLower = solver->getRowLower();
  const double *rowUpper = solver->getRowUpper();
  const double integerTolerance = model_->getIntegerTolerance();
  double primalTolerance = 1.0e-6;
  solver->getDblParam(OsiPrimalTolerance, primalTolerance);
  primalTolerance = std::max(primalTolerance, 1.0e-6);

  for (int j = 0; j < numberColumns; j++) {
    double value = solution[j];
    if (value < colLower[j] - primalTolerance || value > colUpper[j] + primalTolerance)
      return false;
    if (solver->isInteger(j) && fabs(value - floor(value + 0.5)) > integerTolerance)
      return false;
  }
  std::vector< double > activity(numberRows, 0.0);
  solver->getMatrixByCol()->times(solution, activity.data());
  for (int i = 0; i < numberRows; i++) {
    double tolerance = primalTolerance * std::max(1.0, fabs(activity[i]));
    if (activity[i] < rowLower[i] - tolerance || activity[i] > rowUpper[i] + tolerance)
      return false;
  }
  for (int i = 0; i < model_->numberObjects(); i++) {
    const CbcSOS *set = dynamic_cast< const CbcSOS * >(model_->object(i));
    if (!set)
      continue;
    // At most sosType() nonzeros, and consecutive ones for type 2.
    int first = -1;
    int last = -1;
    int numberNonZero = 0;
    for (int k = 0; k < set->numberMembers(); k++) {
      if (fabs(solution[set->members()[k]]) > integerTolerance) {
        if (first < 0)
          first = k;
        last = k;
        numberNonZero++;
      }
    }
    if (numberNonZero > set->sosType() || (numberNonZero && last - first >= set->sosType()))
      return false;
  }
  return true;
}

// ---------------------------------------------------------------------------
// Kernel and buckets
// ---------------------------------------------------------------------------

bool CbcHeuristicKernelPump::buildKernelAndBuckets(OsiSolverInterface *lp,
  const std::vector< int > &binaries, std::vector< int > &kernel,
  std::vector< std::vector< int > > &buckets) const
{
  kernel.clear();
  buckets.clear();

  setLpTimeLimit(lp);
  lp->resolve();
  // Later solves on lp and its clones only change bounds.
  setResolveWithPrimal(lp, false);
  if (!lp->isProvenOptimal())
    return false;

  const double *x = lp->getColSolution();
  const double *reducedCost = lp->getReducedCost();
  // For a maximisation problem the reduced costs are ordered non-increasing.
  const double reducedCostDirection = (lp->getObjSense() < 0.0) ? -1.0 : 1.0;

  std::vector< BinaryInfo > info;
  info.reserve(binaries.size());
  std::vector< int > candidates; // binaries positive in the kernel LP
  for (size_t i = 0; i < binaries.size(); i++) {
    int j = binaries[i];
    BinaryInfo item;
    item.column = j;
    item.distance = fabs(floor(x[j] + 0.5) - x[j]);
    item.reducedCost = reducedCost[j];
    info.push_back(item);
    if (x[j] > kpEps)
      candidates.push_back(j);
  }

  // Order by distance to integrality, ties broken by reduced cost.
  std::stable_sort(info.begin(), info.end(),
    [reducedCostDirection](const BinaryInfo &a, const BinaryInfo &b) {
      if (fabs(a.distance - b.distance) <= kpEps)
        return reducedCostDirection * a.reducedCost < reducedCostDirection * b.reducedCost;
      return a.distance < b.distance;
    });

  // Layer k holds the distances in [first + k*delta, first + (k+1)*delta),
  // and layer numberLayers_ the ones at the far end: numberLayers_+1 ranges.
  const double first = info.front().distance;
  const double last = info.back().distance;
  const int numberLayers = std::max(numberLayers_, 1);
  const double delta = (last - first) / numberLayers;
  std::vector< int > layer(info.size(), 0);
  if (last - first > kpEps) {
    for (size_t i = 0; i < info.size(); i++) {
      int k = static_cast< int >(floor((info[i].distance - first + kpEps) / delta));
      layer[i] = std::min(std::max(k, 0), numberLayers);
    }
    // Inside each layer, order by reduced cost only.
    std::vector< BinaryInfo > sorted;
    std::vector< int > sortedLayer;
    sorted.reserve(info.size());
    for (int k = 0; k <= numberLayers; k++) {
      size_t start = sorted.size();
      for (size_t i = 0; i < info.size(); i++) {
        if (layer[i] == k) {
          sorted.push_back(info[i]);
          sortedLayer.push_back(k);
        }
      }
      std::stable_sort(sorted.begin() + start, sorted.end(),
        [reducedCostDirection](const BinaryInfo &a, const BinaryInfo &b) {
          return reducedCostDirection * a.reducedCost < reducedCostDirection * b.reducedCost;
        });
    }
    info.swap(sorted);
    layer.swap(sortedLayer);
  }

  // Each run of equal (layer, reduced-cost sign) is one group.  The first
  // group is the initial kernel, the others are the buckets.
  std::vector< std::vector< int > > groups;
  for (size_t i = 0; i < info.size(); i++) {
    if (i == 0 || layer[i] != layer[i - 1]
      || signWithTolerance(info[i].reducedCost) != signWithTolerance(info[i - 1].reducedCost))
      groups.push_back(std::vector< int >());
    groups.back().push_back(info[i].column);
  }

  const int numberColumns = lp->getNumCols();
  std::vector< char > inKernel(numberColumns, 0);
  for (size_t i = 0; i < groups[0].size(); i++)
    inKernel[groups[0][i]] = 1;

  if (refineKernel_)
    refineInitialKernel(lp, binaries, candidates, inKernel);

  for (int j = 0; j < numberColumns; j++)
    if (inKernel[j])
      kernel.push_back(j);
  // Variables absorbed by the refinement leave their bucket.
  for (size_t g = 1; g < groups.size(); g++) {
    std::vector< int > bucket;
    for (size_t i = 0; i < groups[g].size(); i++)
      if (!inKernel[groups[g][i]])
        bucket.push_back(groups[g][i]);
    if (!bucket.empty())
      buckets.push_back(bucket);
  }
  return true;
}

bool CbcHeuristicKernelPump::refineInitialKernel(const OsiSolverInterface *lp,
  const std::vector< int > &binaries, const std::vector< int > &candidates,
  std::vector< char > &inKernel) const
{
  // Restricted LP: every binary outside the kernel fixed to zero.
  OsiSolverInterface *restricted = lp->clone();
  for (size_t i = 0; i < binaries.size(); i++)
    if (!inKernel[binaries[i]])
      restricted->setColUpper(binaries[i], 0.0);

  // Repair LP: min sum of the candidates outside the kernel, which are the
  // only binaries outside the kernel allowed to move.  This is the minimum
  // sum of upper-bound relaxations that makes the restricted LP feasible.
  OsiSolverInterface *repair = restricted->clone();
  const int numberColumns = repair->getNumCols();
  std::vector< double > zero(numberColumns, 0.0);
  repair->setObjective(zero.data());
  repair->setObjSense(1.0);
  repair->setDblParam(OsiObjOffset, 0.0);
  // The kernel LP's optimum is feasible for the repair LP (the binaries it
  // keeps at zero are the non-candidates), so its basis is a primal start.
  setResolveWithPrimal(repair, true);

  bool feasible = false;
  while (!mustStop()) {
    setLpTimeLimit(restricted);
    restricted->resolve();
    if (restricted->isProvenOptimal()) {
      feasible = true;
      break;
    }

    int numberCandidates = 0;
    for (size_t i = 0; i < candidates.size(); i++) {
      int j = candidates[i];
      repair->setColUpper(j, 1.0);
      if (!inKernel[j]) {
        repair->setObjCoeff(j, 1.0);
        numberCandidates++;
      } else {
        repair->setObjCoeff(j, 0.0);
      }
    }
    if (!numberCandidates)
      break;
    setLpTimeLimit(repair);
    repair->resolve();
    if (!repair->isProvenOptimal())
      break; // not even every candidate makes the kernel LP feasible

    const double *x = repair->getColSolution();
    int numberAdded = 0;
    for (size_t i = 0; i < candidates.size(); i++) {
      int j = candidates[i];
      if (!inKernel[j] && x[j] > kpEps) {
        inKernel[j] = 1;
        restricted->setColUpper(j, 1.0);
        numberAdded++;
      }
    }
    if (!numberAdded)
      break;
  }
  delete repair;
  delete restricted;
  return feasible;
}

// ---------------------------------------------------------------------------
// Inner heuristics
// ---------------------------------------------------------------------------

bool CbcHeuristicKernelPump::solveSubproblem(const OsiSolverInterface *subproblem,
  double timeLimit, bool /*lastSubproblem*/, double *solution)
{
  switch (innerHeuristic_) {
  case InnerFeasibilityPump:
    return solveSubproblemWithFeasibilityPump(subproblem, timeLimit, solution);
  }
  return false;
}

bool CbcHeuristicKernelPump::solveSubproblemWithFeasibilityPump(
  const OsiSolverInterface *subproblem, double timeLimit, double *solution)
{
  // CbcHeuristicFPump works on a CbcModel, so the subproblem gets its own,
  // sharing the parent's clock so that time limits mean the same thing.
  CbcModel subModel(*subproblem);
  subModel.setUseElapsedTime(model_->useElapsedTime());
  subModel.setDblParam(CbcModel::CbcStartSeconds,
    model_->getDblParam(CbcModel::CbcStartSeconds));
  subModel.setMaximumSeconds(std::min(model_->getMaximumSeconds(),
    model_->getCurrentSeconds() + timeLimit));
  subModel.randomNumberGenerator()->setSeed(model_->randomNumberGenerator()->getSeed());
  subModel.setLogLevel(model_->logLevel() > 2 ? 1 : 0);
  subModel.findIntegers(true);

  OsiSolverInterface *subSolver = subModel.solver();
  setLpTimeLimit(subSolver);
  subSolver->resolve();
  if (!subSolver->isProvenOptimal())
    return false; // the restricted LP is infeasible (or ran out of time)

  CbcHeuristicFPump pump(subModel);
  pump.setHeuristicName("KernelPump/FPump");
  pump.setWhen(2); // when()==1 would require the root cut phase
  pump.setMaximumPasses(maximumPasses_);
  pump.setMaximumRetries(1);
  pump.setMaximumTime(timeLimit);
  pump.setAccumulate(0);
  pump.setFixOnReducedCosts(0);
  pump.setFakeCutoff(COIN_DBL_MAX);

  double objectiveValue = COIN_DBL_MAX;
  return pump.solution(objectiveValue, solution) != 0;
}

// ---------------------------------------------------------------------------
// Main entry point
// ---------------------------------------------------------------------------

int CbcHeuristicKernelPump::solution(double &objectiveValue, double *newSolution)
{
  if (!when() || !invocationBudgetAllows())
    return 0;
  if (skipIfHasIncumbent_ && model_->bestSolution())
    return 0;
  if (model_->maximumSecondsReached() || model_->eventHappened())
    return 0;

  const bool atRoot = model_->getNodeCount() == 0;
  char hook = 0;
  if (atRoot) {
    // Same convention as CbcHeuristicFPump: 999999 marks "after root cuts".
    const int passNumber = model_->getCurrentPassNumber();
    hook = (passNumber == 999999) ? 'C' : (passNumber <= 1 ? 'L' : 'c');
    if (!runsAtRootHook(hook) || hooksDone_.find(hook) != std::string::npos)
      return 0;
  } else if (scheduleMode() == HeuristicScheduleMode::Legacy) {
    return 0;
  }

  OsiSolverInterface *solver = model_->solver();
  const int numberColumns = solver->getNumCols();
  if (!numberColumns || !solver->getNumRows())
    return 0;
  // SOS sets (often added by preprocessing) are checked on each candidate;
  // other branching objects (semi-continuous, ...) are not supported.
  for (int i = 0; i < model_->numberObjects(); i++) {
    if (!dynamic_cast< const CbcSimpleInteger * >(model_->object(i))
      && !dynamic_cast< const CbcSOS * >(model_->object(i)))
      return 0;
  }

  // Free binaries: fixed ones keep their value and stay out of the kernel.
  const double *lower = solver->getColLower();
  const double *upper = solver->getColUpper();
  const int numberIntegers = model_->numberIntegers();
  const int *integerVariable = model_->integerVariable();
  std::vector< int > binaries;
  for (int i = 0; i < numberIntegers; i++) {
    int j = integerVariable[i];
    if (isHeuristicInteger(solver, j) && lower[j] == 0.0 && upper[j] == 1.0)
      binaries.push_back(j);
  }
  if (binaries.empty())
    return 0;
  if (!atRoot && !shouldRunBySchedule())
    return 0;

  RunGuard guard(this);
  recordInvocation();
  if (hook)
    hooksDone_ += hook;
  const double startTime = model_->getCurrentSeconds();
  deadline_ = startTime + maximumTime_;
  const int logLevel = model_->logLevel();
  char line[300];

  // The kernel LP.  The model's cutoff refers to its own objective, so it is
  // dropped: the subproblems may carry another objective.
  OsiSolverInterface *kernelLp = solver->clone();
  applyKernelObjective(kernelLp, binaries);
  kernelLp->setDblParam(OsiDualObjectiveLimit, COIN_DBL_MAX);
  // The current basis is primal feasible; with a new objective it is not dual
  // feasible, and on large models dual simplex from there can take longer
  // than solving the root LP did.
  setResolveWithPrimal(kernelLp, kernelObjective_ != KernelObjOriginal);

  std::vector< int > kernel;
  std::vector< std::vector< int > > buckets;
  if (!buildKernelAndBuckets(kernelLp, binaries, kernel, buckets)) {
    delete kernelLp;
    if (logLevel > 1) {
      model_->messageHandler()->message(CBC_GENERAL, model_->messages())
        << "KernelPump: kernel LP not solved, skipping" << CoinMessageEol;
    }
    guard.finish(false);
    return 0;
  }
  if (logLevel > 1) {
    snprintf(line, sizeof(line), "KernelPump: %d binaries, kernel %d, %d buckets (%.2f seconds)",
      static_cast< int >(binaries.size()), static_cast< int >(kernel.size()),
      static_cast< int >(buckets.size()), model_->getCurrentSeconds() - startTime);
    model_->messageHandler()->message(CBC_GENERAL, model_->messages())
      << line << CoinMessageEol;
  }

  // Subproblem: every binary outside the kernel fixed to zero.  The kernel
  // only grows, so one solver is kept and its bounds relaxed bucket by
  // bucket, which also warm starts each LP from the previous one.  It starts
  // from the kernel LP, whose optimal basis stays dual feasible when bounds
  // are tightened.
  OsiSolverInterface *subproblem = kernelLp;
  for (size_t i = 0; i < binaries.size(); i++)
    subproblem->setColUpper(binaries[i], 0.0);
  for (size_t i = 0; i < kernel.size(); i++)
    subproblem->setColUpper(kernel[i], 1.0);

  const int numberBuckets = static_cast< int >(buckets.size());
  // Equal share for the kernel and every bucket; the last one gets the rest.
  const double timePerSubproblem = std::max(secondsLeft(), 0.0) / (numberBuckets + 1);
  std::vector< double > candidate(numberColumns, 0.0);
  int kernelSize = static_cast< int >(kernel.size());
  int returnCode = 0;
  int lastSubproblem = -1;

  for (int b = -1; b < numberBuckets; b++) {
    if (b >= 0) {
      for (size_t i = 0; i < buckets[b].size(); i++)
        subproblem->setColUpper(buckets[b][i], 1.0);
      kernelSize += static_cast< int >(buckets[b].size());
    }
    if (mustStop())
      break;
    const bool isLast = (b == numberBuckets - 1);
    const double timeLimit = isLast ? secondsLeft() : std::min(timePerSubproblem, secondsLeft());
    lastSubproblem = b + 1;

    bool found = solveSubproblem(subproblem, timeLimit, isLast, candidate.data());
    if (logLevel > 2) {
      snprintf(line, sizeof(line), "KernelPump: subproblem %d/%d, %d/%d binaries free, %s",
        b + 2, numberBuckets + 1, kernelSize, static_cast< int >(binaries.size()),
        found ? "solution found" : "no solution");
      model_->messageHandler()->message(CBC_GENERAL, model_->messages())
        << line << CoinMessageEol;
    }
    // The subproblem only tightens bounds, so its solutions are feasible
    // for the model; check anyway before handing one over.
    if (!found || !isFeasible(candidate.data()))
      continue;
    const double *objective = solver->getObjCoefficients();
    double offset = 0.0;
    solver->getDblParam(OsiObjOffset, offset);
    double value = -offset;
    for (int j = 0; j < numberColumns; j++)
      value += objective[j] * candidate[j];
    value *= solver->getObjSense();
    if (value < objectiveValue) {
      objectiveValue = value;
      std::copy(candidate.begin(), candidate.end(), newSolution);
      returnCode = 1;
    }
    break; // the Kernel Pump stops at its first feasible solution
  }
  delete subproblem;
  guard.finish(returnCode != 0);

  if (logLevel > 1) {
    if (returnCode)
      snprintf(line, sizeof(line), "KernelPump: solution %g after subproblem %d/%d (%.2f seconds)",
        trueObjValue(objectiveValue), lastSubproblem + 1, numberBuckets + 1,
        model_->getCurrentSeconds() - startTime);
    else
      snprintf(line, sizeof(line), "KernelPump: no solution, reached subproblem %d/%d (%.2f seconds)",
        lastSubproblem + 1, numberBuckets + 1, model_->getCurrentSeconds() - startTime);
    model_->messageHandler()->message(CBC_GENERAL, model_->messages())
      << line << CoinMessageEol;
  }
  return returnCode;
}
