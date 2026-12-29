// Copyright (C) 2007, International Business Machines
// Corporation and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).

/*! \file CbcSolver.cpp
    \brief Second level routines for the cbc stand-alone solver.
*/

// Need these up front to define symbols for other imports
#include "CoinUtilsConfig.h"
#include "ClpConfig.h"
#include "CbcConfig.h"

#include <cassert>
#include <atomic>
#include <cfloat>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <mutex>
#include <string>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <limits>
#include <map>
#include <vector>
#include "CbcSolverStatistics.hpp"
#include "CbcInstanceFeatures.hpp"
#include "CbcBoundPropagation.hpp"
#include "CbcCoefficientStrengthening.hpp"
#include "CbcRowReductions.hpp"
#include "CbcPostprocessRepair.hpp"

#if defined(NEW_DEBUG_AND_FILL) || defined(CLP_MALLOC_STATISTICS)
#include <exception>
#include <malloc.h>
#include <new>
#endif
#if defined(HAVE_SIGNAL_H) && defined(HAVE_EXECINFO_H)
#include <execinfo.h>
#include <signal.h>
void CbcCrashHandler(int sig);
#endif

#ifdef COINUTILS_HAS_GLPK
#include "glpk.h"
#endif
#ifdef DMALLOC
#include "dmalloc.h"
#endif

// ###########################################################################
//  COIN-OR headers (do we really need all these?)
//  Should some be in CbcSolver.hpp?
// ###########################################################################

#include "CoinHelperFunctions.hpp"
#include "CoinModel.hpp"
#include "CoinMpsIO.hpp"
#include "CoinParam.hpp"
#include "CoinPragma.hpp"
#include "CoinSignal.hpp"
#include "CoinWarmStartBasis.hpp"

#include "ClpDualRowDantzig.hpp"
#include "ClpDualRowSteepest.hpp"
#include "ClpFactorization.hpp"
#include "ClpLinearObjective.hpp"
#include "ClpNetworkMatrix.hpp"
#include "ClpPEDualRowDantzig.hpp"
#include "ClpPEDualRowSteepest.hpp"
#include "ClpPEPrimalColumnDantzig.hpp"
#include "ClpPEPrimalColumnSteepest.hpp"
#include "ClpPackedMatrix.hpp"
#include "ClpParamUtils.hpp"
#include "ClpPlusMinusOneMatrix.hpp"
#include "ClpPresolve.hpp"
#include "ClpPrimalColumnDantzig.hpp"
#include "ClpPrimalColumnSteepest.hpp"
#include "ClpQuadraticObjective.hpp"
#include "ClpSimplex.hpp"
#include "ClpSimplexOther.hpp"
#include "ClpSolve.hpp"
#include "CoinTime.hpp"

#include "OsiAuxInfo.hpp"
#include "OsiChooseVariable.hpp"
#include "OsiClpSolverInterface.hpp"
#include "OsiFeatures.hpp"
#include "CbcClqFixtureDump.hpp"
#include "CbcLpParamScorer.hpp"
#ifndef CLP_OLD_STYLE
#include "ClpRacingSolver.hpp"
#endif
#include "OsiColCut.hpp"
#include "OsiCuts.hpp"
#include "OsiRowCut.hpp"
#include "OsiRowCutDebugger.hpp"
#include "OsiSolverInterface.hpp"
/* CBC_OTHER_SOLVER == 1 is cplex. */
#if CBC_OTHER_SOLVER == 1
#ifndef CBC_HAS_OSICPX
#error "Configuration did not detect OsiCpx installation."
#else
#include "OsiCpxSolverInterface.hpp"
#endif
#endif

#include "CglBKClique.hpp"
#include "CglClique.hpp"
#include "CglCliqueStrengthening.hpp"
#include "CglCutGenerator.hpp"
#include "CglDuplicateRow.hpp"
#include "CglFlowCover.hpp"
#include "CglGMI.hpp"
#include "CglGomory.hpp"
#include "CglKnapsackCover.hpp"
#include "CglLandP.hpp"
#include "CglMessage.hpp"
#include "CglMixedIntegerRounding2.hpp"
#include "CglOddWheel.hpp"
#include "CglPreProcess.hpp"
#include "CglProbing.hpp"
#include "CglRedSplit.hpp"
#include "CglRedSplit2.hpp"
#include "CglResidualCapacity.hpp"
#include "CglStored.hpp"
#include "CglTwomir.hpp"
#include "CglZeroHalf.hpp"

#include "CbcBranchActual.hpp"
#include "CbcBranchCut.hpp"
#include "CbcBranchLotsize.hpp"
#include "CbcBranchingRanker.hpp"
#include "CbcCompareActual.hpp"
#include "CbcCompareObjective.hpp"
#include "CbcCutGenerator.hpp"
#include "CbcHeuristic.hpp"
#include "CbcHeuristicControl.hpp"
#include "CbcHeuristicSppGrasp.hpp"
#include "CbcHeuristicDiveCoefficient.hpp"
#include "CbcHeuristicDiveFractional.hpp"
#include "CbcHeuristicDiveGuided.hpp"
#include "CbcHeuristicDiveLineSearch.hpp"
#include "CbcHeuristicDivePseudoCost.hpp"
#include "CbcHeuristicDiveVectorLength.hpp"
#include "CbcHeuristicFPump.hpp"
#include "CbcHeuristicGreedy.hpp"
#include "CbcHeuristicLocal.hpp"
#include "CbcHeuristicPivotAndFix.hpp"
#include "CbcHeuristicRINS.hpp"
#include "CbcHeuristicRandRound.hpp"
#include "CbcMessage.hpp"
#include "CbcOutput.hpp"
#include "CbcEventHandler.hpp"
#ifndef CLP_OLD_STYLE
#include "ClpOutput.hpp"
#endif
#include "CoinTable.hpp"
#include "CbcMipStart.hpp"
#include "CbcModel.hpp"
#include "CbcParam.hpp"
#include "CbcParamUtils.hpp"
#include "CbcSolver.hpp"
#include "CbcSolverAnalyze.hpp"
#include "CbcSolverCutSetup.hpp"
#include "CbcSolverExpandKnapsack.hpp"
#include "CbcSolverHeuristics.hpp"
#include "CbcStrategy.hpp"
#include "CbcTreeLocal.hpp"
#ifdef CBC_HAS_NAUTY
#include "CbcSymmetry.hpp"
#endif
// #define CBC_USE_OPENMP
#ifdef CBC_USE_OPENMP
#include "omp.h"
#endif

#define CGRAPH_INFEASIBLE_IMPLICATION_WARNING_LIMIT 5

/* -mipStartFix keywords are passed straight through to computeCompleteSolution()
   as its fixMode, so the two enumerations have to agree value for value. */
static_assert(static_cast< int >(CbcParameters::MipStartFixIntZero)
      == static_cast< int >(CbcMipStart::FixIntegersAssumeZero)
    && static_cast< int >(CbcParameters::MipStartFixInt)
      == static_cast< int >(CbcMipStart::FixIntegers)
    && static_cast< int >(CbcParameters::MipStartFixAll)
      == static_cast< int >(CbcMipStart::FixIntegersAndContinuous),
  "CbcParameters::MipStartFixMode and CbcMipStart::FixMode have diverged");

void printGeneralMessage(CbcModel &model, std::string message, int type)
{
  if (message.length()) {
    model.messageHandler()->message(type, model.messages())
      << message << CoinMessageEol;
  }
}

/* The "Result - " block for the early exits where B&B never starts because
   the time limit was reached first (root LP or preprocessing cut short).
   Without it the log carries no status at all, and log-driven harnesses
   (run_experiments_cbc_210.sh keys on the last "Result - " line) cannot tell
   a timeout from "no solution found". */
static void printStoppedOnTimeResult(CbcModel &model)
{
  std::ostringstream buffer;
  buffer << std::endl
         << "Result - Stopped on time limit" << std::endl
         << std::endl;
  if (model.bestSolution()) {
    char line[20];
    sprintf(line, "%.12g", model.getObjValue());
    buffer << "Objective value:                " << line << std::endl;
  } else {
    buffer << "No feasible solution found" << std::endl;
  }
  printGeneralMessage(model, buffer.str());
}

/* Result of writeCheckSolution(), also used for the one-line log summary. */
struct CbcCheckSolutionSummary {
  bool hasIntSol = false;
  bool lpFeasible = false;
  bool lpOptimal = false;
  bool dualAvailable = true;
  double largestPrimalRel = 0.0;
  double largestDualRel = 0.0;
  double objective = 0.0;
  double solverObjective = 0.0;
};

/* Running maximum/sum/count of violations. Decisions use the relative
   violation (absolute violation divided by the magnitude of the quantities
   it was computed from), so floating-point noise on badly scaled models
   (costs ~1e11, coefficients ~1e7) is not reported as a violation, while
   e.g. a 1e-3 violation of a 0/1 bound always is. */
struct CbcViolationStats {
  int worst = -1;
  double worstAbs = 0.0;
  double worstRel = 0.0;
  int count = 0;
  double sumAbs = 0.0;
  void add(int index, double absViol, double scale, double tol)
  {
    if (absViol <= 0.0)
      return;
    double rel = absViol / std::max(1.0, scale);
    if (rel > tol) {
      count++;
      sumAbs += absViol;
    }
    if (rel > worstRel) {
      worstRel = rel;
      worstAbs = absViol;
      worst = index;
    }
  }
};

/* Violation of a dual value d (minimization sense) of a variable with value
   v in [lo, up]: at the lower bound d must be >= 0, at the upper bound
   d <= 0, strictly in between (or free) d == 0, and fixed variables have no
   sign restriction. Value based rather than status based, so a basis status
   that disagrees with the primal values cannot hide a violation. */
static double dualViolation(double d, double v, double lo, double up, double primalTol)
{
  if (lo == up)
    return 0.0;
  bool atLower = (lo > -COIN_DBL_MAX && v <= lo + primalTol * std::max(1.0, fabs(lo)));
  bool atUpper = (up < COIN_DBL_MAX && v >= up - primalTol * std::max(1.0, fabs(up)));
  if (atLower && atUpper)
    return 0.0;
  if (atLower)
    return std::max(0.0, -d);
  if (atUpper)
    return std::max(0.0, d);
  return fabs(d);
}

/* Bound violation of value v in [lo, up]; *scale is set to |violated bound|. */
static double boundViolation(double v, double lo, double up, double *scale)
{
  if (v < lo) {
    *scale = fabs(lo);
    return lo - v;
  }
  if (v > up) {
    *scale = fabs(up);
    return v - up;
  }
  *scale = 0.0;
  return 0.0;
}

/** Write a solution validation report to a file.
 *  Every metric is recomputed from scratch on the unscaled model, without
 *  modifying the solver: row activities as A*x, primal violations of row
 *  and column bounds, and (for continuous solutions) reduced costs c - A'y
 *  checked for sign/complementarity against the primal values. Clp's own
 *  checkSolution() is deliberately not used: it checks in scaled space (so
 *  unscaled bound violations of 1e-3 can pass) and its largestPrimalError()/
 *  largestDualError() are stale factorization residuals, not violations.
 *  The objective is recomputed as c'x and compared with the solver's.
 *
 *  Violations are judged relative to the magnitude of what they were
 *  computed from (see CbcViolationStats):
 *    row bound:   max(1, |bound|, max_j |a_ij x_j|)
 *    column bound: max(1, |bound|)
 *    column dual: max(1, |c_j|, max_i |a_ij y_i|)   (terms of c_j - a_j'y)
 *    row dual:    max(1, max_j max(|c_j|, max_k |a_kj y_k|) / |a_ij|) */
static bool writeCheckSolution(CbcModel &model, const std::string &fileName,
  CbcCheckSolutionSummary *summary = nullptr,
  OsiClpSolverInterface *rowsSolver = nullptr, bool dualAvailable = true)
{
  OsiClpSolverInterface *clpSolver = rowsSolver ? rowsSolver : dynamic_cast< OsiClpSolverInterface * >(model.solver());
  if (!clpSolver)
    return false;
  ClpSimplex *lp = clpSolver->getModelPtr();

  double primalTol = 0, dualTol = 0;
  clpSolver->getDblParam(OsiPrimalTolerance, primalTol);
  clpSolver->getDblParam(OsiDualTolerance, dualTol);

  const int nRows = lp->numberRows(), nCols = lp->numberColumns();
  const bool hasIntSol = (model.bestSolution() != nullptr);
  std::vector< double > zeroCols, zeroRows;
  const double *colSol = hasIntSol ? model.bestSolution() : lp->primalColumnSolution();
  const double *rowDual = lp->dualRowSolution();
  if (!colSol) {
    zeroCols.assign(nCols, 0.0);
    colSol = zeroCols.data();
  }
  if (!rowDual) {
    zeroRows.assign(nRows, 0.0);
    rowDual = zeroRows.data();
  }
  const double *colLo = lp->columnLower();
  const double *colUp = lp->columnUpper();
  const double *rowLo = lp->rowLower();
  const double *rowUp = lp->rowUpper();
  const double *cost = lp->objective();
  const double dir = lp->optimizationDirection();

  /* Column-wise passes over A: row activities, the largest term of each
     row, A'y with its largest term per column, then the magnitude a row dual
     y_i can carry, max_j max(|c_j|, max_k |a_kj y_k|) / |a_ij|. */
  CoinPackedMatrix colMatrix(*lp->matrix());
  if (!colMatrix.isColOrdered())
    colMatrix.reverseOrdering();
  const double *element = colMatrix.getElements();
  const int *rowIndex = colMatrix.getIndices();
  const CoinBigIndex *colStart = colMatrix.getVectorStarts();
  const int *colLength = colMatrix.getVectorLengths();
  std::vector< double > rowAct(nRows, 0.0), rowTermMax(nRows, 0.0), rowDualScale(nRows, 0.0);
  std::vector< double > aty(nCols, 0.0), colDualTermMax(nCols, 0.0);
  for (int j = 0; j < nCols; j++) {
    const double x = colSol[j];
    double sumAty = 0.0, termMax = 0.0;
    for (CoinBigIndex k = colStart[j]; k < colStart[j] + colLength[j]; k++) {
      const int i = rowIndex[k];
      const double a = element[k];
      rowAct[i] += a * x;
      rowTermMax[i] = std::max(rowTermMax[i], fabs(a * x));
      sumAty += a * rowDual[i];
      termMax = std::max(termMax, fabs(a * rowDual[i]));
    }
    aty[j] = sumAty;
    colDualTermMax[j] = termMax;
  }
  for (int j = 0; j < nCols; j++) {
    const double colScale = std::max(fabs(cost[j]), colDualTermMax[j]);
    for (CoinBigIndex k = colStart[j]; k < colStart[j] + colLength[j]; k++)
      if (element[k] != 0.0)
        rowDualScale[rowIndex[k]] = std::max(rowDualScale[rowIndex[k]], colScale / fabs(element[k]));
  }

  // Integrality (only meaningful for an integer solution)
  double intTol = clpSolver->getIntegerTolerance();
  int numIntViol = 0;
  double worstIntViol = 0.0;
  int worstIntCol = -1;
  if (hasIntSol) {
    for (int j = 0; j < nCols; j++) {
      if (clpSolver->isInteger(j)) {
        double viol = fabs(colSol[j] - floor(colSol[j] + 0.5));
        if (viol > intTol)
          numIntViol++;
        if (viol > worstIntViol) {
          worstIntViol = viol;
          worstIntCol = j;
        }
      }
    }
  }

  // Primal violations and objective
  CbcViolationStats rowPrimal, colPrimal;
  for (int i = 0; i < nRows; i++) {
    double scale;
    double viol = boundViolation(rowAct[i], rowLo[i], rowUp[i], &scale);
    rowPrimal.add(i, viol, std::max(scale, rowTermMax[i]), primalTol);
  }
  double objective = -lp->objectiveOffset();
  for (int j = 0; j < nCols; j++) {
    objective += cost[j] * colSol[j];
    double scale;
    double viol = boundViolation(colSol[j], colLo[j], colUp[j], &scale);
    colPrimal.add(j, viol, scale, primalTol);
  }

  /* Dual violations (continuous solutions only), in minimization sense:
     reduced costs dir*(c - A'y) and row duals dir*y. Clp exports both in the
     user's optimization sense. */
  CbcViolationStats rowDualStats, colDualStats;
  if (!hasIntSol && dualAvailable) {
    for (int j = 0; j < nCols; j++) {
      double d = dir * (cost[j] - aty[j]);
      double viol = dualViolation(d, colSol[j], colLo[j], colUp[j], primalTol);
      colDualStats.add(j, viol, std::max(fabs(cost[j]), colDualTermMax[j]), dualTol);
    }
    for (int i = 0; i < nRows; i++) {
      double viol = dualViolation(dir * rowDual[i], rowAct[i], rowLo[i], rowUp[i], primalTol);
      rowDualStats.add(i, viol, rowDualScale[i], dualTol);
    }
  }

  const double largestPrimalRel = std::max(rowPrimal.worstRel, colPrimal.worstRel);
  const double largestPrimalAbs = std::max(rowPrimal.worstAbs, colPrimal.worstAbs);
  const double largestDualRel = std::max(rowDualStats.worstRel, colDualStats.worstRel);
  const double largestDualAbs = std::max(rowDualStats.worstAbs, colDualStats.worstAbs);
  const bool lpFeasible = (largestPrimalRel <= primalTol);
  const bool lpOptimal = lpFeasible && !hasIntSol && dualAvailable && largestDualRel <= dualTol;
  const double solverObjective = hasIntSol ? model.getObjValue() : lp->objectiveValue();
  const double objRelDiff = fabs(objective - solverObjective) / std::max(1.0, fabs(objective));

  FILE *fp = fopen(fileName.c_str(), "w");
  if (!fp)
    return false;
  fprintf(fp, "solution_type\t%s\n", hasIntSol ? "integer" : "continuous");
  fprintf(fp, "lp_feasible\t%s\n", lpFeasible ? "yes" : "no");
  if (!hasIntSol)
    fprintf(fp, "lp_optimal\t%s\n", !dualAvailable ? "unknown" : lpOptimal ? "yes"
                                                                           : "no");
  if (hasIntSol)
    fprintf(fp, "integer_feasible\t%s\n", (numIntViol == 0) ? "yes" : "no");
  fprintf(fp, "primal_tolerance\t%.2e\n", primalTol);
  fprintf(fp, "dual_tolerance\t%.2e\n", dualTol);
  if (hasIntSol)
    fprintf(fp, "integer_tolerance\t%.2e\n", intTol);
  fprintf(fp, "largest_primal_error\t%.2e\n", largestPrimalRel);
  fprintf(fp, "largest_primal_error_abs\t%.2e\n", largestPrimalAbs);
  if (!hasIntSol && dualAvailable) {
    fprintf(fp, "largest_dual_error\t%.2e\n", largestDualRel);
    fprintf(fp, "largest_dual_error_abs\t%.2e\n", largestDualAbs);
  } else if (!hasIntSol) {
    fprintf(fp, "largest_dual_error\tunavailable\nlargest_dual_error_abs\tunavailable\n");
  }
  fprintf(fp, "sum_primal_infeasibilities\t%.2e\n", rowPrimal.sumAbs + colPrimal.sumAbs);
  if (!hasIntSol) {
    if (dualAvailable)
      fprintf(fp, "sum_dual_infeasibilities\t%.2e\n", rowDualStats.sumAbs + colDualStats.sumAbs);
    else
      fprintf(fp, "sum_dual_infeasibilities\tunavailable\n");
  }
  fprintf(fp, "num_primal_infeasibilities\t%d\n", rowPrimal.count + colPrimal.count);
  if (!hasIntSol) {
    if (dualAvailable)
      fprintf(fp, "num_dual_infeasibilities\t%d\n", rowDualStats.count + colDualStats.count);
    else
      fprintf(fp, "num_dual_infeasibilities\tunavailable\n");
  }
  if (hasIntSol) {
    fprintf(fp, "num_integrality_violations\t%d\n", numIntViol);
    fprintf(fp, "largest_integrality_violation\t%.2e\n", worstIntViol);
  }
  fprintf(fp, "objective\t%.15g\n", objective);
  fprintf(fp, "solver_objective\t%.15g\n", solverObjective);
  fprintf(fp, "objective_rel_diff\t%.2e\n", objRelDiff);
  // worst_* lines: index, name, absolute violation, relative violation
  const struct {
    const char *label;
    const CbcViolationStats &stats;
    bool isRow;
  } worstList[] = {
    { "worst_row", rowPrimal, true },
    { "worst_col", colPrimal, false },
    { "worst_dual_row", rowDualStats, true },
    { "worst_dual_col", colDualStats, false },
  };
  for (const auto &w : worstList) {
    if (w.stats.worst < 0)
      continue;
    fprintf(fp, "%s\t%d\t%s\t%.2e\t%.2e\n", w.label, w.stats.worst,
      (w.isRow ? lp->rowName(w.stats.worst) : lp->columnName(w.stats.worst)).c_str(),
      w.stats.worstAbs, w.stats.worstRel);
  }
  if (hasIntSol && worstIntCol >= 0)
    fprintf(fp, "worst_int_col\t%d\t%s\t%.2e\n", worstIntCol,
      lp->columnName(worstIntCol).c_str(), worstIntViol);
  fclose(fp);

  if (summary) {
    summary->hasIntSol = hasIntSol;
    summary->lpFeasible = lpFeasible;
    summary->lpOptimal = lpOptimal;
    summary->dualAvailable = dualAvailable;
    summary->largestPrimalRel = largestPrimalRel;
    summary->largestDualRel = largestDualRel;
    summary->objective = objective;
    summary->solverObjective = solverObjective;
  }
  return true;
}

static void checkValidityOfUpdatedBoundsWithMIPStart(std::map< std::string, double > &mipStartMap,
  size_t colIdx,
  const std::string &varName,
  double lb,
  double ub,
  CoinMessageHandler *handler,
  CoinMessages *messages,
  const double primalTolerance = 1e-8)
{
  std::map< std::string, double >::const_iterator it = mipStartMap.find(varName);
  if (it == mipStartMap.end())
    return;

  double valInMIPStart = it->second;
  if (valInMIPStart >= (lb - primalTolerance) && valInMIPStart <= (ub + primalTolerance))
    return;

  handler->message(COIN_CGRAPH_FIX_VAR_DIFFER_MIPSTART, *messages)
    << varName << static_cast< int >(colIdx) << valInMIPStart << lb << ub << CoinMessageEol;
  mipStartMap.erase(varName);
}

/**
 * \brief Apply bound tightening derived from the conflict graph and check MIP-start consistency.
 *
 * For each column touched by the latest conflict-graph analysis, this helper updates the solver
 * bounds, emits diagnostics when bounds change, and verifies that any provided MIP start remains
 * feasible w.r.t. the tightened interval. If a MIP-start assignment now violates a bound, a
 * warning is issued (limited via \c COIN_CGRAPH_FIX_VAR_DIFFER_MIPSTART) and the offending entry
 * is removed from \p mipStartMap so downstream consumers do not rely on stale values.
 *
 * \param cgraph       Conflict graph instance that exposes the pending bound updates.
 * \param solver       Solver whose column bounds are tightened in-place.
 * \param handler      Message handler used to announce updates and warnings.
 * \param model        CBC model leveraged for logging helper messages.
 * \param mipStartMap  Map of variable names to MIP-start values; entries are erased if invalidated.
 * \param applyBounds  When false, skips applying any bound changes (and the MIP-start check),
 *                      always returning 0 -- see the caller's doc comment (mode == "after") for
 *                      why this is skipped there: measured empirically (across the full
 *                      mip-sanity-data suite) to never find anything once CglPreProcess has
 *                      already run its own presolve on the model.
 * \return Number of columns whose bounds were modified.
 */
static int applyConflictGraphBoundUpdates(const CoinStaticConflictGraph *cgraph,
  OsiSolverInterface *solver,
  CoinMessageHandler *handler,
  CbcModel &model,
  std::map< std::string, double > &mipStartMap,
  bool applyBounds)
{
  int nBoundsChanged = 0;
  if (!applyBounds || !cgraph || !cgraph->updatedBounds().size())
    return nBoundsChanged;

  handler->setMessageLimit(COIN_CGRAPH_FIX_VAR_DIFFER_MIPSTART, 10);
  double primalTolerance = 1e-8;
  solver->getDblParam(OsiPrimalTolerance, primalTolerance);

  const double *colsLower = solver->getColLower();
  const double *colsUpper = solver->getColUpper();

  // Debugger validation: this runs in "before" mode, ahead of the root LP
  // solve, right after CbcSolver::strengthenBounds() (see this function's
  // caller's doc comment) -- exactly the pre-root-LP strengthening phase.
  // As with CbcCoefficientStrengthening/CbcBoundPropagation, deliberately use
  // getRowCutDebuggerAlways() (not getRowCutDebugger(), which relies on the
  // unreliable OsiRowCutDebugger::onOptimalPath()) and fall back to the
  // -debugCuts debugSolution global when no debugger is attached yet.
  extern OSILIB_EXPORT double *debugSolution;
  extern OSILIB_EXPORT int debugNumberColumns;
  const OsiRowCutDebugger *cgDebugger = solver->getRowCutDebuggerAlways();
  const double *cgOptSol = cgDebugger
    ? cgDebugger->optimalSolution()
    : (debugSolution && debugNumberColumns == solver->getNumCols()
          ? debugSolution
          : nullptr);

  for (const auto &bnd_change : cgraph->updatedBounds()) {
    size_t idx = bnd_change.first;
    double curr_lb = colsLower[idx];
    double curr_ub = colsUpper[idx];
    double lb = bnd_change.second.first;
    double ub = bnd_change.second.second;

    if (lb == curr_lb && ub == curr_ub)
      continue;

#ifdef CGRAPH_DEEP_DIVE
    printf("CGraph var bnd update:  [%s](%zu) coltype %d from [%g,%g] to [%g,%g]\n",
      solver->getColName(idx).c_str(), idx, solver->getColType()[idx], curr_lb, curr_ub, lb, ub);
#endif // CGRAPH_DEEP_DIVE

    if (cgOptSol) {
      const double sv = cgOptSol[idx];
      const double tol = solver->isInteger(static_cast< int >(idx)) ? 0.5 : 1.0e-8;
      if (lb > sv + tol || ub < sv - tol) {
        printf("applyConflictGraphBoundUpdates BAD FIXING: col %zu (%s) new "
               "bounds [%.10g,%.10g] but reference solution has %.10g "
               "(old bounds [%.10g,%.10g])\n",
          idx, solver->getColName(idx).c_str(), lb, ub, sv, curr_lb, curr_ub);
        fflush(stdout);
      }
    }

    solver->setColLower(idx, lb);
    solver->setColUpper(idx, ub);

    checkValidityOfUpdatedBoundsWithMIPStart(mipStartMap,
      idx,
      solver->getColName(idx),
      lb,
      ub,
      handler,
      solver->messagesPointer(),
      primalTolerance);

    nBoundsChanged++;
  }

  return nBoundsChanged;
}

/**
 * \brief Build the conflict graph, tighten bounds, and strengthen cliques.
 *
 * This helper fetches the most recent conflict graph from the solver, applies any
 * bound changes implied by the graph, warns when those changes invalidate values
 * from an existing MIP start, and then runs clique strengthening to extend or
 * dominate constraints. Depending on \p mode, the solver is re-solved either before
 * or after the strengthening pass to propagate the tightened model state.
 *
 * The conflict-graph-derived bound tightening (applyConflictGraphBoundUpdates()) is
 * only actually applied when \p mode == "before" -- i.e. on the original (not yet
 * MIP-preprocessed) model, right after CbcSolver::strengthenBounds() (the general
 * CbcBoundPropagation engine, which this conflict-graph-embedded fixing logic was
 * originally extracted from) has already run. Measured empirically across the full
 * mip-sanity-data suite (471 instances): on that original model it is nearly but not
 * fully redundant with strengthenBounds() (2/470 instances still found a handful of
 * extra fixings there, both dense set-partitioning problems), but on the
 * MIP-preprocessed model (mode == "after", following CglPreProcess) it never found
 * anything (0/469) -- and neither does re-running the full strengthenBounds() engine
 * there (CglPreProcess's own presolve already subsumes it). So bound tightening is
 * skipped entirely in "after" mode; infeasible-implication detection/reporting
 * (below) still runs in both modes, since it is independent diagnostic value, not
 * bound-tightening.
 *
 * \param solver           Active solver instance that owns the conflict graph.
 * \param handler          Message handler used for logging diagnostics.
 * \param mode             When equal to "before" the routine performs an initial solve;
 *                         when equal to "after" it performs a resolve.
 * \param strengthenMode   Strategy flag forwarded to \c CglCliqueStrengthening.
 * \param model            CBC model used for high-level logging.
 * \param mipStart         Named values of the current MIP start, checked against new bounds.
 * \return true if any bounds or constraints were strengthened, false otherwise.
 */
static bool buildConflictGraphAndStrengthenCliques(OsiSolverInterface *solver,
  CoinMessageHandler *handler,
  const std::string &mode,
  int strengthenMode,
  CbcModel &model,
  const std::vector< std::pair< std::string, double > > &mipStart,
  int *clqExtendedOut = nullptr,
  int *clqDominatedOut = nullptr)
{
  std::ostringstream buffer;
  std::map< std::string, double > mipStartMap;
  for (std::vector< std::pair< std::string, double > >::const_iterator it = mipStart.begin(); it != mipStart.end(); ++it) {
    mipStartMap[it->first] = it->second;
  }

  if (mode != "before" && mode != "after")
    return false;

  solver->getColType(true); // Ensure column types are up to date
  {
    double remaining = model.getMaximumSeconds() - model.getCurrentSeconds();
    double cgTimeLimit = (remaining > 0.0 && model.getMaximumSeconds() < 1.0e8)
      ? CoinWallclockTime() + remaining
      : -1.0;
    solver->checkCGraph(handler, cgTimeLimit);
  }
  const CoinStaticConflictGraph *cgraph = solver->getCGraph();
  if (cgraph == NULL)
    return false;

  const std::vector< CoinConflictGraph::BinaryBoundInfeasibility > &infeasibleImplications = cgraph->infeasibleImplications();
  if (!infeasibleImplications.empty() && handler) {
    handler->setMessageLimit(COIN_CGRAPH_INFEASIBLE_IMPLICATION,
      CGRAPH_INFEASIBLE_IMPLICATION_WARNING_LIMIT);
    for (const CoinConflictGraph::BinaryBoundInfeasibility &info : infeasibleImplications) {
      handler->message(COIN_CGRAPH_INFEASIBLE_IMPLICATION, solver->messages())
        << info.variableName.c_str() << static_cast< int >(info.variableIndex)
        << info.fixedToZero.rowName.c_str() << info.fixedToZero.rowIndex
        << info.fixedToOne.rowName.c_str() << info.fixedToOne.rowIndex
        << CoinMessageEol;
    }
  }

  int nBoundsChanged = applyConflictGraphBoundUpdates(cgraph,
    solver,
    handler,
    model,
    mipStartMap,
    mode == "before");

#ifdef CGRAPH_DEEP_DIVE
  if (mipStart.size() > 0) {
    cgraph->validateConflictGraphUsingFeasibleSolution(
      solver->getNumCols(),
      solver->getColType(),
      solver->getColLower(),
      solver->getColUpper(),
      solver->getColNames(),
      mipStart);
  }
#endif

  if (nBoundsChanged > 0 && handler && handler->logLevel()) {
    handler->message(COIN_CGRAPH_FIX_VAR, solver->messages()) << nBoundsChanged << CoinMessageEol;
  }

  CglCliqueStrengthening clqStr(solver, handler);
#ifdef CBC_DUMP_CLQSEP_FIXTURE
  double clqStrSeconds = 0.0;
#endif
  {
    double remaining = model.getMaximumSeconds() - model.getCurrentSeconds();
    if (remaining > 0.0)
      clqStr.setMaximumSeconds(remaining);
#ifdef CBC_DUMP_CLQSEP_FIXTURE
    clqStrSeconds = remaining > 0.0 ? remaining : 0.0;
#endif
  }
#ifdef CBC_DUMP_CLQSEP_FIXTURE
  // Capture the clique-extension fixture, before strengthenCliques() runs: it
  // deletes dominated rows and adds extended ones, so afterwards the matrix no
  // longer matches the graph the extension actually worked from.
  //
  // Called for each of "before" (original problem) and "after" (preprocessed),
  // and more than once per mode across a run, so the tag carries the mode plus a
  // counter to keep the captures apart. strengthenMode goes into the fixture
  // because the two modes ask for different extension methods -- 2 before, 4
  // after -- and 4 needs reduced costs, which only exist in the "after" state.
  //
  // The time limit above is recorded too, because a replay cannot infer it: it is
  // whatever was left of the model's budget at this moment, so a fixture captured
  // late in a run would give strengthening far less time than a default-limit
  // replay. On the current set that potential never materialises -- replaying all
  // 660 clqstr fixtures with the captured limit and again unbounded gave
  // identical extended/dominated counts on every one (`same=660 limit-matters=0`),
  // because strengthening finishes in microseconds even where the LP is slow.
  // Recorded anyway: it costs one number, it is unrecoverable once lost, and the
  // instance that does hit the limit is the one worth being able to explain.
  {
    static int clqStrDumpSeq = 0;
    char clqTag[64];
    sprintf(clqTag, "clqstr-%s-%d", mode.c_str(), clqStrDumpSeq++);
    cbcDumpClqFixture(solver, clqTag, (int)strengthenMode, clqStrSeconds);
  }
#endif
  clqStr.strengthenCliques(strengthenMode);

  // Debugger validation: CglCliqueStrengthening's public API does not expose
  // which specific rows it extended/dominated/removed, so (unlike
  // CbcBoundPropagation/CbcCoefficientStrengthening/CbcRowReductions) this
  // cannot cheaply check only the changed rows -- instead, whenever a
  // reference solution is available, re-check every row's activity against
  // its current bounds. This is only ever run under a debugger/-debugCuts,
  // so the extra O(nz) pass is not a concern for normal use.
  extern OSILIB_EXPORT double *debugSolution;
  extern OSILIB_EXPORT int debugNumberColumns;
  const OsiRowCutDebugger *clqDebugger = solver->getRowCutDebuggerAlways();
  const double *clqOptSol = clqDebugger
    ? clqDebugger->optimalSolution()
    : (debugSolution && debugNumberColumns == solver->getNumCols()
          ? debugSolution
          : nullptr);
  if (clqOptSol && (clqStr.constraintsExtended() || clqStr.constraintsDominated())) {
    const CoinPackedMatrix *mat = solver->getMatrixByRow();
    const double *rowElement = mat->getElements();
    const int *rowColumn = mat->getIndices();
    const CoinBigIndex *rowStart = mat->getVectorStarts();
    const int *rowLength = mat->getVectorLengths();
    const double *rowLower = solver->getRowLower();
    const double *rowUpper = solver->getRowUpper();
    const double tol = 1.0e-6;
    const int nRows = solver->getNumRows();
    for (int iRow = 0; iRow < nRows; iRow++) {
      double activity = 0.0;
      const CoinBigIndex start = rowStart[iRow];
      const int length = rowLength[iRow];
      for (CoinBigIndex j = start; j < start + length; j++)
        activity += rowElement[j] * clqOptSol[rowColumn[j]];
      if (activity > rowUpper[iRow] + tol || activity < rowLower[iRow] - tol) {
        printf("cliqueStrengthening BAD ROW: row %d (%s) activity=%.12g at "
               "reference solution but bounds are [%.12g,%.12g]\n",
          iRow, solver->getRowName(iRow).c_str(), activity,
          rowLower[iRow], rowUpper[iRow]);
        fflush(stdout);
      }
    }
  }

  if (clqExtendedOut)
    *clqExtendedOut = clqStr.constraintsExtended();
  if (clqDominatedOut)
    *clqDominatedOut = clqStr.constraintsDominated();

  int changes = clqStr.constraintsExtended() + clqStr.constraintsDominated() + nBoundsChanged;

  if (changes == 0)
    return false;

  if (mode == "before") {
    // Do NOT call initialSolve() here — the caller (solveInitialLp) will
    // handle it with the LP progress handler active.
  } else {
    bool takeHint;
    OsiHintStrength strength;
    solver->getHintParam(OsiDoDualInResolve, takeHint, strength);
    solver->setHintParam(OsiDoDualInResolve, false, OsiHintTry);
    solver->resolve();
    solver->setHintParam(OsiDoDualInResolve, takeHint, strength);
  }

  if (solver->isProvenPrimalInfeasible()) {
    printGeneralMessage(model, "Clique Strengthening says infeasible!");
  }

  return true;
#undef MAX_WARNINGS_MIPSTART
}

// #############################################################################
// #############################################################################

void printGeneralWarning(CbcModel &model, std::string message, int type)
{
  if (message.length()) {
    model.messageHandler()->message(type, model.messages())
      << message << CoinMessageEol;
  }
}

// Parse an option file into a queue of command tokens.
static bool loadOptionFileIntoQueue(const std::string &fileName,
  std::deque< std::string > &inputQueue,
  std::deque< std::string > &partInputQueue)
{
  std::ifstream file(fileName.c_str());
  if (!file) {
    std::cout << "unable to open option file " << fileName << std::endl;
    partInputQueue.clear();
    return false;
  }

  std::deque< std::string > tempQueue;
  std::string line;

  // std::cout << "Extra options - ";
  while (std::getline(file, line)) {
    if (line.empty())
      continue;
    if (line[0] == '*' || line[0] == '#')
      continue;
    if (line.size() < 2)
      continue;
    if (line[0] != '-')
      line.insert(line.begin(), '-');

    std::istringstream lineStream(line);
    std::string token;
    while (lineStream >> token) {
      tempQueue.push_back(token);
      // std::cout << token << " ";
    }
  }
  std::cout << std::endl;

  inputQueue = tempQueue;
  return true;
}

// If word is the name of a parameter or an action (Cbc's list first, then
// Clp's), the error for giving it without '-'; otherwise "".
static std::string keywordWithoutDash(const std::string &word,
  CbcParameters &parameters)
{
  int matchNdx, shortCount;
  const CoinParam *named = NULL;
  if (CoinParamUtils::matchParam(parameters.paramVec(), word, matchNdx,
        shortCount)
    == 1)
    named = parameters.paramVec()[matchNdx];
  else if (CoinParamUtils::matchParam(parameters.clpParamVec(), word,
             matchNdx, shortCount)
    == 1)
    named = parameters.clpParamVec()[matchNdx];
  if (!named)
    return "";
  const bool isAction = named->type() == CoinParam::paramAct;
  const char *kind = isAction ? "action" : "parameter";
  std::ostringstream buffer;
  buffer << "Error: the keyword '" << word << "' is "
         << (isAction ? "an " : "a ") << kind << " name, but " << kind
         << " names must be preceded by '-'";
  return buffer.str();
}

// A word without '-' on the command line that no parameter read as its value
// and that isn't the file name in first place. Say why it can't be used: it is
// a parameter or action name without its '-', or it follows actionBefore, an
// action that takes no argument, or it matches nothing.
static void reportStrayWord(const std::string &word,
  const CoinParam *actionBefore, CbcParameters &parameters)
{
  std::string error = keywordWithoutDash(word, parameters);
  if (error.empty()) {
    std::ostringstream buffer;
    if (actionBefore)
      buffer << "Error: the keyword '" << actionBefore->name() << "' is an "
             << "action that takes no argument ('" << word << "' is given)";
    else
      buffer << "Error: unmatched keyword or parameter value '" << word
             << "'";
    std::string fileName = word;
    CoinParamUtils::processFile(fileName,
      parameters[CbcParam::DIRECTORY]->dirName());
    if (fileCoinReadable(fileName))
      buffer << ". To read the file " << word << ", put it first or use "
             << "-import " << word;
    error = buffer.str();
  }
  std::cout << error << std::endl;
}

// Print --help output: usage examples and parameters grouped by topic.
static void printHelp(CbcParameters &cbcParams, ClpParameters &clpParams)
{
  std::cout
    << "Cbc version " << CBC_VERSION << " — COIN-OR Branch and Cut MIP solver\n"
    << "\n"
    << "Usage:\n"
    << "  cbc <model.mps[.gz]> [options] -solve\n"
    << "  cbc [options] -import <file> -solve\n"
    << "\n"
    << "Examples:\n"
    << "  cbc model.mps -solve                        Solve with defaults\n"
    << "  cbc model.mps -sec 300 -solve               5-minute time limit\n"
    << "  cbc model.mps -maxN 10000 -ratio 0.01 -solve\n"
    << "  cbc model.mps -preprocess off -solve        Disable preprocessing\n"
    << "  cbc model.mps -cuts off -solve              Disable all cuts\n"
    << "  cbc model.mps -heur off -solve              Disable all heuristics\n"
    << "  cbc model.mps -log 0 -solve                 Silent mode\n"
    << "  cbc model.mps -csvStatistics r.csv -solve -writeStatistics\n"
    << "\n"
    << "Note: parameters must appear BEFORE -solve to take effect.\n"
    << "      Use ? for a flat parameter list, ??? for all including hidden.\n"
    << "      Use <param>?? for detailed help on a specific parameter.\n"
    << "\n";

  // Collect parameters by topic from both Cbc and Clp
  std::map< std::string, std::vector< CoinParam * > > byTopic;
  auto collect = [&](CoinParamVec &pv, int first, int last) {
    for (int i = first + 1; i < last; i++) {
      CoinParam *p = pv[i];
      if (!p || p->type() == CoinParam::paramInvalid)
        continue;
      if (p->getDisplayPriority() == CoinParam::displayPriorityNone)
        continue;
      const std::string &t = p->topic();
      if (!t.empty())
        byTopic[t].push_back(p);
    }
  };
  collect(cbcParams.paramVec(), CbcParam::FIRSTPARAM, CbcParam::LASTPARAM);
  collect(clpParams.paramVec(), ClpParam::FIRSTPARAM, ClpParam::LASTPARAM);

  // Preferred display order
  const char *order[] = {
    "Stopping", "Cuts", "Heuristics",
    "LP Presolve", "MIP Preprocessing", "MIP Preprocessing \u2014 Fast",
    "MIP Preprocessing \u2014 Bound Propagation",
    "Branching", "Tolerances", "Conflict Graph",
    "Strategy", "Solving",
    "Simplex", "Barrier", "Scaling",
    "Output", "I/O", "Parallelism", nullptr
  };

  std::cout << "Parameters by topic:\n";
  for (int k = 0; order[k]; k++) {
    auto it = byTopic.find(order[k]);
    if (it == byTopic.end())
      continue;
    // Subsection: topic contains " — " → indent more
    std::string topic = it->first;
    bool isSub = topic.find(" \u2014 ") != std::string::npos;
    if (isSub)
      std::cout << "\n    " << topic << ":\n";
    else
      std::cout << "\n  " << topic << ":\n";
    for (CoinParam *p : it->second) {
      std::string nm = p->name();
      // Strip the ! used for min-match display
      nm.erase(std::remove(nm.begin(), nm.end(), '!'), nm.end());
      std::cout << (isSub ? "      -" : "    -") << std::left
                << std::setw(28) << nm << p->shortHelp() << "\n";
    }
  }
  std::cout << std::endl;
}

// Escape a string for JSON output.
static std::string jsonEscape(const std::string &s)
{
  std::string out;
  out.reserve(s.size() + 16);
  for (char c : s) {
    switch (c) {
    case '"':
      out += "\\\"";
      break;
    case '\\':
      out += "\\\\";
      break;
    case '\n':
      out += "\\n";
      break;
    case '\r':
      out += "\\r";
      break;
    case '\t':
      out += "\\t";
      break;
    default:
      out += c;
    }
  }
  return out;
}

// Dump all parameter metadata as a JSON array.
static void dumpParametersAsJson(CbcParameters &cbcParams,
  ClpParameters &clpParams, std::ostream &out)
{
  static const char *typeNames[] = {
    "invalid", "action", "integer", "double",
    "string", "directory", "file", "keyword"
  };

  out << "[\n";
  bool first = true;

  auto dump = [&](CoinParamVec &pv, int lo, int hi, const char *source) {
    for (int i = lo + 1; i < hi; i++) {
      CoinParam *p = pv[i];
      if (!p || p->type() == CoinParam::paramInvalid)
        continue;
      // Strip ! from name
      std::string nm = p->name();
      nm.erase(std::remove(nm.begin(), nm.end(), '!'), nm.end());
      if (nm.empty())
        continue;

      if (!first)
        out << ",\n";
      first = false;

      int t = static_cast< int >(p->type());
      const char *tn = (t >= 0 && t <= 7) ? typeNames[t] : "unknown";

      out << "  {\"name\": \"" << jsonEscape(nm) << "\""
          << ", \"source\": \"" << source << "\""
          << ", \"type\": \"" << tn << "\""
          << ", \"topic\": \"" << jsonEscape(p->topic()) << "\""
          << ", \"shortHelp\": \"" << jsonEscape(p->shortHelp()) << "\""
          << ", \"longHelp\": \"" << jsonEscape(p->longHelp()) << "\""
          << ", \"displayPriority\": " << static_cast< int >(p->getDisplayPriority());

      if (p->type() == CoinParam::paramInt) {
        out << ", \"lowerInt\": " << p->lowerIntVal()
            << ", \"upperInt\": " << p->upperIntVal()
            << ", \"autoAllowed\": " << (p->autoAllowed() ? "true" : "false");
        if (p->isAuto())
          out << ", \"defaultValue\": \"auto\"";
        else
          out << ", \"defaultValue\": " << p->intVal();
      } else if (p->type() == CoinParam::paramDbl) {
        out << std::setprecision(15)
            << ", \"lowerDbl\": " << p->lowerDblVal()
            << ", \"upperDbl\": " << p->upperDblVal()
            << ", \"autoAllowed\": " << (p->autoAllowed() ? "true" : "false");
        if (p->isAuto())
          out << ", \"defaultValue\": \"auto\"";
        else
          out << ", \"defaultValue\": " << p->dblVal();
      } else if (p->type() == CoinParam::paramKwd) {
        out << ", \"keywords\": [";
        auto kwds = p->definedKwdsSorted();
        for (size_t k = 0; k < kwds.size(); k++) {
          if (k)
            out << ", ";
          out << "\"" << jsonEscape(kwds[k]) << "\"";
        }
        out << "]"
            << ", \"defaultValue\": \"" << jsonEscape(p->kwdVal()) << "\"";
      } else if (p->type() == CoinParam::paramStr) {
        out << ", \"defaultValue\": \"" << jsonEscape(p->strVal()) << "\"";
      }

      out << "}";
    }
  };

  dump(cbcParams.paramVec(), CbcParam::FIRSTPARAM, CbcParam::LASTPARAM, "cbc");
  dump(clpParams.paramVec(), ClpParam::FIRSTPARAM, ClpParam::LASTPARAM, "clp");

  out << "\n]\n";
}

// Print the general query/help listing for Cbc and Clp parameters.
static void printGeneralQueryHelp(int verbose,
  int commandPrintLevel,
  CbcParameters &cbcParams,
  ClpParameters &clpParams)
{
  if (verbose) {
    std::cout << std::endl
              << "Commands either invoke actions or set parameter values.\n"
              << "When specifying multiple commands on one command line,\n"
              << "parameter/action names should be prepended with a '-',\n"
              << "followed by a value (some actions don't accept values as\n"
              << "arguments). Specifying -stdin at anytime switches to stdin.\n"
              << std::endl
              << "In interactive mode, specify one command per line and\n"
              << "don't prepend command names with '-'.\n"
              << std::endl
              << "Some actions take file names as arguments. If no file name\n"
              << "is provided, then the previous name (or initial default)\n"
              << "will be used.\n"
              << std::endl
              << "abcd? will list commands starting with 'abcd'.\n"
              << "If there is only one match, a short explanation is given.\n"
              << std::endl
              << "abcd?? will list commands with explanations.\n"
              << "If there is only one match, fuller help is given.\n"
              << std::endl
              << "abcd without value gives current value (for parameters).\n"
              << "abcd 'value' sets value (for parameters)\n"
              << std::endl
              << "Commands are:" << std::endl;
  } else {
    std::cout << "Cbc options are set within AMPL with commands like:" << std::endl
              << std::endl;
    std::cout << "         option cbc_options \"cuts=root log=2 "
                 "feas=on slog=1\""
              << std::endl
              << std::endl;
    std::cout << "only maximize, dual, primal, help and quit are "
                 "recognized without ="
              << std::endl;
  }

  int maxAcross = 10;
  if ((verbose % 4) != 0) {
    maxAcross = 1;
  }

  std::vector< std::string > types;
  types.push_back("Invalid parameters:");
  types.push_back("Action parameters:");
  types.push_back("Integer parameters:");
  types.push_back("Double parameters:");
  types.push_back("String parameters:");
  types.push_back("Directory parameters:");
  types.push_back("File parameters:");
  types.push_back("Keyword parameters:");

  std::cout << std::endl
            << "#### Cbc Parameters ####" << std::endl;
  for (int type = 1; type < 8; type++) {
    int across = 0;
    int lengthLine = 0;
    bool first = true;
    for (int iParam = CbcParam::FIRSTPARAM + 1;
      iParam < CbcParam::LASTPARAM; iParam++) {
      CbcParam *p = cbcParams[iParam];
      if (p->type() != type || p->getDisplayPriority() < commandPrintLevel)
        continue;
      if (first) {
        std::cout << std::endl
                  << "*** " << types[type] << " ***" << std::endl
                  << std::endl;
        first = false;
      }

      int length = p->lengthMatchName() + 1;
      if (lengthLine + length > 80) {
        std::cout << std::endl;
        across = 0;
        lengthLine = 0;
      }
      if (!across && (verbose & 2) != 0) {
        std::cout << "Command ";
      }
      std::cout << p->matchName();
      lengthLine += length;
      across++;
      if (verbose) {
        if ((verbose % 4) != 0) {
          if ((verbose & 1) != 0) {
            if (length < 8) {
              std::cout << "\t\t\t";
            } else if (length < 16) {
              std::cout << "\t\t";
            } else {
              std::cout << "\t";
            }
            std::cout << p->shortHelp();
            std::cout << std::endl;
          } else if ((verbose & 2) != 0) {
            std::cout << "---- description" << std::endl;
            p->printLongHelp();
            std::cout << "----" << std::endl
                      << std::endl;
          }
        }
        across = 0;
        lengthLine = 0;
      } else {
        std::cout << " ";
      }
      if (across == maxAcross) {
        across = 0;
        lengthLine = 0;
        std::cout << std::endl;
      }
    }
    if (across) {
      std::cout << std::endl;
    }
  }

  std::cout << std::endl
            << "#### Clp Parameters ####" << std::endl;
  for (int type = 1; type < 8; type++) {
    int across = 0;
    int lengthLine = 0;
    bool first = true;
    for (int iParam = ClpParam::FIRSTPARAM + 1;
      iParam < ClpParam::LASTPARAM; iParam++) {
      if (clpParams[iParam]->type() != type)
        continue;
      ClpParam *p = clpParams[iParam];
      if (p->type() != type || p->getDisplayPriority() < commandPrintLevel)
        continue;
      if (first) {
        std::cout << std::endl
                  << "*** " << types[type] << " ***" << std::endl
                  << std::endl;
        first = false;
      }
      int length = p->lengthMatchName() + 1;
      if (lengthLine + length > 80) {
        std::cout << std::endl;
        across = 0;
        lengthLine = 0;
      }
      if (!across && (verbose & 2) != 0) {
        std::cout << "Command ";
      }
      std::cout << p->matchName();
      lengthLine += length;
      across++;
      if (verbose) {
        if ((verbose & 1) != 0) {
          if (length < 8) {
            std::cout << "\t\t\t";
          } else if (length < 16) {
            std::cout << "\t\t";
          } else {
            std::cout << "\t";
          }
          std::cout << p->shortHelp();
          std::cout << std::endl;
        } else if ((verbose & 2) != 0) {
          std::cout << "---- description" << std::endl;
          p->printLongHelp();
          std::cout << "----" << std::endl
                    << std::endl;
        }
        across = 0;
        lengthLine = 0;
      } else {
        std::cout << " ";
      }
      if (across == maxAcross) {
        across = 0;
        lengthLine = 0;
        std::cout << std::endl;
      }
    }
    if (across) {
      std::cout << std::endl;
    }
  }
}

// ###########################################################################
//  Define symbols
// ###########################################################################

#ifndef COIN_HAS_LINK
#define COIN_HAS_LINK
#endif
#ifdef COIN_HAS_LINK
#include "CbcLinked.hpp"
#endif

#ifndef CLP_OUTPUT_FORMAT
// char CLP_OUTPUT_FORMAT[32] = "%15.8g";
#define CLP_INTEGER_OUTPUT_FORMAT % 15ld
#endif

#define CLP_QUOTE(s) CLP_STRING(s)
#define CLP_STRING(s) #s

#ifndef COINUTILS_HAS_GLPK
#define GLP_UNDEF 1
#define GLP_FEAS 2
#define GLP_INFEAS 3
#define GLP_NOFEAS 4
#define GLP_OPT 5
#endif

#ifndef CBC_QUIET
#define CBC_QUIET 0
#endif

#if defined(WSSMP_BARRIER) || defined(UFL_BARRIER) || defined(TAUCS_BARRIER)
#define FOREIGN_BARRIER
#endif

// #define IN_BRANCH_AND_BOUND (0x01000000|262144)
#define IN_BRANCH_AND_BOUND (0x01000000 | 262144 | 128 | 1024 | 2048)
// #define IN_BRANCH_AND_BOUND (0x01000000|262144|128)

// ###########################################################################
//  Global variables (can we get rid of these?)
// ###########################################################################

static int initialPumpTune = -1;

// debugSolution/debugNumberColumns are defined in Osi/src/Osi/OsiPresolve.cpp;
// only extern-declare them here (see CbcBoundPropagation.cpp too).
// DEBUG_PREPROCESS > 1 additionally activates CglPreProcess.cpp's own
// internal reference-solution validation (writeDebugMps()'s fix-integers-
// and-resolve check) at every intermediate presolve/preprocessing step; see
// the matching #define in Cgl/src/CglPreProcess/CglPreProcess.cpp and
// Osi/src/Osi/OsiPresolve.cpp.
// #define DEBUG_PREPROCESS 2 -- disabled, see OsiPresolve.cpp comment
extern OSILIB_EXPORT double *debugSolution;
extern OSILIB_EXPORT int debugNumberColumns;

static CbcModel *currentBranchModel = NULL;

// cbcPreProcessPointer removed — was dead code (written but never read)

static char cbcCrashAnnounced = 0;

#ifdef CLP_MALLOC_STATISTICS
static double malloc_times = 0.0;
static double malloc_total = 0.0;
static int malloc_amount[] = { 0, 32, 128, 256, 1024,
  4096, 16384, 65536, 262144, INT_MAX };
static int malloc_n = 10;
double malloc_counts[10] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
bool malloc_counts_on = true;
#endif

// ###########################################################################
//  Forward declarations (move to header?)
// ###########################################################################

static void clpStatistics(ClpSimplex *originalModel, ClpSimplex *model);
static bool maskMatches(const int *starts, char **masks, std::string &check);
static void generateCode(CbcModel *model, const char *fileName, int type,
  int preProcess);
#ifdef CBC_HAS_NAUTY
// returns number of constraints added
static int nautiedConstraints(CbcModel &model, int maxPass);
#endif

// dummy fake main programs for UserClp and UserCbc
void fakeMain(ClpSimplex &model, OsiSolverInterface &osiSolver,
  CbcModel &babSolver);
void fakeMain2(ClpSimplex &model, OsiClpSolverInterface &osiSolver,
  int options);

// Set a remaining-time budget on a Clp LP, honouring the CBC time mode.
// Always pair with clearClpTimeLimits() after the solve.
static void applyClpTimeLimit(const CbcModel &cbcModel, ClpSimplex *clp,
  double budget)
{
  if (cbcModel.useElapsedTime())
    clp->setMaximumWallSeconds(budget);
  else
    clp->setMaximumSeconds(budget);
}
// Overload: use full remaining CBC budget.
static void applyClpTimeLimit(const CbcModel &cbcModel, ClpSimplex *clp)
{
  double remaining = std::max(
    cbcModel.getMaximumSeconds() - cbcModel.getCurrentSeconds(), 0.0);
  applyClpTimeLimit(cbcModel, clp, remaining);
}
// Clear both CPU and wall-clock limits to prevent leaking into later solves.
static void clearClpTimeLimits(ClpSimplex *clp)
{
  clp->setMaximumSeconds(-1.0);
  clp->setMaximumWallSeconds(-1.0);
}
// The LPs that polish the solution after postprocessing re-solve the
// original model with the integer variables fixed. They share one deadline:
// the time limit, or, once that has passed or nearly so, a short grace
// period from now (1% of the limit, at least 1 s and at most 30 s), so that
// a search stopped on time can still polish its solution. Returns the
// deadline on cbcModel's clock (getCurrentSeconds()), or -1 if there is no
// time limit.
static double postprocessLpDeadline(const CbcModel &cbcModel)
{
  const double limit = cbcModel.getMaximumSeconds();
  if (limit >= 1.0e8)
    return -1.0;
  const double grace = std::min(30.0, std::max(1.0, 0.01 * limit));
  return std::max(limit, cbcModel.getCurrentSeconds() + grace);
}
// Gives clp the time left until deadline (from postprocessLpDeadline()).
static void applyPostprocessLpDeadline(const CbcModel &cbcModel,
  ClpSimplex *clp, double deadline)
{
  if (deadline >= 0.0)
    applyClpTimeLimit(cbcModel, clp,
      std::max(deadline - cbcModel.getCurrentSeconds(), 0.0));
}

// If PSI > 0, wrap the current dual/primal pivot algorithm with its
// Positive Edge (PE) variant, preserving the underlying mode.
static void applyPositiveEdge(ClpSimplex *lpSolver, double psi)
{
  if (psi <= 0.0)
    return;
  ClpDualRowPivot *dualp = lpSolver->dualRowPivot();
  ClpDualRowSteepest *d1 = dynamic_cast< ClpDualRowSteepest * >(dualp);
  ClpDualRowDantzig *d2 = dynamic_cast< ClpDualRowDantzig * >(dualp);
  if (d1) {
    ClpPEDualRowSteepest p(psi, d1->mode());
    lpSolver->setDualRowPivotAlgorithm(p);
  } else if (d2) {
    ClpPEDualRowDantzig p(psi);
    lpSolver->setDualRowPivotAlgorithm(p);
  }
  ClpPrimalColumnPivot *primalp = lpSolver->primalColumnPivot();
  ClpPrimalColumnSteepest *p1 = dynamic_cast< ClpPrimalColumnSteepest * >(primalp);
  ClpPrimalColumnDantzig *p2 = dynamic_cast< ClpPrimalColumnDantzig * >(primalp);
  if (p1) {
    ClpPEPrimalColumnSteepest p(psi, p1->mode());
    lpSolver->setPrimalColumnPivotAlgorithm(p);
  } else if (p2) {
    ClpPEPrimalColumnDantzig p(psi);
    lpSolver->setPrimalColumnPivotAlgorithm(p);
  }
}

// Enable vectorized matrix operations.  When setMode is true the solver's
// vector mode flag is also turned on (needed before B&B but not before a
// standalone LP solve).
static void applyVectorMode(ClpSimplex *lpSolver, bool setMode = false)
{
  ClpMatrixBase *matrix = lpSolver->clpMatrix();
  if (ClpPackedMatrix *clpMatrix = dynamic_cast< ClpPackedMatrix * >(matrix)) {
    clpMatrix->makeSpecialColumnCopy();
    if (setMode)
      lpSolver->setVectorMode(1);
  }
}

// ─── LP auto-recommendation ───────────────────────────────────────────────
// Settings decoded from an LP parameter tag (see CbcLpParamScorer).
struct LpAutoSettings {
  CbcParameters::LPMethod method; ///< LPDual or LPPrimal
  int idiot; ///< idiot-crash iterations; 0 = disabled
  int sprint; ///< sprint flag: -1 = auto/enabled, 0 = disabled
  double psi; ///< positive-edge weight; 0 = none
  int pertValue; ///< perturbation value; 100 = Clp default (off)
  bool pesteep; ///< use ClpDualRowSteepest(3) as dual pivot
  int scalingMode; ///< clp->scaling() mode; -1 = leave user setting
};

// ─── Protected reoptimization settings ────────────────────────────────────
// A one-shot LP method choice (e.g. the ML auto/recommend tag, or racing's
// per-thread configs) may reconfigure a handful of ClpSimplex knobs purely
// to speed up *that single solve*. Those knobs are also read by every later
// warm-started resolve() -- feasibility pump passes, cut generation, strong
// branching, and B&B node reoptimizations -- which instead rely on Cbc's own
// tuned defaults (steepest-edge pivots, mild perturbation, normal scaling)
// to reoptimize quickly from a warm basis. If a one-shot override is left in
// place after its solve, every later resolve silently inherits it, which can
// turn a fast warm-started reoptimization into a slow, near-cold one.
//
// ClpProtectedLpSettings + captureProtectedLpSettings()/restoreProtectedLpSettings()
// bundle exactly the knobs that must be snapshotted before such a one-shot
// override and put back afterward. Any code path that temporarily reconfigures
// `clp` for a single solve (not a persistent, user-requested setting) should
// capture before mutating and restore right after that solve completes.
//
// Currently covers: dual row pivot algorithm, primal column pivot algorithm
// (both may be wrapped in their Positive-Edge variant by applyPositiveEdge(),
// or replaced outright, e.g. autoS.pesteep's ClpDualRowSteepest(3)), the
// scaling mode, and the perturbation value. Extend this struct (and its
// capture/restore functions) if a future one-shot override starts touching
// another persistent ClpSimplex/OsiClpSolverInterface setting.
struct ClpProtectedLpSettings {
  ClpDualRowPivot *dualPivot = nullptr;
  ClpPrimalColumnPivot *primalPivot = nullptr;
  int scalingFlag = -1;
  int perturbation = -1;
};

static ClpProtectedLpSettings
captureProtectedLpSettings(ClpSimplex *clp)
{
  ClpProtectedLpSettings saved;
  saved.dualPivot = clp->dualRowPivot()->clone();
  saved.primalPivot = clp->primalColumnPivot()->clone();
  saved.scalingFlag = clp->scalingFlag();
  saved.perturbation = clp->perturbation();
  return saved;
}

// Restores everything captureProtectedLpSettings() snapshotted, then frees
// the clones. Safe to call at most once per capture (clears the pointers).
static void
restoreProtectedLpSettings(ClpSimplex *clp, ClpProtectedLpSettings &saved)
{
  if (saved.dualPivot) {
    clp->setDualRowPivotAlgorithm(*saved.dualPivot);
    delete saved.dualPivot;
    saved.dualPivot = nullptr;
  }
  if (saved.primalPivot) {
    clp->setPrimalColumnPivotAlgorithm(*saved.primalPivot);
    delete saved.primalPivot;
    saved.primalPivot = nullptr;
  }
  clp->scaling(saved.scalingFlag);
  clp->setPerturbation(saved.perturbation);
}

// Clp solves the scaled model, so an "optimal" root LP can still violate
// bounds/rows (secondaryStatus 2) or reduced-cost signs (3) by more than the
// tolerances once unscaled - e.g. 4e-4 column bound violations on
// roi5alpha10n8.  Re-solve such a root LP without scaling (dual for primal
// infeasibilities, primal for dual ones); this normally takes only a few
// iterations from the optimal basis.
static void
cleanupUnscaledRootLp(ClpSimplex *clp)
{
  if (!clp || clp->status())
    return;
  const int secondary = clp->secondaryStatus();
  if (secondary < 2 || secondary > 4)
    return;
  const int saveIterations = clp->numberIterations();
  clp->cleanup(secondary == 3 ? 12 : 1);
  clp->setNumberIterations(saveIterations + clp->numberIterations());
}

// Parse a parameter tag (from CbcLpParamScorer) into a LpAutoSettings struct.
// Tag format examples:
//   dual_pesteep_psineg1   primal_idiot30_pertvm1483   primal_sprint
//   dual_pesteep_scaling_off
//
// Scaling modes: 0=off, 1=equilibrium, 2=geometric, 3=automatic (Clp default)
static LpAutoSettings
parseLpParamTag(const char *tag)
{
  LpAutoSettings s;
  s.psi = 0.0;
  s.pertValue = 100;
  s.pesteep = false;
  s.scalingMode = -1; // don't override user setting

  if (strncmp(tag, "primal", 6) == 0) {
    s.method = CbcParameters::LPPrimal;
    s.idiot = 0;
    s.sprint = 0;
    const char *p;
    if ((p = strstr(tag, "_idiot"))) {
      s.idiot = atoi(p + 6);
    } else if (strstr(tag, "_sprint")) {
      s.sprint = -1; // -1 = enabled/auto
    }
    // _pertvm<N> means negative pertValue; _pertv<N> means positive
    if ((p = strstr(tag, "_pertvm"))) {
      s.pertValue = -atoi(p + 7);
    } else if ((p = strstr(tag, "_pertv"))) {
      s.pertValue = atoi(p + 6);
    }
  } else {
    // dual (includes cbc_default)
    s.method = CbcParameters::LPDual;
    s.idiot = 0;
    s.sprint = 0;
    if (strstr(tag, "pesteep"))
      s.pesteep = true;
    const char *p;
    // _psineg<N> must be checked before _psi<N>
    if ((p = strstr(tag, "_psineg"))) {
      s.psi = -atof(p + 7);
    } else if ((p = strstr(tag, "_psi"))) {
      s.psi = atof(p + 4);
    }
    if ((p = strstr(tag, "_pertvm"))) {
      s.pertValue = -atoi(p + 7);
    } else if ((p = strstr(tag, "_pertv"))) {
      s.pertValue = atoi(p + 6);
    }
    // _scaling_off=0, _scaling_equi=1, _scaling_geo=2
    if (strstr(tag, "_scaling_off"))
      s.scalingMode = 0;
    else if (strstr(tag, "_scaling_equi"))
      s.scalingMode = 1;
    else if (strstr(tag, "_scaling_geo"))
      s.scalingMode = 2;
  }
  return s;
}

// Runs the currently configured bound propagation (per -boundPropLevel /
// -boundPropMaxRounds) on `solver` in place; falls back to the legacy
// singleton-only tightening when propagation is off but -singletonBounds is
// on. Shared by CbcSolver::preRootLPStrenghtening() (root-LP path) and the
// standalone BOUNDPROP action (CbcSolver::runBoundPropagation()) so the
// level-mapping and bp.run() call are not duplicated between the two.
bool CbcSolver::strengthenBounds(OsiSolverInterface *solverIn)
{
  OsiSolverInterface *solver = solverIn ? solverIn : model_.solver();

  CbcBoundPropagation::Level bpLevel;
  switch (parameters_.getBoundPropLevel()) {
  case CbcParameters::BndPropSingletons:
    bpLevel = CbcBoundPropagation::Singletons;
    break;
  case CbcParameters::BndPropMILPbt:
    bpLevel = CbcBoundPropagation::MILPbt;
    break;
  case CbcParameters::BndPropFixpoint:
    bpLevel = CbcBoundPropagation::Fixpoint;
    break;
  default:
    bpLevel = CbcBoundPropagation::Off;
    break;
  }

  if (bpLevel != CbcBoundPropagation::Off) {
    const bool useElapsed = model_.useElapsedTime();
    const double startTime = useElapsed ? CoinGetTimeOfDay() : CoinCpuTime();
    const double timeLimit = model_.getDblParam(CbcModel::CbcMaximumSeconds);
    const int maxRounds = parameters_.getBoundPropMaxRounds();
    const int logLevel = model_.messageHandler()->logLevel();

    CbcBoundPropagation bp;
    if (!bp.run(solver, model_.messageHandler(), logLevel,
          bpLevel, maxRounds, useElapsed, timeLimit, startTime)) {
      if (logLevel >= 1)
        printGeneralMessage(model_,
          "Bound tightening: infeasibility proved — skipping solve.");
      return false;
    }
  } else if (parameters_[CbcParam::SINGLETONBOUNDS]->modeVal()) {
    // Legacy singleton-row tightening only
    const double t0 = CoinCpuTime();
    int nFixed = 0;
    int nTightened = solver->tightenBoundsFromSingletonRows(nFixed);
    if (nTightened && model_.messageHandler()->logLevel() >= 1) {
      char buf[256];
      if (nFixed)
        std::snprintf(buf, sizeof(buf),
          "Singleton rows: %d bounds tightened, %d variables fixed (%.2fs)",
          nTightened, nFixed, CoinCpuTime() - t0);
      else
        std::snprintf(buf, sizeof(buf),
          "Singleton rows: %d bounds tightened (%.2fs)",
          nTightened, CoinCpuTime() - t0);
      printGeneralMessage(model_, buf);
    }
  }
  return true;
}

// Builds/refreshes the conflict graph of `solver` and strengthens cliques
// against it. Thin CbcSolver-level wrapper around the free function
// buildConflictGraphAndStrengthenCliques() (defined above), which does the
// actual work; this wrapper just fills in this CbcSolver's own model/handler/
// mipStart context so callers (applyLpMethod(), the "after" clique-merging
// step in the BAB path, and any external caller) do not need direct access
// to those private members.
bool CbcSolver::strengthenCliques(OsiSolverInterface *solverIn,
  const std::string &mode, int strengthenMode,
  int *clqExtendedOut, int *clqDominatedOut, CoinMessageHandler *handlerIn)
{
  OsiSolverInterface *solver = solverIn ? solverIn : model_.solver();
  CoinMessageHandler *handler = handlerIn ? handlerIn : model_.messageHandler();
  return buildConflictGraphAndStrengthenCliques(solver, handler,
    mode, strengthenMode, model_, mipStart_, clqExtendedOut, clqDominatedOut);
}

// Runs coefficient tightening ("big-M strengthening", per -coefStrengthening)
// on `solver` in place: integer coefficients larger than their row's slack are
// shrunk with a compensating right-hand-side change, which tightens the LP
// relaxation without altering the integer-feasible set. Thin wrapper around
// CbcCoefficientStrengthening so the parameter read, statistics and log line
// live next to the phase's other two steps.
void CbcSolver::strengthenCoefficients(OsiSolverInterface *solverIn)
{
  if (!parameters_[CbcParam::COEFSTRENGTHENING]->modeVal())
    return;

  OsiSolverInterface *solver = solverIn ? solverIn : model_.solver();
  const int logLevel = model_.messageHandler()->logLevel();

  CbcCoefficientStrengthening cs;
  cs.run(solver, model_.messageHandler(), logLevel);

  statistics_.coefstr_changed = cs.nCoefficients();
  statistics_.coefstr_rows = cs.nRows();
  statistics_.coefstr_time = cs.timeUsed();
  statistics_.coefstr_cliquecover_rows = cs.nCliqueCoverRows();
  statistics_.coefstr_cliquecover_reduction = cs.cliqueCoverReduction();

  if (logLevel >= 1) {
    if (cs.nCoefficients())
      printf("  Coefficient strengthening: %d coefficients on %d rows (%.2fs)\n",
        cs.nCoefficients(), cs.nRows(), cs.timeUsed());
    else
      printf("  Coefficient strengthening: no changes (%.2fs)\n", cs.timeUsed());
    if (cs.nCliqueCoverRows())
      printf("  Coefficient strengthening: clique cover tightened %d rows"
             " (total slack reduction %d, %.2fs)\n",
        cs.nCliqueCoverRows(), cs.cliqueCoverReduction(),
        cs.cliqueCoverTimeUsed());
    if (logLevel >= 2 && cs.cliqueCoverCandidates())
      printf("  Coefficient strengthening: clique cover candidates %d, pruned %d,"
             " skipped by work budget %d, work %.3g\n",
        cs.cliqueCoverCandidates(), cs.cliqueCoverPruned(),
        cs.cliqueCoverBudgetSkipped(), static_cast< double >(cs.cliqueCoverWork()));
  }
}

// Runs the fast row reductions (per -rowReductions) on `solver` in place:
// removes rows all of whose columns are fixed, and collapses duplicate and
// parallel (scaled) rows into one, merging their bounds. Thin wrapper around
// CbcRowReductions so the parameter read, statistics and log line live next to
// the phase's other steps.
//
// Returns false only if the reductions proved the model infeasible; "nothing
// found" is a successful outcome and returns true.
//
// MIP-only: see preRootLPStrenghtening()'s allowRowRemoval parameter, which is
// what actually decides whether this is called.
bool CbcSolver::reduceRows(OsiSolverInterface *solverIn)
{
  if (!parameters_[CbcParam::ROWREDUCTIONS]->modeVal())
    return true;

  OsiSolverInterface *solver = solverIn ? solverIn : model_.solver();
  const int logLevel = model_.messageHandler()->logLevel();

  CbcRowReductions rr;
  rr.run(solver, model_.messageHandler(), logLevel);

  statistics_.rowred_fixed = rr.nFixedRows();
  statistics_.rowred_duplicate = rr.nDuplicateRows();
  statistics_.rowred_parallel = rr.nParallelRows();
  statistics_.rowred_time = rr.timeUsed();

  if (logLevel >= 1) {
    if (rr.isInfeasible())
      printf("  Row reductions: infeasible (%.2fs)\n", rr.timeUsed());
    else if (rr.nRowsRemoved() || rr.nBoundsTightened())
      printf("  Row reductions: %d rows removed (%d all-fixed, %d duplicate, "
             "%d parallel), %d row bounds tightened (%.2fs)\n",
        rr.nRowsRemoved(), rr.nFixedRows(), rr.nDuplicateRows(),
        rr.nParallelRows(), rr.nBoundsTightened(), rr.timeUsed());
    else
      printf("  Row reductions: no changes (%.2fs)\n", rr.timeUsed());
  }

  return !rr.isInfeasible();
}

// Groups bound propagation + clique merging "before" into a single,
// explicitly callable pre-root-LP strengthening action. This used to be
// steps 1-2 of applyLpMethod(), run unconditionally on every call
// (including plain LP-only actions such as SOLVECONTINUOUS/-dualSimplex/
// -primalSimplex/-barrier); it is now a standalone action, run once ahead of
// applyLpMethod() by the caller -- the BAB pipeline's babPreRootLPStrenghtening()
// (gated by -preRootLPStrenghtening) and runSolveContinuous() only when
// -rowReductions force explicitly requests the strengthened root LP.
//
// Deliberately does NOT resolve/re-solve the LP: clique merging always runs
// in "before" mode here (no resolve) -- the actual LP optimization is left
// entirely to applyLpMethod()/solveInitialLp() downstream.
bool CbcSolver::preRootLPStrenghtening(OsiSolverInterface *solverIn,
  bool allowRowRemoval)
{
  OsiSolverInterface *solver = solverIn ? solverIn : model_.solver();

  // ─── 1. Bound propagation ────────────────────────────────────────────────
  // Tightens bounds using MILP-based bound propagation before building the
  // conflict graph or solving the LP.  Must run first so that the conflict
  // graph and clique merging (step 2) see the tightest possible bounds.
  if (!strengthenBounds(solver))
    return false;

  // ─── 2. Clique merging "before" ──────────────────────────────────────────
  // Strengthens set-packing/partitioning cliques using the conflict graph,
  // The configured LP solve happens later, in applyLpMethod().
  if (clqstrMode_ == "before" || clqstrMode_ == "both") {
    double clqTime = CoinWallclockTime();
    int clqExtended = 0, clqDominated = 0;
    strengthenCliques(solver, "before", 2, &clqExtended, &clqDominated);
    clqTime = CoinWallclockTime() - clqTime;
    statistics_.cgraph_time += solver->getCGraphBuildTime();
    statistics_.cgraph_density = solver->getCGraphDensity();
    statistics_.clqstr_extended = clqExtended;
    statistics_.clqstr_dominated = clqDominated;
    statistics_.clqstr_time = clqTime;
    const int logLevel = model_.messageHandler()->logLevel();
    if (logLevel >= 1) {
      if (clqExtended || clqDominated)
        printf("  Clique strengthening: %d extended, %d dominated (%.2fs)\n",
          clqExtended, clqDominated, clqTime);
      else
        printf("  Clique strengthening: no changes (%.2fs)\n", clqTime);
    }
  }

  // ─── 3. Coefficient tightening ("big-M strengthening") ───────────────────
  // Shrinks integer coefficients that exceed their row's slack, adjusting the
  // right-hand side to compensate. Runs after propagation so it sees tighter
  // bounds from step 1 -- the slack it caps coefficients at is derived from
  // them, so a tighter bound means a tighter cap. Preserves the
  // integer-feasible set exactly, which is why the conflict graph built in
  // step 2 stays valid and is deliberately not rebuilt.
  strengthenCoefficients(solver);

  // ─── 4. LP-independent knapsack cover cuts (MIP only) ───────────────────
  if (allowRowRemoval && parameters_[CbcParam::PREROOTKNAPSACKCUTS]->modeVal()) {
    const double elapsed = model_.getDblParam(CbcModel::CbcStartSeconds) ? model_.getCurrentSeconds() : 0.0;
    if (elapsed < model_.getMaximumSeconds()) {
      CglKnapsackCover generator;
      OsiCuts cuts;
      const bool complete = generator.generatePreRootCuts(*solver, cuts);
      const int numberCuts = cuts.sizeRowCuts();
      if (numberCuts) {
        std::vector< const CoinPackedVectorBase * > rows(numberCuts);
        std::vector< double > lower(numberCuts), upper(numberCuts);
        for (int i = 0; i < numberCuts; ++i) {
          const OsiRowCut &cut = cuts.rowCut(i);
          rows[i] = &cut.row();
          lower[i] = cut.lb();
          upper[i] = cut.ub();
        }
        solver->addRows(numberCuts, rows.data(), lower.data(), upper.data());
      }
      std::ostringstream message;
      message << "Pre-root knapsack covers: " << numberCuts << " cuts";
      if (!complete)
        message << " (work limit reached)";
      printGeneralMessage(model_, message.str());
    } else {
      printGeneralMessage(model_, "Pre-root knapsack covers skipped: time limit reached");
    }
  }

  // ─── 5. Row reductions (MIP only) ────────────────────────────────────────
  // Removes all-fixed rows and collapses duplicate/parallel rows. Runs last so
  // that it sees the fixings from step 1 (which is what creates most all-fixed
  // rows) and the rewritten coefficients from step 3 (which can make two rows
  // that merely resembled each other exactly parallel).
  //
  // Gated on allowRowRemoval because this step *deletes* rows, and a deleted
  // row has no dual value -- there is no postsolve at this point in the
  // pipeline to recover one. Cbc reports no duals for a MIP, so the BAB
  // pipeline passes true. LP-only commands skip this phase unless
  // -rowReductions force explicitly requests the strengthened root LP;
  // that opt-in also passes true and does not preserve original-row duals.
  if (allowRowRemoval) {
    if (!reduceRows(solver))
      return false;
  }

  return true;
}

void CbcSolver::configureReoptimization(OsiClpSolverInterface *solver,
  CbcParameters::ReoptMethod method, int perturbation,
  int presolve, int threads, int barrierOptions)
{
  if (!solver)
    throw CoinError("Reoptimization options require OsiClp",
      "configureReoptimization", "CbcSolver");
  if (method == CbcParameters::ReoptRacing && threads % 100 < 2)
    throw CoinError("reoptMethod=racing requires at least 2 threads",
      "configureReoptimization", "CbcSolver");
  ClpSolve options;
  options.setSpecialOption(4, barrierOptions);
  solver->setResolveOptions(
    static_cast< OsiClpSolverInterface::ResolveMethod >(method), options,
    std::min(2, threads % 100), perturbation, presolve);
}

void CbcSolver::applyReoptimizationOptions(OsiClpSolverInterface *targetSolver)
{
#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *si = targetSolver ? targetSolver : getClpSolver(model_.solver());
  if (!si) {
    if (parameters_.getReoptMethod() != CbcParameters::ReoptAuto
      || parameters_.getReoptPertValue() != -1 || parameters_.getReoptPresolve() != -1)
      throw CoinError("Reoptimization options require OsiClp",
        "applyReoptimizationOptions", "CbcSolver");
    return;
  }
  int threads = 0;
#ifdef CBC_THREAD
  threads = parameters_[CbcParam::THREADS]->intVal();
#endif
  int barrierOptions = choleskyType_;
  if (scaleBarrier_)
    barrierOptions |= 8;
  if (doKKT_)
    barrierOptions |= 16;
  if (gamma_)
    barrierOptions |= 32 * gamma_;
  configureReoptimization(si, parameters_.getReoptMethod(),
    parameters_.getReoptPertValue(), parameters_.getReoptPresolve(),
    threads, barrierOptions);
#else
  if (parameters_.getReoptMethod() != CbcParameters::ReoptAuto
    || parameters_.getReoptPertValue() != -1 || parameters_.getReoptPresolve() != -1)
    throw CoinError("Reoptimization options require OsiClp",
      "applyReoptimizationOptions", "CbcSolver");
#endif
}

// Unified LP-solve entry point: model-level LP settings → racing → full
// ClpSolve with all user options. (Bound propagation and clique merging
// "before" used to be steps 1-2 here; they are now the standalone
// preRootLPStrenghtening() action, run by the caller before this function --
// see that method's doc comment for why.)
//
// Returns:
//   -1  infeasibility proved during preprocessing — caller should skip solve
//    0  LP solve complete (racing winner or standard solve)
//
// The caller is responsible for setting up any LP-progress message handler
// on the ClpSimplex model before calling this function.
// Reoptimization settings are installed after the initial LP has finished.
int CbcSolver::applyLpMethod(OsiClpSolverInterface *targetSolver, int forcedMethod,
  bool inBranchAndBound)
{
  OsiSolverInterface *solver = targetSolver ? static_cast< OsiSolverInterface * >(targetSolver) : model_.solver();
#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *si = targetSolver ? targetSolver : getClpSolver(solver);
  ClpSimplex *clp = si ? si->getModelPtr() : nullptr;
#else
  OsiClpSolverInterface *si = nullptr;
  ClpSimplex *clp = nullptr;
#endif

  // ─── 1. Auto LP param recommendation ─────────────────────────────────────
  // When -lpMethod=auto, the choice between racing (parallel) and recommend
  // (sequential ML recommendation) depends on the number of threads
  // available. When -lpMethod=racing or -lpMethod=recommend is set
  // explicitly, that choice is honored directly (racing requires >= 2
  // threads; it is a hard error to request it with a single thread).
  // The result is stored in `autoS` and applied in sections 3 and 5 below.
  // Skipped when racing is active — racing manages its own per-thread configs.
#ifdef CBC_THREAD
  const int rawThreads = parameters_[CbcParam::THREADS]->intVal();
#else
  // Without threads, the threads parameter is not set up (not an int).
  const int rawThreads = 0;
#endif
  const int nThreads = std::max(1, rawThreads % 100);
  const CbcParameters::LPMethod lpMethodSetting = parameters_.getLpMethod();

  if (lpMethodSetting == CbcParameters::LPRacing && nThreads < 2) {
    throw CoinError(
      "lpMethod=racing requires at least 2 threads (-threads); racing "
      "cannot run with a single thread.",
      "applyLpMethod", "CbcSolver");
  }

  // A forced method (from -dualSimplex/-primalSimplex/-barrier) means the
  // caller wants *that* method run directly — auto-recommendation and
  // racing (which both pick the method themselves) are skipped.
  const bool canRace = (clp != nullptr) && (forcedMethod < 0)
    && (lpMethodSetting == CbcParameters::LPRacing
      || (lpMethodSetting == CbcParameters::LPAuto && nThreads >= 2));
  const int racingThreads = canRace ? std::min(3, nThreads) : 0;
  const bool autoLpMode = (forcedMethod < 0) && (clp != nullptr) && !canRace
    && (lpMethodSetting == CbcParameters::LPRecommend
      || (lpMethodSetting == CbcParameters::LPAuto && nThreads < 2));

  LpAutoSettings autoS;
  if (autoLpMode) {
    double feats[OFCount];
    OsiFeatures::compute(feats, solver);
    const char *tag = cbcRecommendLpParam(feats);
    if (model_.messageHandler()->logLevel() >= 1)
      printf("  LP auto: recommended %s\n", tag);
    autoS = parseLpParamTag(tag);
  } else {
    // Fill with current parameter values so section-3/5 code is uniform.
    ClpParameters &clpP = parameters_.clpParameters();
    autoS.method = parameters_.getLpMethod();
    autoS.idiot = doIdiot_;
    autoS.sprint = doSprint_;
    autoS.psi = clpP[ClpParam::PSI]->dblVal();
    autoS.pertValue = clpP[ClpParam::PERTVALUE]->intVal();
    autoS.pesteep = false;
    autoS.scalingMode = -1;
  }

  // ─── 2. Model-level LP settings ──────────────────────────────────────────
  // PSI, objective scaling, and vector mode modify the ClpSimplex object in
  // place.  They MUST be applied before racing (step 4) so that every racing
  // thread clone inherits them.
  // Holds the pre-root-solve state so autoLpMode's one-shot pivot/scaling/
  // perturbation overrides can be undone once the root solve finishes (see
  // ClpProtectedLpSettings above, and the restore call further below).
  ClpProtectedLpSettings savedLpSettings;
#ifndef CBC_OTHER_SOLVER
  if (clp) {
    // NOTE: all CLP parameters are stored in parameters_.clpParameters(), NOT in
    // the redundant CbcSolver::clpParameters_ member (which is never populated).
    ClpParameters &clpP = parameters_.clpParameters();

    if (!canRace) {
      // autoLpMode's settings (pivot rule, scaling, perturbation) are chosen
      // purely to speed up *this one* root-relaxation solve -- e.g. a
      // primal/idiot/sprint recommendation typically disables perturbation
      // (pertValue=100) and may switch off scaling. Unlike a user's explicit
      // -psi/-pertValue/-scaling choice (which is meant to persist for the
      // whole run), these are a one-shot override: applying them directly to
      // `clp` would otherwise leave them in place for every later warm-started
      // resolve (feasibility pump passes, cut generation, B&B nodes), which
      // rely on Cbc's tuned defaults (dual-friendly steepest edge, mild
      // perturbation) for fast reoptimization. Save the pre-existing state so
      // it can be restored once the root solve completes (see below).
      if (autoLpMode)
        savedLpSettings = captureProtectedLpSettings(clp);

      // When auto mode picked a steepest-edge pivot, install it before the PSI
      // wrapper so that applyPositiveEdge() can wrap it correctly.
      if (autoS.pesteep) {
        ClpDualRowSteepest steep(3);
        clp->setDualRowPivotAlgorithm(steep);
      }

      // Auto scaling override (e.g. scaling_off from a classifier recommendation).
      if (autoS.scalingMode >= 0)
        clp->scaling(autoS.scalingMode);

      applyPositiveEdge(clp, autoS.psi);

      // Apply perturbation value.  PERTVALUE is kept in sync with the
      // PERTURBATION mode switch (see the kwd handler for ClpParam::PERTURBATION),
      // so reading it here is always correct: default is 100 (no perturbation),
      // -perturbation on sets it to 50, and -pertValue X sets it to X.
      clp->setPerturbation(autoS.pertValue);
    }

    const double objScale = clpP[ClpParam::OBJSCALE2]->dblVal();
    if (objScale != 1.0) {
      const int nCols = clp->numberColumns();
      const int nRows = clp->numberRows();
      double *dualColSol = clp->dualColumnSolution();
      double *dualRowSol = clp->dualRowSolution();
      ClpObjective *obj = clp->objectiveAsObject();
      assert(dynamic_cast< ClpLinearObjective * >(obj));
      double offset;
      double *objCoeffs = obj->gradient(nullptr, nullptr, offset, true);
      for (int j = 0; j < nCols; j++) {
        dualColSol[j] *= objScale;
        objCoeffs[j] *= objScale;
      }
      for (int i = 0; i < nRows; i++)
        dualRowSol[i] *= objScale;
      clp->setObjectiveOffset(objScale * clp->objectiveOffset());
    }

    if (doVector_)
      applyVectorMode(clp);
  }
#endif
  if (clp && model_.getMaximumSeconds() < 1.0e8) {
    if (!model_.getDblParam(CbcModel::CbcStartSeconds))
      model_.setDblParam(CbcModel::CbcStartSeconds,
        model_.useElapsedTime() ? CoinGetTimeOfDay() : CoinCpuTime());
    applyClpTimeLimit(model_, clp);
  }
#ifndef CLP_OLD_STYLE
  // ─── 3. LP racing ───────────────────────────────────────────────────────
  // Races multiple LP strategies in parallel threads.  Thread configs are
  // intentionally varied (dual, primal+idiot, sprint) — that is the point
  // of racing.  Model-level settings from step 3 are already baked into the
  // clp model, so every cloned thread inherits PSI, objScale, and vector mode.
  if (canRace) {
    ClpRacingSolver racer(clp, racingThreads);
    racer.addDefaultConfigs();
    racer.setUnscaledPostsolve(true);
    // See the CbcStartSeconds guard at the top of solveInitialLp() -- by
    // this point the model's overall-search start time is guaranteed to
    // already be set, so getCurrentSeconds() is meaningful here. This makes
    // the racing progress rows (printed at intervals from whichever thread
    // reaches them) show elapsed-since-overall-search-start, consistent
    // with every other progress table.
    racer.setSearchElapsedAtStart(model_.getCurrentSeconds());
    racer.solve();
    if (racer.winnerIndex() >= 0) {
      clp->setNumberIterations(racer.winnerIterations());
      cleanupUnscaledRootLp(clp);
      clearClpTimeLimits(clp);
      // Which config won (and its time/iterations) is now reported as part
      // of the unified LP progress table's closing summary line (see
      // ClpLpPhaseState::racingWinner / ClpLpTable::printFinalStatus() in
      // ClpOutput.cpp), which ClpRacingSolver::solve() populates directly --
      // no separate message needed here (a standalone print here used to
      // interleave with, and visually break, that table).
      basisHasValues_ = 1;
      applyReoptimizationOptions(si);
      return 0;
    }
    // All racers failed — fall through to the standard single-threaded solve.
  }
#endif
  // ─── 4. Standard LP solve with full ClpSolve option set ─────────────────
  // Replicates all option-setting logic from the CLP command handlers
  // (DUALSIMPLEX / PRIMALSIMPLEX / BARRIER cases in run()), using member
  // variables so the same code path is followed regardless of whether we
  // were invoked via -initialSolve or -solve.
#ifndef CBC_OTHER_SOLVER
  if (!si || !clp) {
    // Non-CLP solver: OSI-level fallback.
    const CbcParameters::LPMethod method = parameters_.getLpMethod();
    solver->setHintParam(OsiDoDualInInitial,
      method != CbcParameters::LPPrimal, OsiHintDo);
    solver->initialSolve();
    basisHasValues_ = 1;
    applyReoptimizationOptions();
    return 0;
  }

  if (parameters_.noPrinting())
    clp->setLogLevel(0);

  // Local copies of options that may be transiently modified below
  // (we must not mutate member variables as side effects of a single solve).
  int dualize = dualize_;
  int preSolve = preSolve_;
  int doIdiot = autoLpMode ? autoS.idiot : doIdiot_;
  int doSprint = autoLpMode ? autoS.sprint : doSprint_;
  int doCrash = doCrash_;
  int slpValue = slpValue_;

  // Dualize: rarely activates for typical MIPLIB instances (needs
  // numberRows >= 50000 AND 5*numberColumns <= numberRows).
  ClpSimplex *model2 = clp;
  if (dualize) {
    bool tryIt = true;
    double fractionColumn = 1.0;
    double fractionRow = 1.0;
    if (dualize == 3) {
      dualize = 1;
      const CbcParameters::LPMethod methodForDualize = forcedMethod >= 0
        ? static_cast< CbcParameters::LPMethod >(forcedMethod)
        : (autoLpMode ? autoS.method : parameters_.getLpMethod());
      if (methodForDualize == CbcParameters::LPBarrier) {
        // Barrier factorizes A*D*A' (rows x rows); on tall LPs the dual
        // (cols x cols) is far cheaper. Benchmarked: rows >= 1.5*cols wins.
        if (2 * clp->numberRows() < 3 * clp->numberColumns())
          tryIt = false;
      } else if (clp->numberRows() < 50000
        || 5 * clp->numberColumns() > clp->numberRows()) {
        tryIt = false;
      } else {
        fractionColumn = 0.1;
        fractionRow = 0.1;
      }
    }
    if (tryIt) {
      model2 = static_cast< ClpSimplexOther * >(model2)->dualOfModel(
        fractionRow, fractionColumn);
      if (model2) {
        std::ostringstream buf;
        buf << "Dual of model has " << model2->numberRows()
            << " rows and " << model2->numberColumns() << " columns";
        printGeneralMessage(model_, buf.str());
        model2->setOptimizationDirection(1.0);
      } else {
        model2 = clp;
        dualize = 0;
      }
    } else {
      dualize = 0;
    }
  }

  // Build ClpSolve options — mirrors the CLP handler logic exactly.
  ClpSolve solveOptions;
  int presolveOpts = presolveOptions_;
  if (preSolveFile_)
    presolveOpts |= 0x40000000;
  solveOptions.setPresolveActions(presolveOpts);
  solveOptions.setSubstitution(substitution_);
  solveOptions.setSpecialOption(5, printOptions_);

  ClpSolve::PresolveType presolveType;
  if (preSolve != 5 && preSolve) {
    presolveType = ClpSolve::presolveNumber;
    if (preSolve < 0) {
      preSolve = -preSolve;
      if (preSolve <= 100) {
        presolveType = ClpSolve::presolveNumber;
        printGeneralMessage(model_,
          "Doing " + std::to_string(preSolve)
            + " presolve passes - picking up non-costed slacks");
        solveOptions.setDoSingletonColumn(true);
      } else {
        preSolve -= 100;
        presolveType = ClpSolve::presolveNumberCost;
        printGeneralMessage(model_,
          "Doing " + std::to_string(preSolve)
            + " presolve passes - picking up non-costed slacks");
      }
    }
  } else if (preSolve) {
    presolveType = ClpSolve::presolveOn;
  } else {
    presolveType = ClpSolve::presolveOff;
  }
  solveOptions.setPresolveType(presolveType, preSolve);

  const CbcParameters::LPMethod lpMethod = forcedMethod >= 0
    ? static_cast< CbcParameters::LPMethod >(forcedMethod)
    : (autoLpMode ? autoS.method : parameters_.getLpMethod());
  ClpSolve::SolveType clpMethod;
  if (lpMethod == CbcParameters::LPPrimal) {
    clpMethod = ClpSolve::usePrimalorSprint;
  } else if (lpMethod == CbcParameters::LPBarrier) {
    clpMethod = ClpSolve::useBarrier;
    if (crossover_ == 1) {
      clpMethod = ClpSolve::useBarrierNoCross;
    } else if (crossover_ == 2) {
      ClpObjective *obj = clp->objectiveAsObject();
      if (obj->type() > 1) {
        clpMethod = ClpSolve::useBarrierNoCross;
        presolveType = ClpSolve::presolveOff;
        solveOptions.setPresolveType(presolveType, preSolve_);
      }
    }
  } else {
    clpMethod = ClpSolve::useDual;
  }
  solveOptions.setSolveType(clpMethod);

  if (clpMethod == ClpSolve::useDual) {
    if (doCrash)
      solveOptions.setSpecialOption(0, 1, doCrash); // crash
    else if (doIdiot)
      solveOptions.setSpecialOption(0, 2, doIdiot); // idiot
  } else if (clpMethod == ClpSolve::usePrimalorSprint) {
    if (slpValue > 0) {
      // SLP: disables crash, sprint, and idiot
      doCrash = 0;
      doSprint = 0;
      doIdiot = -1;
      solveOptions.setSpecialOption(1, 10, slpValue);
      clpMethod = ClpSolve::usePrimal;
      solveOptions.setSolveType(clpMethod);
    }
    if (doCrash) {
      solveOptions.setSpecialOption(1, 1, doCrash);
    } else if (doSprint > 0) {
      solveOptions.setSpecialOption(1, 3, doSprint);
    } else if (doIdiot > 0) {
      solveOptions.setSpecialOption(1, 2, doIdiot);
    } else if (slpValue <= 0) {
      if (doIdiot == 0) {
        solveOptions.setSpecialOption(1, doSprint == 0 ? 4 : 9);
      } else {
        solveOptions.setSpecialOption(1, doSprint == 0 ? 8 : 7);
      }
    }
    if (basisHasValues_ == -1)
      solveOptions.setSpecialOption(1, 11); // switch off values
  } else {
    // Barrier
    int barrierOptions = choleskyType_;
    if (scaleBarrier_)
      barrierOptions |= 8;
    if (doKKT_)
      barrierOptions |= 16;
    if (gamma_)
      barrierOptions |= 32 * gamma_;
    if (crossover_ == 3)
      barrierOptions |= 256;
    solveOptions.setSpecialOption(4, barrierOptions);
  }

  if (model2 != clp && model_.getMaximumSeconds() < 1.0e8)
    applyClpTimeLimit(model_, model2);
  // Say in Cbc, but only for the root LP of branch and bound. With
  // COIN_CBC_USING_CLP, the dual simplex method accepts a solution that is
  // feasible only for its artificial bounds, so an LP command would report an
  // unbounded LP as optimal (objective at the artificial bound, such as
  // -4e10). 2.10 also set it only in branch and bound. Otherwise clear it, in
  // case an earlier branch and bound left it on this model.
  const auto markInCbc = [inBranchAndBound](ClpSimplex *model) {
    if (inBranchAndBound)
      model->setSpecialOptions(model->specialOptions() | COIN_CBC_USING_CLP);
    else
      model->setSpecialOptions(model->specialOptions() & ~COIN_CBC_USING_CLP);
  };
  markInCbc(model2);
  if (!inBranchAndBound && model2 != clp)
    markInCbc(clp);
  solveOptions.setUnscaledPostsolve(true);
  // Barrier on one formulation can fail in the Cholesky setup (factor too
  // large); retry once on the other formulation (primal <-> dual) before
  // letting Clp fall back to simplex. Only automatic dualize may switch
  // formulation away from the primal.
  const bool barrierRetry = clpMethod != ClpSolve::useDual
    && lpMethod == CbcParameters::LPBarrier && clp->objectiveAsObject()->type() <= 1
    && (dualize || dualize_ == 3);
  if (barrierRetry)
    solveOptions.setSpecialOption(4, solveOptions.getSpecialOption(4) | 8192);
  bool setupFailed = false;
  try {
    model2->initialSolve(solveOptions);
  } catch (CoinError &e) {
    if (!barrierRetry
      || e.message().find("Cholesky setup") == std::string::npos)
      throw;
    setupFailed = true;
  }
  if (model2 != clp)
    clearClpTimeLimits(model2);
  if (setupFailed) {
    ClpSimplex *other = clp;
    if (dualize) {
      delete model2;
      dualize = 0;
    } else {
      other = static_cast< ClpSimplexOther * >(clp)->dualOfModel(1.0, 1.0);
      if (other)
        other->setOptimizationDirection(1.0);
      else
        other = clp;
      dualize = (other != clp) ? 1 : 0;
    }
    model2 = other;
    printGeneralMessage(model_,
      std::string("Barrier Cholesky setup failed; retrying on the ")
        + (dualize ? "dual" : "primal") + " formulation");
    solveOptions.setSpecialOption(4, solveOptions.getSpecialOption(4) & ~8192);
    if (model2 != clp && model_.getMaximumSeconds() < 1.0e8)
      applyClpTimeLimit(model_, model2);
    markInCbc(model2);
    model2->initialSolve(solveOptions);
    if (model2 != clp)
      clearClpTimeLimits(model2);
  }

  // Undo autoLpMode's one-shot pivot/scaling/perturbation overrides now that
  // the root solve is done -- see the matching capture in step 2 above.
  // Without this, e.g. a primal/idiot/sprint recommendation that turns
  // perturbation off (pertValue=100), or a psi/pesteep pivot override, would
  // leave every later warm-started resolve (feasibility pump, cut generation,
  // B&B nodes) running without Cbc's tuned anti-degeneracy perturbation and
  // pivot rules, causing far more iterations per resolve than the fast
  // dual-based reoptimization those callers expect.
  if (clp && savedLpSettings.dualPivot)
    restoreProtectedLpSettings(clp, savedLpSettings);

  basisHasValues_ = 1;

  if (dualize) {
    int rc = static_cast< ClpSimplexOther * >(clp)->restoreFromDual(model2);
    if (model2->status() == 3)
      rc = 0;
    delete model2;
    if (rc && dualize != 2)
      clp->primal(1);
  }

  cleanupUnscaledRootLp(clp);
  clearClpTimeLimits(clp);

  if (lpMethod == CbcParameters::LPBarrier)
    si->setWarmStart(nullptr);

#else
  // Non-CLP solver fallback (CBC_OTHER_SOLVER).
  const CbcParameters::LPMethod method = parameters_.getLpMethod();
  solver->setHintParam(OsiDoDualInInitial,
    method != CbcParameters::LPPrimal, OsiHintDo);
  solver->initialSolve();
  basisHasValues_ = 1;
#endif

  applyReoptimizationOptions(targetSolver);
  return 0;
}

// Backs the SOLVECONTINUOUS action and the CLP DUALSIMPLEX / PRIMALSIMPLEX /
// BARRIER actions (see CbcSolver::runSolveContinuous() below), which used to
// each keep their own copy of the LP-solve + status-mapping + AMPL-info
// sequence built around applyLpMethod()/its predecessor inline code.
int CbcSolver::runSolveContinuous(int forcedMethod,
  int callBack(CbcModel *currentSolver, int whereFrom), ampl_info *info,
  int &returnCode)
{
  standaloneSppAttempted_ = false;
  returnCode = 0;
  OsiClpSolverInterface *clpSolver = getClpSolver(model_.solver());
  ClpSimplex *lpSolver = clpSolver ? clpSolver->getModelPtr() : nullptr;

#ifdef CBC_CLUMSY_CODING
  // Match -solve: numerical parameters are stored until synchronized.
  parameters_.setModel(&model_);
  parameters_.setGoodModel(true);
  parameters_.clpParameters().setModel(lpSolver);
  parameters_.synchronizeModel();
#endif

  // LP-only commands need duals for the original LP. CBC's MIP strengthening
  // changes bounds and rows without a dual postsolve, so skip it by default
  // and leave LP presolve/postsolve to Clp. Keep -rowReductions force as the
  // explicit benchmark opt-in to the strengthened branch-and-bound root LP;
  // duals from that mode are for the modified model, as documented.
  const bool forceRowRemoval = parameters_[CbcParam::ROWREDUCTIONS]->modeVal()
    == CbcParameters::ROWREDUCTIONS_FORCE;
  if (forceRowRemoval
    && !preRootLPStrenghtening(model_.solver(), true)) {
    // Infeasibility proved by bound propagation — mark model.
    model_.setProblemStatus(0);
    model_.setSecondaryStatus(1);
    if (babModel_) {
      babModel_->setProblemStatus(0);
      babModel_->setSecondaryStatus(1);
    }
    return 0;
  }

#ifndef CLP_OLD_STYLE
#ifndef CBC_OTHER_SOLVER
  if (clpSolver)
    clpSolver->setSpecialOptions(clpSolver->specialOptions() | 1024);
  // ------ LP progress output (mirrors the CLP-handler setup) ------
  // Guard entire setup: applyLpMethod() will setLogLevel(0) when
  // noPrinting() is true, so capturing logLevel here (before that call)
  // would incorrectly preserve a non-zero level.
  //
  // Gate on both LOGLEVEL (-log=N, the overall Cbc verbosity knob) and
  // LPLOGLEVEL (-lpLog=N, the LP-solver-specific knob), the same pair the
  // BAB pipeline's solveInitialLp() uses -- NOT lpSolver->logLevel(), which
  // is ClpSimplex's own internal log level and is never synced by -log=N
  // (only LPLOGLEVEL touches it directly). Using lpSolver->logLevel() alone
  // made "-log=0" silence the "Non-default parameters" banner but NOT this
  // progress table, since ClpSimplex's own logLevel_ stayed at its default.
  const int cbcLogLevelSC = model_.messageHandler()->logLevel();
  const int lpLogLevelSC = parameters_[CbcParam::LPLOGLEVEL]->intVal();
  auto lpScState = std::make_shared< ClpLpPhaseState >();
  lpScState->fp = model_.messageHandler()->filePointer();
  lpScState->utf8 = CbcOutput::useUtf8();
  lpScState->compact = CbcOutput::useCompact();
  lpScState->logLevel = (lpSolver && !parameters_.noPrinting()
                          && cbcLogLevelSC >= 1 && lpLogLevelSC >= 1)
    ? lpLogLevelSC
    : 0;
  lpScState->iterFreq = 0;
  lpScState->timeFreq = 5.0;
  lpScState->startTime = CoinWallclockTime();
  lpScState->lastPrintTime = lpScState->startTime;
  lpScState->title = "LP solve";
  ClpLpMsgHandler lpScMsgH(lpScState);
  ClpLpEventHandler lpScEvtH(lpScState);
  bool lpScMsgOldDefault = false;
  CoinMessageHandler *lpScSavedMsg = nullptr;
  ClpLpEventHandler *lpScProg = nullptr;
  CoinMessages::Language lpScSavedLanguage = CoinMessages::us_en;
  if (lpSolver && !parameters_.noPrinting()) {
    lpScSavedMsg = lpSolver->pushMessageHandler(&lpScMsgH, lpScMsgOldDefault);
    lpSolver->passInEventHandler(&lpScEvtH);
    lpScProg = dynamic_cast< ClpLpEventHandler * >(lpSolver->eventHandler());
    // The progress table is Clp's tabular output style
    lpScSavedLanguage = lpSolver->messagesPointer()->language();
    lpSolver->newLanguage(CoinMessages::en_tabular);
  }
#endif
#endif
  applyLpMethod(nullptr, forcedMethod);
#ifndef CLP_OLD_STYLE
#ifndef CBC_OTHER_SOLVER
  if (lpScProg)
    lpScProg->printFinalStatus();
  if (lpSolver && lpScSavedMsg) {
    lpSolver->popMessageHandler(lpScSavedMsg, lpScMsgOldDefault);
    lpSolver->newLanguage(lpScSavedLanguage);
  }
  if (lpSolver) {
    ClpEventHandler defEvt;
    lpSolver->passInEventHandler(&defEvt);
  }
#endif
#endif
  // Map ClpSimplex status codes to Cbc status (same as CLP handlers).
  {
#ifndef CBC_OTHER_SOLVER
    int iStatus = lpSolver ? lpSolver->status() : -1;
    int iStatus2 = lpSolver ? lpSolver->secondaryStatus() : 0;
#else
    int iStatus = -1;
    int iStatus2 = 0;
#endif
    if (iStatus == 0) {
      iStatus2 = 0;
    } else if (iStatus == 1) {
      iStatus = 0;
      iStatus2 = 1; // infeasible
    } else if (iStatus == 2) {
      iStatus = 0;
      iStatus2 = 7; // unbounded
    } else if (iStatus == 3) {
      iStatus = 1;
      iStatus2 = (iStatus2 == 9) ? 4 : 3;
    } else if (iStatus == 4) {
      iStatus = 2; // difficulties
      iStatus2 = 0;
    } else if (iStatus == 5) {
      iStatus = 1;
      iStatus2 = 5; // user event, where Clp gives its event code (100 up)
    }
    model_.setProblemStatus(iStatus);
    model_.setSecondaryStatus(iStatus2);
    if ((iStatus == 2 || iStatus2 > 0) && parameters_.noPrinting()) {
      const char *statusName[] = { "", "Stopped on ", "Run abandoned",
        "", "", "User ctrl-c" };
      const char *minor[] = {
        "Optimal solution found",
        "Linear relaxation infeasible",
        "Optimal solution found (within gap tolerance)",
        "node limit", "time limit", "user event", "solution limit",
        "Linear relaxation unbounded", "iterations limit",
        "Problem proven infeasible"
      };
      std::ostringstream buffer;
      buffer << std::endl
             << "Result - " << statusName[iStatus]
             << minor[iStatus2] << std::endl
             << std::endl;
      buffer << "Enumerated nodes:           0" << std::endl;
      buffer << "Total iterations:           0" << std::endl;
#if CBC_QUIET == 0
      if (interactiveMode_) {
        if (model_.useElapsedTime())
          buffer << "Time (Wallclock seconds):   "
                 << CoinGetTimeOfDay() - time0Elapsed_ << std::endl;
        else
          buffer << "Time (CPU seconds):         "
                 << CoinCpuTime() - time0_ << std::endl;
      }
#endif
      printGeneralMessage(model_, buffer.str());
    }
    assert(clpSolver == getClpSolver(model_.solver()));
    if (clpSolver)
      clpSolver->setWarmStart(nullptr);
    if (babModel_) {
      babModel_->setProblemStatus(iStatus);
      babModel_->setSecondaryStatus(iStatus2);
    }
    if (callBack != NULL) {
      int cbRc = callBack(&model_, 1);
      if (cbRc) {
        delete babModel_;
        babModel_ = nullptr;
        returnCode = cbRc;
        return 3;
      }
    }
  }
  if (statusUserFunction_[0]) {
#ifndef CBC_OTHER_SOLVER
    double value = lpSolver ? lpSolver->getObjValue() : 0.0;
    char buf[300];
    int pos = 0;
    int iStat = lpSolver ? lpSolver->status() : -1;
    if (iStat == 0)
      pos += sprintf(buf + pos, "optimal,");
    else if (iStat == 1)
      pos += sprintf(buf + pos, "infeasible,");
    else if (iStat == 2)
      pos += sprintf(buf + pos, "unbounded,");
    else if (iStat == 3)
      pos += sprintf(buf + pos, "stopped on iterations or time,");
    else if (iStat == 4) {
      iStat = 7;
      pos += sprintf(buf + pos, "stopped on difficulties,");
    } else if (iStat == 5) {
      iStat = 3;
      pos += sprintf(buf + pos, "stopped on ctrl-c,");
    } else
      pos += sprintf(buf + pos, "status unknown,");
    if (info) {
      info->problemStatus = iStat;
      info->objValue = value;
      pos += sprintf(buf + pos, " objective %.*g",
        ampl_obj_prec(), value);
      sprintf(buf + pos, "\n%d iterations",
        lpSolver ? lpSolver->getIterationCount() : 0);
      free(info->primalSolution);
      int numberColumns = lpSolver ? lpSolver->numberColumns() : 0;
      info->primalSolution = reinterpret_cast< double * >(
        malloc(numberColumns * sizeof(double)));
      if (lpSolver)
        CoinCopyN(lpSolver->primalColumnSolution(), numberColumns,
          info->primalSolution);
      int numberRows = lpSolver ? lpSolver->numberRows() : 0;
      free(info->dualSolution);
      info->dualSolution = reinterpret_cast< double * >(
        malloc(numberRows * sizeof(double)));
      if (lpSolver)
        CoinCopyN(lpSolver->dualRowSolution(), numberRows,
          info->dualSolution);
      CoinWarmStartBasis *basis = lpSolver ? lpSolver->getBasis() : nullptr;
      free(info->rowStatus);
      info->rowStatus = reinterpret_cast< int * >(malloc(numberRows * sizeof(int)));
      free(info->columnStatus);
      info->columnStatus = reinterpret_cast< int * >(
        malloc(numberColumns * sizeof(int)));
      if (basis) {
        for (int i = 0; i < numberRows; i++)
          info->rowStatus[i] = basis->getArtifStatus(i);
        for (int i = 0; i < numberColumns; i++)
          info->columnStatus[i] = basis->getStructStatus(i);
        delete basis;
      }
      strcpy(info->buffer, buf);
    }
#endif
  }
  return 0;
}

// ###########################################################################
//  Some debugging routines
// ###########################################################################

// ###########################################################################
// ###########################################################################

#ifdef NEW_DEBUG_AND_FILL

void *operator new(size_t size)
{
  void *p = malloc(size);
  char *xx = (char *)p;
  memset(xx, 0x20, size);
  return p;
}

// ###########################################################################
// ###########################################################################

void operator delete(void *p) throw() { free(p); }

#endif // end NEW_DEBUG_AND_FILL

// ###########################################################################
// ###########################################################################

#ifdef CLP_MALLOC_STATISTICS

#include "stolen_from_ekk_malloc.cpp"

void *operator new(size_t size) throw(std::bad_alloc)
{
  malloc_times++;
  malloc_total += size;
  int i;
  for (i = 0; i < malloc_n; i++) {
    if ((int)size <= malloc_amount[i]) {
      malloc_counts[i]++;
      break;
    }
  }
#ifdef DEBUG_MALLOC
  void *p;
  if (malloc_counts_on)
    p = stolen_from_ekk_mallocBase(size);
  else
    p = malloc(size);
#else
  void *p = malloc(size);
#endif
  // char * xx = (char *) p;
  // memset(xx,0,size);
  // Initialize random seed
  // CoinSeedRandom(987654321);
  return p;
}

// ###########################################################################
// ###########################################################################

void operator delete(void *p) throw()
{
#ifdef DEBUG_MALLOC
  if (malloc_counts_on)
    stolen_from_ekk_freeBase(p);
  else
    free(p);
#else
  free(p);
#endif
}

// ###########################################################################
// ###########################################################################

static void malloc_stats2()
{
  double average = malloc_total / malloc_times;
  printf("count %g bytes %g - average %g\n", malloc_times, malloc_total,
    average);
  for (int i = 0; i < malloc_n; i++) {
    printf("%g ", malloc_counts[i]);
  }
  printf("\n");
  malloc_times = 0.0;
  malloc_total = 0.0;
  memset(malloc_counts, 0, sizeof(malloc_counts));
  // print results
}
#endif // CLP_MALLOC_STATISTICS

// ###########################################################################
//  Debug checks on special ordered sets.

// This is active only for debugging. The entire body of the routine becomes
// a noop when COIN_DEVELOP is not defined. To avoid compiler warnings, the
// formal parameters also need to go away.
// ###########################################################################

#ifdef COIN_DEVELOP
void checkSOS(CbcModel *babModel, const OsiSolverInterface *solver)
#else
void checkSOS(CbcModel * /*babModel*/, const OsiSolverInterface * /*solver*/)
#endif
{
#ifdef COIN_DEVELOP
  if (!babModel->ownObjects())
    return;
#if COIN_DEVELOP > 2
  // const double *objective = solver->getObjCoefficients() ;
  const double *columnLower = solver->getColLower();
  const double *columnUpper = solver->getColUpper();
  const double *solution = solver->getColSolution();
  // int numberRows = solver->getNumRows();
  // double direction = solver->getObjSense();
  // int iRow,iColumn;
#endif

  // Row copy
  CoinPackedMatrix matrixByRow(*solver->getMatrixByRow());
  // const double * elementByRow = matrixByRow.getElements();
  // const int * column = matrixByRow.getIndices();
  // const CoinBigIndex * rowStart = matrixByRow.getVectorStarts();
  const int *rowLength = matrixByRow.getVectorLengths();

  // Column copy
  CoinPackedMatrix matrixByCol(*solver->getMatrixByCol());
  const double *element = matrixByCol.getElements();
  const int *row = matrixByCol.getIndices();
  const CoinBigIndex *columnStart = matrixByCol.getVectorStarts();
  const int *columnLength = matrixByCol.getVectorLengths();

  const double *rowLower = solver->getRowLower();
  const double *rowUpper = solver->getRowUpper();
  OsiObject **objects = babModel->objects();
  int numberObjects = babModel->numberObjects();
  int numberColumns = solver->getNumCols();
  for (int iObj = 0; iObj < numberObjects; iObj++) {
    CbcSOS *objSOS = dynamic_cast< CbcSOS * >(objects[iObj]);
    if (objSOS) {
      int n = objSOS->numberMembers();
      const int *which = objSOS->members();
#if COIN_DEVELOP > 2
      const double *weight = objSOS->weights();
#endif
      int type = objSOS->sosType();
      // convexity row?
      int iColumn;
      iColumn = which[0];
      int j;
      int convex = -1;
      for (j = columnStart[iColumn];
        j < columnStart[iColumn] + columnLength[iColumn]; j++) {
        int iRow = row[j];
        double value = element[j];
        if (rowLower[iRow] == 1.0 && rowUpper[iRow] == 1.0 && value == 1.0) {
          // possible
          if (rowLength[iRow] == n) {
            if (convex == -1)
              convex = iRow;
            else
              convex = -2;
          }
        }
      }
      printf("set %d of type %d has %d members - possible convexity row %d\n",
        iObj, type, n, convex);
      for (int i = 0; i < n; i++) {
        iColumn = which[i];
        // Column may have been added
        if (iColumn < numberColumns) {
          int convex2 = -1;
          for (j = columnStart[iColumn];
            j < columnStart[iColumn] + columnLength[iColumn]; j++) {
            int iRow = row[j];
            if (iRow == convex) {
              double value = element[j];
              if (value == 1.0) {
                convex2 = iRow;
              }
            }
          }
          if (convex2 < 0 && convex >= 0) {
            printf("odd convexity row\n");
            convex = -2;
          }
#if COIN_DEVELOP > 2
          printf("col %d has weight %g and value %g, bounds %g %g\n", iColumn,
            weight[i], solution[iColumn], columnLower[iColumn],
            columnUpper[iColumn]);
#endif
        }
      }
    }
  }
#endif // COIN_DEVELOP
}

// ###########################################################################
//  Signal handling
// ###########################################################################

// ###########################################################################
//  Allow for interrupts
//  But is this threadsafe? (so switched off by option)
// ###########################################################################

extern "C" {
static void signal_handler(int whichSignal)
{
  if (currentBranchModel != NULL) {
    currentBranchModel->sayEventHappened(); // say why stopped
    if (currentBranchModel->heuristicModel())
      currentBranchModel->heuristicModel()->sayEventHappened();
  }
  return;
}
}

// ###########################################################################
//  Handle crashes
// ###########################################################################

#if defined(HAVE_SIGNAL_H) && defined(HAVE_EXECINFO_H)
void CbcCrashHandler(int sig)
{
  char signame[256] = "";
  switch (sig) {
  case SIGILL:
    strcpy(signame, "SIGILL");
    break;
  case SIGSEGV:
    strcpy(signame, "SIGSEGV");
    break;
  case SIGABRT:
    strcpy(signame, "SIGABRT");
    break;
  }

  fflush(stderr);
  fflush(stdout);
  fprintf(
    stderr,
    "\n\nERROR while running Cbc. Signal %s caught. Getting stack trace.\n",
    signame);
  fflush(stderr);
  {
    char *st = getenv("RUNNING_TEST");
    if (st) {
      fprintf(stderr, "Error happened while running the \"%s\" test\n", st);
      fflush(stderr);
    }
  }

#define MAX_FRAMES 50
  void *array[MAX_FRAMES];
  size_t size;
  char **strings;
  size_t i;

  size = backtrace(array, MAX_FRAMES);
  strings = backtrace_symbols(array, size);

  for (i = 0; i < size; i++) {
    fprintf(stderr, "%s\n", strings[i]);
    fflush(stderr);
  }
  fprintf(stderr, "\n\n");
  fflush(stderr);

  free(strings);

  if (!cbcCrashAnnounced) {
    cbcCrashAnnounced = 1;
    abort();
  }
#undef MAX_FRAMES
}
#endif

// ###########################################################################
//  Some additional helper functions
// ###########################################################################

static void putBackOtherSolutions(CbcModel *presolvedModel, CbcModel *model,
  CglPreProcess *preProcess)
{
  int numberSolutions = presolvedModel->numberSavedSolutions();
  int numberColumns = presolvedModel->getNumCols();
  if (numberSolutions > 1) {
    FILE *fp = model->messageHandler()->filePointer();
    if (!fp)
      fp = stdout;
    const int ll = model->messageHandler()->logLevel();
    double funcStart = CoinWallclockTime();
    model->deleteSolutions();
    double *bestSolution = CoinCopyOfArray(presolvedModel->bestSolution(), numberColumns);
    // double cutoff = presolvedModel->getCutoff();
    double objectiveValue = presolvedModel->getObjValue();
    // model->createSpaceForSavedSolutions(numberSolutions-1);
    // Solution index 0 is the current best -- it is deliberately NOT
    // postprocessed here. The caller (CbcSolver::postprocess()) runs its
    // own postProcess() call for the best solution right after this
    // function returns anyway (and that call already benefits from the
    // fast "already feasible -> skip repair pass" path), so postprocessing
    // it a second time here was pure duplicated cost -- on very large
    // models each postProcess() call can take minutes, and this loop used
    // to pay that cost once per saved solution (up to maxSavedSols_,
    // default 10) *plus* one more time in the caller for the identical
    // best solution. The caller now reuses its own result to populate
    // `model`'s best solution instead (see postprocess()).
    for (int iSolution = numberSolutions - 1; iSolution >= 1; iSolution--) {
      double callStart = CoinWallclockTime();
      presolvedModel->setCutoff(COIN_DBL_MAX);
      presolvedModel->solver()->setColSolution(
        presolvedModel->savedSolution(iSolution));
      // presolvedModel->savedSolutionObjective(iSolution));
      preProcess->postProcess(*presolvedModel->solver(), false);
      model->setBestSolution(preProcess->originalModel()->getColSolution(),
        model->solver()->getNumCols(),
        presolvedModel->savedSolutionObjective(iSolution));
      if (ll >= 1) {
        fprintf(fp,
          "  Restored saved solution %d/%d (obj %.6g) in %.2fs\n",
          numberSolutions - iSolution, numberSolutions - 1,
          presolvedModel->savedSolutionObjective(iSolution),
          CoinWallclockTime() - callStart);
        fflush(fp);
      }
    }
    if (ll >= 1 && numberSolutions > 1) {
      fprintf(fp,
        "  Restored %d extra saved solution(s) in %.2fs total\n",
        numberSolutions - 1, CoinWallclockTime() - funcStart);
      fflush(fp);
    }
    presolvedModel->setBestObjectiveValue(objectiveValue);
    presolvedModel->solver()->setColSolution(bestSolution);
    // presolvedModel->setBestSolution(bestSolution,numberColumns,objectiveValue);
    delete[] bestSolution;
  }
}

// ###########################################################################
// ###########################################################################

// For when number of column is messed up e.g. BiLinear
static int numberPrintingColumns(const OsiSolverInterface *solver)
{
#ifdef COIN_HAS_LINK
  const OsiSolverLink *linkSolver = dynamic_cast< const OsiSolverLink * >(solver);
  if (!linkSolver)
    return solver->getNumCols();
  return linkSolver->coinModel()->numberColumns();
#else
  return solver->getNumCols();
#endif
}

// ###########################################################################
// ###########################################################################

// ###########################################################################
//  CbcUser definitions
// ###########################################################################

// ###########################################################################
// ###########################################################################

// User stuff (base class)
CbcUser::CbcUser()
  : coinModel_(NULL)
  , userName_("null")
{
}

// ###########################################################################
// ###########################################################################

CbcUser::~CbcUser() { delete coinModel_; }

// ###########################################################################
// ###########################################################################

// Copy constructor
CbcUser::CbcUser(const CbcUser &rhs)
{
  if (rhs.coinModel_)
    coinModel_ = new CoinModel(*rhs.coinModel_);
  else
    coinModel_ = NULL;
  userName_ = rhs.userName_;
}

// ###########################################################################
// ###########################################################################

// Assignment operator
CbcUser &CbcUser::operator=(const CbcUser &rhs)
{
  if (this != &rhs) {
    if (rhs.coinModel_)
      coinModel_ = new CoinModel(*rhs.coinModel_);
    else
      coinModel_ = NULL;
    userName_ = rhs.userName_;
  }
  return *this;
}

// ###########################################################################
// ###########################################################################

// ###########################################################################
//  CbcStopNow definitions
// ###########################################################################

// ###########################################################################
// ###########################################################################

CbcStopNow::CbcStopNow() {}

// ###########################################################################
// ###########################################################################

CbcStopNow::~CbcStopNow() {}

// ###########################################################################
// ###########################################################################

// Copy constructor
CbcStopNow::CbcStopNow(const CbcStopNow &) {}

// ###########################################################################
// ###########################################################################

// Assignment operator
CbcStopNow &CbcStopNow::operator=(const CbcStopNow &rhs)
{
  if (this != &rhs) {
  }
  return *this;
}

// ###########################################################################
// ###########################################################################

// Clone
CbcStopNow *CbcStopNow::clone() const { return new CbcStopNow(*this); }

// ###########################################################################
// ###########################################################################

// ###########################################################################
//  CbcSsolver definitions
// ###########################################################################

void CbcSolverPerRunState::freePerRunState()
{
  delete babModel_;
  delete saveSolver_;
  // These come from malloc
  free(priorities_);
  free(branchDirection_);
  free(pseudoDown_);
  free(pseudoUp_);
  free(solutionIn_);
  free(prioritiesIn_);
  free(sosStart_);
  free(sosIndices_);
  free(sosType_);
  free(sosReference_);
  free(cut_);
  free(sosPriority_);
  delete[] whichColumn_;
  delete[] knapsackStart_;
  delete[] knapsackRow_;
  delete[] debugValues_;
  delete[] lotsize_;
  delete[] statistics_.number_cuts;
  delete[] statistics_.name_generators;
  delete[] statistics_.time_generators;
#ifdef COINUTILS_HAS_GLPK
  if (coin_glp_prob_) {
    glp_free(coin_glp_prob_);
    glp_mpl_free_wksp(coin_glp_tran_);
    glp_free_env();
  }
#endif
}

// ###########################################################################
// ###########################################################################

CbcSolver::CbcSolver()
  : callBack_(new CbcStopNow())
  , startTime_(CoinCpuTime())
{
  // Every other member's default is declared inline -- in the
  // CbcSolverOptions / CbcSolverPerRunState bases, or alongside the core
  // members in CbcSolver.hpp. Only the two fields that need a runtime
  // value are initialized here.
}

// ###########################################################################
// ###########################################################################

CbcSolver::CbcSolver(const OsiClpSolverInterface &solver)
  : CbcSolver()
{
  model_ = CbcModel(solver);
}

// ###########################################################################
// ###########################################################################

CbcSolver::CbcSolver(const CbcModel &solver)
  : CbcSolver()
{
  model_ = solver;
}

// ###########################################################################
// ###########################################################################

CbcSolver::~CbcSolver()
{
  // Reset model solver state to prevent issues during CbcModel destruction
  // after a full solve cycle (the solver may have been replaced/modified)
  if (model_.solver()) {
    model_.solver()->setWarmStart(nullptr);
  }
  for (int i = 0; i < numberUserFunctions_; i++)
    delete userFunction_[i];
  delete[] userFunction_;
  for (int i = 0; i < numberCutGenerators_; i++)
    delete cutGenerator_[i];
  delete[] cutGenerator_;
  delete[] statusUserFunction_;
  delete originalSolver_;
  delete userRowsSolver_;
  delete standaloneUserRowsSolver_;
  delete originalCoinModel_;
  delete callBack_;
  // Per-run allocations (babModel_, saveSolver_, the AMPL/priority arrays,
  // the knapsack and lotsizing arrays, statistics_'s arrays, GLPK state)
  // are released by ~CbcSolverPerRunState() -> freePerRunState().
}

// ###########################################################################
// ###########################################################################

// Copy constructor
CbcSolver::CbcSolver(const CbcSolver &rhs)
  : CbcSolverOptions(rhs)
  // CbcSolverPerRunState is default-constructed rather than copied: its
  // raw arrays are per-run and owned, so a copy starts from a clean slate
  // instead of aliasing (and eventually double-freeing) rhs's
  // allocations. The two clonable per-run members that the previous
  // hand-written copy constructor *did* propagate -- babModel_ and
  // saveSolver_ -- are deep-copied explicitly in the body below, so the
  // observable copy semantics are unchanged.
  , model_(rhs.model_)
  , numberUserFunctions_(rhs.numberUserFunctions_)
  , numberCutGenerators_(rhs.numberCutGenerators_)
  , callBack_(rhs.callBack_ ? rhs.callBack_->clone() : new CbcStopNow())
  , startTime_(CoinCpuTime())
  , noPrinting_(rhs.noPrinting_)
  , readMode_(rhs.readMode_)
{
  if (rhs.babModel_)
    babModel_ = new CbcModel(*rhs.babModel_);
  if (numberUserFunctions_ > 0) {
    userFunction_ = new CbcUser *[numberUserFunctions_];
    for (int i = 0; i < numberUserFunctions_; i++)
      userFunction_[i] = rhs.userFunction_[i]->clone();
  }
  parameters_ = rhs.parameters_;
  clpParameters_ = rhs.clpParameters_;
  if (numberCutGenerators_ > 0) {
    cutGenerator_ = new CglCutGenerator *[numberCutGenerators_];
    for (int i = 0; i < numberCutGenerators_; i++)
      cutGenerator_[i] = rhs.cutGenerator_[i]->clone();
  }
  if (rhs.originalSolver_) {
    OsiSolverInterface *temp = rhs.originalSolver_->clone();
    originalSolver_ = getClpSolver(temp);
    assert(originalSolver_);
  }
  if (rhs.originalCoinModel_)
    originalCoinModel_ = new CoinModel(*rhs.originalCoinModel_);
  if (rhs.saveSolver_)
    saveSolver_ = rhs.saveSolver_->clone();
}

// ###########################################################################
// ###########################################################################

// Assignment operator
CbcSolver &CbcSolver::operator=(const CbcSolver &rhs)
{
  if (this != &rhs) {
    // Clean up lifetime-owned state (the per-run state is released and
    // re-defaulted by resetPerRunState() below).
    for (int i = 0; i < numberUserFunctions_; i++)
      delete userFunction_[i];
    delete[] userFunction_;
    userFunction_ = nullptr;
    for (int i = 0; i < numberCutGenerators_; i++)
      delete cutGenerator_[i];
    delete[] cutGenerator_;
    cutGenerator_ = nullptr;
    delete[] statusUserFunction_;
    statusUserFunction_ = nullptr;
    delete originalSolver_;
    originalSolver_ = nullptr;
    delete userRowsSolver_;
    userRowsSolver_ = nullptr;
    delete standaloneUserRowsSolver_;
    standaloneUserRowsSolver_ = nullptr;
    delete originalCoinModel_;
    originalCoinModel_ = nullptr;
    delete callBack_;
    callBack_ = nullptr;

    // Free the per-run arrays and restore their declared defaults. The two
    // clonable per-run members are re-established from rhs afterwards, as
    // the previous hand-written operator= did.
    resetPerRunState();

    // Copy all user-settable options and cross-phase bookkeeping in one go.
    CbcSolverOptions::operator=(rhs);

    // Copy core state
    model_ = rhs.model_;
    numberUserFunctions_ = rhs.numberUserFunctions_;
    numberCutGenerators_ = rhs.numberCutGenerators_;
    startTime_ = rhs.startTime_;
    parameters_ = rhs.parameters_;
    clpParameters_ = rhs.clpParameters_;
    noPrinting_ = rhs.noPrinting_;
    readMode_ = rhs.readMode_;
    userFunction_ = new CbcUser *[numberUserFunctions_];
    for (int i = 0; i < numberUserFunctions_; i++)
      userFunction_[i] = rhs.userFunction_[i]->clone();
    if (numberCutGenerators_ > 0) {
      cutGenerator_ = new CglCutGenerator *[numberCutGenerators_];
      for (int i = 0; i < numberCutGenerators_; i++)
        cutGenerator_[i] = rhs.cutGenerator_[i]->clone();
    }
    callBack_ = rhs.callBack_ ? rhs.callBack_->clone() : new CbcStopNow();
    if (rhs.originalSolver_) {
      OsiSolverInterface *temp = rhs.originalSolver_->clone();
      originalSolver_ = getClpSolver(temp);
      assert(originalSolver_);
    }
    if (rhs.originalCoinModel_)
      originalCoinModel_ = new CoinModel(*rhs.originalCoinModel_);
    babModel_ = rhs.babModel_ ? new CbcModel(*rhs.babModel_) : nullptr;
    saveSolver_ = rhs.saveSolver_ ? rhs.saveSolver_->clone() : nullptr;
  }
  return *this;
}

// ###########################################################################
// ###########################################################################

// Get int value
int CbcSolver::intValue(int code)
{
  return parameters_[code]->intVal();
}

// ###########################################################################
// ###########################################################################

// Set int value
void CbcSolver::setIntValue(int code, int value)
{
  if (!parameters_[code]->setVal(value))
    parameters_[code]->markCoverageTuningOverride();
}

// ###########################################################################
// ###########################################################################

// Get double value
double CbcSolver::doubleValue(int code)
{
  return parameters_[code]->dblVal();
}

// ###########################################################################
// ###########################################################################

// Set double value
void CbcSolver::setDoubleValue(int code, double value)
{
  if (!parameters_[code]->setVal(value))
    parameters_[code]->markCoverageTuningOverride();
}

// ###########################################################################
// ###########################################################################

// User function (NULL if no match)
CbcUser *CbcSolver::userFunction(const char *name) const
{
  int i;
  for (i = 0; i < numberUserFunctions_; i++) {
    if (!strcmp(name, userFunction_[i]->name().c_str()))
      break;
  }
  if (i < numberUserFunctions_)
    return userFunction_[i];
  else
    return NULL;
}

// ###########################################################################
// ###########################################################################

// Add user function
void CbcSolver::addUserFunction(CbcUser *function)
{
  CbcUser **temp = new CbcUser *[numberUserFunctions_ + 1];
  int i;
  for (i = 0; i < numberUserFunctions_; i++)
    temp[i] = userFunction_[i];
  delete[] userFunction_;
  userFunction_ = temp;
  userFunction_[numberUserFunctions_++] = function->clone();
  delete[] statusUserFunction_;
  statusUserFunction_ = NULL;
}

// ###########################################################################
// ###########################################################################

// Set user call back
void CbcSolver::setUserCallBack(CbcStopNow *function)
{
  delete callBack_;
  callBack_ = function->clone();
}

// ###########################################################################
// ###########################################################################

// Copy of model on initial load (will contain output solutions)
void CbcSolver::setOriginalSolver(OsiClpSolverInterface *originalSolver)
{
  delete originalSolver_;
  OsiSolverInterface *temp = originalSolver->clone();
  originalSolver_ = getClpSolver(temp);
  assert(originalSolver_);
}

// ###########################################################################
// ###########################################################################

// Copy of model on initial load
void CbcSolver::setOriginalCoinModel(CoinModel *originalCoinModel)
{
  delete originalCoinModel_;
  originalCoinModel_ = new CoinModel(*originalCoinModel);
}

// ###########################################################################
// ###########################################################################

// Add cut generator
void CbcSolver::addCutGenerator(CglCutGenerator *generator)
{
  CglCutGenerator **temp = new CglCutGenerator *[numberCutGenerators_ + 1];
  int i;
  for (i = 0; i < numberCutGenerators_; i++)
    temp[i] = cutGenerator_[i];
  delete[] cutGenerator_;
  cutGenerator_ = temp;
  cutGenerator_[numberCutGenerators_++] = generator->clone();
}

// ###########################################################################
// ###########################################################################

void CbcSolver::resetRunState()
{
  // Free the per-run allocations and restore every per-run field to its
  // declared default.
  resetPerRunState();

  // Restore every user-settable option and cross-phase bookkeeping field
  // to its declared default. The defaults live at the declarations in
  // CbcSolverOptions, so there is no second copy of them to keep in sync
  // with the constructor.
  CbcSolverOptions::operator=(CbcSolverOptions());
}
void CbcSolver::printParamChanges()
{
  if (paramChanges_.empty())
    return;
  // This writes directly to stdout via fprintf, bypassing the message
  // handler's own log-level filtering entirely -- so it must explicitly
  // check the current log level itself, otherwise the "Non-default
  // parameters" banner (and every individual change, including the very
  // "logLevel N -> 0" entry that requested silence) would always print
  // regardless of how quiet the caller asked to be.
  if (model_.messageHandler()->logLevel() < 1) {
    paramChanges_.clear();
    return;
  }
  const bool u8 = CbcOutput::useUtf8();
  const char *arrow = u8 ? " \xe2\x86\x92 " : " -> ";
  FILE *fp = stdout;
  fprintf(fp, "\n%s\n\n",
    CoinTable::phaseStart("Non-default parameters", u8).c_str());
  for (const auto &msg : paramChanges_) {
    std::string name, oldVal, newVal;
    size_t p1 = msg.find("Option for ");
    size_t p2 = msg.find(" changed from ");
    size_t p3 = msg.find(" to ");
    if (p1 != std::string::npos && p2 != std::string::npos && p3 != std::string::npos) {
      name = msg.substr(p1 + 11, p2 - (p1 + 11));
      oldVal = msg.substr(p2 + 14, p3 - (p2 + 14));
      newVal = msg.substr(p3 + 4);
    } else {
      p2 = msg.find(" was changed from ");
      p3 = (p2 != std::string::npos) ? msg.find(" to ", p2 + 18) : std::string::npos;
      if (p2 != std::string::npos && p3 != std::string::npos) {
        name = msg.substr(0, p2);
        oldVal = msg.substr(p2 + 18, p3 - (p2 + 18));
        newVal = msg.substr(p3 + 4);
      }
    }
    while (!newVal.empty() && (newVal.back() == '\n' || newVal.back() == ' '))
      newVal.pop_back();
    if (!name.empty())
      fprintf(fp, "  %s  %s%s%s\n", name.c_str(), oldVal.c_str(), arrow, newVal.c_str());
    else
      fprintf(fp, "  %s", msg.c_str());
  }
  paramChanges_.clear();
}

// ###########################################################################
// ###########################################################################

void CbcSolver::initialize()
{
#if defined(HAVE_SIGNAL_H) && defined(HAVE_EXECINFO_H)
  signal(SIGSEGV, CbcCrashHandler);
  signal(SIGABRT, CbcCrashHandler);
  signal(SIGFPE, CbcCrashHandler);
#endif

  ClpParameters &clpParameters = parameters_.clpParameters();

#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *origSolver = getClpSolver(model_.solver());
#elif CBC_OTHER_SOLVER == 1
  OsiCpxSolverInterface *origSolver = dynamic_cast< OsiCpxSolverInterface * >(model_.solver());
  OsiClpSolverInterface dummySolver;
  ClpSimplex *lpSolver = dummySolver.getModelPtr();
  OsiCpxSolverInterface *clpSolver = origSolver;
#endif
  assert(origSolver);
  CoinMessageHandler *generalMessageHandler = origSolver->messageHandler();
  generalMessageHandler->setPrefix(false);
#ifndef CBC_OTHER_SOLVER
  OsiSolverInterface *solver = model_.solver();
  OsiClpSolverInterface *clpSolver = getClpSolver(solver);
  ClpSimplex *lpSolver = clpSolver->getModelPtr();
  lpSolver->setPerturbation(50);
  lpSolver->messageHandler()->setPrefix(false);
  clpParameters.setModel(lpSolver);
#endif
  int doIdiot = -1;
  int outputFormat = 2;
  int substitution = 3;
  int dualize = 3;
  int preSolve = 5;
  int doSprint = -1;
  int testOsiParameters = -1;
  clpParameters[ClpParam::DUALBOUND]->setVal(lpSolver->dualBoundIsDefault()
      ? CoinParam::autoDblValue()
      : lpSolver->dualBound());
  clpParameters[ClpParam::DUALTOLERANCE]->setVal(lpSolver->dualTolerance());
  clpParameters[ClpParam::IDIOT]->setVal(doIdiot);
  clpParameters[ClpParam::PRESOLVETOLERANCE]->setVal(1.0e-8);
  clpParameters[ClpParam::MAXFACTOR]->setVal(lpSolver->factorizationFrequencyIsDefault()
      ? CoinParam::autoIntValue()
      : lpSolver->factorizationFrequency());
  clpParameters[ClpParam::MAXITERATION]->setVal(lpSolver->maximumIterations());
  clpParameters[ClpParam::PRESOLVEPASS]->setVal(preSolve);
  clpParameters[ClpParam::PERTVALUE]->setVal(lpSolver->perturbation());
  clpParameters[ClpParam::PRIMALTOLERANCE]->setVal(lpSolver->primalTolerance());
  clpParameters[ClpParam::PRIMALWEIGHT]->setVal(lpSolver->infeasibilityCost());
  clpParameters[ClpParam::SPRINT]->setVal(doSprint);
  clpParameters[ClpParam::SUBSTITUTION]->setVal(substitution);
  clpParameters[ClpParam::DUALIZE]->setVal(
    dualize == 3 ? CoinParam::autoIntValue() : dualize);
  parameters_[CbcParam::OUTPUTFORMAT]->setVal(outputFormat);
  parameters_[CbcParam::LOGLEVEL]->setVal(1);
  parameters_[CbcParam::LPLOGLEVEL]->setVal(1);
  clpParameters[ClpParam::LOGLEVEL]->setType(CoinParam::paramInt);
  clpSolver->messageHandler()->setLogLevel(1);
  lpSolver->setLogLevel(1);
  parameters_[CbcParam::TIMELIMIT]->setVal(1.0e8);
  parameters_[CbcParam::TESTOSI]->setVal(testOsiParameters);
  parameters_[CbcParam::FPUMPTUNE]->setVal(1003);
  initialPumpTune_ = 1003;
  initialPumpTune = 1003; // keep file-scope global in sync
#ifdef CBC_THREAD
  parameters_[CbcParam::THREADS]->setVal(0);
#endif
  parameters_[CbcParam::CLIQUECUTS]->setVal("root");
  parameters_[CbcParam::ODDWHEELCUTS]->setVal("ifmove");
  parameters_[CbcParam::IMPLIEDCLIQUECUTS]->setVal("ifmove");
  parameters_[CbcParam::CLQSTRENGTHENING]->setVal("both");
  parameters_[CbcParam::USECGRAPH]->setVal("on");
  parameters_[CbcParam::AGGREGATEMIXED]->setVal(1);
  parameters_[CbcParam::BKPIVOTINGSTRATEGY]->setVal(3);
  parameters_[CbcParam::BKMAXCALLS]->setVal(1000);
  parameters_[CbcParam::BKCLQEXTMETHOD]->setVal(4);
  parameters_[CbcParam::ODDWEXTMETHOD]->setVal(2);
  parameters_[CbcParam::PREPROCESS]->setVal("sos");
  parameters_[CbcParam::MIPOPTIONS]->setVal(1057);
  parameters_[CbcParam::MOREMIPOPTIONS]->setVal(-1);
  parameters_[CbcParam::MAXHOTITS]->setVal(100);
  parameters_[CbcParam::CUTSTRATEGY]->setVal("on");
  parameters_[CbcParam::HEURISTICSTRATEGY]->setVal("on");
  parameters_[CbcParam::NODESTRATEGY]->setVal("fewest");
  parameters_[CbcParam::GOMORYCUTS]->setVal("ifmove");
  parameters_[CbcParam::PROBINGCUTS]->setVal("ifmove");
  parameters_[CbcParam::KNAPSACKCUTS]->setVal("ifmove");
  parameters_[CbcParam::ZEROHALFCUTS]->setVal("ifmove");
  parameters_[CbcParam::REDSPLITCUTS]->setVal("off");
  // RedSplit2/GMI/LandP are expensive at root but were being left entirely
  // off by default. Enabled at "root" here now that CbcCutGenerator has a
  // boundStallAware() gate (see installCutGenerators()/CbcModel::serialCuts())
  // that, combined with the on-by-default adaptive root cut-generator skip,
  // throttles them once root progress stalls -- a 2026-09 fixture-replay
  // sweep (periodic-cuts-bench, see BENCHMARKING-CUT-GENERATORS.md) found
  // this recovers ~99.9-100% of each generator's root bound-improvement
  // value at 21-41% less time versus firing every pass.
  parameters_[CbcParam::REDSPLIT2CUTS]->setVal("root");
  parameters_[CbcParam::GMICUTS]->setVal("root");
  parameters_[CbcParam::MIRCUTS]->setVal("ifmove");
  parameters_[CbcParam::FLOWCUTS]->setVal("ifmove");
  parameters_[CbcParam::TWOMIRCUTS]->setVal("ifmove");
  parameters_[CbcParam::LANDPCUTS]->setVal("root");
  parameters_[CbcParam::RESIDCAPCUTS]->setVal("off");
  parameters_[CbcParam::ROUNDING]->setVal("on");
  // not setVal: the feasibility pump may be switched off automatically
  // (e.g. by SppGrasp) unless the user asked for it
  parameters_[CbcParam::FPUMP]->setModeValAuto(parameters_[CbcParam::FPUMP]->kwdToMode("on"));
  parameters_[CbcParam::GREEDY]->setVal("on");
  parameters_[CbcParam::DIVINGC]->setVal("on");
  parameters_[CbcParam::RINS]->setVal("on");
  parameters_[CbcParam::COMBINE]->setVal("off");
  parameters_[CbcParam::CROSSOVER]->setVal("off");
#ifdef CBC_HAS_NAUTY
#ifndef CBC_LIGHTWEIGHT_NAUTY
  parameters_[CbcParam::ORBITAL]->setVal("on");
#else
  parameters_[CbcParam::ORBITAL]->setVal("lightweight");
#endif
#endif
  parameters_[CbcParam::PIVOTANDFIX]->setVal("off");
  parameters_[CbcParam::RANDROUND]->setVal("off");
  parameters_[CbcParam::NAIVE]->setVal("off");
  parameters_[CbcParam::DINS]->setVal("off");
  parameters_[CbcParam::RENS]->setVal("off");
  parameters_[CbcParam::LOCALTREE]->setVal("off");
  parameters_[CbcParam::BRANCHPRIORITY]->setVal("off");
  parameters_[CbcParam::FEASIBILITYJUMP]->setVal("on");

  model_.messageHandler()->setLogLevel(1);
  model_.setNumberBeforeTrust(10);
  parameters_[CbcParam::NUMBERBEFORE]->setVal(10);
  parameters_[CbcParam::MAXNODES]->setVal(model_.getMaximumNodes());
  model_.setNumberStrong(5);
  parameters_[CbcParam::STRONGBRANCHING]->setVal(model_.numberStrong());
  parameters_[CbcParam::INFEASIBILITYWEIGHT]->setVal(
    model_.getDblParam(CbcModel::CbcInfeasibilityWeight));
  parameters_[CbcParam::INTEGERTOLERANCE]->setVal(
    model_.getDblParam(CbcModel::CbcIntegerTolerance));
  parameters_[CbcParam::INCREMENT]->setVal(
    model_.getDblParam(CbcModel::CbcCutoffIncrement));
}

// ###########################################################################
// ###########################################################################

// argc/argv overload of run()
int CbcSolver::run(int argc, const char *argv[],
  int callBack(CbcModel *currentSolver, int whereFrom),
  ampl_info *info)
{
  std::deque< std::string > inputQueue;
  CoinParamUtils::formInputQueue(inputQueue, "cbc", argc,
    const_cast< char ** >(argv));
  return run(inputQueue, callBack, info);
}

// ###########################################################################
// ###########################################################################

int CbcSolver::solve(const std::string &filename)
{
  // Ensure the model has a solver attached
  if (!model_.solver()) {
    OsiSolverInterface *s = new OsiClpSolverInterface();
    model_.assignSolver(s);
  }
  initialize();
  std::deque< std::string > q;
  q.push_back(filename);
  q.push_back("-solve");
  q.push_back("-quit");
  return run(q);
}

// ###########################################################################
// ###########################################################################

int CbcSolver::importModel(const std::string &filename)
{
  if (!model_.solver()) {
    OsiSolverInterface *s = new OsiClpSolverInterface();
    model_.assignSolver(s);
  }
  initialize();
  std::deque< std::string > q;
  q.push_back(filename);
  q.push_back("-quit");
  return run(q);
}

// ###########################################################################
// ###########################################################################

int CbcSolver::solveLp(const std::string &method)
{
  OsiSolverInterface *solver = model_.solver();
  if (!solver)
    return 1;
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver);
  if (!clpSolver)
    return 1;
  ClpSimplex *lpSolver = clpSolver->getModelPtr();

  if (method == "primal" || method == "primalsimplex") {
    solver->setHintParam(OsiDoDualInInitial, false, OsiHintDo);
    solver->initialSolve();
  } else if (method == "barrier") {
    ClpSolve solveOptions;
    solveOptions.setSolveType(ClpSolve::useBarrier);
    solveOptions.setPresolveType(ClpSolve::presolveOn);
    lpSolver->initialSolve(solveOptions);
  } else {
    // dual (default)
    solver->setHintParam(OsiDoDualInInitial, true, OsiHintDo);
    solver->initialSolve();
  }
  return lpSolver->status();
}

// ###########################################################################
// ###########################################################################

int CbcSolver::status() const
{
  return model_.status();
}

double CbcSolver::objectiveValue() const
{
  double obj = model_.getObjValue();
  // If no MIP solve was done, get the LP objective from the solver
  if (obj >= 1.0e50 && model_.solver())
    obj = model_.solver()->getObjValue();
  return obj;
}

double CbcSolver::bestBound() const
{
  return model_.getBestPossibleObjValue();
}

const double *CbcSolver::bestSolution() const
{
  return model_.bestSolution();
}

int CbcSolver::numCols() const
{
  return model_.solver() ? model_.solver()->getNumCols() : 0;
}

int CbcSolver::nodeCount() const
{
  return model_.getNodeCount();
}

int CbcSolver::iterationCount() const
{
  return model_.getIterationCount();
}

bool CbcSolver::hasSolution() const
{
  return model_.bestSolution() != nullptr;
}

// ###########################################################################
// ###########################################################################

// Extracted from CbcSolver::run() — the `case CbcParam::IMPORT:` block.
// Reads an MPS/LP/GMPL/AMPL file named in inputQueue into model_'s solver
// (via readMps/readLp/GLPK MathProg, as appropriate), resets branching
// input (priorities/pseudocosts/SOS/etc.) unless a user function already
// supplied it, and updates row/column names and time1/totalTime on success.
bool CbcSolver::importModel(std::deque< std::string > &inputQueue,
  OsiClpSolverInterface *clpSolver, ClpSimplex *lpSolver,
  double &time1, double &totalTime, bool implicitImport)
{
  delete standaloneUserRowsSolver_;
  standaloneUserRowsSolver_ = nullptr;
  standaloneSppAttempted_ = false;
  standaloneSppColumns_ = -1;
  CbcParameters &parameters = parameters_;
  ClpParameters &clpParameters = parameters.clpParameters();
  std::ostringstream buffer;
  std::string fileName, message;
  FILE *fp;

  CbcParam *cbcParam = parameters[CbcParam::IMPORT];
  cbcParam->readValue(inputQueue, fileName, &message);
  const std::string typedName = fileName;
  bool canOpen = false;
  CoinParamUtils::processFile(fileName,
    parameters[CbcParam::DIRECTORY]->dirName());
  if (fileName == "") {
    fileName = parameters[CbcParam::IMPORTFILE]->fileName();
  } else {
    parameters[CbcParam::IMPORTFILE]->setFileName(fileName);
  }
  // See if gmpl file
  int gmpl = 0;
  std::string gmplData;
  if (fileName == "-") {
    canOpen = true;
  } else if (fileName == "-lp") {
    canOpen = true;
    fileName = "-";
    gmpl = -1;
  } else {
    const char *c_name = fileName.c_str();
    size_t length = strlen(c_name);
    if ((length > 3 && !strncmp(c_name + length - 3, ".lp", 3)) || (length > 6 && !strncmp(c_name + length - 6, ".lp.gz", 6)) || (length > 7 && !strncmp(c_name + length - 7, ".lp.bz2", 7))) {
      gmpl = -1;
    }
    length = fileName.size();
    size_t percent = fileName.find('%');
    if (percent < length && percent > 0) {
#ifdef COINUTILS_HAS_GLPK
      // model%data: processFile() above put the directory in front of the
      // model file only
      gmplData = fileName.substr(percent + 1);
      fileName = fileName.substr(0, percent);
      if (!gmplData.empty())
        CoinParamUtils::processFile(gmplData,
          parameters[CbcParam::DIRECTORY]->dirName());
      gmpl = gmplData.empty() ? 1 : 2;
      printf("GMPL model file %s and data file %s\n",
        fileName.c_str(), gmplData.c_str());
#else
      printf("Cbc was not built with GMPL support. Exiting.\n");
      abort();
#endif
    }
    if (fileCoinReadable(fileName)) {
      canOpen = true;
      if (gmpl == 2) {
        fp = fopen(gmplData.c_str(), "r");
        if (fp) {
          fclose(fp);
        } else {
          buffer.str("");
          buffer << "Unable to open file " << gmplData.c_str();
          printGeneralMessage(model_, buffer.str());
          return false;
        }
      }
    } else {
      buffer.str("");
      buffer << "Unable to open file " << fileName.c_str();
      // A word without '-' first on the command line is taken as a file
      // name. If it is really a parameter or an action, say so.
      if (implicitImport && !typedName.empty()) {
        const std::string error = keywordWithoutDash(typedName, parameters);
        if (!error.empty())
          buffer << std::endl
                 << error;
      }
      printGeneralMessage(model_, buffer.str());
      return false;
    }
  }
  int status;
#ifndef CBC_OTHER_SOLVER
  lpSolver = clpSolver->getModelPtr();
  CbcImportHandler importHandler;
  bool origDefault;
  CoinMessageHandler *origLpHandler = lpSolver->pushMessageHandler(
    &importHandler, origDefault);
  if (!gmpl) {
    status = clpSolver->readMps(fileName.c_str(), keepImportNames_ != 0,
      allowImportErrors_ != 0);
  } else if (gmpl > 0) {
#if defined(CLP_HAS_GLPK) && defined(COINUTILS_HAS_GLPK)
    status = lpSolver->readGMPL(
      fileName.c_str(), (gmpl == 2) ? gmplData.c_str() : NULL,
      keepImportNames_ != 0, &coin_glp_tran_, &coin_glp_prob_);
#else
    printGeneralMessage(model_, "Clp was not built with GMPL support");
    status = -1;
#endif
  } else {
#ifdef KILL_ZERO_READLP
    status = clpSolver->readLp(fileName.c_str(),
      lpSolver->getSmallElementValue());
#else
    status = clpSolver->readLp(fileName.c_str(), 1.0e-12);
#endif
  }
  lpSolver->popMessageHandler(origLpHandler, origDefault);
#else
  status = clpSolver->readMps(fileName.c_str(), "");
  CbcImportHandler importHandler;
#endif
  if (!status || (status > 0 && allowImportErrors_)) {
    // Only now, so that a file that can't be opened leaves the current model
    // with its SOS sets and priorities
    forgetModelData();
#ifndef CBC_OTHER_SOLVER
    if (keepImportNames_) {
      lengthName_ = lpSolver->lengthNames();
      rowNames_ = *(lpSolver->rowNames());
      columnNames_ = *(lpSolver->columnNames());
    } else {
      lengthName_ = 0;
    }
    double objScale = clpParameters[ClpParam::OBJSCALE2]->dblVal();
    if (objScale != 1.0) {
      int iColumn;
      int numberColumns = lpSolver->numberColumns();
      double *dualColumnSolution = lpSolver->dualColumnSolution();
      ClpObjective *obj = lpSolver->objectiveAsObject();
      assert(dynamic_cast< ClpLinearObjective * >(obj));
      double offset;
      double *objective = obj->gradient(NULL, NULL, offset, true);
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        dualColumnSolution[iColumn] *= objScale;
        objective[iColumn] *= objScale;
      }
      int iRow;
      int numberRows = lpSolver->numberRows();
      double *dualRowSolution = lpSolver->dualRowSolution();
      for (iRow = 0; iRow < numberRows; iRow++)
        dualRowSolution[iRow] *= objScale;
      lpSolver->setObjectiveOffset(objScale * lpSolver->objectiveOffset());
    }
    goodModel_ = true;
    forgetPreviousSolve();
    CbcOutput::printProblemSummary(model_, *clpSolver, &importHandler);
    lpSolver->createStatus();
    // See if sos
    if (clpSolver->numberSOS()) {
      numberSOS_ = clpSolver->numberSOS();
      const CoinSet *setInfo = clpSolver->setInfo();
      sosStart_ = reinterpret_cast< int * >(
        malloc((numberSOS_ + 1) * sizeof(int)));
      sosType_ = reinterpret_cast< char * >(
        malloc(numberSOS_ * sizeof(char)));
      const double *lower = clpSolver->getColLower();
      const double *upper = clpSolver->getColUpper();
      int i;
      int nTotal = 0;
      sosStart_[0] = 0;
      for (i = 0; i < numberSOS_; i++) {
        int type = setInfo[i].setType();
        int n = setInfo[i].numberEntries();
        sosType_[i] = static_cast< char >(type);
        nTotal += n;
        sosStart_[i + 1] = nTotal;
      }
      sosIndices_ = reinterpret_cast< int * >(malloc(nTotal * sizeof(int)));
      sosReference_ = reinterpret_cast< double * >(
        malloc(nTotal * sizeof(double)));
      for (i = 0; i < numberSOS_; i++) {
        int n = setInfo[i].numberEntries();
        const int *which = setInfo[i].which();
        const double *weights = setInfo[i].weights();
        int base = sosStart_[i];
        for (int j = 0; j < n; j++) {
          int k = which[j];
          if (upper[k] > 1.0e15)
            clpSolver->setColUpper(k, 1.0e15);
          if (lower[k] < -1.0e15)
            clpSolver->setColLower(k, -1.0e15);
          sosIndices_[j + base] = k;
          sosReference_[j + base] = weights ? weights[j] : static_cast< double >(j);
        }
      }
    }
    // make sure integer; also deal with semi-continuous
    int numberColumns = lpSolver->numberColumns();
    int i;
    for (i = 0; i < numberColumns; i++) {
      if (clpSolver->integerType(i) > 2)
        break;
      if (lpSolver->isInteger(i))
        clpSolver->setInteger(i);
    }
    if (i < numberColumns) {
      clpSolver->setSpecialOptions(clpSolver->specialOptions() | 8388608);
      int iStart = i;
      for (i = iStart; i < numberColumns; i++) {
        if (clpSolver->integerType(i) > 2)
          numberLotSizing_++;
      }
      typedef struct {
        double low;
        double high;
        int column;
      } lotStruct;
      lotsize_ = reinterpret_cast< LotStruct * >(new lotStruct[numberLotSizing_]);
      numberLotSizing_ = 0;
      const double *lower = clpSolver->getColLower();
      const double *upper = clpSolver->getColUpper();
      for (i = iStart; i < numberColumns; i++) {
        if (clpSolver->integerType(i) > 2) {
          int iType = clpSolver->integerType(i) - 3;
          if (!iType)
            clpSolver->setContinuous(i);
          else
            clpSolver->setInteger(i);
          lotsize_[numberLotSizing_].column = i;
          lotsize_[numberLotSizing_].high = upper[i];
          if (lower[i]) {
            lotsize_[numberLotSizing_++].low = lower[i];
            clpSolver->setColLower(i, 0.0);
          } else {
            lotsize_[numberLotSizing_++].low = 1.0;
          }
        }
      }
    }
#else
    lengthName_ = 0;
    goodModel_ = true;
    forgetPreviousSolve();
    CbcOutput::printProblemSummary(model_, *model_.solver());
#endif
    double time2 = CoinCpuTime();
    totalTime += time2 - time1;
    time1 = time2;
    // Go to canned file if just input file
    if (inputQueue.empty()) {
      char *find = const_cast< char * >(strstr(fileName.c_str(), ".mps"));
      if (find && find[4] == '\0') {
        find[1] = 'p';
        find[2] = 'a';
        find[3] = 'r';
        std::ifstream ifs(fileName.c_str());
        if (ifs.is_open()) {
          while (!inputQueue.empty()) {
            inputQueue.pop_front();
          }
          CoinParamUtils::readFromStream(inputQueue, ifs);
        }
      }
    }
  } else {
    // errors — model did not load. The read may have changed the current
    // model already: OsiClpSolverInterface::readMps() drops its integer
    // variables and SOS sets before it reads. So it isn't the model the user
    // gave any more.
    goodModel_ = false;
    FILE *fpErr = model_.messageHandler()->filePointer();
    if (!fpErr)
      fpErr = stdout;
    const bool u8 = CbcOutput::useUtf8();
    const char *x = u8 ? "✗" : "X";
    fprintf(fpErr, "\n%s\n\n", CoinTable::phaseStart("Problem loading", u8).c_str());
    CbcOutput::printImportErrors(fpErr, importHandler);
    fprintf(fpErr, "\n%s Problem loading failed — %d error(s)\n",
      x, status);
    fflush(fpErr);
  }
  return goodModel_;
}

// ###########################################################################
// ###########################################################################

// ###########################################################################
// ###########################################################################

// TODO Should we replace with the STL version

// ###########################################################################
// ###########################################################################

// Extracted from CbcSolver::run() — preprocessing block (lines 7084–8351).
// Return: 0 = ok, 1 = break BAB, 3 = return from run().

int CbcSolver::preprocess(
  CglPreProcess &process,
  OsiClpSolverInterface *&clpSolver, ClpSimplex *&lpSolver,
  OsiClpSolverInterface *originalSolver,
  CbcSolverStatistics &statistics,
  int &returnCode,
  int callBack(CbcModel *currentSolver, int whereFrom),
  ampl_info *info,
  // BAB-local variables
  int &truncateColumns, int &truncateRows,
  bool &redoSOS, double *&truncatedRhsLower, double *&truncatedRhsUpper,
  int *&newPriorities, bool &integersOK, int numberOriginalColumns,
  CbcPreprocHandler *&preprocHandler, double &preprocStart)
{
  std::ostringstream buffer;
  CbcModel &model = model_;
  typedef struct {
    double low;
    double high;
    int column;
  } lotStruct;
  lotStruct *&lotsize = reinterpret_cast< lotStruct *& >(lotsize_);
  typedef struct {
    lotStruct *lotsize;
    int numberLotSizing;
  } lotStruct2;
  lotStruct2 passSCtopreprocess;

  saveSolver_ = babModel_->solver()->clone();
  /* Do not try and produce equality cliques and
                     do up to 10 passes */
  OsiSolverInterface *solver2;
  {
    // Tell solver we are in Branch and Cut
    saveSolver_->setHintParam(OsiDoInBranchAndCut, true,
      OsiHintDo);
    // Default set of cut generators
    CglProbing generator1;
    generator1.setUsingObjective(1);
    generator1.setMaxPass(1);
    generator1.setMaxPassRoot(1);
    generator1.setMaxProbeRoot(
      std::min(3000, saveSolver_->getNumCols()));
    generator1.setMaxElements(100);
    generator1.setMaxElementsRoot(200);
    generator1.setMaxLookRoot(50);
    if (saveSolver_->getNumCols() > 3000)
      generator1.setMaxProbeRoot(123);
    generator1.setRowCuts(3);
    // switch off duplicate columns if we have a solution
    if (model_.bestSolution() /*||debugValues_*/)
      tunePreProcess_ |= 4096;
    // take off top
    int tune2 = tunePreProcess_ % 10000;
    if ((tune2 & (1 | 512)) != 0) {
      // heavy probing
      generator1.setMaxPassRoot(2);
#ifndef CBC_EXPERIMENT_JJF
      generator1.setMaxElements(1000);
#else
      if ((tune2 & 512) != 0)
        generator1.setMaxElementsRoot(saveSolver_->getNumCols());
      else
        generator1.setMaxElements(1000);
#endif
      generator1.setMaxProbeRoot(saveSolver_->getNumCols());
      if ((tune2 & 512) != 0)
        generator1.setMaxLookRoot(std::min(saveSolver_->getNumCols(), 1000));
      else
        generator1.setMaxLookRoot(std::min(saveSolver_->getNumCols(), 400));
    }
    if ((babModel_->specialOptions() & 65536) != 0)
      process.setOptions(1);
    // Add in generators
    if ((model_.moreSpecialOptions() & 65536) == 0)
      process.addCutGenerator(&generator1);
    int translate[] = { 9999, 0, 0, -3, 2, 3, -2, 9999, 4, 5, 0, -2 };
    process.passInMessageHandler(babModel_->messageHandler());
    // process.messageHandler()->setLogLevel(babModel_->logLevel());
    if (info && info->numberSos && doSOS_ && statusUserFunction_[0]) {
      // SOS
      numberSOS_ = info->numberSos;
      sosStart_ = info->sosStart;
      sosIndices_ = info->sosIndices;
    }
    if (numberSOS_ && doSOS_) {
      // SOS
      int numberColumns = saveSolver_->getNumCols();
      char *prohibited = new char[numberColumns];
      memset(prohibited, 0, numberColumns);
      // worth looking to see if any members can be made integer

      int numberRows = saveSolver_->getNumRows();
      const CoinPackedMatrix *matrixByCol = saveSolver_->getMatrixByCol();
      const double *element = matrixByCol->getElements();
      const int *row = matrixByCol->getIndices();
      const CoinBigIndex *columnStart = matrixByCol->getVectorStarts();
      const int *columnLength = matrixByCol->getVectorLengths();
      const double *columnLower = saveSolver_->getColLower();
      const double *columnUpper = saveSolver_->getColUpper();
      const double *rowLower = saveSolver_->getRowLower();
      const double *rowUpper = saveSolver_->getRowUpper();
      double *sameElement = new double[numberRows];
      int *rowCount = new int[2 * numberRows];
      int *rowUsed = rowCount + numberRows;
      memset(sameElement, 0, numberRows * sizeof(double));
      memset(rowCount, 0, numberRows * sizeof(int));
      int numberInteresting1 = 0;
      int numberInteresting2 = 0;
      int numberChanged = 0;
      for (int iSet = 0; iSet < numberSOS_; iSet++) {
        if (sosType_[iSet] != 1) {
          for (int i = sosStart_[iSet]; i < sosStart_[iSet + 1];
            i++) {
            numberInteresting2++;
            int iColumn = sosIndices_[i];
            prohibited[iColumn] = 1;
          }
        } else {
          int nUsed = 0;
          for (int i = sosStart_[iSet]; i < sosStart_[iSet + 1];
            i++) {
            int iColumn = sosIndices_[i];
            for (CoinBigIndex j = columnStart[iColumn];
              j < columnStart[iColumn] + columnLength[iColumn];
              j++) {
              int iRow = row[j];
              double el = element[j];
              if (rowCount[iRow]) {
                if (el != sameElement[iRow])
                  sameElement[iRow] = 0.0;
              } else {
                sameElement[iRow] = el;
                rowUsed[nUsed++] = iRow;
              }
              rowCount[iRow]++;
            }
          }
          int nInSet = sosStart_[iSet + 1] - sosStart_[iSet];
          double nonzeroValue = COIN_DBL_MAX;
          for (int iUsed = 0; iUsed < nUsed; iUsed++) {
            int iRow = rowUsed[iUsed];
            if (rowCount[iRow] == nInSet && sameElement[iRow] && rowLower[iRow] == rowUpper[iRow]) {
              // all entries must be 0.0 or xx
              nonzeroValue = rowLower[iRow] / sameElement[iRow];
            }
            rowCount[iRow] = 0;
            sameElement[iRow] = 0.0;
          }
          if (nonzeroValue != COIN_DBL_MAX) {
            // could do scaling otherwise
            if (fabs(nonzeroValue - 1.0) < 1.0e-8) {
              for (int i = sosStart_[iSet]; i < sosStart_[iSet + 1];
                i++) {
                int iColumn = sosIndices_[i];
                if (columnUpper[iColumn] < 0.0 || columnLower[iColumn] > 1.0) {
                  printf("sos says infeasible\n");
                }
                if (!saveSolver_->isInteger(iColumn)) {
                  numberChanged++;
                  saveSolver_->setInteger(iColumn);
                }
                if (columnUpper[iColumn] < 1.0)
                  saveSolver_->setColUpper(iColumn, 0.0);
                else
                  saveSolver_->setColUpper(iColumn, 1.0);
                if (columnLower[iColumn] > 0.0)
                  saveSolver_->setColLower(iColumn, 1.0);
                else
                  saveSolver_->setColLower(iColumn, 0.0);
#ifndef DO_LESS_PROHIBITED
                prohibited[iColumn] = 1;
#endif
              }
            } else {
              for (int i = sosStart_[iSet]; i < sosStart_[iSet + 1];
                i++) {
                int iColumn = sosIndices_[i];
#ifndef DO_LESS_PROHIBITED
                prohibited[iColumn] = 1;
#endif
              }
            }
          } else {
            for (int i = sosStart_[iSet]; i < sosStart_[iSet + 1];
              i++) {
              int iColumn = sosIndices_[i];
              if (!saveSolver_->isInteger(iColumn))
                numberInteresting1++;
#ifdef DO_LESS_PROHIBITED
              if (!saveSolver_->isInteger(iColumn))
#endif
                prohibited[iColumn] = 1;
            }
          }
        }
      }
      // SOS info shown in Problem loading section; skip redundant message here.
      delete[] sameElement;
      delete[] rowCount;
      process.passInProhibited(prohibited, numberColumns);
      delete[] prohibited;
    }
    if (0) {

      // Special integers
      int numberColumns = saveSolver_->getNumCols();
      char *prohibited = new char[numberColumns];
      memset(prohibited, 0, numberColumns);
      const CoinPackedMatrix *matrix = saveSolver_->getMatrixByCol();
      const int *columnLength = matrix->getVectorLengths();
      int numberProhibited = 0;
      for (int iColumn = numberColumns - 1; iColumn >= 0;
        iColumn--) {
        if (!saveSolver_->isInteger(iColumn) || columnLength[iColumn] > 1)
          break;
        numberProhibited++;
        prohibited[iColumn] = 1;
      }
      if (numberProhibited) {
        process.passInProhibited(prohibited, numberColumns);
        printf("**** Treating last %d integers as special - give "
               "high priority?\n",
          numberProhibited);
      }
      delete[] prohibited;
    }
    if (!model_.numberObjects() && true) {
      /* model may not have created objects
                             If none then create
                          */
      model_.findIntegers(true);
    }
    // Lotsizing
    if (numberLotSizing_) {
      int numberColumns = saveSolver_->getNumCols();
      int numberRows = saveSolver_->getNumRows();
      char *prohibited = new char[numberColumns + numberRows];
      char *prohibitedRow = prohibited + numberColumns;
      memset(prohibited, 0, numberColumns + numberRows);
      const CoinPackedMatrix *matrix = saveSolver_->getMatrixByCol();
      // const double *element = matrix->getElements();
      const int *row = matrix->getIndices();
      const CoinBigIndex *columnStart = matrix->getVectorStarts();
      const int *columnLength = matrix->getVectorLengths();
      for (int i = 0; i < numberLotSizing_; i++) {
        int iColumn = lotsize[i].column;
        prohibited[iColumn] = 2;
      }
      process.passInProhibited(prohibited, numberColumns);
      process.passInRowTypes(prohibitedRow, numberRows);
      passSCtopreprocess.lotsize = lotsize;
      passSCtopreprocess.numberLotSizing = numberLotSizing_;
      process.setApplicationData(&passSCtopreprocess);
      process.setOptions(128 | 256 | process.options());
      delete[] prohibited;
    }
    if (model_.numberObjects()) {
      OsiObject **oldObjects = babModel_->objects();
      int numberOldObjects = babModel_->numberObjects();
      if (!numberOldObjects) {
        oldObjects = model_.objects();
        numberOldObjects = model_.numberObjects();
      }
      // SOS
      int numberColumns = saveSolver_->getNumCols();
      char *prohibited = new char[numberColumns];
      memset(prohibited, 0, numberColumns);
      int numberProhibited = 0;
      for (int iObj = 0; iObj < numberOldObjects; iObj++) {
        CbcSOS *obj = dynamic_cast< CbcSOS * >(oldObjects[iObj]);
        if (obj) {
          int n = obj->numberMembers();
          const int *which = obj->members();
          for (int i = 0; i < n; i++) {
            int iColumn = which[i];
#ifdef DO_LESS_PROHIBITED
            if (!saveSolver_->isInteger(iColumn))
#endif
              prohibited[iColumn] = 1;
            numberProhibited++;
          }
        }
        CbcLotsize *obj2 = dynamic_cast< CbcLotsize * >(oldObjects[iObj]);
        if (obj2) {
          int iColumn = obj2->columnNumber();
          prohibited[iColumn] = 1;
          numberProhibited++;
        }
      }
      if (numberProhibited)
        process.passInProhibited(prohibited, numberColumns);
      delete[] prohibited;
    }
    int numberPasses = 10;
#ifndef CBC_OTHER_SOLVER
    if (doSprint_ > 0) {
      // Sprint for primal solves
      ClpSolve::SolveType method = ClpSolve::usePrimalorSprint;
      ClpSolve::PresolveType presolveType = ClpSolve::presolveOff;
      int numberPasses = 5;
      int options[] = { 0, 3, 0, 0, 0, 0 };
      int extraInfo[] = { -1, 20, -1, -1, -1, -1 };
      extraInfo[1] = doSprint_;
      int independentOptions[] = { 0, 0, 3 };
      ClpSolve clpSolve(method, presolveType, numberPasses,
        options, extraInfo, independentOptions);
      // say use in OsiClp
      clpSolve.setSpecialOption(6, 1);
      OsiClpSolverInterface *osiclp = getClpSolver(saveSolver_);
      osiclp->setSolveOptions(clpSolve);
      osiclp->setHintParam(OsiDoDualInResolve, false);
      // switch off row copy
      osiclp->getModelPtr()->setSpecialOptions(
        osiclp->getModelPtr()->specialOptions() | 256);
      osiclp->getModelPtr()->setInfeasibilityCost(1.0e11);
    }
#endif
#ifndef CBC_OTHER_SOLVER
    {
      OsiClpSolverInterface *osiclp = getClpSolver(saveSolver_);
      osiclp->setSpecialOptions(osiclp->specialOptions() | 1024);
      osiclp->getModelPtr()->setClpScaledMatrix(NULL); // safer
      int savePerturbation = osiclp->getModelPtr()->perturbation();
      // #define CBC_TEMP1
#ifdef CBC_TEMP1
      if (savePerturbation == 50)
        osiclp->getModelPtr()->setPerturbation(52); // try less
#endif
      if ((model_.moreSpecialOptions() & 65536) != 0)
        process.setOptions(2 + 4 + 8); // no cuts
      int saveOptions = osiclp->getModelPtr()->moreSpecialOptions();
      if ((model_.specialOptions() & 16777216) != 0 && model_.getCutoff() > 1.0e30) {
        osiclp->getModelPtr()->setMoreSpecialOptions(saveOptions | 262144);
      }
#if DEBUG_PREPROCESS > 1
      if (debugValues_) {
        process.setApplicationData(
          const_cast< double * >(debugValues_));
      }
#endif
      if (parameters_[CbcParam::DEBUGFILE]->fileName() == "unitTest") {
        // This is probably wrong, will need to debug
        babModel_->solver()->activateRowCutDebugger(saveInputQueue_[0].c_str());
        OsiRowCutDebugger *debugger = babModel_->solver()->getRowCutDebuggerAlways();
        numberDebugValues_ = babModel_->getNumCols();
        debugValues_ = CoinCopyOfArray(debugger->optimalSolution(),
          numberDebugValues_);
      }
      redoSOS = true;
      bool keepPPN = parameters_[CbcParam::PREPROCNAMES]->modeVal();
#ifdef SAVE_NAUTY
      keepPPN = 1;
#endif
      process.setKeepColumnNames(keepPPN);
      process.setTimeLimit(babModel_->getMaximumSeconds() - babModel_->getCurrentSeconds(),
        babModel_->useElapsedTime());
      if (model.getKeepNamesPreproc())
        process.setKeepColumnNames(true);
      if (keepPPN)
        babModel_->setKeepNamesPreproc(1);
      setPreProcessingMode(saveSolver_, 1);

      // Install preprocessing output handler
      {
        int ll = babModel_->messageHandler()->logLevel();
        if (ll >= 1) {
          FILE *fp = babModel_->messageHandler()->filePointer();
          bool u8 = CbcOutput::useUtf8();
          preprocHandler = new CbcPreprocHandler(fp, u8, ll,
            babModel_->getCurrentSeconds());
          preprocHandler->setStats(&process.stats());
          process.passInMessageHandler(preprocHandler);
          fprintf(fp, "\n%s\n\n",
            CoinTable::phaseStart("Preprocessing", u8).c_str());
          preprocStart = CoinWallclockTime();
          fflush(fp);
        }
      }
#if CBC_USE_PAPILO
      int pOptions = 0;
      int tune2 = preProcess_;
      // Convert to minimize if papilo
      bool maximize = false;
      if (tune2 > 11) {
        OsiClpSolverInterface *clpSolver = getClpSolver(saveSolver_);
        if (clpSolver->getObjSense() == -1.0) {
          maximize = true;
          clpSolver->setObjSense(1.0);
          double objOffset;
          clpSolver->getDblParam(OsiObjOffset, objOffset);
          int numberColumns = clpSolver->getNumCols();
          double *objective = clpSolver->getModelPtr()->objective();
          for (int i = 0; i < numberColumns; i++)
            objective[i] = -objective[i];
          clpSolver->setDblParam(OsiObjOffset, -objOffset);
        }
        bool stopAfter = false;
        if (tune2 > 15) {
          preProcess_ = 10; // say stop
          tune2 -= 4;
        } else {
          preProcess_ = 1;
        }
#ifdef CBC_THREAD
        pOptions = (tune2 & 1) != 0 ? 2 : 1;
#endif
        if ((tune2 & 2) == 0)
          pOptions |= 8; // at beginning
        else
          pOptions |= 16; // at end
      }
      zapPapilo(pOptions, &process);
#endif
      solver2 = process.preProcessNonDefault(*saveSolver_, translate[preProcess_], numberPasses,
        tunePreProcess_);
      if (!solver2 && !babModel_->maximumSecondsReached()) {
        // Case A: preprocessing itself detected infeasibility —
        // retry with simpler settings (no double check possible).
        // Not once the deadline has passed: a NULL then may only mean
        // "ran out of time", which the !solver2 block below reports.
        process.clean();
        solver2 = process.preProcessNonDefault(*saveSolver_,
          0, 99, 0);
      } else if (solver2 && !solver2->isProvenOptimal()
        && !babModel_->maximumSecondsReached()) {
        /* Infeasible - but most real problems are not
           infeasible - so try simpler preprocessing which
           is less affected by tolerance issues */
        // Case B: LP relaxation infeasible — double check with resolve().
        // Cap it to the remaining overall-search time budget: an unbounded
        // resolve() here (e.g. a degenerate/stalling warm start left behind
        // by a preprocessing pass that itself hit the time limit) can by
        // itself blow through the whole time limit unnoticed.
        {
          OsiClpSolverInterface *clpSolver2 = dynamic_cast< OsiClpSolverInterface * >(solver2);
          double remaining = babModel_->getMaximumSeconds() - babModel_->getCurrentSeconds();
          if (clpSolver2 && remaining < 1.0e8)
            clpSolver2->getModelPtr()->setMaximumWallSeconds(std::max(remaining, 0.0));
          solver2->resolve();
          if (clpSolver2 && remaining < 1.0e8)
            clpSolver2->getModelPtr()->setMaximumWallSeconds(1.0e100);
        }
        // A resolve cut short by the deadline is not evidence of
        // infeasibility: keep solver2 and let B&B report the time limit.
        if (!solver2->isProvenOptimal() && !babModel_->maximumSecondsReached()) {
          process.clean();
          solver2 = process.preProcessNonDefault(*saveSolver_,
            0, 99, 0);
        }
      }
      setPreProcessingMode(saveSolver_, 0);

      // Print preprocessing table summary
      if (preprocHandler) {
        preprocHandler->printTableEnd();
        if (parameters_[CbcParam::PREPROCTIMES]->modeVal())
          CbcOutput::printPreprocessTimes(
            babModel_->messageHandler()->filePointer(), CbcOutput::useUtf8(),
            process.stats(), false, CoinWallclockTime() - preprocStart);
      }
#if CBC_USE_PAPILO
      // Convert back
      if (maximize) {
        OsiClpSolverInterface *clpSolver = getClpSolver(saveSolver_);
        double objOffset;
        clpSolver->setObjSense(-1.0);
        clpSolver->getDblParam(OsiObjOffset, objOffset);
        int numberColumns = clpSolver->getNumCols();
        double *objective = clpSolver->getModelPtr()->objective();
        for (int i = 0; i < numberColumns; i++)
          objective[i] = -objective[i];
        clpSolver->setDblParam(OsiObjOffset, -objOffset);
        if (solver2) {
          OsiClpSolverInterface *clpSolver = getClpSolver(solver2);
          double objOffset;
          clpSolver->setObjSense(-1.0);
          clpSolver->getDblParam(OsiObjOffset, objOffset);
          int numberColumns = clpSolver->getNumCols();
          double *objective = clpSolver->getModelPtr()->objective();
          for (int i = 0; i < numberColumns; i++)
            objective[i] = -objective[i];
          clpSolver->setDblParam(OsiObjOffset, -objOffset);
        }
      }
#endif
      if (solver2) {
        setPreProcessingMode(solver2, 0);
        model_.setOriginalColumns(process.originalColumns(),
          solver2->getNumCols());

        osiclp->getModelPtr()->setPerturbation(savePerturbation);
        osiclp->getModelPtr()->setMoreSpecialOptions(saveOptions);
        /* clean solvers - should be done in preProcess but
           that doesn't know about Clp */
        OsiClpSolverInterface *solver;
        solver = dynamic_cast< OsiClpSolverInterface * >(solver2);
        solver->getModelPtr()->cleanScalingEtc();
        solver = getClpSolver(process.originalModel());
        solver->getModelPtr()->cleanScalingEtc();
        solver = getClpSolver(process.startModel());
        if (solver)
          solver->getModelPtr()->cleanScalingEtc();
        int numberSolvers = process.numberSolvers();
        if (numberSolvers == 99)
          numberSolvers = 1; // really just 1
        // some of these may be same
        for (int i = 0; i < numberSolvers; i++) {
          solver = getClpSolver(process.modelAtPass(i));
          if (solver)
            solver->getModelPtr()->cleanScalingEtc();
          solver = getClpSolver(process.modifiedModel(i));
          if (solver)
            solver->getModelPtr()->cleanScalingEtc();
        }
      }
    }
#elif CBC_OTHER_SOLVER == 1
    redoSOS = true;
    if (model.getKeepNamesPreproc())
      process.setKeepColumnNames(true);
    solver2 = process.preProcessNonDefault(
      *saveSolver_, translate[preProcess_], numberPasses,
      tunePreProcess_);
#endif
    // We need to redo if CbcObjects exist: the caller then rebuilds the
    // integer objects on the preprocessed model (#579). Objects added before
    // babModel_ gets that model -- the lot-sizing objects below make
    // addObjects() create integer objects first -- are on the original one.
    integersOK = false;
    // Tell solver we are not in Branch and Cut
    saveSolver_->setHintParam(OsiDoInBranchAndCut, false,
      OsiHintDo);
    if (solver2)
      solver2->setHintParam(OsiDoInBranchAndCut, false,
        OsiHintDo);
  }
  // CglPreProcess also returns NULL when it runs out of time ("Preprocessing
  // exiting on time ... ignore infeasibility message"), and the Case A retry
  // above cannot help once the deadline has passed. That proves nothing, so
  // it must be reported as a time limit, not as infeasibility.
  const bool preprocStoppedOnTime = !solver2 && babModel_->maximumSecondsReached();
  if (info && !solver2 && statusUserFunction_[0]) {
    // infeasible (or stopped on time)
    info->problemStatus = preprocStoppedOnTime ? 3 : 1;
    info->objValue = 1.0e100;
    sprintf(info->buffer, preprocStoppedOnTime ? "stopped on time limit during pre-processing" : "infeasible/unbounded by pre-processing");
    info->primalSolution = NULL;
    info->dualSolution = NULL;
    if (preprocHandler) {
      if (!preprocStoppedOnTime)
        preprocHandler->markInfeasible("infeasible or unbounded");
      process.passInMessageHandler(model_.messageHandler());
      delete preprocHandler;
      preprocHandler = nullptr;
    }
  }
  if (preprocStoppedOnTime) {
    printGeneralMessage(model_, "Pre-processing stopped on time limit");
    // say stopped for solution
    integerStatus_ = 3;
    delete saveSolver_;
    saveSolver_ = NULL;
    model_.setProblemStatus(1);
    model_.setSecondaryStatus(4);
    babModel_->setProblemStatus(1);
    babModel_->setSecondaryStatus(4);
    statistics.result = "Stopped on time limit";
    if (model_.bestSolution()) {
      statistics.obj = model_.getObjValue();
      // B&B/postprocessing will not copy the incumbent into the output solver.
      model_.solver()->setColSolution(model_.bestSolution());
    }
    babModel_->setProgressCsv(parameters_[CbcParam::PROGRESSCSVFILE]->fileName(),
      parameters_[CbcParam::PROGRESSMINCHANGE]->dblVal(),
      parameters_[CbcParam::PROGRESSINTERVAL]->dblVal());
    babModel_->finishPreSearchProgress();
    printStoppedOnTimeResult(model_);
  } else if (!solver2) {
    printGeneralMessage(model_,
      "Pre-processing says infeasible or unbounded");
    if (preprocHandler)
      preprocHandler->markInfeasible("infeasible or unbounded");
    // say infeasible for solution
    integerStatus_ = 6;
    delete saveSolver_;
    saveSolver_ = NULL;
    model_.setProblemStatus(0);
    model_.setSecondaryStatus(1);
    babModel_->setProblemStatus(0);
    babModel_->setSecondaryStatus(1);
  } else {
    statistics.nprocessedrows = solver2->getNumRows();
    statistics.nprocessedcols = solver2->getNumCols();
    model_.setProblemStatus(-1);
    babModel_->setProblemStatus(-1);
  }
  int returnCode_local = 0;
  if (callBack != NULL)
    returnCode_local = callBack(babModel_, 2);
  if (returnCode_local) {
    // exit if user wants — close preprocessing section first
    if (preprocHandler) {
      process.passInMessageHandler(model_.messageHandler());
      delete preprocHandler;
      preprocHandler = nullptr;
    }
    delete babModel_;
    babModel_ = NULL;
    returnCode = returnCode_local;
    delete preprocHandler;
    return 3;
  }
  if (!solver2) {
    // preprocessing says infeasible — section closed by destructor below
    process.passInMessageHandler(model_.messageHandler());
    delete preprocHandler;
    return 1;
  }
  if (model_.bestSolution()) {
    // need to redo - in case no better found in BAB
    // just get integer part right
    const int *originalColumns = process.originalColumns();
    int numberColumns = std::min(solver2->getNumCols(), babModel_->getNumCols());
    int numberColumnsB = babModel_->getNumCols();
    int numberColumns2 = std::max(solver2->getNumCols(), numberColumnsB);
    double *bestSolution = new double[numberColumns2];
    memset(bestSolution, 0, numberColumns2 * sizeof(double));
    const double *oldBestSolution = model_.bestSolution();
    for (int i = 0; i < numberColumns; i++) {
      int jColumn = originalColumns[i];
      if (jColumn < numberColumnsB)
        bestSolution[i] = oldBestSolution[jColumn];
    }
    double obj = model_.getObjValue();
    double newCutoff = model_.getCutoff();
    babModel_->setBestSolution(bestSolution, numberColumns, 1.0e10, false);
    double obj2;
    if (babModel_->getObjSense() != -1.0) {
      newCutoff = std::min(newCutoff, obj + 1.0e-4);
      obj2 = obj;
    } else {
      obj2 = -obj;
      newCutoff = std::min(newCutoff, obj2 + 1.0e-4);
    }
    babModel_->setCutoff(newCutoff);
    babModel_->setMinimizationObjValue(obj2);
    delete[] bestSolution;
  }
  // solver2->resolve();
#ifdef CBC_NAMES_FOR_COMPARE
  {
    OsiClpSolverInterface *solver = getClpSolver(solver2);
    ClpSimplex *simplex = solver->getModelPtr();
    int numberRows = simplex->numberRows();
    int numberColumns = simplex->numberColumns();
    int numberIntegers = 0;
    for (int i = 0; i < numberColumns; i++) {
      if (simplex->isInteger(i))
        numberIntegers++;
    }
    printf("CbC %s after preprocessing %d rows, %d columns, %d integers\n",
      simplex->problemName().c_str(), numberRows,
      numberColumns, numberIntegers);
  }
#endif
  if (preProcess_ == 2 || preProcess_ >= 10) {
    // names are wrong - redo
    const int *originalColumns = process.originalColumns();
    int numberColumns = solver2->getNumCols();
    OsiSolverInterface *originalSolver2 = model.solver();
    int numberOriginalColumns2 = originalSolver2->getNumCols();
    int oddColumn = 1;
    for (int i = 0; i < numberColumns; i++) {
      int iColumn = originalColumns[i];
      if (iColumn < numberOriginalColumns2) {
        std::string columnName = originalSolver2->getColName(iColumn);
        // check if odd name
        if (columnName[0] == 'N') {
          try {
            int sequence = std::atoi(columnName.substr(1).c_str());
            oddColumn = sequence + 1;
          } catch (...) {
          }
        }
        solver2->setColName(i, columnName);
      } else {
        char name[15];
        sprintf(name, "N%.7d", oddColumn);
        oddColumn++;
        solver2->setColName(i, name);
      }
    }
    OsiClpSolverInterface *clpSolver2 = getClpSolver(solver2);
    ClpSimplex *lpSolver2 = clpSolver2->getModelPtr();
    char name[100];
    if (preProcess_ == 2) {
      strcpy(name, "presolved.mps");
    } else {
      strcpy(name,
        parameters_[CbcParam::IMPORTFILE]->fileName().c_str());
      char *dot = strstr(name, ".mps");
      if (!dot)
        dot = strstr(name, ".lp");
      if (preProcess_ >= 10 && !dot) {
        // get some sort of name
        dot = name + strlen(name);
      }
      if (dot) {
        *dot = '\0';
        int n = static_cast< int >(dot - name);
        int i;
        for (i = n - 1; i >= 0; i--) {
          if (name[i] == '/')
            break;
        }
        if (i >= 0)
          memmove(name, name + i + 1, n);
        strcat(name, "_preprocessed.mps");
      } else {
        strcpy(name, "preprocessed.mps");
      }
    }
    lpSolver2->writeMps(name, 0, 1, lpSolver2->optimizationDirection());
    printf("Preprocessed model (minimization) on %s - size %d %d \n",
      name, lpSolver2->getNumRows(), lpSolver2->getNumCols());
    if (preProcess_ >= 10) {
      printf("user wanted to stop\n");
      delete saveSolver_;
      saveSolver_ = NULL;
      delete babModel_;
      babModel_ = NULL;
      returnCode = 0;
      return 3;
    }
  }
  {
    // look at new integers
    int numberOriginalColumns2 = process.originalModel()->getNumCols();
    const int *originalColumns = process.originalColumns();
    OsiClpSolverInterface *osiclp2 = getClpSolver(solver2);
    int numberColumns = osiclp2->getNumCols();
    OsiClpSolverInterface *osiclp = getClpSolver(saveSolver_);
    for (int i = 0; i < numberColumns; i++) {
      int iColumn = originalColumns[i];
      if (iColumn < numberOriginalColumns2) {
        if (osiclp2->isInteger(i) && !osiclp->isInteger(iColumn))
          osiclp2->setOptionalInteger(i); // say optional
      }
    }
    // do lotsizing
    if (numberLotSizing_) {
      const double *columnLower = solver2->getColLower();
      const double *columnUpper = solver2->getColUpper();
      CbcObject **objects = new CbcObject *[numberLotSizing_];
      double points[] = { 0.0, 0.0, 0.0, 0.0 };
      int *back = new int[numberOriginalColumns2];
      for (int i = 0; i < numberOriginalColumns2; i++)
        back[i] = -1;
      for (int i = 0; i < numberColumns; i++) {
        int iColumn = originalColumns[i];
        back[iColumn] = i;
      }
      int n = numberLotSizing_;
      numberLotSizing_ = 0;
      for (int i = 0; i < n; i++) {
        int iColumn = lotsize[i].column;
        iColumn = back[iColumn];
        if (iColumn >= 0) {
          if (columnLower[iColumn] < lotsize[i].low && columnUpper[iColumn] > lotsize[i].low - 1.0e-8) {
            points[2] = lotsize[i].low;
            points[3] = columnUpper[iColumn];
            objects[numberLotSizing_++] = new CbcLotsize(babModel_, iColumn, 2,
              points, true);
          } else {
            // printf("SC %d new bounds %g,%g was %d low %g high %g\n",iColumn,
            //	 columnLower[iColumn],columnUpper[iColumn],
            //	 lotsize[i].column,lotsize[i].low,lotsize[i].high);
            if (columnUpper[iColumn] < lotsize[i].low) {
              if (columnLower[iColumn]) {
                printf("Infeasible due to SC variables?!\n");
              } else {
                solver2->setColUpper(iColumn, 0.0);
              }
            }
          }
        }
      }
      delete[] back;
      babModel_->addObjects(numberLotSizing_, objects);
      for (int i = 0; i < numberLotSizing_; i++)
        delete objects[i];
      delete[] objects;
      if (numberLotSizing_ < n) {
        buffer.str("");
        buffer << "Pre-processing reduced number of SC"
               << " variables from " << n << " to "
               << numberLotSizing_;
        printGeneralMessage(model_, buffer.str());
      }
    }
    // redo existing SOS
    if (osiclp->numberSOS()) {
      redoSOS = false;
      int *back = new int[numberOriginalColumns2];
      for (int i = 0; i < numberOriginalColumns2; i++)
        back[i] = -1;
      for (int i = 0; i < numberColumns; i++) {
        int iColumn = originalColumns[i];
        back[iColumn] = i;
      }
      int numberSOSOld = osiclp->numberSOS();
      int numberSOS = osiclp2->numberSOS();
      assert(numberSOS == numberSOSOld);
      CoinSet *setInfo = const_cast< CoinSet * >(osiclp2->setInfo());
      for (int i = 0; i < numberSOS; i++) {
        // int type = setInfo[i].setType();
        int n = setInfo[i].numberEntries();
        int *which = setInfo[i].modifiableWhich();
#ifndef DO_LESS_PROHIBITED
        for (int j = 0; j < n; j++) {
          int iColumn = which[j];
          iColumn = back[iColumn];
          assert(iColumn >= 0);
          which[j] = iColumn;
        }
#else
        double *weights = setInfo[i].modifiableWeights();
        int n2 = 0;
        for (int j = 0; j < n; j++) {
          int iColumn = which[j];
          iColumn = back[iColumn];
          if (iColumn >= 0) {
            which[n2] = iColumn;
            weights[n2++] = weights[j];
          }
        }
        setInfo[i].setNumberEntries(n2);
#endif
      }
      delete[] back;
    }
  }
  // we have to keep solver2 so pass clone
  solver2 = solver2->clone();
  // see if extra variables wanted
  int threshold = parameters_[CbcParam::EXTRAVARIABLES]->intVal();
  int more2 = parameters_[CbcParam::MOREMOREMIPOPTIONS]->intVal();
  if (threshold || (more2 & (512 | 1024)) != 0) {
    int numberColumns = solver2->getNumCols();
    truncateRows = solver2->getNumRows();
    bool modifiedModel = false;
    int highPriority = 0;
    /*
                          normal - no priorities
                          >10000 equal high priority
                          >20000 higher priority for higher cost
                        */
    if (threshold > 10000) {
      highPriority = threshold / 10000;
      threshold -= 10000 * highPriority;
    }
    // If 1000 set then don't put obj on ne variables
    bool moveObjective = true;
    if (threshold > 1000) {
      moveObjective = false;
      threshold -= 1000;
    }
    const double *columnLower = solver2->getColLower();
    const double *columnUpper = solver2->getColUpper();
    const double *objective = solver2->getObjCoefficients();
    int numberIntegers = 0;
    int numberBinary = 0;
    int numberTotalIntegers = 0;
    double *obj = new double[numberColumns];
    int *which = new int[numberColumns];
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (solver2->isInteger(iColumn)) {
        numberTotalIntegers++;
        if (columnUpper[iColumn] > columnLower[iColumn]) {
          numberIntegers++;
          if (columnLower[iColumn] == 0.0 && columnUpper[iColumn] == 1)
            numberBinary++;
        }
      }
    }
    int numberSort = 0;
    int numberZero = 0;
    int numberZeroContinuous = 0;
    int numberDifferentObj = 0;
    int numberContinuous = 0;
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (columnUpper[iColumn] > columnLower[iColumn]) {
        if (solver2->isInteger(iColumn)) {
          if (!objective[iColumn]) {
            numberZero++;
          } else {
            obj[numberSort] = fabs(objective[iColumn]);
            which[numberSort++] = iColumn;
          }
        } else if (objective[iColumn]) {
          numberContinuous++;
        } else {
          numberZeroContinuous++;
        }
      }
    }
    CoinSort_2(obj, obj + numberSort, which);
    double last = obj[0];
    for (int jColumn = 1; jColumn < numberSort; jColumn++) {
      if (fabs(obj[jColumn] - last) > 1.0e-12) {
        numberDifferentObj++;
        last = obj[jColumn];
      }
    }
    numberDifferentObj++;
    if (numberDifferentObj <= threshold + (numberZero)
        ? 1
        : 0 && numberDifferentObj) {
      int *backward = NULL;
      if (highPriority) {
        newPriorities = new int[numberTotalIntegers + numberDifferentObj + numberColumns];
        backward = newPriorities + numberTotalIntegers + numberDifferentObj;
        numberTotalIntegers = 0;
        for (int iColumn = 0; iColumn < numberColumns;
          iColumn++) {
          if (solver2->isInteger(iColumn)) {
            backward[iColumn] = numberTotalIntegers;
            newPriorities[numberTotalIntegers++] = 10000;
          }
        }
      }
      int iLast = 0;
      double last = obj[0];
      for (int jColumn = 1; jColumn < numberSort; jColumn++) {
        if (fabs(obj[jColumn] - last) > 1.0e-12) {
          buffer.str("");
          buffer << jColumn - iLast << " variables have objective of "
                 << last;
          printGeneralMessage(model_, buffer.str());
          iLast = jColumn;
          last = obj[jColumn];
        }
      }
      buffer.str("");
      buffer << numberSort - iLast << " variables have objective of "
             << last;
      printGeneralMessage(model_, buffer.str());
      int spaceNeeded = numberSort + numberDifferentObj;
      CoinBigIndex *columnAddDummy = new CoinBigIndex[numberDifferentObj + 1];
      int *columnAdd = new int[spaceNeeded];
      double *elementAdd = new double[spaceNeeded];
      CoinBigIndex *rowAdd = new CoinBigIndex[numberDifferentObj + 1];
      double *objectiveNew = new double[3 * numberDifferentObj];
      double *lowerNew = objectiveNew + numberDifferentObj;
      double *upperNew = lowerNew + numberDifferentObj;
      memset(columnAddDummy, 0,
        (numberDifferentObj + 1) * sizeof(CoinBigIndex));
      iLast = 0;
      last = obj[0];
      numberDifferentObj = 0;
      int priorityLevel = 9999;
      int numberElements = 0;
      rowAdd[0] = 0;
      for (int jColumn = 1; jColumn < numberSort + 1; jColumn++) {
        if (jColumn == numberSort || fabs(obj[jColumn] - last) > 1.0e-12) {
          // not if just one
          if (jColumn - iLast > 1) {
            // do priority
            if (highPriority == 1) {
              newPriorities[numberTotalIntegers + numberDifferentObj] = 500;
            } else if (highPriority == 2) {
              newPriorities[numberTotalIntegers + numberDifferentObj] = priorityLevel;
              priorityLevel--;
            }
            int iColumn = which[iLast];
            objectiveNew[numberDifferentObj] = objective[iColumn];
            double lower = 0.0;
            double upper = 0.0;
            for (int kColumn = iLast; kColumn < jColumn;
              kColumn++) {
              iColumn = which[kColumn];
              if (moveObjective)
                solver2->setObjCoeff(iColumn, 0.0);
              double lowerValue = columnLower[iColumn];
              double upperValue = columnUpper[iColumn];
              double elementValue = -1.0;
              if (objectiveNew[numberDifferentObj] * objective[iColumn] < 0.0) {
                lowerValue = -columnUpper[iColumn];
                upperValue = -columnLower[iColumn];
                elementValue = 1.0;
              }
              if (!moveObjective)
                objectiveNew[numberDifferentObj] = 0.0;
              columnAdd[numberElements] = iColumn;
              elementAdd[numberElements++] = elementValue;
              if (lower != -COIN_DBL_MAX) {
                if (lowerValue != -COIN_DBL_MAX)
                  lower += lowerValue;
                else
                  lower = -COIN_DBL_MAX;
              }
              if (upper != COIN_DBL_MAX) {
                if (upperValue != COIN_DBL_MAX)
                  upper += upperValue;
                else
                  upper = COIN_DBL_MAX;
              }
            }
            columnAdd[numberElements] = numberColumns + numberDifferentObj;
            elementAdd[numberElements++] = 1.0;
            lowerNew[numberDifferentObj] = lower;
            upperNew[numberDifferentObj] = upper;
            numberDifferentObj++;
            rowAdd[numberDifferentObj] = numberElements;
          } else if (highPriority) {
            // just one
            // do priority
            int iColumn = which[iLast];
            int iInt = backward[iColumn];
            if (highPriority == 1) {
              newPriorities[iInt] = 500;
            } else {
              newPriorities[iInt] = priorityLevel;
              priorityLevel--;
            }
          }
          if (jColumn < numberSort) {
            iLast = jColumn;
            last = obj[jColumn];
          }
        }
      }
      if (numberDifferentObj) {
        // add columns
        solver2->addCols(numberDifferentObj, columnAddDummy, NULL,
          NULL, lowerNew, upperNew, objectiveNew);
        // add constraints and make integer if all integer in
        // group
        OsiClpSolverInterface *clpSolver2 = getClpSolver(solver2);
        for (int iObj = 0; iObj < numberDifferentObj; iObj++) {
          lowerNew[iObj] = 0.0;
          upperNew[iObj] = 0.0;
          solver2->setInteger(numberColumns + iObj);
          if (clpSolver2)
            clpSolver2->setOptionalInteger(numberColumns + iObj);
        }
        solver2->addRows(numberDifferentObj, rowAdd, columnAdd,
          elementAdd, lowerNew, upperNew);
        buffer.str("");
        buffer << "Replacing model - "
               << numberDifferentObj << " new variables";
        modifiedModel = true;
      }
      delete[] columnAdd;
      delete[] columnAddDummy;
      delete[] elementAdd;
      delete[] rowAdd;
      delete[] objectiveNew;
    }
    delete[] which;
    delete[] obj;
    if ((more2 & (512 | 1024)) != 0) {
      // try for row slacks etc
      // later do row branching
      int iRow, iColumn;
      int numberColumns = solver2->getNumCols();
      int numberRows = solver2->getNumRows();
      int fudgeObjective = more2 & 512;
      int addSlacks = more2 & 1024;
      if (fudgeObjective) {
        bool moveObj = false;
        fudgeObjective = 0;
        const double *objective = solver2->getObjCoefficients();
        const double *columnLower = solver2->getColLower();
        const double *columnUpper = solver2->getColUpper();
        double *newValues = new double[numberColumns + 1];
        int *newColumn = new int[numberColumns + 1];
        bool allInteger = true;
        int n = 0;
        double newLower = 0.0;
        double newUpper = 0.0;
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          if (objective[iColumn]) {
            if (!solver2->isInteger(iColumn)) {
              allInteger = false;
              break;
            } else {
              double value = objective[iColumn];
              double nearest = floor(value + 0.5);
              if (fabs(value - nearest) > 1.0e-8) {
                allInteger = false;
                break;
              } else {
                newValues[n] = nearest;
                newColumn[n++] = iColumn;
                if (nearest > 0.0) {
                  newLower += std::max(columnLower[iColumn], -1.0e20) * nearest;
                  newUpper += std::min(columnUpper[iColumn], 1.0e20) * nearest;
                } else {
                  newUpper += std::max(columnLower[iColumn], -1.0e20) * nearest;
                  newLower += std::min(columnUpper[iColumn], 1.0e20) * nearest;
                }
              }
            }
          }
        }
        if (allInteger && n) {
          fudgeObjective = n;
          solver2->addCol(0, NULL, NULL, newLower, newUpper, 0.0,
            "obj_col");
          solver2->setInteger(numberColumns);
          newValues[n] = -1.0;
          newColumn[n++] = numberColumns;
          solver2->addRow(n, newColumn, newValues, 0.0, 0.0);
          if (moveObj) {
            memset(newValues, 0, numberColumns * sizeof(double));
            newValues[numberColumns] = 1.0;
            solver2->setObjective(newValues);
          }
          numberRows++;
          numberColumns++;
        }
        delete[] newValues;
        delete[] newColumn;
      }
      if (addSlacks) {
        bool moveObj = false;
        addSlacks = 0;
        // get row copy
        const CoinPackedMatrix *matrix = solver2->getMatrixByRow();
        const double *element = matrix->getElements();
        const int *column = matrix->getIndices();
        const CoinBigIndex *rowStart = matrix->getVectorStarts();
        const int *rowLength = matrix->getVectorLengths();
        const double *rowLower = solver2->getRowLower();
        const double *rowUpper = solver2->getRowUpper();
        const double *columnLower = solver2->getColLower();
        const double *columnUpper = solver2->getColUpper();

        // maximum space for additional columns
        CoinBigIndex *newColumnStart = new CoinBigIndex[numberRows + 1];
        newColumnStart[0] = 0;
        int *newRow = new int[numberRows];
        double *newElement = new double[numberRows];
        double *newObjective = new double[numberRows];
        double *newColumnLower = new double[numberRows];
        double *newColumnUpper = new double[numberRows];
        double *oldObjective = CoinCopyOfArray(
          solver2->getObjCoefficients(), numberColumns);
        for (iRow = 0; iRow < numberRows; iRow++) {
          if (rowLower[iRow] != rowUpper[iRow]) {
            bool allInteger = true;
            double newLower = 0.0;
            double newUpper = 0.0;
            double constantObjective = 0.0;
            for (CoinBigIndex j = rowStart[iRow];
              j < rowStart[iRow] + rowLength[iRow]; j++) {
              int iColumn = column[j];
              if (!solver2->isInteger(iColumn)) {
                allInteger = false;
                break;
              } else {
                double value = element[j];
                double nearest = floor(value + 0.5);
                if (fabs(value - nearest) > 1.0e-8) {
                  allInteger = false;
                  break;
                } else {
                  if (!oldObjective[iColumn])
                    constantObjective = COIN_DBL_MAX;
                  if (!constantObjective) {
                    constantObjective = oldObjective[iColumn] / nearest;
                  } else if (constantObjective != COIN_DBL_MAX) {
                    double newConstant = oldObjective[iColumn] / nearest;
                    if (constantObjective > 0.0) {
                      if (newConstant <= 0.0)
                        constantObjective = COIN_DBL_MAX;
                      else
                        constantObjective = std::min(
                          constantObjective, newConstant);
                    } else {
                      if (newConstant >= 0.0)
                        constantObjective = COIN_DBL_MAX;
                      else
                        constantObjective = std::max(
                          constantObjective, newConstant);
                    }
                  }
                  if (nearest > 0.0) {
                    newLower += std::max(columnLower[iColumn], -1.0e20) * nearest;
                    newUpper += std::min(columnUpper[iColumn], 1.0e20) * nearest;
                  } else {
                    newUpper += std::max(columnLower[iColumn], -1.0e20) * nearest;
                    newLower += std::min(columnUpper[iColumn], 1.0e20) * nearest;
                  }
                }
              }
            }
            if (allInteger) {
              newColumnStart[addSlacks + 1] = addSlacks + 1;
              newRow[addSlacks] = iRow;
              newElement[addSlacks] = -1.0;
              newObjective[addSlacks] = 0.0;
              if (moveObj && constantObjective != COIN_DBL_MAX) {
                // move some of objective here if looks constant
                newObjective[addSlacks] = constantObjective;
                for (CoinBigIndex j = rowStart[iRow];
                  j < rowStart[iRow] + rowLength[iRow]; j++) {
                  int iColumn = column[j];
                  double value = element[j];
                  double nearest = floor(value + 0.5);
                  oldObjective[iColumn] -= nearest * constantObjective;
                }
              }
              newColumnLower[addSlacks] = std::max(newLower, ceil(rowLower[iRow]));
              ;
              newColumnUpper[addSlacks] = std::min(newUpper, floor(rowUpper[iRow]));
              addSlacks++;
            }
          }
        }
        if (addSlacks) {
          solver2->setObjective(oldObjective);
          solver2->addCols(addSlacks, newColumnStart, newRow,
            newElement, newColumnLower,
            newColumnUpper, newObjective);
          truncatedRhsLower = CoinCopyOfArray(solver2->getRowLower(), numberRows);
          truncatedRhsUpper = CoinCopyOfArray(solver2->getRowUpper(), numberRows);
          for (int j = 0; j < addSlacks; j++) {
            int iRow = newRow[j];
            solver2->setRowLower(iRow, 0.0);
            solver2->setRowUpper(iRow, 0.0);
            int iColumn = j + numberColumns;
            solver2->setInteger(iColumn);
            std::string name = solver2->getRowName(iRow);
            name += "_int";
            solver2->setColName(iColumn, name);
          }
        }
      }
      if (fudgeObjective || addSlacks) {
        modifiedModel = true;
        if (fudgeObjective && addSlacks) {
          buffer.str("");
          buffer << "Objective integer added with "
                 << fudgeObjective << " elements and "
                 << addSlacks << " Integer slacks added";
        } else if (fudgeObjective) {
          // just objective
          buffer.str("");
          buffer << "Objective integer added with "
                 << fudgeObjective << " elements",
            more2 &= ~1024;
        } else {
          // just slacks
          buffer.str("");
          buffer << addSlacks << " Integer slacks added",
            more2 &= ~512;
        }
      } else {
        more2 &= ~(512 | 1024);
      }
      parameters_[CbcParam::MOREMOREMIPOPTIONS]->setVal(more2);
    }
    if (modifiedModel) {
      printGeneralMessage(model_, buffer.str());
      truncateColumns = numberColumns;
    }
  }
  babModel_->assignSolver(solver2);
  babModel_->setOriginalColumns(process.originalColumns(),
    truncateColumns);
  babModel_->initialSolve();
#if CBC_USE_INITIAL_TIME == 2
  // time starts from here?
  time1Elapsed = CoinGetTimeOfDay();
  time1 = CoinCpuTime();
  if (babModel_->useElapsedTime())
    babModel_->setDblParam(CbcModel::CbcStartSeconds,
      CoinGetTimeOfDay());
  else
    babModel_->setDblParam(CbcModel::CbcStartSeconds,
      CoinCpuTime());
  // babModel_->setMaximumSeconds(timeLeft - (CoinCpuTime() -
  // time2));
#endif

  // preprocHandler (if created) is intentionally left alive here: run()'s
  // caller-side cleanup (after the cgraph/clique-strengthening phase that
  // follows this call) prints the phase-end banner through it, then restores
  // process's handler and deletes it. See the "Print overall preprocessing
  // phase-end banner" block in run().
  return 0;
}

// ###########################################################################
// ###########################################################################

// Extracted from CbcSolver::run() lines 10945-11467 (BAB case postprocessing + result reporting)
// This is the postprocess block that runs after branch-and-bound completes.
// Return: 0 = ok (caller should break out of BAB case), 3 = caller should return returnCode from run().

int CbcSolver::postprocess(
  CglPreProcess &process,
  OsiClpSolverInterface *clpSolver, ClpSimplex *lpSolver,
  OsiClpSolverInterface *originalSolver,
  CbcSolverStatistics &statistics,
  double time1, double time1Elapsed,
  int &returnCode,
  int callBack(CbcModel *currentSolver, int whereFrom),
  ampl_info *info)
{
  std::ostringstream buffer;
  double *bestSolution = NULL;
  // time2 was set just before this block in run(): time2 = CoinCpuTime() + CoinCpuTimeJustChildren()
  double time2 = CoinCpuTime() + CoinCpuTimeJustChildren();
  double totalTime = parameters_.getTotalTime() + (time2 - time1);
  int testOsiOptions = parameters_[CbcParam::TESTOSI]->intVal();
  // In run(), cbcParamCode == CbcParam::BAB for this entire block (the
  // STRENGTHEN action, which used to select an alternate branch here, has
  // been removed -- it was never wired to a push function after the run()
  // refactor and had become dead code).
  int cbcParamCode = CbcParam::BAB;

  // TODO: saveCoinModel and saveTightenedModel are run()-scope locals used only
  // in the AMPL expanded-knapsack path. Stubbed here — wire them in if AMPL
  // knapsack support is needed.
  // CoinModel saveCoinModel;
  // CoinModel saveTightenedModel;

  if (babModel_->getMinimizationObjValue() < 1.0e50 && cbcParamCode == CbcParam::BAB) {
    // post process
    int n;
    if (preProcess_) {
      n = saveSolver_->getNumCols();
      bestSolution = new double[n];
#ifndef CBC_OTHER_SOLVER
      OsiClpSolverInterface *clpSolver = getClpSolver(babModel_->solver());
#else
      OsiCpxSolverInterface *clpSolver = dynamic_cast< OsiCpxSolverInterface * >(
        babModel_->solver());
#endif
      // Save bounds on processed model
      const int *originalColumns = process.originalColumns();
      int numberColumns2 = clpSolver->getNumCols();
      double *lower2 = new double[n];
      double *upper2 = new double[n];
      for (int i = 0; i < n; i++) {
        lower2[i] = COIN_DBL_MAX;
        upper2[i] = -COIN_DBL_MAX;
      }
      const double *columnLower = clpSolver->getColLower();
      const double *columnUpper = clpSolver->getColUpper();
      for (int i = 0; i < numberColumns2; i++) {
        int jColumn = originalColumns[i];
        if (jColumn < n) {
          lower2[jColumn] = columnLower[i];
          upper2[jColumn] = columnUpper[i];
        }
      }
#ifndef CBC_OTHER_SOLVER
      ClpSimplex *lpSolver = clpSolver->getModelPtr();
      lpSolver->setSpecialOptions(
        lpSolver->specialOptions() | IN_BRANCH_AND_BOUND); // say is Cbc (and in branch and
                                                           // bound)
#endif
      // put back any saved solutions
      putBackOtherSolutions(babModel_, &model_, &process);
      // Ensure the best integer solution is loaded into the solver before
      // postProcess, with integer variables FIXED to their B&B values.
      // Without this, postProcess calls resolve() on the input solver which
      // moves the solution to the LP optimal at the terminal B&B node —
      // a fractional solution that back-substitutes with many fractional
      // integers in the original model.  Fixing integer bounds forces the
      // LP re-solve to return the B&B solution (continuous variables become
      // LP-optimal given fixed integers).  We restore bounds afterward.
      std::vector< double > babLbSave, babUbSave;
      if (babModel_->bestSolution()) {
        const double *bs = babModel_->bestSolution();
        int nBabCols = babModel_->getNumCols();
        const double *bsLb = babModel_->solver()->getColLower();
        const double *bsUb = babModel_->solver()->getColUpper();
        babLbSave.assign(bsLb, bsLb + nBabCols);
        babUbSave.assign(bsUb, bsUb + nBabCols);
        for (int j = 0; j < nBabCols; j++) {
          if (babModel_->isInteger(j)) {
            double v = floor(bs[j] + 0.5);
            babModel_->solver()->setColLower(j, v);
            babModel_->solver()->setColUpper(j, v);
          }
        }
        // SOS sets: postprocessing fixes only the integer variables before
        // its last LP on the original model, so that LP can move continuous
        // SOS members and break the SOS conditions (a2 = a3 = 1 in an SOS1
        // set, say).  Fix the members that are zero in the solution at zero
        // in the original model; any solution of the LP is then still valid.
        // model_ has the SOS objects in the original numbering (sets read
        // from a file are turned into objects too).
        {
          const int nOriginal = saveSolver_->getNumCols();
          std::vector< char > sosMember(nOriginal, 0);
          bool anySos = false;
          for (int iObj = 0; iObj < model_.numberObjects(); iObj++) {
            const CbcSOS *sos = dynamic_cast< const CbcSOS * >(model_.object(iObj));
            if (!sos)
              continue;
            for (int k = 0; k < sos->numberMembers(); k++) {
              const int j = sos->members()[k];
              if (j >= 0 && j < nOriginal) {
                sosMember[j] = 1;
                anySos = true;
              }
            }
          }
          if (anySos) {
            const double *lower = saveSolver_->getColLower();
            const double *upper = saveSolver_->getColUpper();
            for (int i = 0; i < nBabCols; i++) {
              const int j = originalColumns[i];
              if (j >= 0 && j < nOriginal && sosMember[j] && fabs(bs[i]) <= 1.0e-14
                && lower[j] <= 0.0 && upper[j] >= 0.0) {
                saveSolver_->setColLower(j, 0.0);
                saveSolver_->setColUpper(j, 0.0);
              }
            }
          }
        }
        babModel_->solver()->setColSolution(bs);
      }
      setPreProcessingMode(babModel_->solver(), 2);
      {
        FILE *ppfp = babModel_->messageHandler()->filePointer();
        if (!ppfp)
          ppfp = stdout;
        const bool u8 = CbcOutput::useUtf8();
        const int ll = babModel_->messageHandler()->logLevel();
        const bool inlineSummary = ll == 1 && !parameters_[CbcParam::PREPROCTIMES]->modeVal();

        // postProcDeadline_ is left at -1.0 (unlimited) for now — aborting
        // postprocessing mid-way would discard the B&B solution just found.
        // The deadline plumbing exists in CglPreProcess so it can be wired
        // in once postprocessing is fast/robust enough to bound safely.
        process.setPostProcDeadline(-1.0);

        double ppStart = CoinWallclockTime();
        if (ll >= 1) {
          fprintf(ppfp, inlineSummary ? "\n%s ... " : "\n%s\n\n",
            CoinTable::phaseStart("Postprocessing", u8).c_str());
          fflush(ppfp);
        }
        process.postProcess(*babModel_->solver());
        double ppElapsed = CoinWallclockTime() - ppStart;
        statistics.postprocess_time = ppElapsed;
        if (ll >= 1 && parameters_[CbcParam::PREPROCTIMES]->modeVal())
          CbcOutput::printPreprocessTimes(ppfp, u8, process.stats(), true, ppElapsed);
        if (ll >= 1) {
          fprintf(ppfp, inlineSummary ? "%s done in %.3gs\n" : "%s Postprocessing complete \xe2\x80\x94 Time: %.3gs\n",
            u8 ? "\xe2\x9c\x94" : "OK", ppElapsed);
          // Warn if postprocessing consumed a surprisingly large amount of
          // time so the anomaly is always visible in logs (this phase runs
          // after the result/stats/sol files are normally written, so a
          // silent multi-hundred-second postprocessing phase can otherwise
          // look identical to an external-watchdog kill with no diagnostic).
          double solveElapsed = babModel_->getCurrentSeconds();
          if (ppElapsed > 30.0 && ppElapsed > 0.1 * solveElapsed) {
            fprintf(ppfp,
              "  Warning: postprocessing took %.0fs (%.0f%% of solve time %.0fs)."
              " This may push total runtime past the time limit.\n",
              ppElapsed, 100.0 * ppElapsed / std::max(solveElapsed, 1.0),
              solveElapsed);
          }
          fflush(ppfp);
        }
      }
      // Restore B&B solver bounds after postProcess.
      if (!babLbSave.empty()) {
        int nBabCols = (int)babLbSave.size();
        for (int j = 0; j < nBabCols; j++) {
          babModel_->solver()->setColLower(j, babLbSave[j]);
          babModel_->solver()->setColUpper(j, babUbSave[j]);
        }
      }
      setPreProcessingMode(saveSolver_, 0);
#ifdef COIN_DEVELOP
      if (model_.bestSolution() && fabs(model_.getMinimizationObjValue() - babModel_->getMinimizationObjValue()) < 1.0e-8) {
        const double *b1 = model_.bestSolution();
        const double *b2 = saveSolver_->getColSolution();
        const double *columnLower = saveSolver_->getColLower();
        const double *columnUpper = saveSolver_->getColUpper();
        for (int i = 0; i < n; i++) {
          if (fabs(b1[i] - b2[i]) > 1.0e-7) {
            printf("%d %g %g %g %g\n", i, b1[i], b2[i],
              columnLower[i], columnUpper[i]);
          }
        }
      }
#endif
      bool tightenB = false;
      if (testOsiOptions < 0) {
        int n = babModel_->numberObjects();
        for (int i = 0; i < n; i++) {
          const OsiObject *obj = babModel_->object(i);
          if (!dynamic_cast< const CbcSimpleInteger * >(obj)) {
            tightenB = true;
            break;
          }
        }
      }
      // Solution now back in saveSolver_
      // Double check bounds
      columnLower = saveSolver_->getColLower();
      columnUpper = saveSolver_->getColUpper();
      // skip tighten if not integer if ((process.options()&128)!=0)
      tightenB = false;
      int numberChanged = 0;
      if ((process.options() & 256) == 0) {
        for (int i = 0; i < n; i++) {
          if (!saveSolver_->isInteger(i) && !tightenB)
            continue;
          if (lower2[i] != COIN_DBL_MAX) {
            if (lower2[i] != columnLower[i] || upper2[i] != columnUpper[i]) {
              if (lower2[i] < columnLower[i] || upper2[i] > columnUpper[i]) {
#ifdef COIN_DEVELOP
                printf("odd bounds tighter");
                printf("%d bab bounds %g %g now %g %g\n",
                  i, lower2[i], upper2[i], columnLower[i],
                  columnUpper[i]);
#endif
              } else {
#ifdef COIN_DEVELOP
                printf("%d bab bounds %g %g now %g %g\n",
                  i, lower2[i], upper2[i], columnLower[i],
                  columnUpper[i]);
#endif
                numberChanged++;
                saveSolver_->setColLower(i, lower2[i]);
                saveSolver_->setColUpper(i, upper2[i]);
              }
            }
          }
        }
#ifdef JJF_ZERO
        // See if sos so we can fix
        OsiClpSolverInterface *osiclp = getClpSolver(saveSolver_);
        if (osiclp && osiclp->numberSOS()) {
          // SOS
          numberSOS_ = osiclp->numberSOS();
          const CoinSet *setInfo = osiclp->setInfo();
          int i;
          for (i = 0; i < numberSOS_; i++) {
            int type = setInfo[i].setType();
            int n = setInfo[i].numberEntries();
            const int *which = setInfo[i].which();
            int first = -1;
            int last = -1;
            for (int j = 0; j < n; j++) {
              int iColumn = which[j];
              if (fabs(solution[iColumn]) > 1.0e-7) {
                last = j;
                if (first < 0)
                  first = j;
              }
            }
            assert(last - first < type);
            for (int j = 0; j < n; j++) {
              if (j < first || j > last) {
                int iColumn = which[j];
                saveSolver_->setColLower(iColumn, 0.0);
                saveSolver_->setColUpper(iColumn, 0.0);
              }
            }
          }
        }
#endif
      }
      delete[] lower2;
      delete[] upper2;
      if (numberChanged) {
        buffer.str("");
        buffer << numberChanged << " bounds tightened after postprocessing"
               << std::endl;
        printGeneralMessage(model_, buffer.str());
      }
      // Repair pass: use original model constraints to fix incorrectly-rounded
      // integer variables after CglPreProcess back-substitution.  Use the
      // full pre-LP-presolve model (originalSolver_) when available, because
      // the LP solve dropping redundant rows from model_.solver() can hide
      // constraint violations in those rows.
      // userRowsSolver_ is the user's model before the pre-root steps
      // changed its rows (see run()); check against it when there is one.
      OsiClpSolverInterface *fullModel = standaloneUserRowsSolver_ ? standaloneUserRowsSolver_
        : originalSolver_                                          ? originalSolver_
        : userRowsSolver_                                          ? userRowsSolver_
                                                                   : getClpSolver(originalSolver);
      // saveSolverFeasible tracks whether saveSolver_'s current solution is
      // already row/bound-feasible for the full original model. It is
      // (re)computed before and, if the repair pass ran, after that pass, so
      // it can also be used below to decide whether originalSolver->resolve()
      // is needed at all (see LP2 note below).
      bool onlyContinuousBounds = false;
      bool saveSolverFeasible = fullModel
        && CbcPostprocessSolutionIsFeasible(saveSolver_, fullModel, 1.0e-6, &onlyContinuousBounds);
      {
        // The repair pass's row-by-row propagation/tabu-search phases can be
        // expensive on large models, and (as found investigating a postprocess
        // infeasibility on MIPLIB's "fiball") its own heuristics can introduce
        // NEW violations in rows it isn't even aware of (it only reasons about
        // pure-integer rows) when "fixing" a row that wasn't actually broken.
        // So only invoke it when the back-substituted solution genuinely has a
        // constraint violation somewhere in the full original model.
        if (saveSolverFeasible) {
          if (model_.messageHandler()->logLevel() >= 2) {
            buffer.str("");
            buffer << "Postprocess solution already feasible - skipping repair pass"
                   << std::endl;
            printGeneralMessage(model_, buffer.str());
          }
        } else if (onlyContinuousBounds) {
          // The rows and the integer variables' bounds are satisfied, and
          // only continuous variables are outside their bounds (on MIPLIB's
          // supportcase7, 7 of them at -1.4e-6 with a lower bound of 0). The
          // repair pass only changes integer variables, so skip it: the LP
          // below recomputes the continuous variables.
          if (model_.messageHandler()->logLevel() >= 2) {
            buffer.str("");
            buffer << "Postprocess solution satisfies the rows but violates continuous variables' bounds by "
                   << CbcPostprocessSolutionViolation(saveSolver_->getColSolution(), fullModel)
                   << " (relative to the size of the bound) - skipping the repair pass"
                   << std::endl;
            printGeneralMessage(model_, buffer.str());
          }
        } else {
          if (fullModel && model_.messageHandler()->logLevel() >= 2
            && saveSolver_->getNumCols() >= fullModel->getNumCols()) {
            buffer.str("");
            buffer << "Postprocess solution violates the problem by "
                   << CbcPostprocessSolutionViolation(saveSolver_->getColSolution(), fullModel)
                   << " (relative to the size of the bound) - running the repair pass"
                   << std::endl;
            printGeneralMessage(model_, buffer.str());
          }
          CbcRepairPostprocessSolution(saveSolver_, fullModel, babModel_, process);
          // Repair may have fixed the violations it targeted -- recheck so
          // the LP2 skip below can still trigger when it did.
          saveSolverFeasible = fullModel && CbcPostprocessSolutionIsFeasible(saveSolver_, fullModel);
        }
      }
#ifndef CBC_OTHER_SOLVER
      // and original solver
      // Note: saveSolver_->initialSolve() (a cold-start LP re-solve of
      // saveSolver_) used to run here, but its result was never used --
      // bestSolution is populated from originalSolver->getColSolution()
      // below, and the bounds copied to originalSolver just below
      // (saveSolver_->getColLower()/getColUpper()) were already set by the
      // repair-pass/rounding block above, not by this LP solve. On large,
      // ill-conditioned instances this cold start (no presolve, no warm
      // start honoured by initialSolve()) could run for minutes; removing
      // it eliminates that cost with no change in the returned solution
      // (mipster commit 7219119e independently found and fixed the same
      // dead LP solve).
      originalSolver->setDblParam(OsiDualObjectiveLimit,
        COIN_DBL_MAX);
      assert(n >= originalSolver->getNumCols());
      n = originalSolver->getNumCols();
      originalSolver->setColLower(saveSolver_->getColLower());
      originalSolver->setColUpper(saveSolver_->getColUpper());
      // The LPs below used to run with no time limit: on MIPLIB's ofi
      // (-seconds 120, 4 threads) LP2 ran for 300 s after the search had
      // stopped on time. They now share one deadline (see
      // postprocessLpDeadline()). An LP stopped by it does not end optimal,
      // and the checks below then keep the solution that violates the problem
      // least, postprocessing's own included.
      const double lpDeadline = postprocessLpDeadline(*babModel_);
      ClpSimplex *originalClp = originalSolver->getModelPtr();
      // LP2: recovers values (mainly for continuous variables) in the full
      // original variable space consistent with the now-fixed integer
      // bounds. This LP can be almost as expensive as the root relaxation
      // itself on large/ill-conditioned instances (e.g. dano3mip took 100+s
      // here under a debug/ASan build) since only the ~500 integer columns
      // are fixed -- everything else starts essentially unconstrained.
      //
      // Two ways to shrink or skip this solve:
      //  (a) if saveSolver_'s current solution is already feasible for the
      //      full original model's rows and column bounds (checked above for
      //      the repair pass), no re-optimization is needed at all for a valid MIP
      //      solution -- just carry that solution over directly.
      //  (b) otherwise, tighten/fix as many additional (mostly continuous)
      //      bounds as possible via bound propagation given the fixed
      //      integers, before resolving, so the LP that Clp actually has to
      //      pivot on is as small as possible.
      if (saveSolverFeasible) {
        originalSolver->setColSolution(saveSolver_->getColSolution());
      } else {
        // LP2 replaces saveSolver_'s solution: keep it, and how far it is
        // from feasible, to fall back on if LP2 does worse (see below).
        const bool checkLp2 = fullModel && n >= fullModel->getNumCols();
        std::vector< double > postSolution(saveSolver_->getColSolution(),
          saveSolver_->getColSolution() + n);
        const double postViolation = checkLp2
          ? CbcPostprocessSolutionViolation(postSolution.data(), fullModel)
          : COIN_DBL_MAX;
        // If only continuous variables' bounds are violated, the integer
        // values are right and only the LP with them fixed has to be solved
        // again. Skip LP2 then and solve that LP from scratch (below): on
        // MIPLIB's supportcase7, LP2 took 400 to 530 s (135,000 to 172,000
        // iterations from babModel_'s basis) and still violated the problem
        // by about 1e-5, while the LP from scratch took 0.4 s.
        const bool runLp2 = !(onlyContinuousBounds && checkLp2);
        if (runLp2) {
          CbcBoundPropagation bp;
          const double bpRemaining = std::max(
            babModel_->getMaximumSeconds() - babModel_->getCurrentSeconds(), 1.0);
          bp.run(originalSolver, NULL, 0, CbcBoundPropagation::MILPbt, 20,
            babModel_->useElapsedTime(), bpRemaining, CoinGetTimeOfDay());
          // basis
          CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(
            babModel_->solver()->getWarmStart());
          originalSolver->setBasis(*basis);
          delete basis;
          applyPostprocessLpDeadline(*babModel_, originalClp, lpDeadline);
          originalSolver->resolve();
          if (!originalSolver->isProvenOptimal()) {
            // try all slack
            CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(
              babModel_->solver()->getEmptyWarmStart());
            originalSolver->setBasis(*basis);
            delete basis;
            applyPostprocessLpDeadline(*babModel_, originalClp, lpDeadline);
            originalSolver->initialSolve();
            OsiClpSolverInterface *osiclp = getClpSolver(originalSolver);
            if (osiclp)
              osiclp->getModelPtr()->checkUnscaledSolution();
          }
        }
        // assert(originalSolver->isProvenOptimal());
        // LP2 starts from the basis of babModel_'s (preprocessed) model and
        // the bounds the propagation above gives, and on a badly scaled model
        // it can stop at a solution that violates the problem. On MIPLIB's
        // supportcase7 with -preprocess papilo it gave 111 rows violated by
        // more than 1e-6 (up to 5.9e-5) and an objective 0.22 better than the
        // optimum, although the same integer values with the LP solved from
        // scratch give the optimum. So check its solution. If it is not
        // feasible, solve the LP again with saveSolver_'s bounds from an
        // all-slack basis (presolve, dual simplex); if that does not give a
        // feasible solution either, keep whichever of the solutions (LP2's,
        // the new LP's, postprocessing's) violates the problem least.
        // Without LP2, this is the only LP.
        // Clp status 3: stopped on the time (or iteration) limit
        const bool lpStopped = runLp2 && !originalSolver->isProvenOptimal()
          && originalClp->status() == 3;
        if (checkLp2) {
          const double tolerance = 1.0e-6;
          const bool lpOptimal = runLp2 && originalSolver->isProvenOptimal();
          const double lpViolation = runLp2
            ? CbcPostprocessSolutionViolation(originalSolver->getColSolution(), fullModel)
            : COIN_DBL_MAX;
          if (!lpOptimal || lpViolation > tolerance) {
            std::vector< double > lpSolution;
            if (runLp2)
              lpSolution.assign(originalSolver->getColSolution(),
                originalSolver->getColSolution() + n);
            originalSolver->setColLower(saveSolver_->getColLower());
            originalSolver->setColUpper(saveSolver_->getColUpper());
            CoinWarmStartBasis *slack = dynamic_cast< CoinWarmStartBasis * >(
              originalSolver->getEmptyWarmStart());
            originalSolver->setWarmStart(slack);
            delete slack;
            bool saveDual, savePresolve;
            OsiHintStrength saveDualStrength, savePresolveStrength;
            originalSolver->getHintParam(OsiDoDualInInitial, saveDual, saveDualStrength);
            originalSolver->getHintParam(OsiDoPresolveInInitial, savePresolve, savePresolveStrength);
            originalSolver->setHintParam(OsiDoDualInInitial, true, OsiHintTry);
            originalSolver->setHintParam(OsiDoPresolveInInitial, true, OsiHintTry);
            applyPostprocessLpDeadline(*babModel_, originalClp, lpDeadline);
            originalSolver->initialSolve();
            originalSolver->setHintParam(OsiDoDualInInitial, saveDual, saveDualStrength);
            originalSolver->setHintParam(OsiDoPresolveInInitial, savePresolve, savePresolveStrength);
            const bool newOptimal = originalSolver->isProvenOptimal();
            const bool newStopped = !newOptimal && originalClp->status() == 3;
            const double newViolation = CbcPostprocessSolutionViolation(
              originalSolver->getColSolution(), fullModel);
            const char *kept = "the new LP's";
            double keptViolation = newViolation;
            if (!newOptimal || newViolation > tolerance) {
              if (runLp2 && lpViolation < keptViolation) {
                kept = "the first LP's";
                keptViolation = lpViolation;
                originalSolver->setColSolution(lpSolution.data());
              }
              if (postViolation < keptViolation) {
                kept = "postprocessing's";
                keptViolation = postViolation;
                originalSolver->setColSolution(postSolution.data());
              }
            }
            buffer.str("");
            if (runLp2) {
              buffer << "Postprocessing: the LP with the integer variables fixed "
                     << (lpOptimal ? "ended optimal"
                          : lpStopped ? "stopped on the time limit" : "did not end optimal")
                     << " with a solution violating the problem by " << lpViolation
                     << "; solved again from scratch it "
                     << (newOptimal ? "ended optimal"
                          : newStopped ? "stopped on the time limit" : "did not end optimal")
                     << ", violation " << newViolation
                     << "; kept " << kept << " solution (violation " << keptViolation
                     << "; before the LP " << postViolation << ")" << std::endl;
              printGeneralMessage(model_, buffer.str());
            } else if (keptViolation > tolerance
              || model_.messageHandler()->logLevel() >= 2) {
              buffer << "Postprocessing: the LP with the integer variables fixed, solved from scratch, "
                     << (newOptimal ? "ended optimal"
                          : newStopped ? "stopped on the time limit" : "did not end optimal")
                     << ", violation " << newViolation
                     << "; kept " << kept << " solution (violation " << keptViolation
                     << "; before the LP " << postViolation << ")" << std::endl;
              printGeneralMessage(model_, buffer.str());
            }
            if (keptViolation > tolerance) {
              buffer.str("");
              buffer << "Warning: the solution after postprocessing violates the problem by "
                     << keptViolation << " (relative to the size of the bound)" << std::endl;
              printGeneralMessage(model_, buffer.str());
            }
          } else if (model_.messageHandler()->logLevel() >= 2) {
            buffer.str("");
            buffer << "Postprocessing: the LP with the integer variables fixed is feasible (violation "
                   << lpViolation << "; before the LP " << postViolation << ")" << std::endl;
            printGeneralMessage(model_, buffer.str());
          }
        } else if (runLp2 && !originalSolver->isProvenOptimal()) {
          // Without the full model the solutions can't be compared. An LP
          // that did not end optimal (stopped on the time limit, say) leaves
          // an unfinished iterate, so keep postprocessing's solution.
          originalSolver->setColSolution(postSolution.data());
          buffer.str("");
          buffer << "Postprocessing: the LP with the integer variables fixed "
                 << (lpStopped ? "stopped on the time limit" : "did not end optimal")
                 << "; kept postprocessing's solution" << std::endl;
          printGeneralMessage(model_, buffer.str());
        }
      }
      clearClpTimeLimits(originalClp);
#endif
      babModel_->assignSolver(saveSolver_);
      memcpy(bestSolution, originalSolver->getColSolution(),
        n * sizeof(double));
      // The "already feasible" fast path just above only calls
      // originalSolver->setColSolution() (no resolve()), so its underlying
      // ClpSimplex's cached objectiveValue() can still reflect whatever
      // *earlier* solve last ran on it -- OsiClpSolverInterface::getObjValue()
      // returns that stale cache verbatim once any iterations have been
      // recorded, instead of recomputing from the column solution just
      // copied in. The commit that removed the setObjValue() call which used
      // to live here ("try and improve solution file on max node/time")
      // assumed the objective was "already set" elsewhere, but nothing
      // downstream recomputes it either: babModel_->getMinimizationObjValue()
      // (read by every setBestSolution()/deleteSolutions() call below, and
      // by the final "Objective value:" print) simply returns babModel_'s
      // own pre-postprocessing bestObjective_ unchanged, so it can disagree
      // with the solution actually returned -- exactly what happened on
      // supportcase7 (console printed -1131.84, matching neither the
      // pre-postprocess incumbent nor BKS, while the .sol file's
      // independently-recomputed header, and the postprocessing sanity
      // check's own re-solve, both landed on the correct -1132.22). Force a
      // fresh recompute here, mirroring the -solu file writer's own
      // "lpSolver->computeObjectiveValue(false)" safeguard, so the console
      // objective and .sol file can never disagree again.
      originalSolver->getModelPtr()->computeObjectiveValue(false);
      babModel_->setObjValue(originalSolver->getObjValue());
      // putBackOtherSolutions() (called earlier in this preProcess_ branch)
      // already pushed any EXTRA saved solutions (indices 1..N-1) into
      // model_, but deliberately skipped index 0 (the best) to avoid
      // running a second, full CglPreProcess::postProcess() call for the
      // identical best solution (this can cost minutes on very large
      // models, e.g. z26's 850513-row original formulation).
      // bestSolution/n above are that same best solution, already computed
      // by this branch's own postProcess() call, so reuse them to populate
      // model_'s best slot here instead.
      if (babModel_->numberSavedSolutions() > 1) {
        model_.setBestSolution(bestSolution, n,
          babModel_->getMinimizationObjValue(), false);
      }
    } else {
      n = babModel_->solver()->getNumCols();
      bestSolution = new double[n];
      memcpy(bestSolution, babModel_->solver()->getColSolution(),
        n * sizeof(double));
      babModel_->setObjValue(babModel_->solver()->getObjValue());
#ifndef CBC_OTHER_SOLVER
      // and put back bounds in very original solver
      ClpSimplex *original = originalSolver->getModelPtr();
      double *lower = original->columnLower();
      double *upper = original->columnUpper();
      int n2 = original->numberColumns();
      memcpy(lower, babModel_->solver()->getColLower(),
        n2 * sizeof(double));
      memcpy(upper, babModel_->solver()->getColUpper(),
        n2 * sizeof(double));
      // Same deadline as the LPs after postprocessing (see
      // postprocessLpDeadline()); the solution of this LP is replaced by
      // bestSolution below anyway.
      applyPostprocessLpDeadline(*babModel_, original,
        postprocessLpDeadline(*babModel_));
      originalSolver->resolve();
      clearClpTimeLimits(original);
#endif
    }
    if (returnMode_ == 1 && model_.numberSavedSolutions() < 2) {
      model_.deleteSolutions();
      model_.setBestSolution(bestSolution, n,
        babModel_->getMinimizationObjValue());
    }
    babModel_->deleteSolutions();
    babModel_->setBestSolution(
      bestSolution, n, babModel_->getMinimizationObjValue());
#ifndef CBC_OTHER_SOLVER
    // Copy bestSolution back into originalSolver and fix integer bounds.
    // A full LP re-solve used to run here (with OsiDoPresolveInResolve
    // enabled), but its result was dead: babExecuteSearchAndPostprocess()
    // unconditionally overwrites lpSolver->primalColumnSolution() from
    // bestSolution right after postprocess() returns, recomputes the row
    // solution as A*bestSolution, and sets the objective from
    // babModel_->getObjValue() -- so this resolve's own solution/duals were
    // always discarded. On large/ill-conditioned instances it could run for
    // tens of seconds; removing it eliminates that cost with no behavior
    // change (mipster commit 7219119e independently found and fixed the
    // same dead LP solve, calling it "LP3").
    // TODO: if dual values on the original model are ever needed (e.g. for
    // sensitivity analysis after the solve), reinstate a resolve here.
    {
      ClpSimplex *original = originalSolver->getModelPtr();
      double *lower = original->columnLower();
      double *upper = original->columnUpper();
      double *solution = original->primalColumnSolution();
      int n = original->numberColumns();
      // assert (!n||n==babModel_->solver()->getNumCols());
      for (int i = 0; i < n; i++) {
        solution[i] = bestSolution[i];
        if (originalSolver->isInteger(i)) {
          lower[i] = solution[i];
          upper[i] = solution[i];
        }
      }
    }
#endif
    checkSOS(babModel_, babModel_->solver());
  } else if (model_.bestSolution() && cbcParamCode == CbcParam::BAB && model_.getMinimizationObjValue() < 1.0e50 && preProcess_) {
    buffer.str("");
    buffer << "Restoring heuristic best solution of "
           << model_.getMinimizationObjValue();
    printGeneralMessage(model_, buffer.str());
    int n = saveSolver_->getNumCols();
    bestSolution = new double[n];
    // Put solution now back in saveSolver_
    saveSolver_->setColSolution(model_.bestSolution());
    babModel_->assignSolver(saveSolver_);
    saveSolver_ = NULL;
    babModel_->setMinimizationObjValue(
      model_.getMinimizationObjValue());
    memcpy(bestSolution, babModel_->solver()->getColSolution(),
      n * sizeof(double));
#ifndef CBC_OTHER_SOLVER
    // and put back in very original solver
    {
      ClpSimplex *original = originalSolver->getModelPtr();
      double *lower = original->columnLower();
      double *upper = original->columnUpper();
      double *solution = original->primalColumnSolution();
      int n = original->numberColumns();
      // assert (!n||n==babModel_->solver()->getNumCols());
      for (int i = 0; i < n; i++) {
        solution[i] = bestSolution[i];
        if (originalSolver->isInteger(i)) {
          lower[i] = solution[i];
          upper[i] = solution[i];
        }
      }
      // basis
      CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(
        babModel_->solver()->getWarmStart());
      originalSolver->setBasis(*basis);
      delete basis;
    }
#endif
  }
#ifndef CBC_OTHER_SOLVER
  else if (statusUserFunction_[0])
    clpSolver = getClpSolver(babModel_->solver());
  lpSolver = clpSolver->getModelPtr();
  // numberChanged and changed come from the outer BAB scope in run().
  // Under normal builds (UNSAFE_FOR_LAZY_CUTS not defined), changed is always NULL
  // and numberChanged (outer) is always 0, so this block is a no-op.
  // If UNSAFE_FOR_LAZY_CUTS support is needed, pass them as parameters.
  // The user's rows back before the row activities are computed below, so
  // that the solution file shows the user's rows (see userRowsSolver_).
  restoreUserRows(originalSolver);
#endif
  if (cbcParamCode == CbcParam::BAB) {
#ifndef CBC_OTHER_SOLVER
    // move best solution (should be there -- but ..)
    int n = lpSolver->getNumCols();
    if (bestSolution) {
      memcpy(lpSolver->primalColumnSolution(), bestSolution,
        n * sizeof(double));
      // now see what that does to row solution
      int numberRows = lpSolver->numberRows();
      double *rowSolution = lpSolver->primalRowSolution();
      memset(rowSolution, 0, numberRows * sizeof(double));
      lpSolver->clpMatrix()->times(1.0, bestSolution, rowSolution);
      lpSolver->setObjectiveValue(babModel_->getObjValue());
    }
    if (parameters_[CbcParam::DEBUGFILE]->fileName() == "create" && bestSolution) {
      ClpParamUtils::saveSolution(lpSolver, "debug.file");
    }
#else
    if (bestSolution) {
      model_.solver()->setColSolution(bestSolution);
    }
#endif
    delete saveSolver_;
    saveSolver_ = nullptr;
    delete[] bestSolution;
    // Status 5 (the search was stopped by an event, a ctrl-c among them) is
    // set together with secondary status 5, "user event" below, so it needs
    // the same prefix as status 1; "User ctrl-c" ran into it ("User
    // ctrl-cuser event").
    std::string statusName[] = {
      "", "Stopped on ", "Run abandoned", "", "", "Stopped on "
    };
    std::string minor[] = {
      "Optimal solution found",
      "Linear relaxation infeasible",
      "Optimal solution found (within gap tolerance)",
      "node limit",
      "time limit",
      "user event",
      "solution limit",
      "Linear relaxation unbounded",
      "Problem proven infeasible",
      "memory limit"
    };
    int iStat = babModel_->status();
    int iStat2 = babModel_->secondaryStatus();
    if (!iStat && !iStat2 && !bestSolution)
      iStat2 = 8;
    if (!iStat && iStat2 == 1 && bestSolution)
      iStat2 = 0; // solution and search completed
    statistics.seconds = time2 - time1;
    statistics.sys_seconds = CoinSysTime();
    statistics.elapsed_seconds = CoinWallclockTime() - time1Elapsed;
    statistics.obj = babModel_->getObjValue();
    // getObjValue() and getBestPossibleObjValue() are in the model's own
    // sense; the two root objectives are kept as for a minimisation.
    const double objSense = babModel_->solver()->getObjSense();
    statistics.bound = babModel_->getBestPossibleObjValue();
    statistics.continuous = babModel_->getContinuousObjective() * objSense;
    statistics.tighter = babModel_->rootObjectiveAfterCuts() * objSense;
    statistics.nodes = babModel_->getNodeCount();
    statistics.iterations = babModel_->getIterationCount();
    statistics.result = statusName[iStat] + minor[iStat2];
    buffer.str("");
    buffer << std::endl
           << "Result - "
           << statusName[iStat].c_str() << minor[iStat2].c_str()
           << std::endl;
    printGeneralMessage(model_, buffer.str());
    buffer.str("");
    if (babModel_->bestSolution()) {
      /* This is an important value
         - don't lose too much precision but try
         and make pretty - suggestions welcome -
         so back to sprintf */
      char line[20];
      sprintf(line, "%.12g", babModel_->getObjValue());
      buffer << "Objective value:                "
             << line << std::endl;
    } else {
      buffer << "No feasible solution found\n";
    }
    if (iStat2 >= 2 && iStat2 <= 6) {
      bool minimizing = babModel_->solver()->getObjSense() > 0.0;
      std::string tmp = minimizing ? "Lower" : "Upper";
      const double bound = babModel_->getBestPossibleObjValue();
      // No bound is known when the time limit stopped the first LP.
      const bool haveBound = fabs(bound) < 1.0e50;
      buffer << tmp << " bound:                    ";
      if (haveBound)
        buffer << bound << std::endl;
      else
        buffer << (minimizing ? "-inf" : "inf") << std::endl;
      if (babModel_->bestSolution() && haveBound) {
        buffer << "Gap:                            "
               << (babModel_->getObjValue() - babModel_->getBestPossibleObjValue()) / fabs(babModel_->getBestPossibleObjValue()) << std::endl;
      }
    }
    buffer << "Enumerated nodes:               "
           << babModel_->getNodeCount() + babModel_->getExtraNodeCount();
    if (babModel_->getExtraNodeCount())
      buffer << "     (from fathoming " << babModel_->getExtraNodeCount() << ")";
    buffer << std::endl;
    buffer << "Total iterations:               ";
    buffer << babModel_->getIterationCount()
        + babModel_->numberExtraIterations()
           << std::endl;
#if CBC_QUIET == 0
    if (interactiveMode_) {
      if (babModel_->useElapsedTime())
        buffer << "Time (B&C, Wallclock seconds):  "
               << CoinGetTimeOfDay() - time1Elapsed << std::endl;
      else
        buffer << "Time (B&C, CPU seconds):        "
               << CoinCpuTime() - time1 << std::endl;
    }
#endif
    printGeneralMessage(model_, buffer.str());
    int returnCode_local = 0;
    if (callBack != NULL)
      returnCode_local = callBack(babModel_, 5);
    if (returnCode_local) {
      // exit if user wants
      model_.moveInfo(*babModel_);
      delete babModel_;
      babModel_ = NULL;
      returnCode = returnCode_local;
      return 3;
    }
    if (info && statusUserFunction_[0]) {
      clpSolver = getClpSolver(babModel_->solver());
      lpSolver = clpSolver->getModelPtr();
      double value = babModel_->getObjValue();
      char buf[300];
      int pos = 0;
      if (iStat == 0) {
        if (fabs(value) < 1.0e40) {
          pos += sprintf(buf + pos, "optimal,");
        } else {
          // infeasible
          iStat = 1;
          pos += sprintf(buf + pos, "infeasible,");
        }
      } else if (iStat == 1) {
        if (iStat2 != 6)
          iStat = 3;
        else
          iStat = 4;
        pos += sprintf(buf + pos, "stopped on %s,",
          minor[iStat2].c_str());
      } else if (iStat == 2) {
        iStat = 7;
        pos += sprintf(buf + pos, "stopped on difficulties,");
      } else if (iStat == 5) {
        iStat = 3;
        pos += sprintf(buf + pos, "stopped on ctrl-c,");
      } else {
        pos += sprintf(buf + pos, "status unknown,");
        iStat = 6;
      }
      info->problemStatus = iStat;
      info->objValue = value;
      if (fabs(value) < 1.0e40) {
        int precision = ampl_obj_prec();
        if (precision > 0)
          pos += sprintf(buf + pos, " objective %.*g", precision,
            value);
        else
          pos += sprintf(buf + pos, " objective %g", value);
      }
      sprintf(buf + pos, "\n%d nodes, %d iterations, %g seconds",
        babModel_->getNodeCount(),
        babModel_->getIterationCount(), totalTime);
      if (bestSolution) {
        free(info->primalSolution);
        if (!numberKnapsack_) {
          info->primalSolution = (double *)malloc(n * sizeof(double));
          CoinCopyN(lpSolver->primalColumnSolution(), n,
            info->primalSolution);
          int numberRows = lpSolver->numberRows();
          free(info->dualSolution);
          info->dualSolution = (double *)malloc(numberRows * sizeof(double));
          CoinCopyN(lpSolver->dualRowSolution(), numberRows,
            info->dualSolution);
        } else {
          // expanded knapsack
          info->dualSolution = NULL;
          // TODO: saveCoinModel and saveTightenedModel are run()-scope locals.
          // Wire them in if AMPL expanded-knapsack support is needed.
          // int numberColumns = saveCoinModel.numberColumns();
          // info->primalSolution = (double *)malloc(numberColumns * sizeof(double));
          // afterKnapsack(saveTightenedModel, whichColumn_,
          //   knapsackStart_, knapsackRow_, numberKnapsack_,
          //   lpSolver->primalColumnSolution(),
          //   info->primalSolution, 1);
          info->primalSolution = NULL; // stub
        }
      } else {
        info->primalSolution = NULL;
        info->dualSolution = NULL;
      }
      // put buffer into info
      strcpy(info->buffer, buf);
    }
  } else {
    buffer.str("");
    buffer << "Model strengthened - now has "
           << clpSolver->getNumRows() << " rows";
    printGeneralMessage(model_, buffer.str());
  }
  time1 = time2;
  if (statusUserFunction_[0]) {
    // keep if going to be destroyed
    OsiSolverInterface *solver = babModel_->solver();
    OsiClpSolverInterface *clpSolver = getClpSolver(solver);
    ClpSimplex *lpSolver2 = clpSolver->getModelPtr();
    if (lpSolver == lpSolver2)
      babModel_->setModelOwnsSolver(false);
  }
  // delete babModel_;
  // babModel_=NULL;
  return 0;
}
#ifdef CLP_OLD_STYLE
// !!!!! next use CbcOutput
// Format a time value (seconds) with dynamic precision:
//   t < 1   → 3 decimal places  e.g. "0.001"
//   t < 10  → 2 decimal places  e.g. "1.23"
//   t < 100 → 1 decimal place   e.g. "43.2"
//   t >= 100→ 0 decimal places  e.g. "99876"
static std::string fmtTime(double t)
{
  char buf[32];
  if (t < 1.0)
    std::snprintf(buf, sizeof(buf), "%.3f", t);
  else if (t < 10.0)
    std::snprintf(buf, sizeof(buf), "%.2f", t);
  else if (t < 100.0)
    std::snprintf(buf, sizeof(buf), "%.1f", t);
  else
    std::snprintf(buf, sizeof(buf), "%.0f", t);
  return buf;
}
int oldStyleInitialSolve(CbcModel *model, double startTime)
{
  OsiClpSolverInterface *si = getClpSolver(model->solver());
  ClpSimplex *clpModel = si->getModelPtr();
  // Capture integer variable info before solve (solver may relax types internally)
  int numInts = 0;
  std::vector< int > intCols;
  int nc = si->getNumCols();
  for (int j = 0; j < nc; ++j) {
    if (!si->isContinuous(j))
      intCols.push_back(j);
  }
  numInts = static_cast< int >(intCols.size());
  // say in Cbc
  clpModel->setSpecialOptions(clpModel->specialOptions() | 0x01000000);
  si->initialSolve();
  FILE *outfp = model->messageHandler()->filePointer();
  if (!outfp)
    outfp = stdout;
  if (!si->isProvenOptimal()) {
    fprintf(outfp, "Model infeasible or unbounded");
    fflush(outfp);
    return -1;
  }
  // Compute fractional integer variable count for status line
  int numFrac = 0;
  if (numInts > 0) {
    const double *sol = si->getColSolution();
    for (int j : intCols) {
      double v = sol[j];
      double frac = std::fabs(v - std::floor(v));
      if (frac > 0.5)
        frac = 1.0 - frac;
      if (frac > 1e-5)
        ++numFrac;
    }
  }
  // very primitive for now
  int iters = clpModel->numberIterations();
  // Build summary line: "LP Optimal — Frac: N/M (P%)   Obj: X   Iters: N  "
  char summary[512];
  const bool u8 = CbcOutput::useUtf8();
  double elapsed = CoinGetTimeOfDay() - startTime;
  const std::string tStr = fmtTime(elapsed);
  if (numInts > 0 && numFrac >= 0) {
    double pct = (numInts > 0) ? 100.0 * numFrac / numInts : 0.0;
    std::snprintf(summary, sizeof(summary),
      "LP Optimal%sFrac: %d/%d (%.1f%%)   Obj: %g   Iters: %d   Time: %ss",
      CoinTable::dashSep(u8),
      numFrac, numInts, pct, clpModel->objectiveValue(), iters, tStr.c_str());
  } else {
    std::snprintf(summary, sizeof(summary),
      "LP Optimal%sObj: %g   Iters: %d   Time: %ss",
      CoinTable::dashSep(u8),
      clpModel->objectiveValue(), iters, tStr.c_str());
  }
  fprintf(outfp, "\n%s\n", CoinTable::phaseEnd(summary, u8).c_str());
  fflush(outfp);
  return 0;
}
#endif
// ###########################################################################
// ###########################################################################

// Extracted from CbcSolver::run() — called from babSetupAndRootLp() as the
// BAB pipeline's root-LP-relaxation step. Runs applyLpMethod() on model_'s
// solver with the shared LP progress handler installed, maps the resulting
// ClpSimplex status onto model_, prints the CLI summary, invokes the
// "solution found" user callback, and updates the AMPL info buffer -- the
// same sequence runSolveContinuous() performs for the standalone
// SOLVECONTINUOUS/DUALSIMPLEX/PRIMALSIMPLEX/BARRIER actions.
int CbcSolver::solveInitialLp(
  int logLevel, int cbcLogLevel,
  CbcSolverStatistics &statistics,
  int &returnCode,
  int callBack(CbcModel *currentSolver, int whereFrom))
{
  std::ostringstream buffer;

  double time1a = CoinCpuTime();
  // Ensure the model's overall-search start time is captured before any
  // LP-racing / progress-table timing reads it below via getCurrentSeconds()
  // -- otherwise it would default to 0 and yield a huge, meaningless elapsed
  // value (this used to only be set much later, inside applyLpMethod(),
  // *after* LP racing had already run and read a stale/zero start time).
  if (!model_.getDblParam(CbcModel::CbcStartSeconds))
    model_.setDblParam(CbcModel::CbcStartSeconds,
      model_.useElapsedTime() ? CoinGetTimeOfDay() : CoinCpuTime());
  OsiSolverInterface *solver = model_.solver();
  OsiClpSolverInterface *si = getClpSolver(solver);
  CoinMessageHandler *lpSavedMsg = nullptr;
#ifdef CLP_OLD_STYLE
  // initial solve and report
  bool clpFeasible = true;
  double clpStartTime = CoinGetTimeOfDay();
  int status = oldStyleInitialSolve(&model_, clpStartTime);
  if (status)
    return 2;
#else
#ifndef CBC_OTHER_SOLVER
  if (si)
    si->setSpecialOptions(si->specialOptions() | 1024);
#endif
  // ------ root LP progress output ------
#ifndef CBC_OTHER_SOLVER
  int lpIterFreq = parameters_[CbcParam::LPITERFREQ]->intVal();
  double lpTimeFreq = parameters_[CbcParam::LPTIMEFREQ]->dblVal();
  ClpLpEventHandler *lpProgressHandler = nullptr;
  ClpLpMsgHandler *lpMsgHandler = nullptr;
  bool lpMsgOldDefault = false;
  bool lpSavedOsiDefault = true;
  CoinMessages::Language lpSavedLanguage = CoinMessages::us_en;
  if (cbcLogLevel >= 1 && logLevel >= 1 && si && (lpIterFreq > 0 || lpTimeFreq > 0.0)) {
    ClpSimplex *clpModel = si->getModelPtr();
    // Do NOT setLogLevel(0) — Idiot checks model log level before
    // constructing any messages; setting it to 0 silences Idiot entirely.
    // ClpLpMsgHandler suppresses all noisy Clp messages instead.
    auto lpState = std::make_shared< ClpLpPhaseState >();
    lpState->fp = model_.messageHandler()->filePointer();
    lpState->utf8 = CbcOutput::useUtf8();
    lpState->compact = CbcOutput::useCompact();
    lpState->logLevel = logLevel;
    lpState->iterFreq = lpIterFreq;
    lpState->timeFreq = lpTimeFreq;
    // Shift the local wall-clock reference back by however much overall
    // search time has already elapsed (problem loading, bound tightening,
    // clique strengthening, ...), so every "CoinWallclockTime() -
    // startTime" computation in ClpOutput.cpp yields time elapsed since
    // the *overall search* began, not just since this LP phase started.
    // (CbcStartSeconds is guaranteed to already be set, see top of this
    // function.)
    lpState->startTime = CoinWallclockTime() - model_.getCurrentSeconds();
    lpState->lastPrintTime = lpState->startTime;
    // The "Root LP relaxation" section banner is now printed earlier, by
    // babPreRootLPStrenghtening() (so bound-propagation/clique-strengthening
    // messages appear inside the same section) -- clear the title here (it
    // defaults to "LP solve") so lpPhaseOpenTable only prints the table
    // header, not a repeated/redundant banner.
    lpState->title.clear();
    lpMsgHandler = new ClpLpMsgHandler(lpState);
    ClpLpEventHandler tmpEvt(lpState);
    lpSavedMsg = clpModel->pushMessageHandler(lpMsgHandler, lpMsgOldDefault);
    // Temporarily mark OsiClp as using default handler so initialSolve()
    // won't override our ClpSimplex handler with its own.
    lpSavedOsiDefault = si->defaultHandler();
    si->setDefaultHandler(true);
    clpModel->passInEventHandler(&tmpEvt);
    lpProgressHandler = dynamic_cast< ClpLpEventHandler * >(clpModel->eventHandler());
    // The progress table is Clp's tabular output style
    lpSavedLanguage = clpModel->messagesPointer()->language();
    clpModel->newLanguage(CoinMessages::en_tabular);
  }
#endif
  // Capture integer variable info before solve (solver may relax types internally)
  int numMipInts = 0;
  std::vector< int > intCols;
  if (si) {
    int nc = si->getNumCols();
    for (int j = 0; j < nc; ++j) {
      if (!si->isContinuous(j))
        intCols.push_back(j);
    }
    numMipInts = static_cast< int >(intCols.size());
  }
  // NOTE: bound propagation and clique merging "before" used to run here,
  // as the first two steps of applyLpMethod() -- they are now the
  // standalone preRootLPStrenghtening() action, already run (and its
  // infeasibility, if any, already handled) by babPreRootLPStrenghtening()
  // before babSetupAndRootLp()/solveInitialLp() are even reached. So
  // applyLpMethod() can no longer report infeasibility here.
#ifndef CBC_OTHER_SOLVER
  // With -log 0 or -lpLog 0 no progress handler is installed above, and Clp
  // would print the root LP through its own handler at its own log level
  // (#533). Keep it quiet for this solve and restore the level afterwards.
  int savedClpLogLevel = -1;
  if (si && !lpMsgHandler && (cbcLogLevel < 1 || logLevel < 1)) {
    savedClpLogLevel = si->getModelPtr()->logLevel();
    si->getModelPtr()->setLogLevel(0);
  }
#endif
  applyLpMethod(nullptr, -1, true);
#ifndef CBC_OTHER_SOLVER
  if (savedClpLogLevel >= 0)
    si->getModelPtr()->setLogLevel(savedClpLogLevel);
#endif
#endif
  // NOTE: clique strengthening "before" and the actual LP solve are already
  // performed inside applyLpMethod() (steps 2 and 5) above — this used to be
  // duplicated here as well, gated on `lpMethodResult > 0`, but applyLpMethod()
  // only ever returns -1 or 0, so that duplicate block (and a duplicate
  // model_.initialSolve() call) was dead code and has been removed.
#ifndef CBC_OTHER_SOLVER
  if (lpSavedMsg && si) {
    ClpSimplex *clpModel = si->getModelPtr();
#ifndef CLP_OLD_STYLE
    if (lpProgressHandler) {
      // Compute fractional integer variable count for status line
      int numFrac = 0;
      const OsiSolverInterface *osi = model_.solver();
      if (osi && numMipInts > 0) {
        const double *sol = osi->getColSolution();
        for (int j : intCols) {
          double v = sol[j];
          double frac = std::fabs(v - std::floor(v));
          if (frac > 0.5)
            frac = 1.0 - frac;
          if (frac > 1e-5)
            ++numFrac;
        }
      }
      lpProgressHandler->printFinalStatus(numMipInts, numFrac);
    }
#endif
#ifndef CLP_OLD_STYLE
    // Restore message handler and language, and remove LP event handler
    clpModel->popMessageHandler(lpSavedMsg, lpMsgOldDefault);
    clpModel->newLanguage(lpSavedLanguage);
    si->setDefaultHandler(lpSavedOsiDefault);
    delete lpMsgHandler;
    lpMsgHandler = nullptr;
    ClpEventHandler defaultHandler;
    clpModel->passInEventHandler(&defaultHandler);
#endif
  }
#endif
  // ------ end root LP progress output ------
#ifndef CBC_OTHER_SOLVER
  ClpSimplex *clpSolver = si->getModelPtr();
  int iStatus = clpSolver->status();
  int iStatus2 = clpSolver->secondaryStatus();
  if (iStatus == 0) {
    iStatus2 = 0;
  } else if (iStatus == 1) {
    iStatus = 0;
    iStatus2 = 1; // say infeasible
  } else if (iStatus == 2) {
    iStatus = 0;
    iStatus2 = 7; // say unbounded
  } else if (iStatus == 3) {
    iStatus = 1;
    if (iStatus2 == 9)
      iStatus2 = 4;
    else
      iStatus2 = 3; // Use nodes - as closer than solutions
  } else if (iStatus == 4) {
    iStatus = 2; // difficulties
    iStatus2 = 0;
  }
  model_.setProblemStatus(iStatus);
  model_.setSecondaryStatus(iStatus2);
  si->setWarmStart(NULL);
  returnCode = 0;
  if (callBack != NULL)
    returnCode = callBack(&model_, 1);
  if (returnCode) {
    // exit if user wants
    delete babModel_;
    babModel_ = NULL;
    return 3;
  }
  if (clpSolver->status() > 0) {
    // and in babModel if exists
    if (babModel_) {
      babModel_->setProblemStatus(iStatus);
      babModel_->setSecondaryStatus(iStatus2);
    }
    iStatus = clpSolver->status();
    const char *msg[] = { "infeasible", "unbounded", "stopped",
      "difficulties", "other" };
    buffer.str("");
    // Record what actually happened in `statistics.result` too -- B&B never
    // starts on this path (see the early `break`/`return 1` in the
    // CbcParam::BAB case of run(), triggered by babSetupAndRootLp()
    // returning 1 here), so the "result"/"objective" fields normally set
    // right before B&B completion (case CbcParam::BAB block, further down
    // in this file) are never reached. Without this, a -writeStat CSV
    // consumer would see a blank "result" and the "no solution" 1e50
    // sentinel `obj` default and could misclassify e.g. a timed-out root LP
    // relaxation as "solved" with some other, unrelated objective.
    if (iStatus == 3 && clpSolver->secondaryStatus() == 9) {
      buffer << "LP relaxation stopped on time limit";
      statistics.result = "Stopped on time limit";
    } else {
      buffer << "Problem is " << msg[iStatus - 1];
      if (iStatus == 1)
        statistics.result = "Linear relaxation infeasible";
      else if (iStatus == 2)
        statistics.result = "Linear relaxation unbounded";
      else
        statistics.result = std::string("Problem is ") + msg[iStatus - 1];
    }
    buffer << " - " << CoinCpuTime() - time1a << " seconds";
    printGeneralMessage(model_, buffer.str());
    if (iStatus == 3 && clpSolver->secondaryStatus() == 9)
      printStoppedOnTimeResult(model_);
    return 1;
  }
  clpSolver->setSpecialOptions(
    clpSolver->specialOptions() | IN_BRANCH_AND_BOUND); // say is Cbc (and in branch and
                                                        // bound)
#elif CBC_OTHER_SOLVER == 1
#endif
  buffer.str("");
  statistics.lp_seconds = CoinCpuTime() - time1a;
  // "Continuous objective value is ..." suppressed: shown by LP progress table footer.
  // If the LP solve itself consumed all (or most) of the time budget
  // there is nothing useful left to do — exit early rather than
  // spending hundreds of seconds in preprocessing, conflict graph
  // build, or cut generation with essentially no time remaining.
  if (model_.maximumSecondsReached()) {
    model_.setProblemStatus(1); // stopped on time
    model_.setSecondaryStatus(4);
    if (babModel_) {
      babModel_->setProblemStatus(1);
      babModel_->setSecondaryStatus(4);
    }
    // See the comment on the `clpSolver->status() > 0` branch above: B&B
    // never starts here either, so record the timeout in `statistics.result`
    // ourselves (the "obj" field is left at its 1e50 "no solution" default).
    statistics.result = "Stopped on time limit";
    printStoppedOnTimeResult(model_);
    return 1;
  }
  if (model_.getMaximumNodes() == -987654321) {
    // See if No objective!
    int numberColumns = clpSolver->getNumCols();
    const double *obj = clpSolver->getObjCoefficients();
    const double *lower = clpSolver->getColLower();
    const double *upper = clpSolver->getColUpper();
    int nObj = 0;
    for (int i = 0; i < numberColumns; i++) {
      if (upper[i] > lower[i] && obj[i])
        nObj++;
    }
    if (!nObj) {
      printf("************No objective!!\n");
      model_.setMaximumSolutions(1);
      // Column copy
      CoinPackedMatrix matrixByCol(
        *model_.solver()->getMatrixByCol());
      // const double * element = matrixByCol.getElements();
      // const int * row = matrixByCol.getIndices();
      // const CoinBigIndex * columnStart =
      // matrixByCol.getVectorStarts();
      const int *columnLength = matrixByCol.getVectorLengths();
      for (int i = 0; i < numberColumns; i++) {
        double value = (CoinDrand48() + 0.5) * 10000;
        value = 10;
        value *= columnLength[i];
        int iValue = static_cast< int >(value) / 10;
        // iValue=1;
        clpSolver->setObjCoeff(i, iValue);
      }
    }
  }
#ifndef CBC_OTHER_SOLVER
  if (!complicatedInteger_ && preProcess_ == 0 && clpSolver->tightenPrimalBounds(0.0, 0, true) != 0) {
    printGeneralMessage(model_,
      "Problem is infeasible - tightenPrimalBounds!");
    model_.setProblemStatus(0);
    model_.setSecondaryStatus(1);
    // say infeasible for solution
    integerStatus_ = 6;
    // and in babModel if exists
    if (babModel_) {
      babModel_->setProblemStatus(0);
      babModel_->setSecondaryStatus(1);
    }
    // B&B never starts here either (see the comment on the
    // `clpSolver->status() > 0` branch above) -- record it in
    // `statistics.result` ourselves.
    statistics.result = "Linear relaxation infeasible";
    return 1;
  }
  if (clpSolver->dualBoundIsDefault()) {
    ClpSimplex temp = *clpSolver;
    temp.setLogLevel(0);
    // Cap this silent re-solve so it cannot consume a large portion
    // of the remaining budget.  For large models the solve is
    // expensive; the default dual bound of 1e10 is acceptable when
    // there is not enough time for a thorough calibration.
    {
      double remaining = model_.getMaximumSeconds() - model_.getCurrentSeconds();
      if (remaining < 0.0)
        remaining = 0.0;
      // Use at most 5% of remaining time, capped at 60 s.
      double budget = std::min(remaining * 0.05, 60.0);
      applyClpTimeLimit(model_, &temp, budget);
    }
    temp.dual(0, 7);
    // user did not set - so modify
    // get largest scaled away from bound
    double largest = 1.0e-12;
    double largestScaled = 1.0e-12;
    int numberRows = temp.numberRows();
    const double *rowPrimal = temp.primalRowSolution();
    const double *rowLower = temp.rowLower();
    const double *rowUpper = temp.rowUpper();
    const double *rowScale = temp.rowScale();
    int iRow;
    for (iRow = 0; iRow < numberRows; iRow++) {
      double value = rowPrimal[iRow];
      double above = value - rowLower[iRow];
      double below = rowUpper[iRow] - value;
      if (above < 1.0e12) {
        largest = std::max(largest, above);
      }
      if (below < 1.0e12) {
        largest = std::max(largest, below);
      }
      if (rowScale) {
        double multiplier = rowScale[iRow];
        above *= multiplier;
        below *= multiplier;
      }
      if (above < 1.0e12) {
        largestScaled = std::max(largestScaled, above);
      }
      if (below < 1.0e12) {
        largestScaled = std::max(largestScaled, below);
      }
    }

    int numberColumns = temp.numberColumns();
    const double *columnPrimal = temp.primalColumnSolution();
    const double *columnLower = temp.columnLower();
    const double *columnUpper = temp.columnUpper();
    const double *columnScale = temp.columnScale();
    int iColumn;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      double value = columnPrimal[iColumn];
      double above = value - columnLower[iColumn];
      double below = columnUpper[iColumn] - value;
      // If both large then make larger (but still not much larger)
      if (above>=1.0e12&&below>=1.0e12)
	largest = std::max(largest,1.0001e10);
      if (above < 1.0e12) {
        largest = std::max(largest, above);
      }
      if (below < 1.0e12) {
        largest = std::max(largest, below);
      }
      if (columnScale) {
        double multiplier = 1.0 / columnScale[iColumn];
        above *= multiplier;
        below *= multiplier;
      }
      if (above < 1.0e12) {
        largestScaled = std::max(largestScaled, above);
      }
      if (below < 1.0e12) {
        largestScaled = std::max(largestScaled, below);
      }
    }
#ifdef COIN_DEVELOP
    buffer.str("");
    buffer << "Largest (scaled) away from bound "
           << largestScaled << " unscaled " << largest
           << std::endl;
    printGeneralMessage(model_, buffer.str());
#endif
    clpSolver->setDualBound(
      std::max(1.0001e8, std::min(100.0 * largest, 1.00001e10)));
  }
  // Set the remaining time as a limit on this clean-up re-solve so
  // it cannot run past the CBC time limit on large instances.
  {
    OsiClpSolverInterface *siClp = getClpSolver(si);
    if (siClp) {
      applyClpTimeLimit(model_, siClp->getModelPtr());
    }
  }
  si->resolve(); // clean up
  {
    OsiClpSolverInterface *siClp = dynamic_cast< OsiClpSolverInterface * >(si);
    if (siClp)
      clearClpTimeLimits(siClp->getModelPtr());
  }
#endif
  return 0;
}

static bool originalRowsMatch(const OsiClpSolverInterface &original,
  const OsiClpSolverInterface &current)
{
  if (original.getNumRows() != current.getNumRows()
    || original.getNumCols() != current.getNumCols())
    return false;
  for (int i = 0; i < original.getNumRows(); ++i)
    if (original.getRowLower()[i] != current.getRowLower()[i]
      || original.getRowUpper()[i] != current.getRowUpper()[i])
      return false;
  const CoinPackedMatrix *a = original.getMatrixByCol();
  const CoinPackedMatrix *b = current.getMatrixByCol();
  for (int j = 0; j < original.getNumCols(); ++j) {
    CoinShallowPackedVector av = a->getVector(j), bv = b->getVector(j);
    if (av.getNumElements() != bv.getNumElements())
      return false;
    for (int k = 0; k < av.getNumElements(); ++k)
      if (av.getIndices()[k] != bv.getIndices()[k]
        || av.getElements()[k] != bv.getElements()[k])
        return false;
  }
  return true;
}

static std::unique_ptr< OsiClpSolverInterface > withOriginalRows(
  const OsiClpSolverInterface &original, const OsiClpSolverInterface &current)
{
  std::unique_ptr< OsiClpSolverInterface > result(new OsiClpSolverInterface(original));
  for (int j = 0; j < current.getNumCols(); ++j) {
    result->setObjCoeff(j, current.getObjCoefficients()[j]);
    result->setColBounds(j, current.getColLower()[j], current.getColUpper()[j]);
  }
  result->setObjSense(current.getObjSense());
  double offset = 0.0;
  current.getDblParam(OsiObjOffset, offset);
  result->setDblParam(OsiObjOffset, offset);
  result->setColSolution(current.getColSolution());
  if (originalRowsMatch(original, current)) {
    CoinCopyN(current.getRowPrice(), current.getNumRows(), result->getModelPtr()->dualRowSolution());
    CoinCopyN(current.getReducedCost(), current.getNumCols(), result->getModelPtr()->dualColumnSolution());
  }
  result->getModelPtr()->setProblemStatus(current.getModelPtr()->status());
  result->getModelPtr()->setSecondaryStatus(current.getModelPtr()->secondaryStatus());
  return result;
}

// Extracted from CbcSolver::run() — the WRITESOL/PRINTSOL/WRITEGMPLSOL/
// WRITENEXTSOL action group (`cbcParamCode` selects which variant). Writes
// the current best solution (model_ or babModel_, whichever is populated)
// to a file/stdout in the requested format, honoring the "append" filename
// convention and skipping cleanly if no solution is available.
void CbcSolver::writeSolution(int cbcParamCode,
  std::deque< std::string > &inputQueue,
  OsiClpSolverInterface *clpSolver, ClpSimplex *lpSolver)
{
  std::unique_ptr< OsiClpSolverInterface > originalRows;
  if (standaloneUserRowsSolver_ && clpSolver
    && standaloneUserRowsSolver_->getNumCols() == clpSolver->getNumCols()) {
    originalRows = withOriginalRows(*standaloneUserRowsSolver_, *clpSolver);
    if (!originalRowsMatch(*standaloneUserRowsSolver_, *clpSolver)) {
      ClpSimplex *originalLp = originalRows->getModelPtr();
      const double unavailable = std::numeric_limits< double >::quiet_NaN();
      std::fill_n(originalLp->dualRowSolution(), originalRows->getNumRows(), unavailable);
      std::fill_n(originalLp->dualColumnSolution(), originalRows->getNumCols(), unavailable);
      printGeneralWarning(model_, "Solution duals and reduced costs are unavailable for the original rows after strengthening\n");
    }
    clpSolver = originalRows.get();
    lpSolver = clpSolver->getModelPtr();
  }
  std::ostringstream buffer;
  std::string fileName, message;
  FILE *fp = NULL;
  bool canOpen = false;

  if (!goodModel_) {
    printGeneralWarning(model_, "** Current model not valid\n");
    return;
  }
  if (standaloneSppAttempted_ && !model_.bestSolution()) {
    if (cbcParamCode != CbcParam::PRINTSOL)
      parameters_[cbcParamCode]->readValue(inputQueue, fileName, &message);
    printGeneralWarning(model_, "SppGrasp did not produce an integer solution\n");
    return;
  }
  fp = NULL;
  // Default to overwrite: a plain "-solu <file>"/"writeSolution <file>"
  // should replace any previous contents of <file>, matching the
  // parameter's documented behaviour ("writes solution to file"). Append
  // mode is only meant to be used when the special "append" filename
  // convention below is invoked (which reuses the previously-set file name
  // and explicitly asks to append to it). Leaving this true unconditionally
  // silently accumulated multiple concatenated solution blocks in the same
  // file across repeated cbc invocations targeting the same output path,
  // which downstream tools parsing "the solution" in that file could
  // misinterpret as a corrupt/partial result.
  bool append = false;
  ClpSimplex *saveLpSolver = NULL;
  canOpen = false;
  if (cbcParamCode == CbcParam::PRINTSOL) {
    fp = stdout;
    fprintf(fp, "\n");
  } else {
    parameters_[cbcParamCode]->readValue(inputQueue, fileName, &message);
    if (fileName == "append") {
      switch (cbcParamCode) {
      case CbcParam::WRITESOL:
        fileName = parameters_[CbcParam::SOLUTIONFILE]->fileName();
        break;
      case CbcParam::WRITENEXTSOL:
        fileName = parameters_[CbcParam::NEXTSOLFILE]->fileName();
        break;
      case CbcParam::WRITEGMPLSOL:
        fileName = parameters_[CbcParam::SOLUTIONFILE]->fileName();
        break;
      }
      CoinParamUtils::processFile(fileName,
        parameters_[CbcParam::DIRECTORY]->dirName(),
        &canOpen);
      if (!canOpen) {
        buffer.str("");
        buffer << "Unable to open file " << fileName.c_str();
        printGeneralMessage(model_, buffer.str());
        return;
      }
      append = true;
    } else if ((cbcParamCode == CbcParam::WRITESOL
                 || cbcParamCode == CbcParam::WRITENEXTSOL)
      && (fileName == "stdout" || fileName == "stderr")) {
      // As in 2.10: "stdout" and "stderr" print the solution instead of
      // writing a file of that name. (2.10 also took "-", but here the
      // parser takes a "-" field as "switch to line mode", so it never
      // arrives.) The saved file name is left alone, so that a later
      // "append" still means that file.
      fp = (fileName == "stderr") ? stderr : stdout;
    } else if (cbcParamCode == CbcParam::WRITESOL) {
      CoinParamUtils::processFile(fileName,
        parameters_[CbcParam::DIRECTORY]->dirName());
      if (fileName == "") {
        fileName = parameters_[CbcParam::SOLUTIONFILE]->fileName();
      } else {
        parameters_[CbcParam::SOLUTIONFILE]->setFileName(fileName);
      }
    } else if (cbcParamCode == CbcParam::WRITENEXTSOL) {
      CoinParamUtils::processFile(fileName,
        parameters_[CbcParam::DIRECTORY]->dirName());
      if (fileName == "") {
        fileName = parameters_[CbcParam::NEXTSOLFILE]->fileName();
      } else {
        parameters_[CbcParam::NEXTSOLFILE]->setFileName(fileName);
      }
    } else if (cbcParamCode == CbcParam::WRITEGMPLSOL) {
      CoinParamUtils::processFile(fileName,
        parameters_[CbcParam::DIRECTORY]->dirName());
      if (fileName == "") {
        fileName = parameters_[CbcParam::GMPLSOLFILE]->fileName();
      } else {
        parameters_[CbcParam::GMPLSOLFILE]->setFileName(fileName);
      }
    }
    if (fp) {
      // stdout or stderr
    } else if (!append) {
      fp = fopen(fileName.c_str(), "w");
    } else {
      fp = fopen(fileName.c_str(), "a");
    }
    if (!fp) {
      buffer.str("");
      buffer << "Unable to open file " << fileName.c_str();
      printGeneralMessage(model_, buffer.str());
      return;
    }
  }

#ifndef CBC_OTHER_SOLVER
  // See if Glpk
  if (cbcParamCode == CbcParam::WRITEGMPLSOL) {
    int numberRows = lpSolver->getNumRows();
    int numberColumns = lpSolver->getNumCols();
    int numberGlpkRows = numberRows + 1;
#ifdef COINUTILS_HAS_GLPK
    if (coin_glp_prob_) {
      // from gmpl
      numberGlpkRows = glp_get_num_rows(coin_glp_prob_);
      if (numberGlpkRows != numberRows)
        printf("Mismatch - cbc %d rows, glpk %d\n", numberRows,
          numberGlpkRows);
    }
#endif
    fprintf(fp, "%d %d\n", numberGlpkRows, numberColumns);
    int iStat = lpSolver->status();
    int iStat2 = GLP_UNDEF;
    bool integerProblem = false;
    if (integerStatus_ >= 0) {
      iStat = integerStatus_;
      integerProblem = true;
    }
    if (iStat == 0) {
      // optimal
      if (integerProblem)
        iStat2 = GLP_OPT;
      else
        iStat2 = GLP_FEAS;
    } else if (iStat == 1) {
      // infeasible
      iStat2 = GLP_NOFEAS;
    } else if (iStat == 2) {
      // unbounded
      // leave as 1
    } else if (iStat >= 3 && iStat <= 5) {
      if (babModel_ && !babModel_->bestSolution())
        iStat2 = GLP_NOFEAS;
      else
        iStat2 = GLP_FEAS;
    } else if (iStat == 6) {
      // bab infeasible
      iStat2 = GLP_NOFEAS;
    }
    lpSolver->computeObjectiveValue(false);
    double objValue = clpSolver->getObjValue();
    if (integerProblem)
      fprintf(fp, "%d %g\n", iStat2, objValue);
    else
      fprintf(fp, "%d 2 %g\n", iStat2, objValue);
    if (numberGlpkRows > numberRows) {
      // objective as row
      if (integerProblem) {
        fprintf(fp, "%g\n", objValue);
      } else {
        fprintf(fp, "4 %g 1.0\n", objValue);
      }
    }
    int lookup[6] = { 4, 1, 3, 2, 4, 5 };
    const double *primalRowSolution = lpSolver->primalRowSolution();
    const double *dualRowSolution = lpSolver->dualRowSolution();
    for (int i = 0; i < numberRows; i++) {
      if (integerProblem) {
        fprintf(fp, "%g\n", primalRowSolution[i]);
      } else {
        fprintf(fp, "%d %g %g\n",
          lookup[lpSolver->getRowStatus(i)],
          primalRowSolution[i], dualRowSolution[i]);
      }
    }
    const double *primalColumnSolution = lpSolver->primalColumnSolution();
    const double *dualColumnSolution = lpSolver->dualColumnSolution();
    for (int i = 0; i < numberColumns; i++) {
      if (integerProblem) {
        fprintf(fp, "%g\n", primalColumnSolution[i]);
      } else {
        fprintf(fp, "%d %g %g\n",
          lookup[lpSolver->getColumnStatus(i)],
          primalColumnSolution[i], dualColumnSolution[i]);
      }
    }
    fclose(fp);
#ifdef COINUTILS_HAS_GLPK
    if (coin_glp_prob_) {
      if (integerProblem) {
        glp_read_mip(coin_glp_prob_, fileName.c_str());
        glp_mpl_postsolve(coin_glp_tran_, coin_glp_prob_, GLP_MIP);
      } else {
        glp_read_sol(coin_glp_prob_, fileName.c_str());
        glp_mpl_postsolve(coin_glp_tran_, coin_glp_prob_, GLP_SOL);
      }
      // free up as much as possible
      glp_free(coin_glp_prob_);
      glp_mpl_free_wksp(coin_glp_tran_);
      coin_glp_prob_ = NULL;
      coin_glp_tran_ = NULL;
      // gmp_free_mem();
      /* check that no memory blocks are still allocated */
      glp_free_env();
    }
#endif
    return;
  }

  bool printingAllAsCsv = false;
  if (printMode_ == CbcParameters::PMAllCsv) {
    // when allcsv then set printMode_ to all and
    // change the output format to csv
    printMode_ = CbcParameters::PMAll;
    printingAllAsCsv = true;
  }

  if (printMode_ < CbcParameters::PMCsv) {
    if (cbcParamCode == CbcParam::WRITENEXTSOL) {
      // save
      const double *nextBestSolution = model_.savedSolution(currentBestSolution_++);
      if (!nextBestSolution) {
        buffer.str("");
        buffer << "All alternative solutions printed";
        printGeneralMessage(model_, buffer.str());
        return;
      } else {
        buffer.str("");
        buffer << "Alternative solution - "
               << model_.numberSavedSolutions() - 2 << " remaining";
        printGeneralMessage(model_, buffer.str());
      }
      saveLpSolver = lpSolver;
      assert(clpSolver->getModelPtr() == saveLpSolver);
      lpSolver = new ClpSimplex(*saveLpSolver);
#ifndef NDEBUG
      ClpSimplex *oldSimplex = clpSolver->swapModelPtr(lpSolver);
      assert(oldSimplex == saveLpSolver);
#else
      clpSolver->swapModelPtr(lpSolver);
#endif
      double *solution = lpSolver->primalColumnSolution();
      double *lower = lpSolver->columnLower();
      double *upper = lpSolver->columnUpper();
      int numberColumns = lpSolver->numberColumns();
      memcpy(solution, nextBestSolution,
        numberColumns * sizeof(double));
      model_.deleteSavedSolution(1);
      for (int i = 0; i < numberColumns; i++) {
        if (clpSolver->isInteger(i)) {
          double value = floor(solution[i] + 0.5);
          lower[i] = value;
          upper[i] = value;
        }
      }
      lpSolver->allSlackBasis();
      lpSolver->initialSolve();
    }
    // Write solution header (suggested by Luigi Poderico)
    // Refresh solver
    lpSolver = clpSolver->getModelPtr();
    ClpQuadraticObjective *quadObj = dynamic_cast< ClpQuadraticObjective * >(lpSolver->objectiveAsObject());
    double objValue;
    if (!quadObj) {
      lpSolver->computeObjectiveValue(false);
      objValue = lpSolver->getObjValue(); // why not just use model_.getObjValue(); - maybe if no solution
    } else {
      double *solution = lpSolver->primalColumnSolution();
      objValue = quadObj->objectiveValue(lpSolver, solution);
      // offset
      objValue -= lpSolver->objectiveOffset();
    }
    int iStat = lpSolver->status();
    int iStat2 = -1;
    if (integerStatus_ >= 0) {
      iStat = integerStatus_;
      iStat2 = babModel_ ? babModel_->secondaryStatus()
                         : model_.secondaryStatus();
    } else if (iStat == 3) {
      // LP solve stopped before B&B: translate Clp secondary status
      // (9 = time limit) to CBC secondary status (4 = time limit).
      iStat2 = (lpSolver->secondaryStatus() == 9) ? 4 : 3;
    }
    if (standaloneSppAttempted_ && integerStatus_ == 3
      && model_.status() == -1 && !babModel_ && model_.bestSolution()) {
      fprintf(fp, "Stopped after SppGrasp");
    } else if (iStat == 0) {
      fprintf(fp, "Optimal");
      if (iStat2 == 2) {
        fprintf(fp, " (within gap tolerance)");
      }
    } else if (iStat == 1) {
      // infeasible
      fprintf(fp, "Infeasible");
    } else if (iStat == 2) {
      // unbounded
      fprintf(fp, "Unbounded");
    } else if (iStat >= 3 && iStat <= 5) {
      if (iStat == 3) {
        if (iStat2 == 4) {
          fprintf(fp, "Stopped on time");
        } else {
          fprintf(fp, "Stopped on iterations");
        }
      } else if (iStat == 4) {
        fprintf(fp, "Stopped on difficulties");
      } else {
        fprintf(fp, "Stopped on ctrl-c");
      }
      if (babModel_ && !babModel_->bestSolution())
        fprintf(fp, " (no integer solution - continuous used)");
      else if (integerStatus_ < 0 && iStat == 3)
        fprintf(fp, " (LP relaxation not completed - no integer solution)");
    } else if (iStat == 6) {
      // bab infeasible
      fprintf(fp, "Integer infeasible");
    } else {
      fprintf(fp, "Status unknown");
    }
    fprintf(fp, " - objective value %.8f\n", objValue);
  }
#endif
  // make fancy later on
  int iRow;
  int numberRows = clpSolver->getNumRows();
  const double *dualRowSolution = clpSolver->getRowPrice();
  const double *primalRowSolution = clpSolver->getRowActivity();
  const double *rowLower = clpSolver->getRowLower();
  const double *rowUpper = clpSolver->getRowUpper();
  double primalTolerance;
  clpSolver->getDblParam(OsiPrimalTolerance, primalTolerance);
  size_t lengthPrint = static_cast< size_t >(std::max(lengthName_, 8));
  bool doMask = (parameters_[CbcParam::PRINTMASK]->strVal()
      != ""
    && lengthName_);
  int *maskStarts = NULL;
  int maxMasks = 0;
  char **masks = NULL;
  if (doMask) {
    int nAst = 0;
    // strVal() returns a copy: keep it alive while pMask2 points into it
    const std::string printMask = parameters_[CbcParam::PRINTMASK]->strVal();
    const char *pMask2 = printMask.c_str();
    char pMask[100];
    size_t iChar;
    size_t lengthMask = strlen(pMask2);
    assert(lengthMask < 100);
    if (*pMask2 == '"') {
      if (pMask2[lengthMask - 1] != '"') {
        printf("mismatched \" in mask %s\n", pMask2);
        return;
      } else {
        strcpy(pMask, pMask2 + 1);
        *strchr(pMask, '"') = '\0';
      }
    } else if (*pMask2 == '\'') {
      if (pMask2[lengthMask - 1] != '\'') {
        printf("mismatched ' in mask %s\n", pMask2);
        return;
      } else {
        strcpy(pMask, pMask2 + 1);
        *strchr(pMask, '\'') = '\0';
      }
    } else {
      strcpy(pMask, pMask2);
    }
    if (lengthMask > static_cast< size_t >(lengthName_)) {
      printf("mask %s too long - skipping\n", pMask);
      return;
    }
    maxMasks = 1;
    for (iChar = 0; iChar < lengthMask; iChar++) {
      if (pMask[iChar] == '*') {
        nAst++;
        maxMasks *= (lengthName_ + 1);
      }
    }
    int nEntries = 1;
    maskStarts = new int[lengthName_ + 2];
    masks = new char *[maxMasks];
    char **newMasks = new char *[maxMasks];
    int i;
    for (i = 0; i < maxMasks; i++) {
      masks[i] = new char[lengthName_ + 1];
      newMasks[i] = new char[lengthName_ + 1];
    }
    strcpy(masks[0], pMask);
    for (int iAst = 0; iAst < nAst; iAst++) {
      int nOldEntries = nEntries;
      nEntries = 0;
      for (int iEntry = 0; iEntry < nOldEntries; iEntry++) {
        char *oldMask = masks[iEntry];
        char *ast = strchr(oldMask, '*');
        assert(ast);
        size_t length = strlen(oldMask) - 1;
        size_t nBefore = ast - oldMask;
        size_t nAfter = length - nBefore;
        // and add null
        nAfter++;
        for (int i = 0;
          i <= lengthName_ - static_cast< int >(length); i++) {
          char *maskOut = newMasks[nEntries];
          memcpy(maskOut, oldMask, nBefore);
          for (int k = 0; k < i; k++)
            maskOut[k + nBefore] = '?';
          memcpy(maskOut + nBefore + i, ast + 1, nAfter);
          nEntries++;
          assert(nEntries <= maxMasks);
        }
      }
      char **temp = masks;
      masks = newMasks;
      newMasks = temp;
    }
    // Now extend and sort
    int *sort = new int[nEntries];
    for (i = 0; i < nEntries; i++) {
      char *maskThis = masks[i];
      size_t length = strlen(maskThis);
      while (length > 0 && maskThis[length - 1] == ' ')
        length--;
      maskThis[length] = '\0';
      sort[i] = static_cast< int >(length);
    }
    CoinSort_2(sort, sort + nEntries, masks);
    int lastLength = -1;
    for (i = 0; i < nEntries; i++) {
      int length = sort[i];
      while (length > lastLength)
        maskStarts[++lastLength] = i;
    }
    maskStarts[++lastLength] = nEntries;
    delete[] sort;
    for (i = 0; i < maxMasks; i++)
      delete[] newMasks[i];
    delete[] newMasks;
  }
  if (printMode_ > CbcParameters::PMCsv && printMode_ < CbcParameters::PMFixInt) {
    ClpSimplex *solver = clpSolver->getModelPtr();
    int numberColumns = numberPrintingColumns(clpSolver);
    // int numberColumns = solver->numberColumns();
    // column length unless rhs ranging
    int number = numberColumns;
    if (lpSolver->status()) {
      fprintf(fp, "**** Results not valid when LP not optimal\n");
      number = 0;
    }
    switch (printMode_) {
      // bound ranging
    case CbcParameters::PMBoundRanging:
      fprintf(fp, "Bound ranging");
      break;
      // rhs ranging
    case CbcParameters::PMRhsRanging:
      fprintf(fp, "Rhs ranging");
      if (!lpSolver->status())
        number = numberRows;
      break;
      // objective ranging
    case CbcParameters::PMObjectiveRanging:
      fprintf(fp, "Objective ranging");
      break;
    }
    if (lengthName_)
      fprintf(fp, ",name");
    fprintf(fp, ",increase,variable,decrease,variable\n");
    int *which = new int[number];
    if (printMode_ != CbcParameters::PMRhsRanging) {
      if (!doMask) {
        for (int i = 0; i < number; i++)
          which[i] = i;
      } else {
        int n = 0;
        for (int i = 0; i < number; i++) {
          if (maskMatches(maskStarts, masks, columnNames_[i]))
            which[n++] = i;
        }
        if (n) {
          number = n;
        } else {
          printf("No names match - doing all\n");
          for (int i = 0; i < number; i++)
            which[i] = i;
        }
      }
    } else {
      if (!doMask) {
        for (int i = 0; i < number; i++)
          which[i] = i + numberColumns;
      } else {
        int n = 0;
        for (int i = 0; i < number; i++) {
          if (maskMatches(maskStarts, masks, rowNames_[i]))
            which[n++] = i + numberColumns;
        }
        if (n) {
          number = n;
        } else {
          printf("No names match - doing all\n");
          for (int i = 0; i < number; i++)
            which[i] = i + numberColumns;
        }
      }
    }
    double *valueIncrease = new double[number];
    int *sequenceIncrease = new int[number];
    double *valueDecrease = new double[number];
    int *sequenceDecrease = new int[number];
    switch (printMode_) {
      // bound or rhs ranging
    case CbcParameters::PMBoundRanging:
    case CbcParameters::PMRhsRanging:
      solver->primalRanging(number, which, valueIncrease,
        sequenceIncrease, valueDecrease,
        sequenceDecrease);
      break;
      // objective ranging
    case CbcParameters::PMObjectiveRanging:
      solver->dualRanging(number, which, valueIncrease,
        sequenceIncrease, valueDecrease,
        sequenceDecrease);
      break;
    }
    for (int i = 0; i < number; i++) {
      int iWhich = which[i];
      fprintf(fp, "%d,",
        (iWhich < numberColumns) ? iWhich
                                 : iWhich - numberColumns);
      if (lengthName_) {
        const char *name = (printMode_ == CbcParameters::PMRhsRanging)
          ? rowNames_[iWhich - numberColumns].c_str()
          : columnNames_[iWhich].c_str();
        fprintf(fp, "%s,", name);
      }
      if (valueIncrease[i] < 1.0e30) {
        fprintf(fp, "%.10g,", valueIncrease[i]);
        int outSequence = sequenceIncrease[i];
        if (outSequence < numberColumns) {
          if (lengthName_)
            fprintf(fp, "%s,", columnNames_[outSequence].c_str());
          else
            fprintf(fp, "C%7.7d,", outSequence);
        } else {
          outSequence -= numberColumns;
          if (lengthName_)
            fprintf(fp, "%s,", rowNames_[outSequence].c_str());
          else
            fprintf(fp, "R%7.7d,", outSequence);
        }
      } else {
        fprintf(fp, "1.0e100,,");
      }
      if (valueDecrease[i] < 1.0e30) {
        fprintf(fp, "%.10g,", valueDecrease[i]);
        int outSequence = sequenceDecrease[i];
        if (outSequence < numberColumns) {
          if (lengthName_)
            fprintf(fp, "%s", columnNames_[outSequence].c_str());
          else
            fprintf(fp, "C%7.7d", outSequence);
        } else {
          outSequence -= numberColumns;
          if (lengthName_)
            fprintf(fp, "%s", rowNames_[outSequence].c_str());
          else
            fprintf(fp, "R%7.7d", outSequence);
        }
      } else {
        fprintf(fp, "1.0e100,");
      }
      fprintf(fp, "\n");
    }
    if (fp != stdout && fp != stderr)
      fclose(fp);
    delete[] which;
    delete[] valueIncrease;
    delete[] sequenceIncrease;
    delete[] valueDecrease;
    delete[] sequenceDecrease;
    if (masks) {
      delete[] maskStarts;
      for (int i = 0; i < maxMasks; i++)
        delete[] masks[i];
      delete[] masks;
    }
    return;
  }

  char printFormat[50];
  sprintf(printFormat, " %s         %s\n",
    parameters_[CbcParam::OUTPUTPRECISION]->strVal().c_str(),
    parameters_[CbcParam::OUTPUTPRECISION]->strVal().c_str());
  char printIntFormat[50];
  sprintf(printIntFormat, " %s         %s\n",
    CLP_QUOTE(CLP_INTEGER_OUTPUT_FORMAT),
    parameters_[CbcParam::OUTPUTPRECISION]->strVal().c_str());
  if (printMode_ > CbcParameters::PMSpecial && printMode_ < CbcParameters::PMCsv) {
    for (iRow = 0; iRow < numberRows; iRow++) {
      int type = printMode_ - CbcParameters::PMRows;

      std::string valueHasTolerance;
      std::string rowName;

      if (primalRowSolution[iRow] > rowUpper[iRow] + primalTolerance || primalRowSolution[iRow] < rowLower[iRow] - primalTolerance) {
        if (printingAllAsCsv) {
          valueHasTolerance = "**";
        } else {
          fprintf(fp, "** ");
        }
        type = 2;
      } else if (fabs(primalRowSolution[iRow]) > 1.0e-8) {
        type = 1;
      } else if (numberRows < 50) {
        type = 3;
      }
      if (doMask && !maskMatches(maskStarts, masks, rowNames_[iRow]))
        type = 0;
      if (type) {
        if (!printingAllAsCsv) {
          fprintf(fp, "%7d ", iRow);
        }

        if (lengthName_) {
          if (printingAllAsCsv) {
            rowName = rowNames_[iRow];
          } else {
            const char *name = rowNames_[iRow].c_str();
            size_t n = strlen(name);
            size_t i;

            for (i = 0; i < n; i++)
              fprintf(fp, "%c", name[i]);
            for (; i < lengthPrint; i++)
              fprintf(fp, " ");
          }
        }

        if (!printingAllAsCsv) {
          fprintf(fp, printFormat, primalRowSolution[iRow],
            dualRowSolution[iRow]);
        } else {
          fprintf(fp,
            "%s,%d,%s,%.15g,%.15g\n",
            valueHasTolerance.c_str(),
            iRow,
            rowName.c_str(),
            primalRowSolution[iRow],
            dualRowSolution[iRow]);
        }
      }
    }
  }
  int iColumn;
  int numberColumns = numberPrintingColumns(clpSolver);
  const double *dualColumnSolution = clpSolver->getReducedCost();
  const double *primalColumnSolution = clpSolver->getColSolution();
  const double *columnLower = clpSolver->getColLower();
  const double *columnUpper = clpSolver->getColUpper();
  if (printMode_ != CbcParameters::PMSpecial && printMode_ < CbcParameters::PMFixInt) {
    if (printMode_ == CbcParameters::PMCsv) {
      if (lengthName_)
        fprintf(fp, "name");
      else
        fprintf(fp, "number");
      fprintf(fp, ",solution\n");
    }
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int type = (printMode_ > CbcParameters::PMRows) ? 1 : 0;

      std::string valueHasTolerance;
      std::string colName;

      if (primalColumnSolution[iColumn] > columnUpper[iColumn] + primalTolerance || primalColumnSolution[iColumn] < columnLower[iColumn] - primalTolerance) {
        if (printingAllAsCsv) {
          valueHasTolerance = "**";
        } else {
          fprintf(fp, "** ");
        }
        type = 2;
      } else if (fabs(primalColumnSolution[iColumn]) > 1.0e-8) {
        type = 1;
      } else if (numberColumns < 50) {
        type = 3;
      }
      // see if integer
      if ((!clpSolver->isInteger(iColumn) || fabs(primalColumnSolution[iColumn]) < 1.0e-8) && printMode_ == CbcParameters::PMInteger)
        type = 0;
      if (doMask && !maskMatches(maskStarts, masks, columnNames_[iColumn]))
        type = 0;
      if (type) {
        if (printMode_ != CbcParameters::PMCsv) {
          if (!printingAllAsCsv) {
            fprintf(fp, "%7d ", iColumn);
          }

          if (lengthName_) {
            if (printingAllAsCsv) {
              colName = columnNames_[iColumn];
            } else {
              const char *name = columnNames_[iColumn].c_str();
              size_t n = strlen(name);
              size_t i;
              for (i = 0; i < n; i++)
                fprintf(fp, "%c", name[i]);
              for (; i < lengthPrint; i++)
                fprintf(fp, " ");
            }
          }
          if (!printingAllAsCsv) {
            double value = primalColumnSolution[iColumn];
            double nearest = floor(value + 0.5);
            if (!clpSolver->isInteger(iColumn) || fabs(value - nearest) > 1.0e-8) {
              fprintf(fp, printFormat, value,
                dualColumnSolution[iColumn]);
            } else {
              // allow for very very large integer values
              long int iValue = nearest;
              fprintf(fp, printIntFormat, iValue,
                dualColumnSolution[iColumn]);
            }
          } else {
            fprintf(fp,
              "%s,%d,%s,%.15g,%.15g\n",
              valueHasTolerance.c_str(),
              iColumn,
              colName.c_str(),
              primalColumnSolution[iColumn],
              dualColumnSolution[iColumn]);
          }
        } else {
          char temp[100];
          if (lengthName_) {
            const char *name = columnNames_[iColumn].c_str();
            for (int i = 0; i < lengthName_; i++)
              temp[i] = name[i];
            temp[lengthName_] = '\0';
          } else {
            sprintf(temp, "%7d", iColumn);
          }
          sprintf(temp + strlen(temp), ", %15.8g",
            primalColumnSolution[iColumn]);
          size_t n = strlen(temp);
          size_t k = 0;
          for (size_t i = 0; i < n + 1; i++) {
            if (temp[i] != ' ')
              temp[k++] = temp[i];
          }
          fprintf(fp, "%s\n", temp);
        }
      }
    }

    if (cbcParamCode == CbcParam::WRITENEXTSOL) {
      if (saveLpSolver) {
        clpSolver->swapModelPtr(saveLpSolver);
        delete lpSolver;
        lpSolver = saveLpSolver;
        saveLpSolver = NULL;
      }
    }
  } else if (printMode_ == CbcParameters::PMSpecial) {
    // special format suitable for OsiRowCutDebugger
    int n = 0;
    bool comma = false;
    bool newLine = false;
    fprintf(fp, "\tint intIndicesV[]={\n");
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (primalColumnSolution[iColumn] > 0.5 && model_.solver()->isInteger(iColumn)) {
        if (comma)
          fprintf(fp, ",");
        if (newLine)
          fprintf(fp, "\n");
        fprintf(fp, "%d ", iColumn);
        comma = true;
        newLine = false;
        n++;
        if (n == 10) {
          n = 0;
          newLine = true;
        }
      }
    }
    fprintf(fp, "};\n");
    n = 0;
    comma = false;
    newLine = false;
    fprintf(fp, "\tdouble intSolnV[]={\n");
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (primalColumnSolution[iColumn] > 0.5 && model_.solver()->isInteger(iColumn)) {
        if (comma)
          fprintf(fp, ",");
        if (newLine)
          fprintf(fp, "\n");
        int value = static_cast< int >(primalColumnSolution[iColumn] + 0.5);
        fprintf(fp, "%d. ", value);
        comma = true;
        newLine = false;
        n++;
        if (n == 10) {
          n = 0;
          newLine = true;
        }
      }
    }
    fprintf(fp, "};\n");
  } else {
    // Make up a fake bounds section
    char outputValue[24];
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (printMode_ == CbcParameters::PMFixAll || model_.solver()->isInteger(iColumn)) {
        fprintf(fp, " FX BOUND001  ");
        const char *name = columnNames_[iColumn].c_str();
        size_t n = strlen(name);
        size_t i;
        for (i = 0; i < n; i++)
          fprintf(fp, "%c", name[i]);
        for (; i < lengthPrint; i++)
          fprintf(fp, " ");
        CoinConvertDouble(5, 2, primalColumnSolution[iColumn],
          outputValue);
        fprintf(fp, "  %s\n", outputValue);
      } else {
        fprintf(fp, " LO BOUND001  ");
        const char *name = columnNames_[iColumn].c_str();
        size_t n = strlen(name);
        size_t i;
        for (i = 0; i < n; i++)
          fprintf(fp, "%c", name[i]);
        for (; i < lengthPrint; i++)
          fprintf(fp, " ");
        CoinConvertDouble(5, 2,
          std::max(-1.0e30, columnLower[iColumn]),
          outputValue);
        fprintf(fp, "  %s\n", outputValue);
        fprintf(fp, " UP BOUND001  ");
        for (i = 0; i < n; i++)
          fprintf(fp, "%c", name[i]);
        for (; i < lengthPrint; i++)
          fprintf(fp, " ");
        CoinConvertDouble(5, 2,
          std::min(1.0e30, columnUpper[iColumn]),
          outputValue);
        fprintf(fp, "  %s\n", outputValue);
      }
    }
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (primalColumnSolution[iColumn] > columnUpper[iColumn] + primalTolerance || primalColumnSolution[iColumn] < columnLower[iColumn] - primalTolerance) {
        fprintf(fp, " FX BOUND002  ");
        const char *name = columnNames_[iColumn].c_str();
        size_t n = strlen(name);
        size_t i;
        for (i = 0; i < n; i++)
          fprintf(fp, "%c", name[i]);
        for (; i < lengthPrint; i++)
          fprintf(fp, " ");
        CoinConvertDouble(5, 2, primalColumnSolution[iColumn],
          outputValue);
        fprintf(fp, "  %s\n", outputValue);
      }
    }
  }
  if (fp != stdout && fp != stderr)
    fclose(fp);
  if (masks) {
    delete[] maskStarts;
    for (int i = 0; i < maxMasks; i++)
      delete[] masks[i];
    delete[] masks;
  }
}
static bool ends_with(std::string const &value, std::string const &ending)
{
  if (ending.size() > value.size())
    return false;
  return std::equal(ending.rbegin(), ending.rend(), value.rbegin());
}

// ###########################################################################
//  Wrappers for CbcMain0, CbcMain1. The various forms of callCbc will
//  eventually resolve to a call to CbcMain0 followed by a call to callCbc1.
// ###########################################################################
//  For dealing with printing frequency
//  clean up later
static double printFrequency = 0.7;

// ###########################################################################
//  This is the function for setting things up, default parameters, etc.
// ###########################################################################

void CbcMain0(CbcModel &model, CbcParameters &parameters)
{
#if defined(HAVE_SIGNAL_H) && defined(HAVE_EXECINFO_H)
  signal(SIGSEGV, CbcCrashHandler);
  signal(SIGABRT, CbcCrashHandler);
  signal(SIGFPE, CbcCrashHandler);

#endif

  ClpParameters &clpParameters = parameters.clpParameters();

#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *originalSolver = getClpSolver(model.solver());
#elif CBC_OTHER_SOLVER == 1
  OsiCpxSolverInterface *originalSolver = dynamic_cast< OsiCpxSolverInterface * >(model.solver());
  // Dummy solvers
  OsiClpSolverInterface dummySolver;
  ClpSimplex *lpSolver = dummySolver.getModelPtr();
  OsiCpxSolverInterface *clpSolver = originalSolver;
#endif
  assert(originalSolver);
  CoinMessageHandler *generalMessageHandler = originalSolver->messageHandler();
  generalMessageHandler->setPrefix(false);
#ifndef CBC_OTHER_SOLVER
  OsiSolverInterface *solver = model.solver();
  OsiClpSolverInterface *clpSolver = getClpSolver(solver);
  ClpSimplex *lpSolver = clpSolver->getModelPtr();
  lpSolver->setPerturbation(50);
  lpSolver->messageHandler()->setPrefix(false);
  clpParameters.setModel(lpSolver);
#endif
  // establishParams(numberParameters, parameters) ;
  int doIdiot = -1;
  int outputFormat = 2;
  int substitution = 3;
  int dualize = 3;
  int preSolve = 5;
  int doSprint = -1;
  int testOsiParameters = -1;
  clpParameters[ClpParam::DUALBOUND]->setVal(lpSolver->dualBoundIsDefault()
      ? CoinParam::autoDblValue()
      : lpSolver->dualBound());
  clpParameters[ClpParam::DUALTOLERANCE]->setVal(lpSolver->dualTolerance());
  clpParameters[ClpParam::IDIOT]->setVal(doIdiot);
  clpParameters[ClpParam::PRESOLVETOLERANCE]->setVal(1.0e-8);
  clpParameters[ClpParam::MAXFACTOR]->setVal(lpSolver->factorizationFrequencyIsDefault()
      ? CoinParam::autoIntValue()
      : lpSolver->factorizationFrequency());
  clpParameters[ClpParam::MAXITERATION]->setVal(lpSolver->maximumIterations());
  clpParameters[ClpParam::PRESOLVEPASS]->setVal(preSolve);
  clpParameters[ClpParam::PERTVALUE]->setVal(lpSolver->perturbation());
  clpParameters[ClpParam::PRIMALTOLERANCE]->setVal(lpSolver->primalTolerance());
  clpParameters[ClpParam::PRIMALWEIGHT]->setVal(lpSolver->infeasibilityCost());
  clpParameters[ClpParam::SPRINT]->setVal(doSprint);
  clpParameters[ClpParam::SUBSTITUTION]->setVal(substitution);
  clpParameters[ClpParam::DUALIZE]->setVal(
    dualize == 3 ? CoinParam::autoIntValue() : dualize);
  parameters[CbcParam::OUTPUTFORMAT]->setVal(outputFormat);
  parameters[CbcParam::LOGLEVEL]->setVal(1);
  parameters[CbcParam::LPLOGLEVEL]->setVal(1);
  clpParameters[ClpParam::LOGLEVEL]->setType(CoinParam::paramInt); // as can be set
  clpSolver->messageHandler()->setLogLevel(1);
  lpSolver->setLogLevel(1);
  parameters[CbcParam::TIMELIMIT]->setVal(1.0e8);
  parameters[CbcParam::TESTOSI]->setVal(testOsiParameters);
  parameters[CbcParam::FPUMPTUNE]->setVal(1003);
  initialPumpTune = 1003;
#ifdef CBC_THREAD
  parameters[CbcParam::THREADS]->setVal(0);
#endif
  // Set up likely cut generators and defaults
  parameters[CbcParam::CLIQUECUTS]->setVal("root");
  parameters[CbcParam::ODDWHEELCUTS]->setVal("ifmove");
  parameters[CbcParam::IMPLIEDCLIQUECUTS]->setVal("ifmove");
  parameters[CbcParam::CLQSTRENGTHENING]->setVal("both");
  parameters[CbcParam::USECGRAPH]->setVal("on");
  parameters[CbcParam::AGGREGATEMIXED]->setVal(1);
  parameters[CbcParam::BKPIVOTINGSTRATEGY]->setVal(3);
  parameters[CbcParam::BKMAXCALLS]->setVal(1000);
  parameters[CbcParam::BKCLQEXTMETHOD]->setVal(4);
  parameters[CbcParam::ODDWEXTMETHOD]->setVal(2);
  parameters[CbcParam::PREPROCESS]->setVal("sos");
  parameters[CbcParam::MIPOPTIONS]->setVal(1057);
  parameters[CbcParam::MOREMIPOPTIONS]->setVal(-1);
  parameters[CbcParam::MAXHOTITS]->setVal(100);
  parameters[CbcParam::CUTSTRATEGY]->setVal("on");
  parameters[CbcParam::HEURISTICSTRATEGY]->setVal("on");
  parameters[CbcParam::NODESTRATEGY]->setVal("fewest");
  parameters[CbcParam::GOMORYCUTS]->setVal("ifmove");
  parameters[CbcParam::PROBINGCUTS]->setVal("ifmove");
  parameters[CbcParam::KNAPSACKCUTS]->setVal("ifmove");
  parameters[CbcParam::ZEROHALFCUTS]->setVal("ifmove");
  parameters[CbcParam::REDSPLITCUTS]->setVal("off");
  parameters[CbcParam::REDSPLIT2CUTS]->setVal("root");
  parameters[CbcParam::GMICUTS]->setVal("root");
  parameters[CbcParam::MIRCUTS]->setVal("ifmove");
  parameters[CbcParam::FLOWCUTS]->setVal("ifmove");
  parameters[CbcParam::TWOMIRCUTS]->setVal("ifmove");
  parameters[CbcParam::LANDPCUTS]->setVal("root");
  parameters[CbcParam::RESIDCAPCUTS]->setVal("off");
  parameters[CbcParam::ROUNDING]->setVal("on");
  parameters[CbcParam::FPUMP]->setModeValAuto(parameters[CbcParam::FPUMP]->kwdToMode("on"));
  parameters[CbcParam::GREEDY]->setVal("on");
  parameters[CbcParam::DIVINGC]->setVal("on");
  parameters[CbcParam::RINS]->setVal("on");
  parameters[CbcParam::COMBINE]->setVal("off");
  parameters[CbcParam::CROSSOVER]->setVal("off");
#ifdef CBC_HAS_NAUTY
#ifndef CBC_LIGHTWEIGHT_NAUTY
  parameters[CbcParam::ORBITAL]->setVal("on");
#else
  parameters[CbcParam::ORBITAL]->setVal("lightweight");
#endif
#endif
  // parameters[CbcParam::PIVOTANDCOMPLEMENT]->setVal("off");
  parameters[CbcParam::PIVOTANDFIX]->setVal("off");
  parameters[CbcParam::RANDROUND]->setVal("off");
  parameters[CbcParam::NAIVE]->setVal("off");
  parameters[CbcParam::DINS]->setVal("off");
  parameters[CbcParam::RENS]->setVal("off");
  parameters[CbcParam::LOCALTREE]->setVal("off");
  parameters[CbcParam::BRANCHPRIORITY]->setVal("off");
  parameters[CbcParam::FEASIBILITYJUMP]->setVal("on");

  model.messageHandler()->setLogLevel(1);
  model.setNumberBeforeTrust(10);
  parameters[CbcParam::NUMBERBEFORE]->setVal(10);
  parameters[CbcParam::MAXNODES]->setVal(model.getMaximumNodes());
  model.setNumberStrong(5);
  parameters[CbcParam::STRONGBRANCHING]->setVal(model.numberStrong());
  parameters[CbcParam::INFEASIBILITYWEIGHT]->setVal(model.getDblParam(CbcModel::CbcInfeasibilityWeight));
  parameters[CbcParam::INTEGERTOLERANCE]->setVal(model.getDblParam(CbcModel::CbcIntegerTolerance));
  parameters[CbcParam::INCREMENT]->setVal(model.getDblParam(CbcModel::CbcCutoffIncrement));
}

// RAII guard that installs structured B&B message handlers (FPump progress,
// cut-generation table, B&B tree output, Nauty interception) on babModel
// before branchAndBound() and restores the original handler on destruction.
class BabHandlerGuard {
public:
  BabHandlerGuard(CbcModel &babModel, CbcModel &originalModel,
    CbcParameters &parameters, int cbcLogLevel)
    : babModel_(babModel)
  {
    babModel_.setProgressCsv(parameters[CbcParam::PROGRESSCSVFILE]->fileName(),
      parameters[CbcParam::PROGRESSMINCHANGE]->dblVal(),
      parameters[CbcParam::PROGRESSINTERVAL]->dblVal());
    // FPump progress output
    int fpumpPassFreq = parameters[CbcParam::FPUMPPASSFREQ]->intVal();
    double fpumpTimeFreq = parameters[CbcParam::FPUMPTIMEFREQ]->dblVal();
    if (cbcLogLevel >= 1 && (fpumpPassFreq > 0 || fpumpTimeFreq > 0.0)) {
      for (int i = 0; i < babModel_.numberHeuristics(); i++) {
        CbcHeuristicFPump *pump = dynamic_cast< CbcHeuristicFPump * >(
          babModel_.heuristic(i));
        if (pump) {
          FILE *outfp = originalModel.messageHandler()->filePointer();
          if (!outfp)
            outfp = stdout;
          fpumpOut_ = std::unique_ptr< CbcFPumpOutput >(new CbcFPumpOutput(
            outfp, CbcOutput::useUtf8(), cbcLogLevel,
            fpumpPassFreq, fpumpTimeFreq));
          pump->setFPumpOutput(fpumpOut_.get());
          break;
        }
      }
    }

    // Cut generation output
    if (cbcLogLevel >= 1 && babModel_.numberIntegers() > 0) {
      FILE *outfp = babModel_.messageHandler()->filePointer();
      if (!outfp)
        outfp = stdout;
      cutGenOut_ = std::unique_ptr< CbcCutGenOutput >(new CbcCutGenOutput(outfp, CbcOutput::useUtf8(), cbcLogLevel));
    }

    // Root node heuristics output
    if (cbcLogLevel >= 1 && babModel_.numberHeuristics() > 0 && babModel_.numberIntegers() > 0) {
      FILE *outfp = babModel_.messageHandler()->filePointer();
      if (!outfp)
        outfp = stdout;
      rootHeurOut_ = std::unique_ptr< CbcRootHeurOutput >(new CbcRootHeurOutput(outfp, CbcOutput::useUtf8(), cbcLogLevel));
      babModel_.setRootHeurOutput(rootHeurOut_.get());
    }

    // B&B tree output

    if (cbcLogLevel >= 1 && babModel_.numberIntegers() > 0) {
      // for now only one event so use default constructor
      // while somebody thinks
      // keep a handler already installed (e.g. by the C interface) so its callbacks still run
      if (!babModel_.getEventHandler()) {
        CbcEventHandler handler(&babModel_);
        babModel_.passInEventHandler(&handler);
      }
      FILE *outfp = babModel_.messageHandler()->filePointer();
      if (!outfp)
        outfp = stdout;
      CbcBnBOutput *outputManager = new CbcBnBOutput(outfp, CbcOutput::useUtf8(), cbcLogLevel);
      bnbOut_ = std::unique_ptr< CbcBnBOutput >(outputManager);
      // Set to we can get more information
      babModel_.setBnBOutput(outputManager);
    }

    // Composite message handler (Nauty + FPump suppression + cut gen + B&B)
    if (cbcLogLevel >= 1
      && (fpumpOut_ != nullptr
        || rootHeurOut_ != nullptr
        || cutGenOut_ != nullptr
        || bnbOut_ != nullptr
#ifdef CBC_HAS_NAUTY
        || (babModel_.moreSpecialOptions2() & (128 | 256)) != 0
#endif
        )) {
      FILE *outfp = babModel_.messageHandler()->filePointer();
      if (!outfp)
        outfp = stdout;
      outputHandler_ = new CbcOutputHandler(outfp, CbcOutput::useUtf8(), cbcLogLevel);
      outputHandler_->setFPumpOutput(fpumpOut_.get());
      outputHandler_->setRootHeurOutput(rootHeurOut_.get());
      outputHandler_->setCutGenOutput(cutGenOut_.get());
      outputHandler_->setBnBOutput(bnbOut_.get());
      savedMsgHandler_ = originalModel.messageHandler();
      babModel_.passInMessageHandler(outputHandler_);
      // Give the LP solver its own silent handler so OsiDoReducePrint
      // doesn't silence our CBC-level handler.
      lpSilentHandler_ = new CoinMessageHandler();
      lpSilentHandler_->setLogLevel(0);
      babModel_.solver()->passInMessageHandler(lpSilentHandler_);
    }

    // Configure B&B status print frequency for structured output.
    if (bnbOut_) {
      // OsiClpSolverInterface *bnbSolver = getClpSolver(babModel_.solver());
      double progVal = printFrequency; // bnbSolver->getModelPtr()->getMinIntervalProgressUpdate();
      if (progVal <= 0.0) {
        babModel_.setSecsPrintFrequency(-1.0);
        if (progVal < -1.0)
          babModel_.setPrintFrequency(static_cast< int >(-progVal));
        else
          babModel_.setPrintFrequency(babModel_.getNumCols() > 2000 ? 100 : 1000);
      } else {
        babModel_.setPrintFrequency(1);
        babModel_.setSecsPrintFrequency(progVal);
      }
      babModel_.setPrintingMode(1);
    }
  }

  ~BabHandlerGuard()
  {
    babModel_.finishPreSearchProgress();
    if (cutGenOut_)
      cutGenOut_->close();
    if (fpumpOut_) {
      for (int i = 0; i < babModel_.numberHeuristics(); i++) {
        CbcHeuristicFPump *pump = dynamic_cast< CbcHeuristicFPump * >(
          babModel_.heuristic(i));
        if (pump) {
          pump->setFPumpOutput(nullptr);
          break;
        }
      }
    }
    if (outputHandler_) {
      babModel_.passInMessageHandler(savedMsgHandler_);
      // Also restore the LP solver's handler before deleting lpSilentHandler_.
      // The solver still holds a pointer to it; leaving it dangling causes a
      // use-after-free when postprocess() calls resolve() on babModel_.solver().
      if (babModel_.solver())
        babModel_.solver()->passInMessageHandler(savedMsgHandler_);
      delete outputHandler_;
      delete lpSilentHandler_;
    }
  }

  BabHandlerGuard(const BabHandlerGuard &) = delete;
  BabHandlerGuard &operator=(const BabHandlerGuard &) = delete;

private:
  CbcModel &babModel_;
  std::unique_ptr< CbcFPumpOutput > fpumpOut_;
  std::unique_ptr< CbcRootHeurOutput > rootHeurOut_;
  std::unique_ptr< CbcCutGenOutput > cutGenOut_;
  std::unique_ptr< CbcBnBOutput > bnbOut_;
  CbcOutputHandler *outputHandler_ = nullptr;
  CoinMessageHandler *savedMsgHandler_ = nullptr;
  CoinMessageHandler *lpSilentHandler_ = nullptr;
};

// Extracted from CbcSolver::run() — the `case CbcParam::BOUNDPROP:` block.
// Delegates the actual level-mapping and bp.run() call to the shared
// strengthenBounds() action (also used internally by
// preRootLPStrenghtening()); this wrapper only adds the CLI-specific
// "disabled" message and goodModel_ bookkeeping.
int CbcSolver::runBoundPropagation()
{
  if (!goodModel_) {
    printGeneralWarning(model_, "** Current model not valid\n");
    return 1;
  }
  if (parameters_.getBoundPropLevel() == CbcParameters::BndPropOff) {
    printGeneralMessage(model_,
      "Bound propagation is disabled (boundPropLevel=off); "
      "nothing to do.");
    return 1;
  }
  if (!strengthenBounds(model_.solver())) {
    // strengthenBounds() already logged the infeasibility details at
    // level >= 1. Mark model bad so downstream commands know.
    goodModel_ = false;
  }
  return 0;
}

// Extracted as a standalone CLI action mirroring runBoundPropagation():
// clique strengthening previously had no manually-triggerable action, only
// reachable indirectly through preRootLPStrenghtening()/applyLpMethod().
// Runs in "before" mode (no resolve), in place, on the current model.
int CbcSolver::runCliqueStrengthening()
{
  if (!goodModel_) {
    printGeneralWarning(model_, "** Current model not valid\n");
    return 1;
  }
  double clqTime = CoinWallclockTime();
  int clqExtended = 0, clqDominated = 0;
  strengthenCliques(model_.solver(), "before", 2, &clqExtended, &clqDominated);
  clqTime = CoinWallclockTime() - clqTime;
  std::ostringstream buffer;
  if (clqExtended || clqDominated)
    buffer << "Clique strengthening: " << clqExtended << " extended, "
           << clqDominated << " dominated (" << clqTime << "s)";
  else
    buffer << "Clique strengthening: no changes (" << clqTime << "s)";
  printGeneralMessage(model_, buffer.str());
  return 0;
}

static void forgetKeptSolutions(CbcModel &model);
static bool sppGraspFeasible(const OsiSolverInterface &solver,
  const std::vector< double > &solution);

void CbcSolver::validateStandaloneSppIncumbent()
{
  OsiSolverInterface *solver = model_.solver();
  if (standaloneSppColumns_ >= 0 && model_.bestSolution()) {
    bool valid = standaloneSppColumns_ == solver->getNumCols();
    if (valid) {
      std::vector< double > previous(model_.bestSolution(),
        model_.bestSolution() + standaloneSppColumns_);
      valid = sppGraspFeasible(*solver, previous);
      double offset = 0.0, objective = 0.0;
      solver->getDblParam(OsiObjOffset, offset);
      objective = -offset;
      for (int j = 0; j < standaloneSppColumns_; ++j)
        objective += solver->getObjCoefficients()[j] * previous[j];
      objective *= solver->getObjSense();
      valid = valid && std::isfinite(objective)
        && fabs(objective - model_.getMinimizationObjValue()) <= 1.0e-7;
    }
    if (!valid) {
      forgetKeptSolutions(model_);
      model_.setCutoff(standaloneSppPreviousCutoff_);
      standaloneSppColumns_ = -1;
      integerStatus_ = -1;
      model_.setProblemStatus(-1);
      model_.setSecondaryStatus(-1);
      delete babModel_;
      babModel_ = nullptr;
    }
  } else if (!model_.bestSolution()) {
    standaloneSppColumns_ = -1;
  }
}

int CbcSolver::strengthenModel()
{
  OsiSolverInterface *solver = model_.solver();
  if (!solver || !solver->getNumCols()) {
    printGeneralWarning(model_, "No model to strengthen\n");
    return -1;
  }
  if (!parameters_[CbcParam::PROGRESSCSVFILE]->fileName().empty() || model_.getEventHandler())
    model_.prepareStandaloneProgress();
  if (solveStartSaved_) {
    startSolveFromUserModel();
    solveStartSaved_ = false;
  }
  validateStandaloneSppIncumbent();
  const int mode = parameters_[CbcParam::CLQSTRENGTHENING]->modeVal();
  clqstrMode_ = mode == CbcParameters::ClqStrBoth ? "both"
    : mode == CbcParameters::ClqStrBefore         ? "before"
    : mode == CbcParameters::ClqStrAfter          ? "after"
                                                  : "off";
  const double previousStart = model_.getDblParam(CbcModel::CbcStartSeconds);
  const double previousLimit = model_.getMaximumSeconds();
  model_.setMaximumSeconds(std::min(previousLimit,
    parameters_[CbcParam::TIMELIMIT]->dblVal()));
  model_.setDblParam(CbcModel::CbcStartSeconds,
    model_.useElapsedTime() ? CoinGetTimeOfDay() : CoinCpuTime());
  const bool feasible = preRootLPStrenghtening(solver, true);
  model_.finishStandalonePreparation();
  model_.setDblParam(CbcModel::CbcStartSeconds, previousStart);
  model_.setMaximumSeconds(previousLimit);
  delete babModel_;
  babModel_ = nullptr;
  integerStatus_ = -1;
  model_.setProblemStatus(-1);
  model_.setSecondaryStatus(-1);
  if (!feasible) {
    forgetKeptSolutions(model_);
    goodModel_ = false;
    return 1;
  }
  validateStandaloneSppIncumbent();
  if (standaloneSppAttempted_ && model_.bestSolution()) {
    solver->setColSolution(model_.bestSolution());
    integerStatus_ = 3;
  }
  return 0;
}

static bool sppGraspFeasible(const OsiSolverInterface &solver,
  const std::vector< double > &solution)
{
  const int n = solver.getNumCols(), m = solver.getNumRows();
  if (static_cast< int >(solution.size()) != n)
    return false;
  double primalTol = 1.0e-7;
  solver.getDblParam(OsiPrimalTolerance, primalTol);
  const double *lower = solver.getColLower(), *upper = solver.getColUpper();
  for (int j = 0; j < n; ++j) {
    const double x = solution[j];
    if (!std::isfinite(x) || std::isnan(lower[j]) || std::isnan(upper[j])
      || x < lower[j] - primalTol
      || x > upper[j] + primalTol
      || (solver.isInteger(j) && fabs(x - floor(x + 0.5)) > 1.0e-7))
      return false;
  }
  std::vector< double > activity(m, 0.0);
  solver.getMatrixByCol()->times(solution.data(), activity.data());
  const double *rowLower = solver.getRowLower(), *rowUpper = solver.getRowUpper();
  for (int i = 0; i < m; ++i) {
    if (!std::isfinite(activity[i]) || std::isnan(rowLower[i]) || std::isnan(rowUpper[i])
      || activity[i] < rowLower[i] - primalTol
      || activity[i] > rowUpper[i] + primalTol)
      return false;
  }
  return true;
}

class CbcStandaloneSppProgress : public CbcSppGrasp::Observer {
public:
  CbcStandaloneSppProgress(CbcModel &model, const std::string &filename,
    double heartbeat, double cutoff)
    : model_(model)
    , solver_(*model.solver())
    , file_(NULL)
    , heartbeat_(heartbeat)
    , cutoff_(cutoff)
    , best_(COIN_DBL_MAX)
    , primal_(1.0e50)
    , lastNotify_(0.0)
    , stopped_(false)
    , failed_(false)
  {
    model_.beginStandaloneProgress();
    if (!filename.empty()) {
      file_ = fopen(filename.c_str(), "w");
      if (!file_) {
        fprintf(stderr, "Cannot open SppGrasp progress CSV '%s': %s\n",
          filename.c_str(), strerror(errno));
        failed_ = true;
      } else if (fprintf(file_, "time,primal,dual,source,nodes\n"
                                "0.000,1e+50,-1e+50,start,0\n"
                                "0.000,1e+50,-1e+50,SppGraspStart,0\n")
          < 0
        || fflush(file_)) {
        fprintf(stderr, "Cannot write SppGrasp progress CSV '%s'\n", filename.c_str());
        failed_ = true;
      }
    }
  }

  ~CbcStandaloneSppProgress()
  {
    if (file_ && fclose(file_))
      fprintf(stderr, "Cannot close SppGrasp progress CSV\n");
  }

  bool candidate(const CbcSppGrasp &engine, const std::vector< char > &solution) override
  {
    if (stopped_.load())
      return false;
    std::vector< double > x(solver_.getNumCols());
    engine.toOriginal(solution, x.data());
    return accept(x, false);
  }

  bool accept(const std::vector< double > &solution, bool existing)
  {
    if (stopped_.load())
      return false;
    std::lock_guard< std::mutex > lock(mutex_);
    if (stopped_.load())
      return false;
    double offset = 0.0;
    solver_.getDblParam(OsiObjOffset, offset);
    double objective = -offset;
    const double *coefficients = solver_.getObjCoefficients();
    for (int j = 0; j < solver_.getNumCols(); ++j)
      objective += coefficients[j] * solution[j];
    const double minimum = objective * solver_.getObjSense();
    if (!std::isfinite(minimum) || (!existing && minimum >= cutoff_))
      return true;
    if (minimum >= best_ - 1.0e-7 || !sppGraspFeasible(solver_, solution))
      return true;
    best_ = minimum;
    primal_ = objective;
    bestSolution_ = solution;
    model_.recordPreSearchIncumbent(minimum, "SppGrasp");
    notify(CbcProgressInfo::incumbent, "SppGrasp", true);
    return !stopped_.load();
  }

  bool poll() override
  {
    if (stopped_.load())
      return false;
    if (heartbeat_ <= 0.0 || model_.getProgressElapsedSeconds() - lastNotify_.load() < heartbeat_)
      return true;
    std::lock_guard< std::mutex > lock(mutex_);
    if (!stopped_.load() && model_.getProgressElapsedSeconds() - lastNotify_.load() >= heartbeat_)
      notify(CbcProgressInfo::tick, "tick", false);
    return !stopped_.load();
  }

  bool finish()
  {
    std::lock_guard< std::mutex > lock(mutex_);
    if (model_.bestSolution()) {
      double offset = 0.0;
      solver_.getDblParam(OsiObjOffset, offset);
      double objective = -offset;
      for (int j = 0; j < solver_.getNumCols(); ++j)
        objective += solver_.getObjCoefficients()[j] * model_.bestSolution()[j];
      const double minimum = objective * solver_.getObjSense();
      if (minimum < best_ - 1.0e-7)
        model_.recordPreSearchIncumbent(minimum, "SppGrasp");
      best_ = minimum;
      primal_ = objective;
    } else {
      primal_ = 1.0e50;
    }
    notify(CbcProgressInfo::final, "final", true);
    if (file_) {
      if (fclose(file_)) {
        fprintf(stderr, "Cannot close SppGrasp progress CSV\n");
        failed_ = true;
      }
      file_ = NULL;
    }
    return !failed_;
  }

  bool stopped() const { return stopped_.load(); }
  bool failed() const { return failed_; }
  bool bestCandidate(std::vector< double > &solution)
  {
    std::lock_guard< std::mutex > lock(mutex_);
    if (bestSolution_.empty())
      return false;
    solution = bestSolution_;
    return true;
  }

private:
  void notify(CbcProgressInfo::Kind kind, const char *source, bool row)
  {
    CbcProgressInfo info;
    info.seconds = model_.getProgressElapsedSeconds();
    info.primal = primal_;
    info.dual = -1.0e50;
    info.nodes = 0;
    info.kind = kind;
    info.source = source;
    lastNotify_.store(info.seconds);
    if (row && file_ && (fprintf(file_, "%.9f,%.17g,-1e+50,%s,0\n", info.seconds, info.primal, source) < 0 || fflush(file_))) {
      fprintf(stderr, "Cannot write SppGrasp progress CSV\n");
      failed_ = true;
      stopped_.store(true);
    }
    if (model_.notifyStandaloneProgress(info) && kind != CbcProgressInfo::final)
      stopped_.store(true);
  }

  CbcModel &model_;
  const OsiSolverInterface &solver_;
  FILE *file_;
  double heartbeat_, cutoff_, best_, primal_;
  std::vector< double > bestSolution_;
  std::atomic< double > lastNotify_;
  std::atomic< bool > stopped_;
  bool failed_;
  std::mutex mutex_;
};

int CbcSolver::runSppGrasp()
{
  OsiSolverInterface *solver = model_.solver();
  if (!solver || !solver->getNumCols()) {
    printGeneralWarning(model_, "No model for SppGrasp\n");
    return -1;
  }
  if (solveStartSaved_) {
    startSolveFromUserModel();
    solveStartSaved_ = false;
  }
  validateStandaloneSppIncumbent();
  OsiClpSolverInterface *clp = dynamic_cast< OsiClpSolverInterface * >(solver);
  bool unsupported = clp && clp->numberSOS();
  for (int i = 0; i < model_.numberObjects(); ++i)
    if (!dynamic_cast< const CbcSimpleInteger * >(model_.object(i)))
      unsupported = true;
  for (int i = 0; i < model_.numberCutGenerators(); ++i)
    if (model_.cutGenerator(i)->atSolution())
      unsupported = true;
  if (unsupported) {
    printGeneralWarning(model_, "Standalone SppGrasp does not support SOS, non-integer objects, or lazy constraints\n");
    return -1;
  }
  const std::vector< std::pair< std::string, double > > &startValues = !mipStart_.empty() ? mipStart_ : model_.getMIPStart();
  if (!startValues.empty()) {
    std::map< std::string, int > columns;
    for (int j = 0; j < solver->getNumCols(); ++j) {
      const std::string name = solver->getColName(j);
      if (!columns.insert(std::make_pair(name, j)).second)
        columns[name] = -1;
    }
    std::vector< double > candidate(solver->getNumCols(), 0.0);
    std::vector< char > assigned(solver->getNumCols(), 0);
    bool valid = true;
    for (const auto &entry : startValues) {
      const auto it = columns.find(entry.first);
      if (it == columns.end() || it->second < 0 || assigned[it->second]) {
        valid = false;
        break;
      }
      assigned[it->second] = 1;
      candidate[it->second] = entry.second;
    }
    valid = valid && sppGraspFeasible(*solver, candidate);
    double offset = 0.0, objective = 0.0;
    solver->getDblParam(OsiObjOffset, offset);
    objective = -offset;
    for (int j = 0; j < solver->getNumCols(); ++j)
      objective += solver->getObjCoefficients()[j] * candidate[j];
    objective *= solver->getObjSense();
    valid = valid && std::isfinite(objective);
    if (!valid) {
      printGeneralWarning(model_, "SppGrasp: MIP start is incomplete or infeasible with omitted variables set to zero; preserving it for solve\n");
    } else if (!model_.bestSolution() || objective < model_.getMinimizationObjValue() - 1.0e-7) {
      if (standaloneSppColumns_ < 0)
        standaloneSppPreviousCutoff_ = model_.getCutoff();
      model_.setBestSolution(candidate.data(), solver->getNumCols(), objective, false);
      model_.setCutoff(std::min(model_.getCutoff(), objective + 1.0e-4));
      model_.setSolutionCount(std::max(1, model_.getSolutionCount()));
      standaloneSppColumns_ = solver->getNumCols();
    }
  }
  if (model_.bestSolution()) {
    solver->setColSolution(model_.bestSolution());
    integerStatus_ = 3;
  }
  const double cutoff = std::min(model_.getCutoff(),
    parameters_[CbcParam::CUTOFF]->dblVal());
  const std::string progressFile = parameters_[CbcParam::PROGRESSCSVFILE]->fileName();
  std::unique_ptr< CbcStandaloneSppProgress > progress;
  if (!progressFile.empty() || model_.getEventHandler()) {
    progress.reset(new CbcStandaloneSppProgress(model_, progressFile,
      parameters_[CbcParam::PROGRESSINTERVAL]->dblVal(), cutoff));
    if (progress->failed())
      return -1;
    if (model_.bestSolution()) {
      std::vector< double > incumbent(model_.bestSolution(),
        model_.bestSolution() + solver->getNumCols());
      progress->accept(incumbent, true);
    }
  }
  auto finishProgress = [&](int result) {
    if (progress) {
      const bool ok = progress->finish();
      if (progress->stopped()) {
        model_.setProblemStatus(1);
        model_.setSecondaryStatus(5);
      }
      if (!ok)
        return -1;
    }
    if (result >= 0)
      standaloneSppAttempted_ = true;
    return result;
  };
  if (progress && progress->stopped())
    return finishProgress(0);
  const bool useElapsed = model_.useElapsedTime();
  const double start = useElapsed ? CoinGetTimeOfDay() : CoinCpuTime();
  const double artificial = parameters_[CbcParam::SPPGRASPARTIFICIAL]->dblVal();
  const double coverage = parameters_[CbcParam::SPPGRASPMINNATIVECOVERAGE]->dblVal();
  std::string reason;
  const int applicable = CbcHeuristicSppGrasp::applicability(*solver, artificial, &reason, coverage);
  if (!applicable) {
    printGeneralMessage(model_, "SppGrasp not applicable: " + reason);
    return finishProgress(0);
  }
  CbcModel work(*solver);
  work.messageHandler()->setLogLevel(model_.messageHandler()->logLevel());
  work.setUseElapsedTime(useElapsed);
  work.setDblParam(CbcModel::CbcStartSeconds, start);
  work.setMaximumSeconds(std::min(model_.getMaximumSeconds(),
    parameters_[CbcParam::TIMELIMIT]->dblVal()));
  if (work.maximumSecondsReached() || parameters_[CbcParam::SPPGRASPTIME]->dblVal() <= 0.0) {
    printGeneralMessage(model_, "SppGrasp skipped: time limit reached");
    return finishProgress(0);
  }
  if (model_.bestSolution())
    work.setBestSolution(model_.bestSolution(), solver->getNumCols(),
      model_.getMinimizationObjValue(), false);
  CbcHeuristicSppGrasp heuristic(work);
  int randomSeed = parameters_[CbcParam::RANDOMSEED]->intVal();
  if (randomSeed == 0)
    randomSeed = static_cast< int >(std::fmod(CoinGetTimeOfDay() * 1.0e6, static_cast< double >(COIN_INT_MAX))) + 1;
  else if (randomSeed < 0)
    randomSeed = 42;
  heuristic.setStandaloneSeed(static_cast< unsigned int >(randomSeed));
  heuristic.setRootThreadLimit(parameters_[CbcParam::SPPGRASPTHREADS]->intVal());
  heuristic.setMinimumNativeCoverage(coverage);
  if (applicable == 2)
    heuristic.setArtificialSlacks(artificial);
  heuristic.setMaxTime(parameters_[CbcParam::SPPGRASPTIME]->dblVal());
  heuristic.setMaxWork(1.0e6 * parameters_[CbcParam::SPPGRASPWORK]->dblVal());
  heuristic.setMaxNoImprove(parameters_[CbcParam::SPPGRASPNOIMPROVE]->intVal());
  CbcSppGrasp::RunParams options = heuristic.runParams();
  options.lnsIterations = parameters_[CbcParam::SPPGRASPITERATIONS]->intVal();
  options.destroyRows = parameters_[CbcParam::SPPGRASPDESTROYROWS]->intVal();
  options.stallIterations = parameters_[CbcParam::SPPGRASPSTALL]->intVal();
  options.destroyGrowProbability = parameters_[CbcParam::SPPGRASPDESTROYGROW]->dblVal();
  options.relatedRowProbability = parameters_[CbcParam::SPPGRASPRELATEDROWS]->dblVal();
  options.maxRealStallWork = 1.0e6 * parameters_[CbcParam::SPPGRASPREALSTALLWORK]->dblVal();
  options.relatedAfterFeasible = true;
  heuristic.setRunParams(options);
  configureSppGraspCoverageTuning(heuristic, parameters_, "standalone");
  int threads = 1;
#ifdef CBC_THREAD
  threads = std::max(1, parameters_[CbcParam::THREADS]->intVal() % 100);
#endif
  std::vector< double > solution(solver->getNumCols());
  double objective = COIN_DBL_MAX;
  if (!heuristic.solution(objective, solution.data(), !parameters_.noPrinting(), threads, progress.get())) {
    if (!progress || !progress->bestCandidate(solution))
      return finishProgress(0);
  }
  if (!sppGraspFeasible(*solver, solution)) {
    printGeneralWarning(model_, "SppGrasp returned a solution infeasible in the current model\n");
    return finishProgress(-1);
  }
  double offset = 0.0;
  solver->getDblParam(OsiObjOffset, offset);
  objective = -offset;
  for (int j = 0; j < solver->getNumCols(); ++j)
    objective += solver->getObjCoefficients()[j] * solution[j];
  objective *= solver->getObjSense();
  if (!std::isfinite(objective)) {
    printGeneralWarning(model_, "SppGrasp returned a nonfinite objective\n");
    return finishProgress(-1);
  }
  if (objective >= cutoff
    || (model_.bestSolution() && objective >= model_.getMinimizationObjValue() - 1.0e-7))
    return finishProgress(0);
  if (standaloneSppColumns_ < 0)
    standaloneSppPreviousCutoff_ = model_.getCutoff();
  model_.setBestSolution(solution.data(), solver->getNumCols(), objective, false);
  standaloneSppColumns_ = solver->getNumCols();
  model_.setCutoff(std::min(cutoff, objective + 1.0e-4));
  model_.setSolutionCount(std::max(1, model_.getSolutionCount()));
  solver->setColSolution(solution.data());
  delete babModel_;
  babModel_ = nullptr;
  model_.setProblemStatus(-1);
  model_.setSecondaryStatus(-1);
  integerStatus_ = 3;
  return finishProgress(1);
}

// Extracted from CbcSolver::run() — the `case CbcParam::CHECKSOLUTION:` block.
int CbcSolver::runCheckSolution(CbcParam *cbcParam, std::deque< std::string > &inputQueue)
{
  std::string fileName, message;
  std::ostringstream buffer;
  cbcParam->readValue(inputQueue, fileName, &message);
  CoinParamUtils::processFile(fileName,
    parameters_[CbcParam::DIRECTORY]->dirName());
  if (fileName == "")
    fileName = "sol_validation.txt";
  if (!goodModel_) {
    printGeneralWarning(model_, "** Current model not valid\n");
    return 1;
  }
  CbcCheckSolutionSummary summary;
  std::unique_ptr< OsiClpSolverInterface > rows;
  OsiClpSolverInterface *current = getClpSolver(model_.solver());
  bool dualAvailable = true;
  if (standaloneUserRowsSolver_ && current
    && standaloneUserRowsSolver_->getNumCols() == current->getNumCols()) {
    rows = withOriginalRows(*standaloneUserRowsSolver_, *current);
    dualAvailable = originalRowsMatch(*standaloneUserRowsSolver_, *current);
  }
  if (!writeCheckSolution(model_, fileName, &summary, rows.get(), dualAvailable)) {
    buffer << "Unable to open file " << fileName;
    printGeneralMessage(model_, buffer.str());
    return 1;
  }
  buffer.str("");
  buffer << "Solution validation written to " << fileName
         << " (" << (summary.hasIntSol ? "integer" : "continuous")
         << ", feasible=" << (summary.lpFeasible ? "yes" : "no");
  if (!summary.hasIntSol)
    buffer << ", optimal=" << (!summary.dualAvailable ? "unknown" : summary.lpOptimal ? "yes"
                                                                                      : "no");
  buffer << ", largest_primal=" << summary.largestPrimalRel;
  if (!summary.hasIntSol) {
    if (summary.dualAvailable)
      buffer << ", largest_dual=" << summary.largestDualRel;
    else
      buffer << ", largest_dual=unavailable";
  }
  buffer << ", obj=" << summary.objective << ")";
  printGeneralMessage(model_, buffer.str());
  return 0;
}

// Put back model_'s cutoff and its solver's dual objective limit as the last
// solve found them, or apply a -cutoff given since. The last solve set both
// from its solution, and a root LP that reaches the limit counts as
// infeasible.
void CbcSolver::restoreSolveStartCutoff()
{
  const double cutoffParam = parameters_[CbcParam::CUTOFF]->dblVal();
  if (cutoffParam != solveStartCutoffParam_) {
    model_.setCutoff(cutoffParam);
  } else if (model_.solver()->getObjSense() == solveStartObjSense_) {
    model_.setDblParam(CbcModel::CbcCurrentCutoff, solveStartCutoff_);
    model_.solver()->setDblParam(OsiDualObjectiveLimit, solveStartObjectiveLimit_);
  } else {
    // -maximize or -minimize since: the solver keeps the limit multiplied by
    // the sense, so the saved one would now cut off every LP
    model_.setCutoff(solveStartCutoff_);
  }
}

// Drop the solutions model_ keeps from the last solve
static void forgetKeptSolutions(CbcModel &model)
{
  model.deleteSolutions();
  model.setMinimizationObjValue(COIN_DBL_MAX);
  model.setSolutionCount(0);
}

void CbcSolver::startSolveFromUserModel()
{
  OsiSolverInterface *solver = model_.solver();
  const int numberColumns = solver->getNumCols();
  if (solveStartSaved_ && static_cast< int >(solveStartLower_.size()) == numberColumns) {
    // The last solve's postprocessing fixed the integer variables at its
    // solution, and its bound propagation tightened others. Solve the model
    // the user gave, with the last solution as the incumbent to start from.
    for (int i = 0; i < numberColumns; i++)
      solver->setColBounds(i, solveStartLower_[i], solveStartUpper_[i]);
    // The kept solution solves the last solve's problem. After -maximize,
    // -minimize or -reverse its objective value is wrong and would set a
    // wrong cutoff; after -cutoff it may not be better than the new cutoff
    // and would be reported as optimal. Then this solve starts without it.
    const double *objective = solver->getObjCoefficients();
    if (solver->getObjSense() != solveStartObjSense_
      || !std::equal(solveStartObjective_.begin(), solveStartObjective_.end(), objective)
      || parameters_[CbcParam::CUTOFF]->dblVal() != solveStartCutoffParam_)
      forgetKeptSolutions(model_);
    restoreSolveStartCutoff();
    // The last solve's preprocessing set model_'s mapping to its own
    // preprocessed model, and the copy of model_ this solve makes takes it
    model_.setOriginalColumns(solveStartHasOriginalColumns_ ? &solveStartOriginalColumns_[0] : nullptr,
      numberColumns);
    // The last solve's preprocessing gave model_ branching objects, SOS sets
    // included, in model_'s column numbers. This solve's copy of model_
    // would take them, and its preprocessing would not renumber the sets
    // (it renumbers the solver's sets instead).
    if (!solveStartHadObjects_)
      model_.deleteObjects(false);
  }
  validateStandaloneSppIncumbent();
  solveStartSaved_ = true;
  solveStartHadObjects_ = model_.numberObjects() > 0;
  solveStartLower_.assign(solver->getColLower(), solver->getColLower() + numberColumns);
  solveStartUpper_.assign(solver->getColUpper(), solver->getColUpper() + numberColumns);
  solveStartCutoff_ = model_.getCutoff();
  solver->getDblParam(OsiDualObjectiveLimit, solveStartObjectiveLimit_);
  solveStartCutoffParam_ = parameters_[CbcParam::CUTOFF]->dblVal();
  solveStartObjSense_ = solver->getObjSense();
  solveStartObjective_.assign(solver->getObjCoefficients(), solver->getObjCoefficients() + numberColumns);
  const int *originalColumns = model_.originalColumns();
  solveStartHasOriginalColumns_ = (originalColumns != nullptr && numberColumns > 0);
  if (solveStartHasOriginalColumns_)
    solveStartOriginalColumns_.assign(originalColumns, originalColumns + numberColumns);
  else
    solveStartOriginalColumns_.clear();
}

void CbcSolver::forgetPreviousSolve()
{
  if (!solveStartSaved_)
    return;
  restoreSolveStartCutoff();
  solveStartSaved_ = false;
  solveStartLower_.clear();
  solveStartUpper_.clear();
  solveStartObjective_.clear();
  // The solution and the original-column mapping belong to the old model
  forgetKeptSolutions(model_);
  model_.setOriginalColumns(nullptr);
  solveStartHasOriginalColumns_ = false;
  solveStartOriginalColumns_.clear();
  // A solve with preprocessing gives model_ branching objects for the old
  // model's columns. A solve without preprocessing would use them.
  model_.deleteObjects(false);
}

void CbcSolver::forgetModelData()
{
  // With a user function (AMPL) these come from it
  if (!statusUserFunction_[0]) {
    free(priorities_);
    priorities_ = NULL;
    free(branchDirection_);
    branchDirection_ = NULL;
    free(pseudoDown_);
    pseudoDown_ = NULL;
    free(pseudoUp_);
    pseudoUp_ = NULL;
    free(solutionIn_);
    solutionIn_ = NULL;
    free(prioritiesIn_);
    prioritiesIn_ = NULL;
    numberSOS_ = 0;
    free(sosStart_);
    sosStart_ = NULL;
    free(sosIndices_);
    sosIndices_ = NULL;
    free(sosType_);
    sosType_ = NULL;
    free(sosReference_);
    sosReference_ = NULL;
    free(cut_);
    cut_ = NULL;
    free(sosPriority_);
    sosPriority_ = NULL;
  }
  numberLotSizing_ = 0;
  delete[] lotsize_;
  lotsize_ = NULL;
}

// New first phase of the BAB pipeline, extracted out of applyLpMethod()
// (steps 1-2, run there unconditionally on every LP solve). Runs bound
// propagation and clique merging "before" once, ahead of
// babSetupAndRootLp(), gated by the -preRootLPStrenghtening meta switch
// (default on) so users who want neither sub-step can disable the whole
// phase in one shot -- the individual sub-steps are still independently
// controlled by -boundPropLevel/-singletonBounds and -clqStrengthening.
// Also prints the "Root LP relaxation" section banner (previously printed
// from inside solveInitialLp(), only when LP progress printing was active)
// unconditionally when applicable, so these messages are grouped visually
// with the root LP solve that immediately follows, instead of introducing a
// separate, more verbose section.
// \return 0=success (caller continues), 2=continue the command loop
//         (infeasibility proved)
int CbcSolver::babPreRootLPStrenghtening(int logLevel, int cbcLogLevel)
{
  if (!parameters_[CbcParam::PREROOTLPSTRENGTHENING]->modeVal())
    return 0;

  if (cbcLogLevel >= 1 && logLevel >= 1) {
    FILE *fp = model_.messageHandler()->filePointer();
    if (fp) {
      fprintf(fp, "\n%s\n\n",
        CoinTable::phaseStart("Root LP relaxation", CbcOutput::useUtf8()).c_str());
    }
  }

  // allowRowRemoval=true: this is the branch-and-bound path, and Cbc reports no
  // dual values for a MIP, so the row-removal step is safe here. It is *not*
  // safe on the LP-only path -- see preRootLPStrenghtening()'s step 4.
  if (!preRootLPStrenghtening(model_.solver(), true)) {
    // Mirrors the infeasibility handling previously done in solveInitialLp()
    // when applyLpMethod() returned -1 from this same bound-propagation
    // step: mark the model infeasible so the solution writer reports
    // "Integer infeasible" instead of "Status unknown".
    integerStatus_ = 6;
    model_.setProblemStatus(0);
    model_.setSecondaryStatus(1);
    if (babModel_) {
      babModel_->setProblemStatus(0);
      babModel_->setSecondaryStatus(1);
    }
    return 2;
  }
  return 0;
}

// Puts the user's rows back into solver once a solve is over; see
// userRowsSolver_. The columns are the same (the pre-root steps change only
// rows and bounds), so the column solution stays valid for the restored rows.
void CbcSolver::restoreUserRows(OsiClpSolverInterface *solver)
{
  OsiClpSolverInterface *user = userRowsSolver_;
  if (!user)
    return;
  userRowsSolver_ = nullptr;
  if (solver && solver->getNumCols() == user->getNumCols()) {
    // Changing the rows makes Clp's status unknown; the solution file
    // reports it, so keep what the solve left
    ClpSimplex *lp = solver->getModelPtr();
    const int status = lp->status();
    const int secondaryStatus = lp->secondaryStatus();
    const double objectiveValue = lp->objectiveValue();
    const int numberRows = solver->getNumRows();
    std::vector< int > which(numberRows);
    for (int i = 0; i < numberRows; i++)
      which[i] = i;
    if (numberRows)
      solver->deleteRows(numberRows, which.data());
    const int numberUserRows = user->getNumRows();
    if (numberUserRows) {
      CoinPackedMatrix byRow(*user->getMatrixByRow());
      byRow.removeGaps();
      solver->addRows(numberUserRows, byRow.getVectorStarts(),
        byRow.getIndices(), byRow.getElements(),
        user->getRowLower(), user->getRowUpper());
    }
    const ClpSimplex *userLp = user->getModelPtr();
    if (userLp->lengthNames()
      && static_cast< int >(userLp->rowNames()->size()) >= numberUserRows)
      lp->copyRowNames(*userLp->rowNames(), 0, numberUserRows);
    // Row activities of the restored rows at the current column solution.
    // The row duals belonged to the changed rows, so there are none.
    double *rowActivity = lp->primalRowSolution();
    const double *columnSolution = lp->primalColumnSolution();
    if (rowActivity && columnSolution) {
      CoinZeroN(rowActivity, numberUserRows);
      lp->clpMatrix()->times(1.0, columnSolution, rowActivity);
    }
    if (lp->dualRowSolution())
      CoinZeroN(lp->dualRowSolution(), numberUserRows);
    lp->setProblemStatus(status);
    lp->setSecondaryStatus(secondaryStatus);
    lp->setObjectiveValue(objectiveValue);
  }
  delete user;
}

#if !defined(CBC_OTHER_SOLVER) && defined(COIN_HAS_LINK)
// Extracted from babSetupAndRootLp() (COIN_HAS_LINK branch): detects a
// quadratic objective, rebuilds model_'s solver as an OsiSolverLink loaded
// from a CoinModel, and solves the linearized SLP relaxation with its own
// inner CbcModel (cut generators + heuristics), recording the best solution
// found as model_'s incumbent and, if the problem is convex, adding an
// outer-approximation cut to storedAmpl.
// \return 0=success (caller continues), 1=break BAB (infeasible via
//         tightenPrimalBounds)
int CbcSolver::babSetupQuadraticLink(OsiSolverInterface *&solver,
  OsiClpSolverInterface *&clpSolver, ClpSimplex *&lpSolver,
  CoinModel *&coinModel, CglStored &storedAmpl, int &preProcess,
  int &testOsiParameters, int &complicatedInteger, bool &biLinearProblem)
{
  CbcParameters &parameters = parameters_;
  std::ostringstream buffer;
  if (complicatedInteger)
    return 0;
  ClpQuadraticObjective *obj = (dynamic_cast< ClpQuadraticObjective * >(
    lpSolver->objectiveAsObject()));
  if (!obj)
    return 0;
  preProcess = 0;
  int testOsiOptions = parameters[CbcParam::TESTOSI]->intVal();
  parameters[CbcParam::TESTOSI]->setVal(std::max(0, testOsiOptions));
  // create coin model
  coinModel = lpSolver->createCoinModel();
  assert(coinModel);
  // load from coin model
  OsiSolverLink solver1;
  OsiSolverInterface *solver2 = solver1.clone();
  model_.assignSolver(solver2, false);
  OsiSolverLink *si = dynamic_cast< OsiSolverLink * >(model_.solver());
  assert(si != NULL);
  si->setDefaultMeshSize(0.001);
  // need some relative granularity
  si->setDefaultBound(100.0);
  double dextra3 = parameters[CbcParam::DEXTRA3]->dblVal();
  if (dextra3)
    si->setDefaultMeshSize(dextra3);
  si->setDefaultBound(1000.0);
  si->setIntegerPriority(1000);
  si->setBiLinearPriority(10000);
  biLinearProblem = true;
  si->setSpecialOptions2(2 + 4 + 8);
  CoinModel *model2 = coinModel;
  si->load(*model2, true, parameters[CbcParam::LPLOGLEVEL]->intVal());
  // redo
  solver = model_.solver();
  clpSolver = getClpSolver(solver);
  lpSolver = clpSolver->getModelPtr();
  clpSolver->messageHandler()->setLogLevel(0);
  testOsiParameters = 0;
  complicatedInteger = 2; // allow cuts
  OsiSolverInterface *coinSolver = model_.solver();
  OsiSolverLink *linkSolver = dynamic_cast< OsiSolverLink * >(coinSolver);
  if (!linkSolver->quadraticModel())
    return 0;
  ClpSimplex *qp = linkSolver->quadraticModel();
  // linkSolver->nonlinearSLP(std::max(slpValue_,10),1.0e-5);
  qp->nonlinearSLP(std::max(slpValue_, 40), 1.0e-5);
  qp->primal(1);
  OsiSolverLinearizedQuadratic solver2b(qp);
  const double *solution = NULL;
  // Reduce printout
  solver2b.setHintParam(OsiDoReducePrint, true, OsiHintTry);
  CbcModel model2b(solver2b);
  // Now do requested saves and modifications
  CbcModel *cbcModel = &model2b;
  OsiSolverInterface *osiModel = model2b.solver();
  OsiClpSolverInterface *osiclpModel = getClpSolver(osiModel);
  ClpSimplex *clpModel = osiclpModel->getModelPtr();

  // Set changed values
  int numCutGens = 0;

  CglProbing probing;
  probing.setMaxProbe(10);
  probing.setMaxLook(10);
  probing.setMaxElements(200);
  probing.setMaxProbeRoot(50);
  probing.setMaxLookRoot(10);
  probing.setRowCuts(-3);
  probing.setUsingObjective(true);
  cbcModel->addCutGenerator(&probing, -1, "Probing", true,
    false, false, -100, -1, -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglGomory gomory;
  gomory.setLimitAtRoot(512);
  cbcModel->addCutGenerator(&gomory, -98, "Gomory", true,
    false, false, -100, -1, -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglKnapsackCover knapsackCover;
  cbcModel->addCutGenerator(&knapsackCover, -98,
    "KnapsackCover", true, false,
    false, -100, -1, -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglRedSplit redSplit;
  cbcModel->addCutGenerator(&redSplit, -99, "RedSplit",
    true, false, false, -100, -1,
    -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglBKClique bkClique;
  bkClique.setMaxCallsBK(1000);
  bkClique.setExtendingMethod(4);
  bkClique.setPivotingStrategy(CoinBronKerbosch::PivotingStrategy::Weight);
  cbcModel->addCutGenerator(&bkClique, -98, "Clique", true,
    false, false, -100, -1, -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglOddWheel oddWheel;
  oddWheel.setExtendingMethod(2);
  cbcModel->addCutGenerator(&oddWheel, -98, "OddWheel",
    true, false, false, -100, -1,
    -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglMixedIntegerRounding2 mixedIntegerRounding2;
  cbcModel->addCutGenerator(&mixedIntegerRounding2, -98,
    "MixedIntegerRounding2", true,
    false, false, -100, -1, -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglFlowCover flowCover;
  cbcModel->addCutGenerator(&flowCover, -98, "FlowCover",
    true, false, false, -100, -1,
    -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);

  CglTwomir twomir;
  twomir.setMaxElements(250);
  cbcModel->addCutGenerator(&twomir, -99, "Twomir", true,
    false, false, -100, -1, -1);
  cbcModel->cutGenerator(numCutGens++)->setTiming(true);
  int heuristicOption = parameters[CbcParam::HEURISTICSTRATEGY]->modeVal();
  if (heuristicOption) {
    CbcHeuristicFPump heuristicFPump(*cbcModel);
    heuristicFPump.setWhen(13);
    heuristicFPump.setMaximumPasses(20);
    heuristicFPump.setMaximumRetries(7);
    heuristicFPump.setHeuristicName("feasibility pump");
    heuristicFPump.setInitialWeight(1);
    heuristicFPump.setFractionSmall(0.6);
    cbcModel->addHeuristic(&heuristicFPump);

    CbcRounding rounding(*cbcModel);
    rounding.setHeuristicName("rounding");
    cbcModel->addHeuristic(&rounding);

    CbcHeuristicLocal heuristicLocal(*cbcModel);
    heuristicLocal.setHeuristicName("combine solutions");
    heuristicLocal.setSearchType(1);
    heuristicLocal.setFractionSmall(0.6);
    cbcModel->addHeuristic(&heuristicLocal);

    CbcHeuristicGreedyCover heuristicGreedyCover(*cbcModel);
    heuristicGreedyCover.setHeuristicName("greedy cover");
    cbcModel->addHeuristic(&heuristicGreedyCover);

    CbcHeuristicGreedyEquality heuristicGreedyEquality(
      *cbcModel);
    heuristicGreedyEquality.setHeuristicName(
      "greedy equality");
    cbcModel->addHeuristic(&heuristicGreedyEquality);
#ifdef CBC_EXPERIMENT_JJF
#ifndef CBC_OTHER_SOLVER
    CbcHeuristicRandRound heuristicRandRound(*cbcModel);
    heuristicRandRound.setHeuristicName("random rounding");
    cbcModel->addHeuristic(&heuristicRandRound);
#endif
#endif
  }
  CbcCompareDefault compare;
  cbcModel->setNodeComparison(compare);
  cbcModel->setNumberBeforeTrust(10);
  cbcModel->setSpecialOptions(2);
  cbcModel->messageHandler()->setLogLevel(1);
  cbcModel->setMaximumCutPassesAtRoot(-100);
  cbcModel->setMaximumCutPasses(1);
  cbcModel->setMinimumDrop(0.05);
  // For branchAndBound this may help
  clpModel->defaultFactorizationFrequency();
  clpModel->setDualBound(1.0001e+08);
  clpModel->setPerturbation(50);
  osiclpModel->setSpecialOptions(193);
  osiclpModel->messageHandler()->setLogLevel(0);
  osiclpModel->setIntParam(OsiMaxNumIterationHotStart, 100);
  osiclpModel->setHintParam(OsiDoReducePrint, true,
    OsiHintTry);
  // You can save some time by switching off message
  // building
  // clpModel->messagesPointer()->setDetailMessages(100,10000,(int
  // *) NULL);

  // Solve

  cbcModel->initialSolve();
  if (clpModel->tightenPrimalBounds() != 0) {
    buffer.str("");
    buffer << "Problem is infeasible - tightenPrimalBounds!";
    printGeneralMessage(model_, buffer.str());
    return 1;
  }
  clpModel->dual(); // clean up
  cbcModel->initialSolve();
#ifdef CBC_THREAD
  int numberThreads = parameters[CbcParam::THREADS]->intVal();
  cbcModel->setNumberThreads(numberThreads % 100);
  cbcModel->setThreadMode(std::min((numberThreads % 1000) / 100, 7));
#endif
  // setCutAndHeuristicOptions(*cbcModel);
  cbcModel->branchAndBound();
  OsiSolverLinearizedQuadratic *solver3 = dynamic_cast< OsiSolverLinearizedQuadratic * >(
    model2b.solver());
  assert(solver3);
  solution = solver3->bestSolution();
  double bestObjectiveValue = solver3->bestObjectiveValue();
  linkSolver->setBestObjectiveValue(bestObjectiveValue);
  if (solution) {
    // make sure array large enough
    int arraySize = solver3->getNumCols();
    int wanted = linkSolver->getNumCols();
    double *solution2 = new double[wanted];
    memset(solution2, 0, wanted * sizeof(double));
    memcpy(solution2, solution, arraySize * sizeof(double));
    linkSolver->setBestSolution(solution2, solver3->getNumCols());
    model_.setBestSolution(solution2, model_.getNumCols(),
      bestObjectiveValue);
    model_.setCutoff(bestObjectiveValue + 1.0e-4);
    delete[] solution2;
  }
  CbcHeuristicDynamic3 dynamic(model_);
  dynamic.setHeuristicName("dynamic pass thru");
  if (heuristicOption)
    model_.addHeuristic(&dynamic);
  // if convex
  if ((linkSolver->specialOptions2() & 4) != 0 && solution) {
    int numberColumns = coinModel->numberColumns();
    assert(linkSolver->objectiveVariable() == numberColumns);
    // add OA cut
    double offset;
    double *gradient = new double[numberColumns + 1];
    memcpy(gradient,
      qp->objectiveAsObject()->gradient(
        qp, solution, offset, true, 2),
      numberColumns * sizeof(double));
    double rhs = 0.0;
    int *column = new int[numberColumns + 1];
    int n = 0;
    for (int i = 0; i < numberColumns; i++) {
      double value = gradient[i];
      if (fabs(value) > 1.0e-12) {
        gradient[n] = value;
        rhs += value * solution[i];
        column[n++] = i;
      }
    }
    gradient[n] = -1.0;
    column[n++] = numberColumns;
    storedAmpl.addCut(-COIN_DBL_MAX, offset + 1.0e-7, n,
      column, gradient);
    linkSolver->addRow(n, column, gradient, -COIN_DBL_MAX,
      offset + 1.0e-7);
    delete[] gradient;
    delete[] column;
  }
  // could do three way branching round a) continuous b)
  // best solution
  // printf("obj %g\n", bestObjectiveValue);
  linkSolver->initialSolve();
  return 0;
}
#endif

// Extracted from CbcSolver::run() — the setup + root-LP-relaxation portion
// of the `case CbcParam::BAB:` block (cutoff sign flip, printout hints, the
// legacy OsiSolverLink/quadratic-model path under COIN_HAS_LINK, and the
// solveInitialLp() call). Preserves the original control-flow escapes:
// \return 0=success (fall through), 1=break BAB, 2=continue command loop,
//         3=return from run() (returnCode is set)
int CbcSolver::babSetupAndRootLp(int logLevel, int cbcLogLevel,
  OsiClpSolverInterface *&clpSolver, ClpSimplex *&lpSolver,
  CglStored &storedAmpl, CoinModel *&coinModel,
  CbcSolverStatistics &statistics, int &returnCode,
  int callBack(CbcModel *currentSolver, int whereFrom))
{
  CbcParameters &parameters = parameters_;
  ClpParameters &clpParameters = parameters.clpParameters();

  if (model_.solver()->getObjSense() == -1.0) {
    // If cutoff set flip
    if (model_.getCutoff() < 1.0e30) {
      double cutoff = model_.getCutoff();
      model_.setCutoff(-cutoff);
    }
  }
  // Reduce printout
  if (logLevel <= 1) {
    model_.solver()->setHintParam(OsiDoReducePrint, true,
      OsiHintTry);
  } else {
    model_.solver()->setHintParam(OsiDoReducePrint, false,
      OsiHintTry);
  }
  {
    OsiSolverInterface *solver = model_.solver();
#ifndef CBC_OTHER_SOLVER
    OsiClpSolverInterface *si = getClpSolver(solver);
    assert(si != NULL);
    si->getModelPtr()->scaling(doScaling_);
    ClpSimplex *lpSolver = si->getModelPtr();
    applyPositiveEdge(lpSolver, clpParameters[ClpParam::PSI]->dblVal());
    if (doVector_) {
      applyVectorMode(lpSolver);
    }
#elif CBC_OTHER_SOLVER == 1
    OsiCpxSolverInterface *si = dynamic_cast< OsiCpxSolverInterface * >(solver);
    assert(si != NULL);
#endif
    statistics.nrows = si->getNumRows();
    statistics.ncols = si->getNumCols();
    statistics.nprocessedrows = si->getNumRows();
    statistics.nprocessedcols = si->getNumCols();
    // See if quadratic
#ifndef CBC_OTHER_SOLVER
#ifdef COIN_HAS_LINK
    if (babSetupQuadraticLink(solver, clpSolver, lpSolver, coinModel,
          storedAmpl, preProcess_, testOsiParameters_, complicatedInteger_,
          biLinearProblem_)
      == 1)
      return 1;
#endif
#endif
    // OsiDoReducePrint reduces log level by 1 inside
    // OsiClpSolverInterface::initialSolve() when logLevel<=1.
    // applyLpMethod() calls ClpSimplex::initialSolve(ClpSolve&)
    // directly, so this hint has no effect on our path.
    if (logLevel <= 1)
      si->setHintParam(OsiDoReducePrint, true, OsiHintTry);
#ifndef CBC_OTHER_SOLVER
    // Bit 0x40000000 is never tested in OsiClpSolverInterface;
    // it is a harmless legacy marker with no functional effect.
    // The functionally important bit (1024 = don't borrow model)
    // is added with |= inside solveInitialLp().
    si->setSpecialOptions(0x40000000);
#endif
  }
  int returnCode2 = 0;
  int lpStatus = solveInitialLp(logLevel, cbcLogLevel, statistics, returnCode2, callBack);
  if (lpStatus == 1)
    return 1;
  if (lpStatus == 2)
    return 2;
  if (lpStatus == 3) {
    returnCode = returnCode2;
    return 3;
  }
  return 0;
}

// Extracted from CbcSolver::run() — the second part of `case CbcParam::BAB:`,
// immediately following babSetupAndRootLp(). (Re)configures babModel_ from
// model_: applies scaling-hint / tighten-bounds-on-continuous-infeasibility
// user settings, builds the conflict-graph branching ranker (if any weight is
// requested via rankerConfig), tunes the factorization frequency, adds
// lotsizing objects, and disables preprocessing when the dual objective
// limit already dominates the root LP bound.
// \return 0=success (caller continues), 1=break BAB (tighten bounds found
//         the problem infeasible)
int CbcSolver::babConfigureBabModel(int logLevel,
  OsiClpSolverInterface *&clpSolver, ClpSimplex *&lpSolver,
  CglStored &storedAmpl,
  double time1, double &time2, double &totalTime,
  const RankerConfig &rankerConfig, int &numberOriginalColumns)
{
  bool &defaultSettings = defaultSettings_;
  int &doScaling = doScaling_;
  int &complicatedInteger = complicatedInteger_;
  double &tightenFactor = tightenFactor_;
  int &preProcess = preProcess_;
  bool &useStrategy = useStrategy_;
  int &numberLotSizing = numberLotSizing_;
  typedef struct {
    double low;
    double high;
    int column;
  } lotStruct;
  lotStruct *&lotsize = reinterpret_cast< lotStruct *& >(lotsize_);
  // In run(), cbcParamCode == CbcParam::BAB for this entire block.
  int cbcParamCode = CbcParam::BAB;
  const double &rankConflictWeight = rankerConfig.rankConflictWeight;
  const std::string &rankConflictType = rankerConfig.rankConflictType;
  const double &rankConflictPowerTrusted = rankerConfig.rankConflictPowerTrusted;
  const double &rankConflictPowerUntrusted = rankerConfig.rankConflictPowerUntrusted;
  const double &rankRangeWeight = rankerConfig.rankRangeWeight;
  const double &rankRangePowerTrusted = rankerConfig.rankRangePowerTrusted;
  const double &rankRangePowerUntrusted = rankerConfig.rankRangePowerUntrusted;
  const double &rankRangeMax = rankerConfig.rankRangeMax;
  const double &rankNzWeight = rankerConfig.rankNzWeight;
  const double &rankNzPowerTrusted = rankerConfig.rankNzPowerTrusted;
  const double &rankNzPowerUntrusted = rankerConfig.rankNzPowerUntrusted;
  const double &rankObjCoeffWeight = rankerConfig.rankObjCoeffWeight;
  const double &rankObjCoeffPowerTrusted = rankerConfig.rankObjCoeffPowerTrusted;
  const double &rankObjCoeffPowerUntrusted = rankerConfig.rankObjCoeffPowerUntrusted;
  const double &rankConflictMaxPercBin = rankerConfig.rankConflictMaxPercBin;

  // If user made settings then use them
  if (!defaultSettings) {
    OsiSolverInterface *solver = model_.solver();
    if (!doScaling)
      solver->setHintParam(OsiDoScale, false, OsiHintTry);
#ifndef CBC_OTHER_SOLVER
    OsiClpSolverInterface *si = getClpSolver(solver);
    assert(si != NULL);
    // get clp itself
    ClpSimplex *modelC = si->getModelPtr();
    // if (modelC->tightenPrimalBounds()!=0) {
    // std::cout<<"Problem is infeasible!"<<std::endl;
    // break;
    //}
    // bounds based on continuous
    if (tightenFactor && !complicatedInteger) {
      if (modelC->tightenPrimalBounds(tightenFactor) != 0) {
        printGeneralMessage(model_, "Problem is infeasible!");
        model_.setProblemStatus(0);
        model_.setSecondaryStatus(1);
        // and in babModel if exists
        if (babModel_) {
          babModel_->setProblemStatus(0);
          babModel_->setSecondaryStatus(1);
        }
        return 1; // signal caller to break the BAB case
      }
    }
#endif
  }

  // See if we want preprocessing
  // FIXME: Why does code break if this is defined here instead of up top?
  // OsiSolverInterface *saveSolver = NULL;
  // CglPreProcess process;
  // Say integers in sync
  // Build conflict-graph branching ranker if requested, and attach it
  // to model_ before babModel_ is copy-constructed (so it propagates).
  if (rankConflictWeight > 0.0 || rankRangeWeight > 0.0 || rankNzWeight > 0.0
    || rankObjCoeffWeight > 0.0) {
    // Auto-disable on near-pure-binary instances: the conflict ranker
    // helps most when not all integer variables are binary. If percBin
    // of the instance is >= rankConflictMaxPercBin, skip the ranker.
    bool rankerEnabled = true;
    if (rankConflictMaxPercBin < 100.0) {
      const OsiSolverInterface *si = model_.solver();
      if (si) {
        int nInt = 0, nBin = 0;
        const double *lb = si->getColLower();
        const double *ub = si->getColUpper();
        for (int j = 0; j < si->getNumCols(); j++) {
          if (si->isInteger(j)) {
            nInt++;
            if (lb[j] == 0.0 && ub[j] == 1.0)
              nBin++;
          }
        }
        if (nInt > 0) {
          double percBin = 100.0 * nBin / nInt;
          if (percBin >= rankConflictMaxPercBin) {
            rankerEnabled = false;
            if (model_.messageHandler()->logLevel() >= 2) {
              char msgBuf[128];
              std::snprintf(msgBuf, sizeof(msgBuf),
                "RankConflict: disabled (%.1f%% binary >= maxPercBin=%.1f%%)",
                percBin, rankConflictMaxPercBin);
              model_.messageHandler()->message(CBC_GENERAL,
                *model_.messagesPointer())
                << msgBuf << CoinMessageEol;
            }
          }
        }
      }
    }
    if (rankerEnabled) {
      CbcBranchingRanker *ranker = new CbcBranchingRanker();
      ranker->weightConflict_ = rankConflictWeight;
      ranker->scalingPowerTrusted_ = rankConflictPowerTrusted;
      ranker->scalingPowerUntrusted_ = rankConflictPowerUntrusted;
      if (rankConflictType == "sum")
        ranker->formula_ = CbcBranchingRanker::CONFLICT_SUM;
      else if (rankConflictType == "product")
        ranker->formula_ = CbcBranchingRanker::CONFLICT_PRODUCT;
      else
        ranker->formula_ = CbcBranchingRanker::CONFLICT_MIN;
      ranker->weightRange_ = rankRangeWeight;
      ranker->scalingPowerRangeTrusted_ = rankRangePowerTrusted;
      ranker->scalingPowerRangeUntrusted_ = rankRangePowerUntrusted;
      ranker->maxRangeForPriority_ = rankRangeMax;
      ranker->weightNonzeros_ = rankNzWeight;
      ranker->scalingPowerNzTrusted_ = rankNzPowerTrusted;
      ranker->scalingPowerNzUntrusted_ = rankNzPowerUntrusted;
      ranker->weightObjCoeff_ = rankObjCoeffWeight;
      ranker->scalingPowerObjTrusted_ = rankObjCoeffPowerTrusted;
      ranker->scalingPowerObjUntrusted_ = rankObjCoeffPowerUntrusted;
      model_.setBranchingRanker(ranker); // model_ takes ownership
    }
  }
  delete babModel_;
  babModel_ = new CbcModel(model_);
#ifndef CBC_OTHER_SOLVER
  int numberChanged = 0;
  OsiSolverInterface *solver3 = clpSolver->clone();
  babModel_->assignSolver(solver3);
  OsiClpSolverInterface *clpSolver2 = getClpSolver(babModel_->solver());
  if (clpSolver2->messageHandler()->logLevel())
    clpSolver2->messageHandler()->setLogLevel(1);
  if (logLevel > -1)
    clpSolver2->messageHandler()->setLogLevel(logLevel);
  lpSolver = clpSolver2->getModelPtr();
  if (lpSolver->factorizationFrequencyIsDefault()) {
    // User did not touch preset
    int numberRows = lpSolver->numberRows();
    const int cutoff1 = 10000;
    const int cutoff2 = 100000;
    const int base = 75;
    const int freq0 = 50;
    const int freq1 = 200;
    const int freq2 = 400;
    const int maximum = 1000;
    int frequency;
    if (numberRows < cutoff1)
      frequency = base + numberRows / freq0;
    else if (numberRows < cutoff2)
      frequency = base + cutoff1 / freq0 + (numberRows - cutoff1) / freq1;
    else
      frequency = base + cutoff1 / freq0 + (cutoff2 - cutoff1) / freq1 + (numberRows - cutoff2) / freq2;
    lpSolver->setFactorizationFrequency(
      std::min(maximum, frequency));
  }
#elif CBC_OTHER_SOLVER == 1
  OsiSolverInterface *solver3 = model_.solver()->clone();
  babModel_->assignSolver(solver3);
#endif
  time2 = CoinCpuTime();
  totalTime += time2 - time1;
  // time1 = time2;
  double timeLeft = babModel_->getMaximumSeconds();
  numberOriginalColumns = babModel_->solver()->getNumCols();
  if (preProcess == 7) {
    // use strategy instead
    preProcess = 0;
    useStrategy = true;
#ifdef COIN_HAS_LINK
    // empty out any cuts
    if (storedAmpl.sizeRowCuts()) {
      printf(
        "Emptying ampl stored cuts as internal preprocessing\n");
      CglStored temp;
      storedAmpl = temp;
    }
#endif
  }
  if (preProcess && cbcParamCode == CbcParam::BAB) {
    // see whether to switch off preprocessing
    // only allow SOS and integer
    OsiObject **objects = babModel_->objects();
    int numberObjects = babModel_->numberObjects();
    for (int iObj = 0; iObj < numberObjects; iObj++) {
      CbcSOS *objSOS = dynamic_cast< CbcSOS * >(objects[iObj]);
      CbcSimpleInteger *objSimpleInteger = dynamic_cast< CbcSimpleInteger * >(objects[iObj]);
      if (!objSimpleInteger && !objSOS) {
        // find all integers anyway
        babModel_->findIntegers(true);
        preProcess = 0;
        break;
      }
    }
  }
  if (cbcParamCode == CbcParam::BAB) {
    if (preProcess == 0 && numberLotSizing) {
      if (!babModel_->numberObjects()) {
        /* model may not have created objects
                           If none then create
                        */
        babModel_->findIntegers(true);
      }
      // Lotsizing
      // int numberColumns = babModel_->solver()->getNumCols();
      CbcObject **objects = new CbcObject *[numberLotSizing];
      double points[] = { 0.0, 0.0, 0.0, 0.0 };
      for (int i = 0; i < numberLotSizing; i++) {
        int iColumn = lotsize[i].column;
        points[2] = lotsize[i].low;
        points[3] = lotsize[i].high;
        objects[i] = new CbcLotsize(&model_, iColumn, 2, points, true);
      }
      babModel_->addObjects(numberLotSizing, objects);
      for (int i = 0; i < numberLotSizing; i++)
        delete objects[i];
      delete[] objects;
    }
    double limit;
    clpSolver->getDblParam(OsiDualObjectiveLimit, limit);
    if (clpSolver->getObjValue() * clpSolver->getObjSense() >= limit * clpSolver->getObjSense())
      preProcess = 0;
  }

  return 0;
}

// Extracted from CbcSolver::run() — the block immediately following the
// preprocess() call in `case CbcParam::BAB:`. Handles the cgraph/clique-
// strengthening mode switches (disabling new-style clique/odd-wheel cuts
// and clique strengthening when -cgraph=off, applying MIP-start values to
// the preprocessed model), prints the preprocessing phase-end banner
// through preprocHandler and tears it down, then re-strengthens cliques
// ("after" mode) and re-activates the row-cut debugger if requested.
// \return 0=success (caller continues), 1=break BAB (tighten bounds found
//         the problem infeasible)
int CbcSolver::babPostPreprocessCleanup(
  CglPreProcess &process, CglTwomir &twomirGen,
  CbcPreprocHandler *&preprocHandler, double preprocStart,
  CbcSolverStatistics &statistics)
{
  std::string &cgraphMode = cgraphMode_;
  std::string &clqstrMode = clqstrMode_;
  int &cliqueMode = cliqueMode_;
  int &oddWheelMode = oddWheelMode_;
  std::vector< std::pair< std::string, double > > &mipStart = mipStart_;
  int &complicatedInteger = complicatedInteger_;
  OsiSolverInterface *&saveSolver = saveSolver_;
  int &integerStatus = integerStatus_;
  double *&debugValues = debugValues_;
  CbcParameters &parameters = parameters_;

  if (cgraphMode == "off") {
    // switch off new clique, odd wheel and clique strengthening
    cliqueMode = CbcParameters::CGOff;
    oddWheelMode = CbcParameters::CGOff;
    parameters[CbcParam::ODDWHEELCUTS]->setModeVal(CbcParameters::CGOff);
    parameters[CbcParam::IMPLIEDCLIQUECUTS]->setModeVal(CbcParameters::CGOff);
    clqstrMode = "off";
  } else if (cgraphMode == "clq") {
    // old style
    // CglClique clique;
    // clique.setStarCliqueReport(false);
    // clique.setRowCliqueReport(false);
    // clique.setMinViolation(0.05);
    // int translate[] = {-100, -1, -99, -98, 1, -1098};
    // babModel_->addCutGenerator(&clique, translate[cliqueMode],
    //                         "Clique");
    cliqueMode = CbcParameters::CGOff;
    parameters[CbcParam::CLIQUECUTS]->setVal("off");
    oddWheelMode = CbcParameters::CGOff;
    parameters[CbcParam::ODDWHEELCUTS]->setVal("off");
    parameters[CbcParam::IMPLIEDCLIQUECUTS]->setVal("off");
    clqstrMode = "off";
  }
  if (clqstrMode == "after" || clqstrMode == "both") {
    if (!babModel_->maximumSecondsReached()) {
      int clqExtended = 0, clqDominated = 0;
      // Use preprocHandler when available so that Coin0011I and Cgl0015I
      // are intercepted and suppressed (they will be shown formatted by
      // printCgraphSummary() below). Fall back to model handler otherwise.
      CoinMessageHandler *clqHandler = preprocHandler
        ? static_cast< CoinMessageHandler * >(preprocHandler)
        : babModel_->messageHandler();
      strengthenCliques(babModel_->solver(), "after", 4,
        &clqExtended, &clqDominated, clqHandler);
      statistics.cgraph_time += babModel_->solver()->getCGraphBuildTime();
      statistics.cgraph_density = babModel_->solver()->getCGraphDensity();
      // Print cgraph + clique summary through preproc handler
      if (preprocHandler) {
        bool cgraphBuilt = (statistics.cgraph_time > 0.0 || statistics.cgraph_density > 0.0);
        preprocHandler->printCgraphSummary(cgraphBuilt,
          statistics.cgraph_time, statistics.cgraph_density,
          true, clqExtended, clqDominated);
      }
    }
  } // clique Strengthening

  // Print overall preprocessing phase-end banner and clean up handler.
  // Restore process's handler to a valid one before deleting preprocHandler,
  // because process.postProcess() (below) calls handler_->message().
  if (preprocHandler) {
    double totalPreprocTime = CoinWallclockTime() - preprocStart;
    preprocHandler->printPhaseEnd(totalPreprocTime);
    process.passInMessageHandler(model_.messageHandler());
    delete preprocHandler;
    preprocHandler = nullptr;
  }

// now tighten bounds
#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *si = getClpSolver(babModel_->solver());
  assert(si != NULL);
  // get clp itself
  ClpSimplex *modelC = si->getModelPtr();
  // if (noPrinting_)
  // modelC->setLogLevel(0);
  if (!complicatedInteger && modelC->tightenPrimalBounds(0.0, 0, true) != 0) {
    printGeneralMessage(model_, "Problem is infeasible!");
    model_.setProblemStatus(0);
    model_.setSecondaryStatus(1);
    // say infeasible for solution
    integerStatus = 6;
    delete saveSolver;
    saveSolver = NULL;
    // and in babModel_ if exists
    if (babModel_) {
      babModel_->setProblemStatus(0);
      babModel_->setSecondaryStatus(1);
    }
    return 1; // signal caller to break the BAB case
  }
  if (!babModel_->maximumSecondsReached()) {
    // Set remaining time on the solver so this clean-up re-solve
    // cannot run past the CBC time limit.
    applyClpTimeLimit(*babModel_, modelC);
    si->resolve();
    clearClpTimeLimits(modelC);
  }
#elif CBC_OTHER_SOLVER == 1
#endif
  if (debugValues) {
    // for debug
    std::string problemName;
    babModel_->solver()->getStrParam(OsiProbName, problemName);
    babModel_->solver()->activateRowCutDebugger(
      problemName.c_str());
    twomirGen.probname_ = CoinStrdup(problemName.c_str());
    // checking seems odd
    // redsplitGen.set_given_optsol(babModel_->solver()->getRowCutDebuggerAlways()->optimalSolution(),
    //                         babModel_->getNumCols());
  }

  return 0;
}

// Extracted from CbcSolver::run() — the first remaining inline block in
// `case CbcParam::BAB:` following babPostPreprocessCleanup(). Handles the
// optional linked-model (OsiSolverLink) knapsack expansion via
// expandKnapsack(), cost-based branching-priority assignment (-cost),
// heuristic registration (configureHeuristics(type=1)), local-tree setup,
// cut-generator installation (configureCutGenerators()), minimum-drop /
// cut-pass tuning, cutoff-increment / repeated-use solver options, and
// debug-value mapping -- i.e. all the shared branch-and-bound search setup
// that must run once, right before the actual search, regardless of
// whether preprocessing ran.
void CbcSolver::babConfigureSearchModel(int cbcParamCode,
  OsiClpSolverInterface *&clpSolver, ClpSimplex *&lpSolver,
  CglPreProcess &process, CglStored &storedAmpl, CoinModel &saveCoinModel,
  CoinModel &saveTightenedModel,
  CoinBronKerbosch::PivotingStrategy bkPivotingStrategy,
  int *&newPriorities, int &testOsiOptions, bool &integersOK,
  ampl_info *info)
{
  CbcParameters &parameters = parameters_;
  std::ostringstream buffer;
  CoinMessageHandler *generalMessageHandler = model_.messageHandler();
  int &complicatedInteger = complicatedInteger_;
  int &useCosts = useCosts_;
  int *&whichColumn = whichColumn_;
  int *&knapsackStart = knapsackStart_;
  int *&knapsackRow = knapsackRow_;
  int &numberKnapsack = numberKnapsack_;
  double &normalIncrement = normalIncrement_;
  double *&debugValues = debugValues_;
  int &numberDebugValues = numberDebugValues_;

  testOsiOptions = parameters[CbcParam::TESTOSI]->intVal();
  // If linked then see if expansion wanted
  {
    OsiSolverLink *solver3 = dynamic_cast< OsiSolverLink * >(babModel_->solver());
    int options = parameters[CbcParam::MIPOPTIONS]->intVal() / 10000;
    if (solver3 || (options & 16) != 0) {
      if (options) {
        /*
                              1 - force mini branch and bound
                              2 - set priorities high on continuous
                              4 - try adding OA cuts
                              8 - try doing quadratic linearization
                              16 - try expanding knapsacks
                            */
        if ((options & 16)) {
          // FIXME As far as I can see, saveCoinModel is never set anywhere. The only
          // place it should have been set is in the AMPL parsing, but that block
          // was never entered as far as I can see. Check whether this block is
          // needed.
          int numberColumns = saveCoinModel.numberColumns();
          int numberRows = saveCoinModel.numberRows();
          whichColumn = new int[numberColumns];
          knapsackStart = new int[numberRows + 1];
          knapsackRow = new int[numberRows];
          numberKnapsack = 10000;
          int extra1 = parameters[CbcParam::EXTRA1]->intVal();
          int extra2 = parameters[CbcParam::EXTRA2]->intVal();
          int logLevel = parameters[CbcParam::LPLOGLEVEL]->intVal();
          OsiSolverInterface *solver = expandKnapsack(
            saveCoinModel, whichColumn, knapsackStart,
            knapsackRow, numberKnapsack, storedAmpl, logLevel,
            extra1, extra2, saveTightenedModel);
          if (solver) {
#ifndef CBC_OTHER_SOLVER
            clpSolver = getClpSolver(solver);
            assert(clpSolver);
            lpSolver = clpSolver->getModelPtr();
#endif
            babModel_->assignSolver(solver);
            testOsiOptions = 0;
            // allow gomory
            complicatedInteger = 0;
            // Priorities already done
            if (info) {
              free(info->priorities);
              info->priorities = NULL;
            }
          } else {
            numberKnapsack = 0;
            delete[] whichColumn;
            delete[] knapsackStart;
            delete[] knapsackRow;
            whichColumn = NULL;
            knapsackStart = NULL;
            knapsackRow = NULL;
          }
        }
      }
    }
  }
  if (useCosts && testOsiOptions < 0) {
    int numberColumns = babModel_->getNumCols();
    int *sort = new int[numberColumns];
    double *dsort = new double[numberColumns];
    int *priority = new int[numberColumns];
    const double *objective = babModel_->getObjCoefficients();
    const double *lower = babModel_->getColLower();
    const double *upper = babModel_->getColUpper();
    const CoinPackedMatrix *matrix = babModel_->solver()->getMatrixByCol();
    const int *columnLength = matrix->getVectorLengths();
    int iColumn;
    int n = 0;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (babModel_->isInteger(iColumn)) {
        sort[n] = n;
        if (useCosts == CbcParameters::BPCost) {
          dsort[n++] = -fabs(objective[iColumn]);
        } else if (useCosts == CbcParameters::BPOrder) {
          dsort[n++] = iColumn;
        } else if (useCosts == CbcParameters::BPBinaryFirst) {
          dsort[n++] = (upper[iColumn] - lower[iColumn]) == 1.0 ? 1 : 2;
        } else if (useCosts == CbcParameters::BPBinaryLast) {
          dsort[n++] = (upper[iColumn] - lower[iColumn]) != 1.0 ? 1 : 2;
        } else if (useCosts == CbcParameters::BPLength) {
          dsort[n++] = -columnLength[iColumn];
        } else if (useCosts == CbcParameters::BPSingleton) {
          dsort[n++] = (columnLength[iColumn] == 1) ? -1.0 : 0.0;
        } else if (useCosts == CbcParameters::BPNonzero) {
          dsort[n++] = (objective[iColumn]) ? -1.0 : 0.0;
        }
      }
    }
    CoinSort_2(dsort, dsort + n, sort);
    int level = 999;
    double last = -1.0e100;
    for (int i = 0; i < n; i++) {
      int iPut = sort[i];
      if (dsort[i] != last) {
        level++;
        last = dsort[i];
      }
      priority[iPut] = level;
    }
    if (newPriorities) {
      // get rid of
      delete[] newPriorities;
      newPriorities = NULL;
    }
    babModel_->passInPriorities(priority, false);
    integersOK = true;
    delete[] priority;
    delete[] sort;
    delete[] dsort;
  }
  // Set up heuristics
  configureHeuristics(babModel_, 1);
  if (parameters[CbcParam::LOCALTREE]->modeVal()) {
    CbcTreeLocal localTree(babModel_, NULL, 10, 0, 0, 10000,
      2000);
    babModel_->passInTreeHandler(localTree);
  }
  int experimentFlag = parameters[CbcParam::EXPERIMENT]->intVal();
  int strategyFlag = parameters[CbcParam::STRATEGY]->modeVal();
  int bothFlags = std::max(std::min(experimentFlag, 1), strategyFlag);
  // add cut generators if wanted
  // installCutGenerators() uses rootCutFilterScope 0 whenever rootCutFilterScore
  // is 0 (the legacy fitness exists only in the per-generator filters). Say so
  // if the scope was set explicitly, since the two options then disagree.
  if (!parameters[CbcParam::ROOTCUTFILTERSCORE]->intVal()
    && parameters[CbcParam::ROOTCUTFILTERSCOPE]->intVal()
    && !parameters[CbcParam::ROOTCUTFILTERSCOPE]->isDefault())
    printGeneralWarning(model_, "rootCutFilterScore 0 (legacy fitness) needs the "
                                "per-generator filters; using rootCutFilterScope 0");
  std::string switchOffChoice;
  configureCutGenerators(*babModel_, bkPivotingStrategy, &switchOffChoice);
  if (model_.messageHandler()->logLevel() >= 2)
    printGeneralMessage(model_, switchOffChoice);
  // Could tune more
  // passCuts and minDrop may be `auto', resolved here from the instance;
  // Resolved values are logged at level 2 and above.
  std::string autoChoices;
  const CbcRootCutSettings rootCuts = resolveRootCutSettings(*babModel_, parameters);
  const double minimumDrop = rootCuts.minimumDrop;
  if (parameters[CbcParam::MINIMUMDROP]->isAuto()) {
    std::ostringstream choice;
    choice << "minDrop auto -> " << minimumDrop;
    autoChoices = choice.str();
  }
  if (parameters[CbcParam::CUTPASS]->isAuto()) {
    // Root cut-pass budget, tiered by column count with a *row*-count OR
    // condition widening eligibility for the top (unconditional, minDrop
    // ignored) tier.
    //
    // Historically this tiered purely on getNumCols() (<500 -> unlimited/
    // -100, <5000 -> 100 with minDrop enforced, else -> 50 with minDrop
    // enforced). Column count alone is a poor proxy for reoptimization cost
    // for small-row problems: e.g. the "500 cols, 105 rows" instance that
    // motivated this change lands just outside the <500 unlimited tier by
    // column count alone despite being tiny by row count, so it gets capped
    // by minDrop after ~10 passes even though later passes keep improving
    // the bound.
    //
    // Several more invasive rewrites (fully row-tiering everything, ignoring
    // minDrop for all small/medium row counts, aggressively scaling minDrop
    // down) were tried and full-tree validated (500- and 104-instance
    // ./test runs on mip-sanity-data) before settling on the version below;
    // all of them regressed more instances than they improved:
    //   - fully row-tiering the whole rule (keeping minDrop enforced,
    //     scale=1.0, i.e. just swapping the tiering variable from cols to
    //     rows with no other change): 32 regressed / 26 improved on the
    //     104-instance sensitive subset -- reassigning tier boundaries by
    //     rows instead of cols moves many unrelated instances into a
    //     different pass cap even with minDrop untouched.
    //   - fully ignoring minDrop for numRows<20000: 26 improved / 22
    //     regressed (500-instance run).
    //   - scaling minDrop by 0.02x/0.1x for numRows<2000/<20000: worse (39
    //     improved / 52 regressed, 500-instance run) -- at that scale
    //     minDrop is loose enough to be practically equivalent to ignoring
    //     it.
    //   Every variant that let cut generation run substantially past where
    //     minDrop would normally stop it showed the same failure mode:
    //     combinatorial-structure instances (Steiner tree, CVRP, job-shop/
    //     upms scheduling) regularly regressed from proven-optimal to
    //     30-80%+ gap within their tuned node budgets -- not a wall-clock
    //     blowup, but the extra root cuts visibly distorting the LP/
    //     branching landscape enough to make the subsequent tree search
    //     much less effective for these problem shapes.
    //
    // The fix kept here is deliberately minimal: leave the historical
    // cols-based tiering (and minDrop) completely untouched for every
    // instance it already handled, and only *widen* the unconditional top
    // tier with an OR on row count, so a small-row problem that happens to
    // have >=500 columns (like the motivating instance) still gets routed
    // there instead of the minDrop-limited middle tier. The row threshold
    // (500) was chosen by sweeping {200,300,400,480,500,550,600,700,1000}
    // against the 104-instance sensitive subset and picking the best
    // regressed/improved ratio, then confirmed on the full 500-instance
    // ./test run: 500/500 pass, 0 new failures/overtimes/errors, 8
    // regressed (all gap widenings, no timeouts/errors) / 11 improved.
    //
    // The tiers are now the cutPassSmall/cutPassMedium/cutPassLarge parameters and
    // the thresholds sizeSmallRows/sizeSmallCols/sizeLargeCols, with the
    // values above as their defaults.
    int numCols = babModel_->getNumCols();
    int numRows = babModel_->getNumRows();
    int smallRows = parameters[CbcParam::SIZESMALLROWS]->intVal();
    int smallCols = parameters[CbcParam::SIZESMALLCOLS]->intVal();
    int largeCols = parameters[CbcParam::SIZELARGECOLS]->intVal();
    std::ostringstream choice;
    const int cutPass = rootCuts.passes;
    if (numCols < smallCols || numRows < smallRows) {
      choice << "passCuts auto -> " << cutPass << " (small: ";
      if (numRows < smallRows)
        choice << "rows " << numRows << " < sizeSmallRows " << smallRows;
      else
        choice << "cols " << numCols << " < sizeSmallCols " << smallCols;
    } else if (numCols < largeCols) {
      choice << "passCuts auto -> " << cutPass << " (medium: cols "
             << numCols << " < sizeLargeCols " << largeCols;
    } else {
      choice << "passCuts auto -> " << cutPass << " (large: cols "
             << numCols << " >= sizeLargeCols " << largeCols;
    }
    choice << (cutPass < 0 ? ", minDrop ignored)" : ")");
    autoChoices = autoChoices.empty() ? choice.str() : choice.str() + ", " + autoChoices;
    babModel_->setMaximumCutPassesAtRoot(cutPass);
  } else {
    babModel_->setMaximumCutPassesAtRoot(rootCuts.passes);
  }
  if (!autoChoices.empty() && model_.messageHandler()->logLevel() >= 2)
    printGeneralMessage(model_, autoChoices);
  babModel_->setMinimumDrop(minimumDrop);
  babModel_->setRootCutDropPatience(rootCuts.dropPatience);
  babModel_->setMaximumCutPasses(parameters[CbcParam::CUTPASSINTREE]->intVal());
  babModel_->setStopCutsDepth(parameters[CbcParam::STOPCUTSDEPTH]->intVal());
  // Do more strong branching if small
  // if (babModel_->getNumCols()<5000)
  // babModel_->setNumberStrong(20);
  // Switch off strong branching if wanted
  // if (babModel_->getNumCols()>10*babModel_->getNumRows())
  // babModel_->setNumberStrong(0);
  if (!parameters.noPrinting()) {
    int iLevel = parameters[CbcParam::LOGLEVEL]->intVal();
    if (iLevel < 0) {
      if (iLevel > -10) {
        babModel_->setPrintingMode(1);
      } else {
        babModel_->setPrintingMode(2);
        iLevel += 10;
        parameters[CbcParam::LOGLEVEL]->setVal(iLevel);
      }
      iLevel = -iLevel;
    }
    babModel_->messageHandler()->setLogLevel(iLevel);
    // if (babModel_->getNumCols() > 2000 || babModel_->getNumRows()
    // > 1500 || babModel_->messageHandler()->logLevel() > 1)
    //  babModel_->setPrintFrequency(100);
    babModel_->setPrintFrequency(1);
  }

  babModel_->solver()->setIntParam(
    OsiMaxNumIterationHotStart,
    parameters[CbcParam::MAXHOTITS]->intVal());
#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *osiclp = getClpSolver(babModel_->solver());
  // go faster stripes
  if ((osiclp->getNumRows() < 300 && osiclp->getNumCols() < 500)) {
    osiclp->setupForRepeatedUse(2, parameters[CbcParam::LPLOGLEVEL]->intVal());
    if (bothFlags >= 1) {
      ClpSimplex *lp = osiclp->getModelPtr();
      int specialOptions = lp->specialOptions();
      lp->setSpecialOptions(specialOptions | (2048 + 4096));
    }
  } else {
    osiclp->setupForRepeatedUse(0, parameters[CbcParam::LPLOGLEVEL]->intVal());
  }
  if (bothFlags >= 2) {
    ClpSimplex *lp = osiclp->getModelPtr();
    int specialOptions = lp->specialOptions();
    lp->setSpecialOptions(specialOptions | (2048 + 4096));
  }
  double increment = babModel_->getCutoffIncrement();
  ;
  int *changed = NULL;
#ifdef UNSAFE_FOR_LAZY_CUTS
  if (increment == normalIncrement)
    changed = analyze(osiclp, numberChanged, increment, false,
      generalMessageHandler, parameters.noPrinting());
#endif
#elif CBC_OTHER_SOLVER == 1
  double increment = babModel_->getCutoffIncrement();
  ;
#endif
  if (debugValues) {
    int numberColumns = babModel_->solver()->getNumCols();
    if (numberDebugValues == numberColumns) {
      // for debug
      babModel_->solver()->activateRowCutDebugger(debugValues);
    } else {
      int numberOriginalColumns = process.originalModel()->getNumCols();
      // Always use the robust originalColumns()-based remap (fix known
      // integers, re-solve for continuous values) rather than relying on
      // the global debugSolution having been correctly tracked through
      // every CglPreProcess-internal substitution/renumbering step: most
      // writeDebugMps() call sites don't pass the OsiPresolve/pinfo needed
      // to keep debugSolution's remap in sync (see CglPreProcess.cpp), so
      // debugSolution can be stale by the time preprocessing finishes even
      // though DEBUG_PREPROCESS > 1 is enabled for the internal checks.
      // This branch is independent of that and always correct here since it
      // remaps directly from process.originalColumns() after preprocessing
      // has fully completed.
      if (numberDebugValues <= numberOriginalColumns) {
        const int *originalColumns = process.originalColumns();
        double *newValues = new double[numberColumns];
        // in case preprocess added columns!
        // need to find values
        OsiSolverInterface *siCopy = babModel_->solver()->clone();
        for (int i = 0; i < numberColumns; i++) {
          int jColumn = originalColumns[i];
          if (jColumn < numberDebugValues && siCopy->isInteger(i)) {
            // integer variable
            double soln = floor(debugValues[jColumn] + 0.5);
            // Set bounds to fix variable to its solution
            siCopy->setColUpper(i, soln);
            siCopy->setColLower(i, soln);
          }
        }
        // All integers have been fixed at optimal value.
        // Now solve to get continuous values
        siCopy->setHintParam(OsiDoScale, false);
        siCopy->initialSolve();
        if (siCopy->isProvenOptimal()) {
          memcpy(newValues, siCopy->getColSolution(),
            numberColumns * sizeof(double));
        } else {
          printf("BAD debug file\n");
          siCopy->writeMps("Bad");
          exit(22);
        }
        delete siCopy;
        // for debug
        babModel_->solver()->activateRowCutDebugger(newValues);
        if (getenv("MIP_DEBUG_DUMP_PREPROCESSED")) {
          // Dump the preprocessed model plus the remapped reference solution
          // so an independent solver (e.g. HiGHS) can verify the true
          // optimum is still reachable in the PRE-PROCESSED variable space,
          // decoupled from Cbc's own B&B/cut-generation code entirely.
          babModel_->solver()->writeMpsNative("/tmp/mipdebug/preprocessed.mps", NULL, NULL, 0);
          FILE *fp2 = fopen("/tmp/mipdebug/preprocessed_known.csv", "w");
          if (fp2) {
            for (int i = 0; i < numberColumns; i++)
              fprintf(fp2, "%s,%.15g\n", babModel_->solver()->getColName(i).c_str(), newValues[i]);
            fclose(fp2);
          }
        }
        delete[] newValues;
      } else {
        printf("debug file has incorrect number of columns\n");
      }
    }
  }
  babModel_->setCutoffIncrement(
    std::max(babModel_->getCutoffIncrement(), increment));
  // Turn this off if you get problems
  // Used to be automatically set
  int mipOptions = parameters[CbcParam::MIPOPTIONS]->intVal() % 10000;
  if (mipOptions != (1057) && mipOptions != 1025) {
    buffer.str("");
    buffer << "mip options " << mipOptions;
    printGeneralMessage(model_, buffer.str());
  }
#ifndef CBC_OTHER_SOLVER
  osiclp->setSpecialOptions(mipOptions);
#elif CBC_OTHER_SOLVER == 1
#endif
  // probably faster to use a basis to get integer solutions
  babModel_->setSpecialOptions(babModel_->specialOptions() | 2);
  currentBranchModel = babModel_;
  // OsiSolverInterface * strengthenedModel=NULL;
  if (cbcParamCode == CbcParam::BAB) {
    if (strategyFlag == CbcParameters::StrategyDefault) {
      // try reduced model
      babModel_->setSpecialOptions(babModel_->specialOptions() | 512);
    }
    if (experimentFlag >= 5 || strategyFlag == CbcParameters::StrategyAggressive) {
      // try reduced model at root
      babModel_->setSpecialOptions(babModel_->specialOptions() | 32768);
      if (experimentFlag >= 10000) {
        // try reduced model at root with cuts
        babModel_->setSpecialOptions(babModel_->specialOptions() | 512);
      }
    }
    {
      // auto is resolved from the problem size further down (see
      // sizeMiniBab); until then it is carried as fastNodeDepth 1.
      if (parameters[CbcParam::DEPTHMINIBAB]->isAuto()) {
        babModel_->setFastNodeDepth(1);
      } else {
        int depthMiniBab = parameters[CbcParam::DEPTHMINIBAB]->intVal();
        if (depthMiniBab != -1)
          babModel_->setFastNodeDepth(depthMiniBab);
      }
    }
    // auto is -1, resolved from the problem size in adjustHeuristics().
    babModel_->setDiveMaxIterTree(parameters[CbcParam::DIVEMAXITERTREE]->isAuto()
        ? -1
        : parameters[CbcParam::DIVEMAXITERTREE]->intVal());
    babModel_->setDiveMaxIterRoot(parameters[CbcParam::DIVEMAXITERROOT]->isAuto()
        ? -1
        : parameters[CbcParam::DIVEMAXITERROOT]->intVal());
    babModel_->setStrongBoostRows(parameters[CbcParam::STRONGBOOSTROWS]->intVal());
    babModel_->setStrongBoostSize(parameters[CbcParam::STRONGBOOSTSIZE]->intVal());
    {
      CbcCutAdaptiveSkipSettings skip;
      skip.minTries = parameters[CbcParam::CUTSKIPMINTRIES]->intVal();
      skip.missThreshold = parameters[CbcParam::CUTSKIPMISSTHRESHOLD]->intVal();
      skip.initialPeriod = parameters[CbcParam::CUTSKIPINITIALPERIOD]->intVal();
      skip.maxPeriod = parameters[CbcParam::CUTSKIPMAXPERIOD]->intVal();
      skip.minCols = parameters[CbcParam::CUTSKIPMINCOLS]->intVal();
      babModel_->setCutAdaptiveSkipSettings(skip);
    }
    babModel_->setNodeBoundProp(
      parameters[CbcParam::NODEBOUNDPROP]->modeVal());
    babModel_->setNodeBoundPropMaxDepth(
      parameters[CbcParam::NODEBOUNDPROPMAXDEPTH]->intVal());
    babModel_->setNodeBoundPropMinDepth(
      parameters[CbcParam::NODEBOUNDPROPMINDEPTH]->intVal());
    babModel_->setNodeBoundPropDepthInterval(
      parameters[CbcParam::NODEBOUNDPROPDEPTHINTERVAL]->intVal());
    int extra4 = parameters[CbcParam::EXTRA4]->intVal();
    if (extra4 >= 0) {
      int strategy = extra4 % 10;
      extra4 /= 10;
      int method = extra4 % 100;
      extra4 /= 100;
      extra4 = strategy + method * 8 + extra4 * 1024;
      babModel_->setMoreSpecialOptions(extra4);
    }
    int moreMipOptions = parameters[CbcParam::MOREMIPOPTIONS]->intVal();
    if (moreMipOptions >= 0) {
      buffer.str("");
      buffer << "more mip options " << moreMipOptions;
      printGeneralMessage(model_, buffer.str());
#if 1
      // some options may have been set already
      // e.g. use elapsed time
      babModel_->setMoreSpecialOptions(
        moreMipOptions | babModel_->moreSpecialOptions());
#else
      OsiClpSolverInterface *osiclp = getClpSolver(babModel_->solver());
      if (moreMipOptions == 10000) {
        // test memory saving
        moreMipOptions -= 10000;
        ClpSimplex *lpSolver = osiclp->getModelPtr();
        lpSolver->setPersistenceFlag(1);
        // switch off row copy if few rows
        if (lpSolver->numberRows() < 150)
          lpSolver->setSpecialOptions(lpSolver->specialOptions() | 256);
      }
      if (moreMipOptions < 10000 && moreMipOptions) {
        if (((moreMipOptions + 1) % 1000000) != 0)
          babModel_->setSearchStrategy(moreMipOptions % 1000000);
      } else if (moreMipOptions < 100000) {
        // try reduced model
        babModel_->setSpecialOptions(babModel_->specialOptions() | 512);
      }
      // go faster stripes
      if (moreMipOptions >= 999999) {
        if (osiclp) {
          int save = osiclp->specialOptions();
          osiclp->setupForRepeatedUse(2, 0);
          osiclp->setSpecialOptions(save | osiclp->specialOptions());
        }
      }
#endif
    }
  }
  {
    int extra1 = parameters[CbcParam::EXTRA1]->intVal();
    if (extra1 != -1) {
      if (extra1 < 0) {
        if (extra1 == -7777)
          extra1 = -1;
        else if (extra1 == -8888)
          extra1 = 1;
        babModel_->setWhenCuts(-extra1);
      } else if (extra1 < 19000) {
        babModel_->setSearchStrategy(extra1);
        printf("XXXXX searchStrategy %d\n", extra1);
      } else {
        int n = extra1 - 20000;
        if (!n)
          n--;
        babModel_->setNumberAnalyzeIterations(n);
        printf("XXXXX analyze %d\n", extra1);
      }
    } else if (bothFlags >= 1) {
      babModel_->setWhenCuts(999998);
    }
  }
}

// Extracted from CbcSolver::run() — the remaining inline tail of
// `case CbcParam::BAB:` after babConfigureSearchModel(): BAB-specific
// object/SOS setup (lotsizing/SOS objects, priorities, pseudocosts, branch
// direction), the actual babModel_->branchAndBound() call (including any
// racing/multi-threaded/donor-model variants), search statistics
// collection/printing, and the final postprocess() call that restores the
// original (pre-preprocessing) solver and reports results.
// \return 0=success (caller breaks BAB), 3=return from run() (returnCode
//         is set)
int CbcSolver::babExecuteSearchAndPostprocess(int cbcParamCode,
  int cbcLogLevel, int testOsiOptions, OsiClpSolverInterface *&clpSolver,
  ClpSimplex *&lpSolver, OsiClpSolverInterface *originalSolver,
  CglPreProcess &process, CglStored &storedAmpl,
  CbcSolverStatistics &statistics,
  double time1, double time1Elapsed, double &time2, double &totalTime,
  int truncateColumns, int truncateRows, bool redoSOS,
  double *&truncatedRhsLower, double *&truncatedRhsUpper,
  int *&newPriorities, bool integersOK, int numberOriginalColumns,
  int &returnCode, int callBack(CbcModel *currentSolver, int whereFrom),
  ampl_info *info)
{
  CbcParameters &parameters = parameters_;
  ClpParameters &clpParameters = parameters.clpParameters();
  std::ostringstream buffer;
  CbcModel &model = model_;
  FILE *fp = NULL;
  int logLevel = parameters[CbcParam::LPLOGLEVEL]->intVal();
  int &preProcess = preProcess_;
  bool &useStrategy = useStrategy_;
  bool &strongChanged = strongChanged_;
  double &tightenFactor = tightenFactor_;
  int &nodeStrategy = nodeStrategy_;
  int &doSOS = doSOS_;
  int &doVector = doVector_;
  int &doSprint = doSprint_;
  int &slpValue = slpValue_;
  int &cppValue = cppValue_;
  int &printOptions = printOptions_;
  int &outputFormat = outputFormat_;
  int &useSolution = useSolution_;
  int &useCosts = useCosts_;
  bool &biLinearProblem = biLinearProblem_;
  int &numberSOS = numberSOS_;
  int *&priorities = priorities_;
  int *&branchDirection = branchDirection_;
  double *&pseudoDown = pseudoDown_;
  double *&pseudoUp = pseudoUp_;
  double *&solutionIn = solutionIn_;
  int *&prioritiesIn = prioritiesIn_;
  std::vector< std::pair< std::string, double > > &mipStart = mipStart_;
  std::vector< std::pair< std::string, double > > &mipStartBefore = mipStartBefore_;
  std::string &mipStartFile = mipStartFile_;
  int *&sosStart = sosStart_;
  int *&sosIndices = sosIndices_;
  char *&sosType = sosType_;
  double *&sosReference = sosReference_;
  int *&sosPriority = sosPriority_;
  int *&cut = cut_;
  int &integerStatus = integerStatus_;
  OsiSolverInterface *&saveSolver = saveSolver_;

#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *osiclp = NULL;
#endif
  int experimentFlag = parameters[CbcParam::EXPERIMENT]->intVal();
  int strategyFlag = parameters[CbcParam::STRATEGY]->modeVal();
  int bothFlags = std::max(std::min(experimentFlag, 1), strategyFlag);
  if (cbcParamCode == CbcParam::BAB) {
    if (info && statusUserFunction_[0]) {
      priorities = info->priorities;
      branchDirection = info->branchDirection;
      pseudoDown = info->pseudoDown;
      pseudoUp = info->pseudoUp;
      solutionIn = info->primalSolution;
      prioritiesIn = info->priorities;
      if (info->numberSos && doSOS) {
        // SOS
        numberSOS = info->numberSos;
        sosStart = info->sosStart;
        sosIndices = info->sosIndices;
        sosType = info->sosType;
        sosReference = info->sosReference;
        sosPriority = info->sosPriority;
      }
    }
    const int *originalColumns = preProcess ? process.originalColumns() : NULL;
    if (model.getMIPStart().size())
      mipStart = model.getMIPStart();
    std::string testEmpty = mipStartFile.substr(0, 6);
    if ((mipStart.size() || testEmpty == "empty.") && !mipStartBefore.size() && babModel_->getNumCols()) {
      std::vector< std::string > colNames;
      if (preProcess) {
        /* translating mipstart solution */
        std::map< std::string, double > mipStartV;
        for (size_t i = 0; (i < mipStart.size()); ++i)
          mipStartV[mipStart[i].first] = mipStart[i].second;

        std::vector< std::pair< std::string, double > > mipStart2;
        for (int i = 0; (i < babModel_->solver()->getNumCols());
          ++i) {
          int iColumn = babModel_->originalColumns()[i];
          if (iColumn >= 0 && iColumn < model.getNumCols()) {
            std::string cname = model_.solver()->getColName(iColumn);
            colNames.push_back(cname);
            babModel_->solver()->setColName(i, cname);
            std::map< std::string, double >::const_iterator msIt = mipStartV.find(cname);
            if (msIt != mipStartV.end())
              mipStart2.push_back(std::pair< std::string, double >(
                cname, msIt->second));
          } else {
            // created variable
            char newName[15];
            sprintf(newName, "C%7.7d", i);
            colNames.push_back(newName);
          }
        }
        mipStart = mipStart2;
      } else {
        for (int i = 0; (i < babModel_->solver()->getNumCols());
          ++i)
          colNames.push_back(model_.solver()->getColName(i));
      }
      // printf("--- %s %d\n",
      // babModel_->solver()->getColName(0).c_str(),
      // babModel_->solver()->getColNames().size() ); printf("--
      // SIZES of models %d %d %d\n", model_.getNumCols(),
      // babModel_->solver()->getNumCols(),
      // babModel_->solver()->getColNames().size() );
      std::vector< double > x(babModel_->getNumCols(), 0.0);
      double obj;
      babModel_->findIntegers(true);
      int extraActions = 0;
      int lengthFileName = mipStartFile.size();
      const char *checkEnd[6] = { ".low", ".high",
        ".lowcheap", ".highcheap",
        ".lowexpensive", ".highexpensive" };
      for (extraActions = 0; extraActions < 6; extraActions++) {
        if (ends_with(mipStartFile,
              std::string(checkEnd[extraActions])))
          break;
      }
      if (extraActions == 6)
        extraActions = 0;
      else
        extraActions++;
      int status = CbcMipStart::computeCompleteSolution(
        babModel_, babModel_->solver(), colNames, mipStart, &x[0],
        obj, extraActions, babModel_->messageHandler(),
        babModel_->messagesPointer(), parameters.getMipStartFixMode());
      if (!status) {
        CoinMessages *messages = babModel_->messagesPointer();
        const int roundingDetail = babModel_->messageHandler()->detail(CBC_ROUNDING, *messages);
        messages->message_[CBC_ROUNDING]->setDetail(std::max(2, roundingDetail));
        // need to check more babModel_->setBestSolution( &x[0],
        // static_cast<int>(x.size()), obj, false );
        OsiBabSolver dummy;
        babModel_->passInSolverCharacteristics(&dummy);
        babModel_->createContinuousSolver();
        /* This is a mess - mipStart does not really know about
           SOS (but I am not going to try and fix that at present).
           But at least we should make sure solution is valid */
        int numberObjects = babModel_->numberObjects();
        OsiObject **oldObjects = babModel_->objects();
        int numberSOS = 0;
        if (preProcess && redoSOS) {
          for (int iObj = 0; iObj < numberObjects; iObj++) {
            int iColumn = oldObjects[iObj]->columnNumber();
            if (iColumn < 0 || iColumn >= numberOriginalColumns) {
              CbcSOS *objSOS = dynamic_cast< CbcSOS * >(oldObjects[iObj]);
              if (objSOS) {
                numberSOS++;
              } else {
                printf("not sure mipstart can deal with this\n");
                abort();
              }
            }
          }
        }
        if (!numberSOS) {
          // normal
          babModel_->setBestSolution(CBC_ROUNDING,
            obj, &x[0], 1);
        } else {
          // save and restore!
          OsiObject **sosObjects = new OsiObject *[numberSOS];
          int *newColumn = new int[numberOriginalColumns];
          int i;
          for (i = 0; i < numberOriginalColumns; i++)
            newColumn[i] = -1;
          for (i = 0; i < babModel_->getNumCols(); i++)
            newColumn[originalColumns[i]] = i;
          int nSOS = 0;
          for (int iObj = 0; iObj < numberObjects; iObj++) {
            int iColumn = oldObjects[iObj]->columnNumber();
            if (iColumn < 0 || iColumn >= numberOriginalColumns) {
              CbcSOS *objSOS = dynamic_cast< CbcSOS * >(oldObjects[iObj]);
              if (objSOS) {
                sosObjects[nSOS++] = objSOS->clone();
                int n = objSOS->numberMembers();
                int *which = objSOS->mutableMembers();
                int nn = 0;
                for (i = 0; i < n; i++) {
                  int iColumn = which[i];
                  int jColumn = newColumn[iColumn];
                  if (jColumn >= 0) {
                    which[nn++] = jColumn;
                  }
                }
                objSOS->setNumberMembers(nn);
              }
            }
          }
          delete[] newColumn;
          babModel_->setBestSolution(CBC_ROUNDING,
            obj, &x[0], 1);
          // restore!
          nSOS = 0;
          for (int iObj = 0; iObj < numberObjects; iObj++) {
            int iColumn = oldObjects[iObj]->columnNumber();
            if (iColumn < 0 || iColumn >= numberOriginalColumns) {
              CbcSOS *objSOS = dynamic_cast< CbcSOS * >(oldObjects[iObj]);
              if (objSOS) {
                delete oldObjects[iObj];
                oldObjects[iObj] = sosObjects[nSOS++];
              }
            }
          }
          delete[] sosObjects;
        }
        messages->message_[CBC_ROUNDING]->setDetail(roundingDetail);
        /* But this is outside branchAndBound so needs to know
           about direction */
        if (babModel_->getObjSense() == -1.0) {
          babModel_->setCutoff(-obj);
          babModel_->setMinimizationObjValue(-obj);
        }
        babModel_->clearContinuousSolver();
        babModel_->passInSolverCharacteristics(NULL);
        babModel_->recordPreSearchIncumbent(
          babModel_->getMinimizationObjValue(), "mipstart");
        if (useSolution == 0)
          babModel_->setHotstartSolution(&x[0]);
      }
    }

    if (solutionIn && useSolution >= 0) {
      if (!prioritiesIn) {
        int n;
        if (preProcess) {
          int numberColumns = babModel_->getNumCols();
          // extend arrays in case SOS
          n = originalColumns[numberColumns - 1] + 1;
        } else {
          n = babModel_->getNumCols();
        }
        prioritiesIn = reinterpret_cast< int * >(malloc(n * sizeof(int)));
        for (int i = 0; i < n; i++)
          prioritiesIn[i] = 100;
      }
      if (preProcess) {
        int numberColumns = babModel_->getNumCols();
        // extend arrays in case SOS
        int n = originalColumns[numberColumns - 1] + 1;
        int nSmaller = std::min(n, numberOriginalColumns);
        double *solutionIn2 = new double[n];
        int *prioritiesIn2 = new int[n];
        int i;
        for (i = 0; i < nSmaller; i++) {
          solutionIn2[i] = solutionIn[i];
          prioritiesIn2[i] = prioritiesIn[i];
        }
        for (; i < n; i++) {
          solutionIn2[i] = 0.0;
          prioritiesIn2[i] = 1000000;
        }
#ifndef NDEBUG
        int iLast = -1;
#endif
        for (i = 0; i < numberColumns; i++) {
          int iColumn = originalColumns[i];
#ifndef NDEBUG
          assert(iColumn > iLast);
          iLast = iColumn;
#endif
          solutionIn2[i] = solutionIn2[iColumn];
          if (prioritiesIn)
            prioritiesIn2[i] = prioritiesIn2[iColumn];
        }
        if (useSolution)
          babModel_->setHotstartSolution(solutionIn2,
            prioritiesIn2);
        else
          babModel_->setBestSolution(solutionIn2, numberColumns,
            COIN_DBL_MAX, true);
        delete[] solutionIn2;
        delete[] prioritiesIn2;
      } else {
        if (useSolution)
          babModel_->setHotstartSolution(solutionIn, prioritiesIn);
        else
          babModel_->setBestSolution(solutionIn,
            babModel_->getNumCols(),
            COIN_DBL_MAX, true);
      }
    }
    OsiSolverInterface *testOsiSolver = (testOsiOptions >= 0) ? babModel_->solver() : NULL;
    if (!testOsiSolver) {
      // *************************************************************
      // CbcObjects
      if (preProcess && (process.numberSOS() || babModel_->numberObjects())) {
        int numberSOS = process.numberSOS();
        int numberIntegers = babModel_->numberIntegers();
        /* model may not have created objects
                               If none then create
                            */
        if (!integersOK) {
          int type = (pseudoUp) ? 1 : 0;
          babModel_->findIntegers(true, type);
          numberIntegers = babModel_->numberIntegers();
        }
        OsiObject **oldObjects = babModel_->objects();
        // Do sets and priorities
        OsiObject **objects = new OsiObject *[numberSOS];
        // set old objects to have low priority
        int numberOldObjects = babModel_->numberObjects();
        int numberColumns = babModel_->getNumCols();
        // backward pointer to new variables
        // extend arrays in case SOS
        assert(originalColumns);
        int n = std::min(truncateColumns, numberColumns);
        // allow for empty problem
        n = (n) ? originalColumns[n - 1] + 1 : 0;
        n = std::max(n,
          std::max(numberColumns, numberOriginalColumns));
        int *newColumn = new int[n];
        int i;
        for (i = 0; i < numberOriginalColumns; i++)
          newColumn[i] = -1;
        for (i = 0; i < std::min(truncateColumns, numberColumns);
          i++)
          newColumn[originalColumns[i]] = i;
        int nMissing = 0;
        for (int iObj = 0; iObj < numberOldObjects; iObj++) {
          if (process.numberSOS())
            oldObjects[iObj]->setPriority(numberColumns + 1);
          int iColumn = oldObjects[iObj]->columnNumber();
          if (iColumn < 0 || iColumn >= numberOriginalColumns) {
            if (redoSOS) { // now done earlier??
              CbcSOS *obj = dynamic_cast< CbcSOS * >(oldObjects[iObj]);
              if (obj) {
                int n = obj->numberMembers();
                int *which = obj->mutableMembers();
                double *weights = obj->mutableWeights();
                int nn = 0;
                for (i = 0; i < n; i++) {
                  int iColumn = which[i];
                  int jColumn = newColumn[iColumn];
                  if (jColumn >= 0) {
                    which[nn] = jColumn;
                    weights[nn++] = weights[i];
                  } else {
                    nMissing++;
                  }
                }
                obj->setNumberMembers(nn);
              }
            }
            continue;
          }
          if (originalColumns)
            iColumn = originalColumns[iColumn];
          if (branchDirection) {
            CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(oldObjects[iObj]);
            if (obj) {
              obj->setPreferredWay(branchDirection[iColumn]);
            } else {
              CbcObject *obj = dynamic_cast< CbcObject * >(oldObjects[iObj]);
              assert(obj);
              obj->setPreferredWay(branchDirection[iColumn]);
            }
          }
          if (pseudoUp) {
            CbcSimpleIntegerPseudoCost *obj1a = dynamic_cast< CbcSimpleIntegerPseudoCost * >(
              oldObjects[iObj]);
            assert(obj1a);
            if (pseudoDown[iColumn] > 0.0)
              obj1a->setDownPseudoCost(pseudoDown[iColumn]);
            if (pseudoUp[iColumn] > 0.0)
              obj1a->setUpPseudoCost(pseudoUp[iColumn]);
          }
        }
        if (nMissing) {
#ifndef DO_LESS_PROHIBITED
          buffer.str("");
          buffer << nMissing << " SOS variables vanished due to preprocessing?"
                 << " - check validity?";
#else
          buffer.str("");
          buffer << nMissing << " SOS variables eliminated by preprocessing";
#endif
          printGeneralMessage(model_, buffer.str());
        }
        delete[] newColumn;
        const int *starts = process.startSOS();
        const int *which = process.whichSOS();
        const int *type = process.typeSOS();
        const double *weight = process.weightSOS();
        int iSOS;
        for (iSOS = 0; iSOS < numberSOS; iSOS++) {
          int iStart = starts[iSOS];
          int n = starts[iSOS + 1] - iStart;
          // #define MAKE_SOS_CLIQUES
#ifndef MAKE_SOS_CLIQUES
          objects[iSOS] = new CbcSOS(babModel_, n, which + iStart,
            weight + iStart, iSOS, type[iSOS]);
#else
          objects[iSOS] = new CbcClique(
            babModel_, 1, n, which + iStart, NULL, -iSOS - 1);
#endif
          // branch on long sets first
          objects[iSOS]->setPriority(numberColumns - n);
        }
        if (numberSOS)
          babModel_->addObjects(numberSOS, objects);
        for (iSOS = 0; iSOS < numberSOS; iSOS++)
          delete objects[iSOS];
        delete[] objects;
      } else if (priorities || branchDirection || pseudoDown || pseudoUp || numberSOS) {
        // do anyway for priorities etc
        int numberIntegers = babModel_->numberIntegers();
        /* model may not have created objects
                               If none then create
                            */
        if (!numberIntegers || !babModel_->numberObjects()) {
          int type = (pseudoUp) ? 1 : 0;
          babModel_->findIntegers(true, type);
        }
        if (numberSOS) {
          // Do sets and priorities
          OsiObject **objects = new OsiObject *[numberSOS];
          int iSOS;
          // The model's sets use its own column numbers and are kept for
          // later solves, so renumber copies for the preprocessed model.
          int *setStart = sosStart;
          int *setIndices = sosIndices;
          double *setReference = sosReference;
          if (originalColumns) {
            // redo sequence numbers
            int numberColumns = babModel_->getNumCols();
            int nOld = originalColumns[numberColumns - 1] + 1;
            int *back = new int[nOld];
            int i;
            for (i = 0; i < nOld; i++)
              back[i] = -1;
            for (i = 0; i < numberColumns; i++)
              back[originalColumns[i]] = i;
            setStart = CoinCopyOfArray(sosStart, numberSOS + 1);
            setIndices = CoinCopyOfArray(sosIndices, sosStart[numberSOS]);
            setReference = CoinCopyOfArray(sosReference, sosStart[numberSOS]);
            // Really need better checks
            int nMissing = 0;
#ifndef DO_LESS_PROHIBITED
            int n = setStart[numberSOS];
            for (i = 0; i < n; i++) {
              int iColumn = setIndices[i];
              int jColumn = back[iColumn];
              if (jColumn >= 0)
                setIndices[i] = jColumn;
              else
                nMissing++;
            }
#else
            int startSet = 0;
            int iPut = 0;
            for (int j = 0; j < numberSOS; j++) {
              for (i = startSet; i < setStart[j + 1]; i++) {
                int iColumn = setIndices[i];
                int jColumn = back[iColumn];
                if (jColumn >= 0) {
                  setReference[iPut] = setReference[i];
                  setIndices[iPut++] = jColumn;
                } else {
                  nMissing++;
                }
              }
              startSet = setStart[j + 1];
              setStart[j + 1] = iPut;
            }
#endif
            delete[] back;
            if (nMissing) {
#ifndef DO_LESS_PROHIBITED
              buffer.str("");
              buffer << nMissing << " SOS variables vanished due to preprocessing?"
                     << " - check validity?";
#else
              buffer.str("");
              buffer << nMissing << " SOS variables eliminated by preprocessing";
#endif
              printGeneralMessage(model_, buffer.str());
            }
          }
          int sosPriorityOption = parameters[CbcParam::SOSPRIORITIZE]->modeVal();
          if (sosPriorityOption) {
            const char *msg[4] = {
              "high with equal priority",
              "low with equal priority",
              "high but with decreasing priority",
              "low and decreasing priority"
            };
            buffer.str("");
            buffer << "Setting " << numberSOS << " SOS priorities "
                   << msg[sosPriorityOption - CbcParameters::SOSHigh];
            printGeneralMessage(model_, buffer.str());
          }
          for (iSOS = 0; iSOS < numberSOS; iSOS++) {
            int iStart = setStart[iSOS];
            int n = setStart[iSOS + 1] - iStart;
            CbcSOS *sosObject = new CbcSOS(
              babModel_, n, setIndices + iStart,
              setReference + iStart, iSOS, sosType[iSOS]);
            if (sosPriority) {
              sosObject->setPriority(sosPriority[iSOS]);
            } else if (sosPriorityOption) {
              int priority = 10;
              switch (sosPriorityOption) {
              case CbcParameters::SOSLow:
                priority = 100000;
                break;
              case CbcParameters::SOSOrderHigh:
                // really should check <990 sets
                priority = 10 + iSOS;
                break;
              case CbcParameters::SOSOrderLow:
                priority = 100000 + iSOS;
                break;
              }
              sosObject->setPriority(priority);
            } else if (!prioritiesIn) {
              sosObject->setPriority(10); // rather than 1000
            }
            objects[iSOS] = sosObject;
          }
          if (setStart != sosStart) {
            delete[] setStart;
            delete[] setIndices;
            delete[] setReference;
          }
          // delete any existing SOS objects
          int numberObjects = babModel_->numberObjects();
          OsiObject **oldObjects = babModel_->objects();
          int nNew = 0;
          for (int i = 0; i < numberObjects; i++) {
            OsiObject *objThis = oldObjects[i];
            CbcSOS *obj1 = dynamic_cast< CbcSOS * >(objThis);
            OsiSOS *obj2 = dynamic_cast< OsiSOS * >(objThis);
            if (!obj1 && !obj2) {
              oldObjects[nNew++] = objThis;
            } else {
              delete objThis;
            }
          }
          babModel_->setNumberObjects(nNew);
          babModel_->addObjects(numberSOS, objects);
          for (iSOS = 0; iSOS < numberSOS; iSOS++)
            delete objects[iSOS];
          delete[] objects;
        }
      }
      OsiObject **objects = babModel_->objects();
      int numberObjects = babModel_->numberObjects();
      for (int iObj = 0; iObj < numberObjects; iObj++) {
        // skip sos
        CbcSOS *objSOS = dynamic_cast< CbcSOS * >(objects[iObj]);
        if (objSOS)
          continue;
#ifdef MAKE_SOS_CLIQUES
        // skip cliques
        CbcClique *objClique = dynamic_cast< CbcClique * >(objects[iObj]);
        if (objClique)
          continue;
#endif
        int iColumn = objects[iObj]->columnNumber();
        assert(iColumn >= 0);
        if (originalColumns)
          iColumn = originalColumns[iColumn];
        if (branchDirection) {
          CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(objects[iObj]);
          if (obj) {
            obj->setPreferredWay(branchDirection[iColumn]);
          } else {
            CbcObject *obj = dynamic_cast< CbcObject * >(objects[iObj]);
            assert(obj);
            obj->setPreferredWay(branchDirection[iColumn]);
          }
        }
        if (priorities) {
          int iPriority = priorities[iColumn];
          if (iPriority > 0)
            objects[iObj]->setPriority(iPriority);
        }
        if (pseudoUp && pseudoUp[iColumn]) {
          CbcSimpleIntegerPseudoCost *obj1a = dynamic_cast< CbcSimpleIntegerPseudoCost * >(
            objects[iObj]);
          assert(obj1a);
          if (pseudoDown[iColumn] > 0.0)
            obj1a->setDownPseudoCost(pseudoDown[iColumn]);
          if (pseudoUp[iColumn] > 0.0)
            obj1a->setUpPseudoCost(pseudoUp[iColumn]);
        }
      }
      // *************************************************************
    } else {
      // *************************************************************
      // OsiObjects
      // Find if none
      int numberIntegers = testOsiSolver->getNumIntegers();
      /* model may not have created objects
                           If none then create
                        */
      if (!numberIntegers || !testOsiSolver->numberObjects()) {
        // int type = (pseudoUp) ? 1 : 0;
        testOsiSolver->findIntegers(false);
        numberIntegers = testOsiSolver->getNumIntegers();
      }
      if (preProcess && process.numberSOS()) {
        int numberSOS = process.numberSOS();
        OsiObject **oldObjects = testOsiSolver->objects();
        // Do sets and priorities
        OsiObject **objects = new OsiObject *[numberSOS];
        // set old objects to have low priority
        int numberOldObjects = testOsiSolver->numberObjects();
        int numberColumns = testOsiSolver->getNumCols();
        for (int iObj = 0; iObj < numberOldObjects; iObj++) {
          oldObjects[iObj]->setPriority(numberColumns + 1);
          int iColumn = oldObjects[iObj]->columnNumber();
          assert(iColumn >= 0);
          if (iColumn >= numberOriginalColumns)
            continue;
          if (originalColumns)
            iColumn = originalColumns[iColumn];
          if (branchDirection) {
            OsiSimpleInteger *obj = dynamic_cast< OsiSimpleInteger * >(oldObjects[iObj]);
            if (obj) {
              obj->setPreferredWay(branchDirection[iColumn]);
            } else {
              OsiObject2 *obj = dynamic_cast< OsiObject2 * >(oldObjects[iObj]);
              if (obj)
                obj->setPreferredWay(branchDirection[iColumn]);
            }
          }
          if (pseudoUp) {
            abort();
          }
        }
        const int *starts = process.startSOS();
        const int *which = process.whichSOS();
        const int *type = process.typeSOS();
        const double *weight = process.weightSOS();
        int iSOS;
        for (iSOS = 0; iSOS < numberSOS; iSOS++) {
          int iStart = starts[iSOS];
          int n = starts[iSOS + 1] - iStart;
          objects[iSOS] = new OsiSOS(testOsiSolver, n, which + iStart,
            weight + iStart, type[iSOS]);
          // branch on long sets first
          objects[iSOS]->setPriority(numberColumns - n);
        }
        testOsiSolver->addObjects(numberSOS, objects);
        for (iSOS = 0; iSOS < numberSOS; iSOS++)
          delete objects[iSOS];
        delete[] objects;
      } else if (priorities || branchDirection || pseudoDown || pseudoUp || numberSOS) {
        if (numberSOS) {
          // Do sets and priorities
          OsiObject **objects = new OsiObject *[numberSOS];
          int iSOS;
          // As above: renumber a copy, the model keeps its sets
          int *setIndices = sosIndices;
          if (originalColumns) {
            // redo sequence numbers
            int numberColumns = testOsiSolver->getNumCols();
            int nOld = originalColumns[numberColumns - 1] + 1;
            int *back = new int[nOld];
            int i;
            for (i = 0; i < nOld; i++)
              back[i] = -1;
            for (i = 0; i < numberColumns; i++)
              back[originalColumns[i]] = i;
            // Really need better checks
            int nMissing = 0;
            int n = sosStart[numberSOS];
            setIndices = CoinCopyOfArray(sosIndices, n);
            for (i = 0; i < n; i++) {
              int iColumn = setIndices[i];
              int jColumn = back[iColumn];
              if (jColumn >= 0)
                setIndices[i] = jColumn;
              else
                nMissing++;
            }
            delete[] back;
            if (nMissing) {
              buffer.str("");
              buffer << nMissing << " SOS variables vanished due to preprocessing?"
                     << " - check validity?";
              printGeneralMessage(model_, buffer.str());
            }
          }
          for (iSOS = 0; iSOS < numberSOS; iSOS++) {
            int iStart = sosStart[iSOS];
            int n = sosStart[iSOS + 1] - iStart;
            objects[iSOS] = new OsiSOS(testOsiSolver, n, setIndices + iStart,
              sosReference + iStart, sosType[iSOS]);
            if (sosPriority)
              objects[iSOS]->setPriority(sosPriority[iSOS]);
            else if (!prioritiesIn)
              objects[iSOS]->setPriority(10); // rather than 1000
          }
          if (setIndices != sosIndices)
            delete[] setIndices;
          // delete any existing SOS objects
          int numberObjects = testOsiSolver->numberObjects();
          OsiObject **oldObjects = testOsiSolver->objects();
          int nNew = 0;
          for (int i = 0; i < numberObjects; i++) {
            OsiObject *objThis = oldObjects[i];
            OsiSOS *obj1 = dynamic_cast< OsiSOS * >(objThis);
            OsiSOS *obj2 = dynamic_cast< OsiSOS * >(objThis);
            if (!obj1 && !obj2) {
              oldObjects[nNew++] = objThis;
            } else {
              delete objThis;
            }
          }
          testOsiSolver->setNumberObjects(nNew);
          testOsiSolver->addObjects(numberSOS, objects);
          for (iSOS = 0; iSOS < numberSOS; iSOS++)
            delete objects[iSOS];
          delete[] objects;
        }
      }
      OsiObject **objects = testOsiSolver->objects();
      int numberObjects = testOsiSolver->numberObjects();
      int logLevel = parameters[CbcParam::LPLOGLEVEL]->intVal();
      for (int iObj = 0; iObj < numberObjects; iObj++) {
        // skip sos
        OsiSOS *objSOS = dynamic_cast< OsiSOS * >(objects[iObj]);
        if (objSOS) {
          if (logLevel > 2)
            printf("Set %d is SOS - priority %d\n", iObj,
              objSOS->priority());
          continue;
        }
        int iColumn = objects[iObj]->columnNumber();
        if (iColumn >= 0) {
          if (originalColumns)
            iColumn = originalColumns[iColumn];
          if (branchDirection) {
            OsiSimpleInteger *obj = dynamic_cast< OsiSimpleInteger * >(objects[iObj]);
            if (obj) {
              obj->setPreferredWay(branchDirection[iColumn]);
            } else {
              OsiObject2 *obj = dynamic_cast< OsiObject2 * >(objects[iObj]);
              if (obj)
                obj->setPreferredWay(branchDirection[iColumn]);
            }
          }
          if (priorities) {
            int iPriority = priorities[iColumn];
            if (iPriority > 0)
              objects[iObj]->setPriority(iPriority);
          }
          if (logLevel > 2)
            printf("Obj %d is int? - priority %d\n", iObj,
              objects[iObj]->priority());
          if (pseudoUp && pseudoUp[iColumn]) {
            abort();
          }
        }
      }
      // *************************************************************
    }
    int doStatistics = (printOptions > 0) ? printOptions : 0;
    if (!statusUserFunction_[0]) {
      free(priorities);
      priorities = NULL;
      free(branchDirection);
      branchDirection = NULL;
      free(pseudoDown);
      pseudoDown = NULL;
      free(pseudoUp);
      pseudoUp = NULL;
      free(solutionIn);
      solutionIn = NULL;
      free(prioritiesIn);
      prioritiesIn = NULL;
      // Keep the SOS sets: they are part of the model, and another solve
      // of it needs them. They go when a new model is read.
      free(cut);
      cut = NULL;
    }
    if (nodeStrategy) {
      // change default
      if (nodeStrategy > 2) {
        // up or down
        int way = (((nodeStrategy - 1) % 2) == 1) ? -1 : +1;
        babModel_->setPreferredWay(way);
#ifdef JJF_ZERO
        OsiObject **objects = babModel_->objects();
        int numberObjects = babModel_->numberObjects();
        for (int iObj = 0; iObj < numberObjects; iObj++) {
          CbcObject *obj = dynamic_cast< CbcObject * >(objects[iObj]);
          assert(obj);
          obj->setPreferredWay(way);
        }
#endif
      }
      if (nodeStrategy == 2 || nodeStrategy > 4) {
        // depth
        CbcCompareDefault compare;
        compare.setWeight(-3.0);
        babModel_->setNodeComparison(compare);
      } else if (nodeStrategy == 0) {
        // hybrid was default i.e. mixture of low depth and
        // infeasibility
      } else if (nodeStrategy == 1 || nodeStrategy == 3 || nodeStrategy == 4) {
        // Fewest infeasibilities, with or without a preferred child direction.
        CbcCompareDefault compare;
        compare.setWeight(-2.0);
        babModel_->setNodeComparison(compare);
      }
    }
    if (cppValue >= 0) {
      int prepro = useStrategy ? -1 : preProcess;
      // generate code
      fp = fopen("user_driver.cpp", "w");
      if (fp) {
        // generate enough to do BAB
        babModel_->generateCpp(fp, 1);
        OsiClpSolverInterface *osiclp = getClpSolver(babModel_->solver());
        // Make general so do factorization
        int factor = osiclp->getModelPtr()->factorizationFrequency();
        bool exactFactor = osiclp->getModelPtr()->exactFactorizationFrequency();
        osiclp->getModelPtr()->setFactorizationFrequency(200);
        osiclp->generateCpp(fp);
        if (exactFactor)
          osiclp->getModelPtr()->setExactFactorizationFrequency(factor);
        else
          osiclp->getModelPtr()->setFactorizationFrequency(factor);
        // solveOptions.generateCpp(fp);
        fclose(fp);
        // now call generate code
        generateCode(babModel_, "user_driver.cpp", cppValue,
          prepro);
      } else {
        std::cout << "Unable to open file user_driver.cpp"
                  << std::endl;
      }
    }
    if (!babModel_->numberStrong() && babModel_->numberBeforeTrust() > 0)
      babModel_->setNumberBeforeTrust(0);
    if (useStrategy) {
      CbcStrategyDefault strategy(1, babModel_->numberStrong(),
        babModel_->numberBeforeTrust());
      strategy.setupPreProcessing(1);
      babModel_->setStrategy(strategy);
    }
    if (testOsiOptions >= 0) {
      buffer.str("");
      buffer << "Testing OsiObject options " << testOsiOptions;
      printGeneralMessage(model_, buffer.str());
      if (!numberSOS) {
        babModel_->solver()->findIntegersAndSOS(false);
#ifdef COIN_HAS_LINK
        // If linked then pass in model
        OsiSolverLink *solver3 = dynamic_cast< OsiSolverLink * >(babModel_->solver());
        if (solver3) {
          CbcHeuristicDynamic3 serendipity(*babModel_);
          serendipity.setHeuristicName("linked");
          int heuristicOption = parameters[CbcParam::HEURISTICSTRATEGY]->modeVal();
          if (heuristicOption)
            babModel_->addHeuristic(&serendipity);
          double dextra3 = parameters[CbcParam::DEXTRA3]->dblVal();
          if (dextra3)
            solver3->setMeshSizes(dextra3);
          int options = parameters[CbcParam::MIPOPTIONS]->intVal() / 10000;
          CglStored stored;
          if (options) {
            printf("nlp options %d\n", options);
            /*
                                      1 - force mini branch and
               bound 2 - set priorities high on continuous 4 - try
               adding OA cuts 8 - try doing quadratic linearization
                                      16 - try expanding knapsacks
                                                  32 - OA cuts
               strictly concave 64 - no branching at all on bilinear
               x-x!
                                    */
            if ((options & 2)) {
              solver3->setBiLinearPriorities(
                10, tightenFactor > 0.0 ? tightenFactor : 1.0);
            } else if (tightenFactor > 0.0) {
              // set grid size for all continuous bi-linear
              solver3->setMeshSizes(tightenFactor);
            }
            if ((options & 4)) {
              solver3->setSpecialOptions2(
                solver3->specialOptions2() | (8 + 4));
              // say convex
              solver3->sayConvex((options & 32) == 0);
            }
            int extra1 = parameters[CbcParam::EXTRA1]->intVal();
            if ((options & 1) != 0 && extra1 > 0)
              solver3->setFixedPriority(extra1);
            double cutoff = COIN_DBL_MAX;
            if ((options & 8))
              cutoff = solver3->linearizedBAB(&stored);
            if (cutoff < babModel_->getCutoff()) {
              babModel_->setCutoff(cutoff);
              // and solution
              // babModel_->setBestObjectiveValue(solver3->bestObjectiveValue());
              babModel_->setBestSolution(
                solver3->bestSolution(), solver3->getNumCols(),
                solver3->bestObjectiveValue());
            }
            if ((options & 64))
              solver3->setBranchingStrategyOnVariables(16, -1, 4);
          }
          solver3->setCbcModel(babModel_);
          if (stored.sizeRowCuts())
            babModel_->addCutGenerator(&stored, 1, "Stored");
          CglTemporary temp;
          babModel_->addCutGenerator(&temp, 1, "OnceOnly");
          // choose.setNumberBeforeTrusted(2000);
          // choose.setNumberStrong(20);
        }
        // For temporary testing of heuristics
        // int testOsiOptions =
        // parameters[CbcParam::TESTOSI,numberParameters_,parameters)]->intVal();
        if (testOsiOptions >= 10) {
          if (testOsiOptions >= 20)
            testOsiOptions -= 10;
          printf("*** Temp heuristic with mode %d\n",
            testOsiOptions - 10);
          OsiSolverLink *solver3 = dynamic_cast< OsiSolverLink * >(babModel_->solver());
          assert(solver3);
          int extra1 = parameters[CbcParam::EXTRA1]->intVal();
          solver3->setBiLinearPriority(extra1);
          printf("bilinear priority now %d\n", extra1);
          int extra2 = parameters[CbcParam::EXTRA2]->intVal();
          double saveDefault = solver3->defaultBound();
          solver3->setDefaultBound(static_cast< double >(extra2));
          double *solution = solver3->heuristicSolution(
            slpValue > 0 ? slpValue : 40, 1.0e-5,
            testOsiOptions - 10);
          solver3->setDefaultBound(saveDefault);
          if (!solution)
            printf("Heuristic failed\n");
        }
#endif
      } else {
        // move across
        babModel_->deleteObjects(false);
        // babModel_->addObjects(babModel_->solver()->numberObjects(),babModel_->solver()->objects());
      }
      CbcBranchDefaultDecision decision;
      if (babModel_->numberStrong()) {
        OsiChooseStrong choose(babModel_->solver());
        choose.setNumberBeforeTrusted(
          babModel_->numberBeforeTrust());
        choose.setNumberStrong(babModel_->numberStrong());
        choose.setShadowPriceMode(testOsiOptions);
        decision.setChooseMethod(choose);
      } else {
        OsiChooseVariable choose(babModel_->solver());
        decision.setChooseMethod(choose);
      }
      babModel_->setBranchingMethod(decision);
      if (useCosts && testOsiOptions >= 0) {
        if (newPriorities) {
          // get rid of
          delete[] newPriorities;
          newPriorities = NULL;
        }
        int numberColumns = babModel_->getNumCols();
        int *sort = new int[numberColumns];
        double *dsort = new double[numberColumns];
        int *priority = new int[numberColumns];
        const double *objective = babModel_->getObjCoefficients();
        const double *lower = babModel_->getColLower();
        const double *upper = babModel_->getColUpper();
        const CoinPackedMatrix *matrix = babModel_->solver()->getMatrixByCol();
        const int *columnLength = matrix->getVectorLengths();
        int iColumn;
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          sort[iColumn] = iColumn;
          if (useCosts == CbcParameters::BPCost)
            dsort[iColumn] = -fabs(objective[iColumn]);
          else if (useCosts == CbcParameters::BPOrder)
            dsort[iColumn] = iColumn;
          else if (useCosts == CbcParameters::BPBinaryFirst)
            dsort[iColumn] = upper[iColumn] - lower[iColumn];
          else if (useCosts == CbcParameters::BPBinaryLast)
            dsort[iColumn] = -(upper[iColumn] - lower[iColumn]);
          else if (useCosts == CbcParameters::BPLength)
            dsort[iColumn] = -columnLength[iColumn];
        }
        CoinSort_2(dsort, dsort + numberColumns, sort);
        int level = 0;
        double last = -1.0e100;
        for (int i = 0; i < numberColumns; i++) {
          int iPut = sort[i];
          if (dsort[i] != last) {
            level++;
            last = dsort[i];
          }
          priority[iPut] = level;
        }
        OsiObject **objects = babModel_->objects();
        int numberObjects = babModel_->numberObjects();
        for (int iObj = 0; iObj < numberObjects; iObj++) {
          OsiObject *obj = objects[iObj];
          int iColumn = obj->columnNumber();
          if (iColumn >= 0)
            obj->setPriority(priority[iColumn]);
        }
        delete[] priority;
        delete[] sort;
        delete[] dsort;
      }
    }
    checkSOS(babModel_, babModel_->solver());
    if (doSprint > 0) {
      // Sprint for primal solves
      ClpSolve::SolveType method = ClpSolve::usePrimalorSprint;
      ClpSolve::PresolveType presolveType = ClpSolve::presolveOff;
      int numberPasses = 5;
      int options[] = { 0, 3, 0, 0, 0, 0 };
      int extraInfo[] = { -1, 20, -1, -1, -1, -1 };
      extraInfo[1] = doSprint;
      int independentOptions[] = { 0, 0, 3 };
      ClpSolve clpSolve(method, presolveType, numberPasses, options,
        extraInfo, independentOptions);
      // say use in OsiClp
      clpSolve.setSpecialOption(6, 1);
      OsiClpSolverInterface *osiclp = getClpSolver(babModel_->solver());
      osiclp->setSolveOptions(clpSolve);
      osiclp->setHintParam(OsiDoDualInResolve, false);
      // switch off row copy
      osiclp->getModelPtr()->setSpecialOptions(
        osiclp->getModelPtr()->specialOptions() | 256);
      osiclp->getModelPtr()->setInfeasibilityCost(1.0e11);
    }
#ifdef COIN_HAS_LINK
    if (storedAmpl.sizeRowCuts()) {
      if (preProcess) {
        const int *originalColumns = process.originalColumns();
        int numberColumns = babModel_->getNumCols();
        int *newColumn = new int[numberOriginalColumns];
        int i;
        for (i = 0; i < numberOriginalColumns; i++)
          newColumn[i] = -1;
        for (i = 0; i < numberColumns; i++) {
          int iColumn = originalColumns[i];
          newColumn[iColumn] = i;
        }
        int *buildColumn = new int[numberColumns];
        // Build up valid cuts
        int nBad = 0;
        int nCuts = storedAmpl.sizeRowCuts();
        CglStored newCuts;
        for (i = 0; i < nCuts; i++) {
          const OsiRowCut *cut = storedAmpl.rowCutPointer(i);
          double lb = cut->lb();
          double ub = cut->ub();
          int n = cut->row().getNumElements();
          const int *column = cut->row().getIndices();
          const double *element = cut->row().getElements();
          bool bad = false;
          for (int i = 0; i < n; i++) {
            int iColumn = column[i];
            iColumn = newColumn[iColumn];
            if (iColumn >= 0) {
              buildColumn[i] = iColumn;
            } else {
              bad = true;
              break;
            }
          }
          if (!bad) {
            newCuts.addCut(lb, ub, n, buildColumn, element);
          } else {
            nBad++;
          }
        }
        storedAmpl = newCuts;
        if (nBad)
          printf("%d cuts dropped\n", nBad);
        delete[] newColumn;
        delete[] buildColumn;
      }
    }
#endif
#ifdef CLP_MALLOC_STATISTICS
    malloc_stats();
    malloc_stats2();
#endif
#ifndef CBC_OTHER_SOLVER
    if (outputFormat == 5) {
      osiclp = getClpSolver(babModel_->solver());
      lpSolver = osiclp->getModelPtr();
      lpSolver->setPersistenceFlag(1);
    }
#endif
    // add in lotsizing
    if (info && statusUserFunction_[0] && info->special) {
      int numberColumns = babModel_->getNumCols();
      int i;
      int n = 0;
      if (preProcess) {
        const int *originalColumns = process.originalColumns();
        for (i = 0; i < numberColumns; i++) {
          int iColumn = originalColumns[i];
          assert(iColumn >= i);
          int iType = info->special[iColumn];
          if (iType) {
            assert(iType == 1);
            n++;
          }
          info->special[i] = iType;
        }
      }
      if (n) {
        int numberIntegers = 0;
        int numberOldObjects = 0;
        OsiObject **oldObjects = NULL;
        const double *lower = babModel_->solver()->getColLower();
        const double *upper = babModel_->solver()->getColUpper();
        if (testOsiOptions < 0) {
          // *************************************************************
          // CbcObjects
          numberIntegers = babModel_->numberIntegers();
          /* model may not have created objects
                                If none then create
                                */
          if (!numberIntegers || !babModel_->numberObjects()) {
            int type = (pseudoUp) ? 1 : 0;
            babModel_->findIntegers(true, type);
            numberIntegers = babModel_->numberIntegers();
          }
          oldObjects = babModel_->objects();
          numberOldObjects = babModel_->numberObjects();
        } else {
          numberIntegers = testOsiSolver->getNumIntegers();
          if (!numberIntegers || !testOsiSolver->numberObjects()) {
            /* model may not have created objects
                                       If none then create
                                    */
            testOsiSolver->findIntegers(false);
            numberIntegers = testOsiSolver->getNumIntegers();
          }
          oldObjects = testOsiSolver->objects();
          numberOldObjects = testOsiSolver->numberObjects();
        }
        OsiObject **objects = new OsiObject *[n];
        n = 0;
        // set new objects to have one lower priority
        double ranges[] = { -COIN_DBL_MAX, -1.0, 1.0, COIN_DBL_MAX };
        for (int iObj = 0; iObj < numberOldObjects; iObj++) {
          int iColumn = oldObjects[iObj]->columnNumber();
          if (iColumn >= 0 && info && info->special[iColumn]) {
            if (lower[iColumn] <= -1.0 && upper[iColumn] >= 0.0) {
              ranges[0] = lower[iColumn];
              ranges[3] = upper[iColumn];
              int priority = oldObjects[iObj]->priority();
              if (testOsiOptions < 0) {
                objects[n] = new CbcLotsize(babModel_, iColumn, 2,
                  ranges, true);
              } else {
                objects[n] = new OsiLotsize(testOsiSolver, iColumn,
                  2, ranges, true);
              }
              objects[n++]->setPriority(priority - 1);
            }
          }
        }
        if (testOsiOptions < 0) {
          babModel_->addObjects(n, objects);
        } else {
          testOsiSolver->addObjects(n, objects);
        }
        for (i = 0; i < n; i++)
          delete objects[i];
        delete[] objects;
      }
    }
    if (storedAmpl.sizeRowCuts()) {
      // babModel_->addCutGenerator(&storedAmpl,1,"AmplStored");
      int numberRowCuts = storedAmpl.sizeRowCuts();
      for (int i = 0; i < numberRowCuts; i++) {
        const OsiRowCut *rowCutPointer = storedAmpl.rowCutPointer(i);
        babModel_->makeGlobalCut(rowCutPointer);
      }
    }
    // If defaults then increase trust for small models
    if (!strongChanged && false) { // out for now
      int numberColumns = babModel_->getNumCols();
      if (numberColumns <= 50)
        babModel_->setNumberBeforeTrust(1000);
      else if (numberColumns <= 100)
        babModel_->setNumberBeforeTrust(100);
      else if (numberColumns <= 300)
        babModel_->setNumberBeforeTrust(50);
    }
#ifdef CBC_THREAD
    int numberThreads = parameters[CbcParam::THREADS]->intVal();
    babModel_->setNumberThreads(numberThreads % 100);
    // switch off deterministic if large problem and fastNodeDepth>0
    if (numberThreads / 100 == 2) {
      numberThreads -= 100;
      if (babModel_->fastNodeDepth() > 0 && babModel_->solver()->getNumRows() > 2000)
        babModel_->setFastNodeDepth(-999);
    }
    babModel_->setThreadMode((numberThreads % 1000) / 100);
#ifdef CBC_USE_OPENMP
    if (numberThreads > 100) {
      int realThreads = numberThreads % 100;
      int pretendThreads;
      bool ompMode = true;
      if (numberThreads < 1000) {
        if (numberThreads < 800) {
          omp_set_num_threads(realThreads);
          pretendThreads = 2 * realThreads;
        } else {
          babModel_->setThreadMode(1);
          ompMode = false;
          pretendThreads = realThreads;
        }
      } else {
        int multiplier = std::max((numberThreads % 1000) / 100, 1);
        babModel_->setThreadMode(1);
        pretendThreads = multiplier * realThreads;
      }
      char buffer[100];
      if (ompMode) {
        omp_set_num_threads(realThreads);
        sprintf(buffer, "Deterministic parallel using %d OpenMP threads and pretending %d", realThreads, pretendThreads);
      } else {
        sprintf(buffer, "Deterministic parallel using %d threads", realThreads);
      }
      babModel_->messageHandler()->message(CBC_GENERAL, babModel_->messages())
        << buffer << CoinMessageEol;
      babModel_->setNumberThreads(pretendThreads);
    }
#endif
#endif
    // Enable root heuristic schedule (works with or without threads)
    if (parameters[CbcParam::ROOTHEURSCHED]->intVal() > 0)
      babModel_->setUseRootHeuristicSchedule(true);
    returnCode = 0;
    if (callBack != NULL)
      returnCode = callBack(babModel_, 3);
    if (returnCode) {
      // exit if user wants
      delete babModel_;
      babModel_ = NULL;
      return 3;
    }
#ifndef CBC_OTHER_SOLVER
    osiclp = getClpSolver(babModel_->solver());
    lpSolver = osiclp->getModelPtr();
    int hotits = parameters[CbcParam::MAXHOTITS]->intVal();
    if (hotits > 100) {
      osiclp->setSpecialOptions(osiclp->specialOptions() & ~32);
      osiclp->setIntParam(OsiMaxNumIterationHotStart, hotits);
    } else {
      osiclp->setIntParam(OsiMaxNumIterationHotStart, hotits);
    }
#elif CBC_OTHER_SOLVER == 1
#endif
    // depthMiniBab auto (carried as 1) and -1 depend on the problem size.
    // An explicit 1 is used as given.
    bool miniBabAuto = parameters[CbcParam::DEPTHMINIBAB]->isAuto();
    if ((experimentFlag >= 1 || strategyFlag >= CbcParameters::StrategyDefault) && babModel_->fastNodeDepth() == (miniBabAuto ? 1 : -1)) {
      int iType = babModel_->fastNodeDepth();
      int iDepth = iType < 0 ? -12 : 5;
      int iSize = parameters[CbcParam::SIZEMINIBAB]->intVal();
      int size = babModel_->solver()->getNumCols() + babModel_->solver()->getNumRows();
      if (size < iSize) {
        babModel_->setFastNodeDepth(iDepth);
      } else {
        if (iDepth == -12 || size > 2 * iSize)
          babModel_->setFastNodeDepth(-1);
        else
          babModel_->setFastNodeDepth(8);
      }
      std::ostringstream choice;
      choice << "depthMiniBab " << (miniBabAuto ? "auto" : "-1") << " -> "
             << babModel_->fastNodeDepth() << " (rows+cols " << size
             << (size < iSize ? " < " : " >= ") << "sizeMiniBab " << iSize << ")";
      if (model_.messageHandler()->logLevel() >= 2)
        printGeneralMessage(model_, choice.str());
    } else if (babModel_->fastNodeDepth() == -999) {
      babModel_->setFastNodeDepth(-1);
    }
    int heurOptions = parameters[CbcParam::HEUROPTIONS]->intVal();
    if (heurOptions > 100)
      babModel_->setSpecialOptions(babModel_->specialOptions() | 8192);

#ifndef CBC_OTHER_SOLVER
#ifdef CLP_MULTIPLE_FACTORIZATIONS
    int denseCode = clpParameters[ClpParam::DENSE]->intVal();
    int smallCode = clpParameters[ClpParam::SMALLFACT]->intVal();
    if (bothFlags >= 1) {
      if (denseCode < 0)
        denseCode = 40;
      if (smallCode < 0 && !lpSolver->factorization()->isDenseOrSmall())
        smallCode = 40;
    }
    if (denseCode > 0) {
      lpSolver->factorization()->setGoDenseThreshold(denseCode);
      assert(osiclp == babModel_->solver());
      osiclp->setSpecialOptions(osiclp->specialOptions() | 1024);
    }
    if (smallCode > 0 && smallCode > denseCode)
      lpSolver->factorization()->setGoSmallThreshold(smallCode);
    // if (denseCode>=lpSolver->numberRows()) {
    // lpSolver->factorization()->goDense();
    //}
    if (lpSolver->factorization()->goOslThreshold() > 1000) {
      // use osl in gomory (may not if CglGomory decides not to)
      int numberGenerators = babModel_->numberCutGenerators();
      int nGomory = 0;
      for (int iGenerator = 0; iGenerator < numberGenerators;
        iGenerator++) {
        CbcCutGenerator *generator = babModel_->cutGenerator(iGenerator);
        CglGomory *gomory = dynamic_cast< CglGomory * >(generator->generator());
        if (gomory) {
          if (nGomory < 2) {
            gomory->useAlternativeFactorization();
          } else if (gomory->originalSolver()) {
            OsiClpSolverInterface *clpSolver = getClpSolver(
              gomory->originalSolver());
            if (clpSolver) {
              ClpSimplex *simplex = clpSolver->getModelPtr();
              simplex->factorization()->setGoOslThreshold(0);
            }
          }
          nGomory++;
        }
      }
    }
#endif
#endif
#ifdef CLIQUE_ANALYSIS
    if (!storedAmpl.sizeRowCuts()) {
      printf("looking at probing\n");
      babModel_->addCutGenerator(&storedAmpl, 1, "Stored");
    }
#endif
#ifdef SOS_AS_CUTS
    /* SOS as cuts
                       Could be a bit more sophisticated e.g. only
       non duplicates Could do something for SOS 2?
                    */
    {
      OsiClpSolverInterface *clpSolver = getClpSolver(babModel_->solver());
      if (clpSolver && clpSolver->numberSOS()) {
        // SOS
        int numberSOS = clpSolver->numberSOS();
        const CoinSet *setInfo = clpSolver->setInfo();
        CglStored sosCuts;
        const double *lower = clpSolver->getColLower();
        const double *upper = clpSolver->getColUpper();
        // Start Cliques
        // sizes
        int nEls = 0;
        for (int i = 0; i < numberSOS; i++)
          nEls += setInfo[i].numberEntries();
        double *els = new double[nEls + 2 * numberSOS];
        for (int i = 0; i < nEls; i++)
          els[i] = 1.0;
        double *lo = els + nEls;
        double *up = lo + numberSOS;
        // need to get rid of sos
        ClpSimplex *fakeSimplex = new ClpSimplex(*clpSolver->getModelPtr());
        int *starts = new int[numberSOS + 1];
        int *columns = new int[nEls];
        int nAdded = 0;
        starts[0] = 0;
        nEls = 0;

        // just SOS 1 with 0-1
        for (int i = 0; i < numberSOS; i++) {
          int type = setInfo[i].setType();
          if (type == 2)
            continue;
          int n = setInfo[i].numberEntries();
          const int *which = setInfo[i].which();
          for (int j = 0; j < n; j++) {
            int iColumn = which[j];
            if (lower[iColumn] || upper[iColumn] != 1.0) {
              n = -1;
              break; // no good
            }
          }
          if (n > 0) {
            memcpy(columns + nEls, which, n * sizeof(int));
            lo[nAdded] = -COIN_DBL_MAX;
            up[nAdded] = 1.0;
            nAdded++;
            nEls += n;
            starts[nAdded] = nEls;
          }
        }
        if (nAdded)
          fakeSimplex->addRows(nAdded, lo, up, starts, columns,
            els);
        if (nAdded) {
          OsiClpSolverInterface fakeSolver(fakeSimplex);
          CglFakeClique fakeGen(&fakeSolver, false);
          fakeGen.setStarCliqueReport(false);
          fakeGen.setRowCliqueReport(false);
          fakeGen.setMinViolation(0.05);
          babModel_->addCutGenerator(&fakeGen, 1, "SosCuts");
          // fakeSimplex->writeMps("bad.mps",0,1);
          sosCuts.setProbingInfo(
            new CglTreeProbingInfo(&fakeSolver));
        }
        delete fakeSimplex;
        // End Cliques
        // Start Stored
        nAdded = 0;
        for (int i = 0; i < numberSOS; i++) {
          int type = setInfo[i].setType();
          int n = setInfo[i].numberEntries();
          const int *which = setInfo[i].which();
          double rhs = 0.0;
          double previous = 0.0;
          for (int j = 0; j < n; j++) {
            int iColumn = which[j];
            if (lower[iColumn]) {
              n = -1;
              break; // no good
            }
            rhs = std::max(upper[iColumn] + previous, rhs);
            if (type == 2)
              previous = upper[iColumn];
          }
          if (n > 0) {
            sosCuts.addCut(0.0, rhs, n, which, els);
            nAdded++;
          }
        }
        if (nAdded)
          babModel_->addCutGenerator(&sosCuts, 1, "SosCuts2");
        // End Stored
        delete[] els;
        delete[] columns;
        delete[] starts;
      }
    }
#endif
    if (useSolution > 1) {
      // use hotstart to try and find solution
      CbcHeuristicPartial partial(*babModel_, 10000, useSolution);
      partial.setHeuristicName("Partial solution given");
      babModel_->addHeuristic(&partial);
    }
    if (logLevel <= 1 && babModel_->solver()->messageHandler() != babModel_->messageHandler())
      babModel_->solver()->setHintParam(OsiDoReducePrint, true,
        OsiHintTry);
#ifdef CBC_TEMP1
    if (osiclp->getModelPtr()->perturbation() == 50)
      osiclp->getModelPtr()->setPerturbation(52); // try less
#endif
#ifdef JJF_ZERO
    if (osiclp->getNumCols() == 29404) {
      void restoreSolution(ClpSimplex * lpSolver,
        std::string fileName, int mode);
      restoreSolution(osiclp->getModelPtr(), "debug.file", 0);
      int numberColumns = osiclp->getNumCols();
      const double *solution = osiclp->getColSolution();
      const int *originalColumns = process.originalColumns();
      for (int i = 0; i < numberColumns; i++) {
        int iColumn = originalColumns[i];
        if (saveSolver->isInteger(iColumn)) {
          double value = solution[i];
          double value2 = floor(value + 0.5);
          assert(fabs(value - value2) < 1.0e-3);
          saveSolver->setColLower(iColumn, value2);
          saveSolver->setColUpper(iColumn, value2);
        }
      }
      saveSolver->writeMps("fixed");
      babModel_->setBestSolution(osiclp->getColSolution(),
        osiclp->getNumCols(), 1.5325e10);
    } else {
      // for very fine tuning
      if (parameters[CbcParam::OPTIONS]->intVal()) {
        int addOptions = parameters[CbcParam::OPTIONS]->intVal();
        int options = babModel_->specialOptions();
        babModel_->setSpecialOptions(options | addOptions);
      }
      babModel_->setMaximumSavedSolutions(parameters.getMaxSavedSols());
      babModel_->branchAndBound(doStatistics);
    }
#else
#ifdef ORBITAL
    CbcOrbital orbit(babModel_);
    orbit.morph();
    exit(1);
#endif
    int hOp1 = parameters[CbcParam::HEUROPTIONS]->intVal() / 100000;
    if (hOp1 % 10) {
      CbcCompareDefault compare;
      compare.setBreadthDepth(hOp1 % 10);
      babModel_->setNodeComparison(compare);
    } else if (hOp1 == 10) {
      CbcCompareObjective compare;
      babModel_->setNodeComparison(compare);
    }
#if CBC_OTHER_SOLVER == 1
    if (dynamic_cast< OsiCpxSolverInterface * >(babModel_->solver()))
      babModel_->solver()->messageHandler()->setLogLevel(0);
#endif
    if (parameters[CbcParam::CPX]->modeVal()) {
      babModel_->setSpecialOptions(babModel_->specialOptions() | 16384);
      // if (babModel_->fastNodeDepth()==-1)
      babModel_->setFastNodeDepth(-2); // Use Cplex at root
    }
    int hOp2 = parameters[CbcParam::HEUROPTIONS]->intVal() / 10000;
    if (hOp2 % 10) {
      babModel_->setSpecialOptions(babModel_->specialOptions() | 16384);
      if (babModel_->fastNodeDepth() == -1)
        babModel_->setFastNodeDepth(-2); // Use Cplex at root
    }
    if (experimentFlag >= 5 && experimentFlag < 10000) {
      CbcModel donor(*babModel_);
      int options = babModel_->specialOptions();
      donor.setSpecialOptions(options | 262144);
      ClpSimplex *lpSolver2;
      OsiClpSolverInterface *clpSolver2;
      clpSolver2 = getClpSolver(donor.solver());
      assert(clpSolver2);
      lpSolver2 = clpSolver2->getModelPtr();
      assert(lpSolver2);
      if (lpSolver->factorization()->isDenseOrSmall()) {
        lpSolver2->factorization()->forceOtherFactorization(0);
        lpSolver2->factorization()->setGoOslThreshold(0);
        lpSolver2->factorization()->setGoDenseThreshold(0);
        lpSolver2->factorization()->setGoSmallThreshold(0);
        lpSolver2->allSlackBasis();
        lpSolver2->initialSolve();
        int numberGenerators = donor.numberCutGenerators();
        for (int iGenerator = 0; iGenerator < numberGenerators;
          iGenerator++) {
          CbcCutGenerator *generator = donor.cutGenerator(iGenerator);
          CglGomory *gomory = dynamic_cast< CglGomory * >(generator->generator());
          if (gomory)
            gomory->useAlternativeFactorization(false);
        }
      } else {
        printf("code this\n");
        abort();
      }
      babModel_->setSpecialOptions(options | 524288);
      CglStored *stored = new CglStored(donor.getNumCols());
      donor.setStoredRowCuts(stored);
      donor.branchAndBound(0);
      babModel_->setStoredRowCuts(donor.storedRowCuts());
      donor.setStoredRowCuts(NULL);
    }
    // We may have priorities from extra variables
    int more2 = parameters[CbcParam::MOREMOREMIPOPTIONS]->intVal();
    if (newPriorities) {
      if (truncateColumns < babModel_->getNumCols()) {
        // set new ones as high prority
        babModel_->passInPriorities(newPriorities, false);
      }
      delete[] newPriorities;
    } else if ((more2 & (512 | 1024)) != 0) {
      babModel_->findIntegers(true);
      int numberIntegers = babModel_->numberIntegers();
      int *newPriorities = new int[numberIntegers];
      int n = numberIntegers - (babModel_->getNumCols() - truncateColumns);
      for (int i = 0; i < n; i++)
        newPriorities[i] = babModel_->priority(i);
#if 1
      int ixxxxxx = parameters[CbcParam::MAXNODES]->intVal();
      int obj_priority = 1000;
      int slack_priority = 1000;
      if (ixxxxxx >= 1000000 && ixxxxxx < 1010000) {
        ixxxxxx -= 1000000;
        if (ixxxxxx == 0) {
          obj_priority = 1000;
          slack_priority = 1000;
        } else if (ixxxxxx == 1) {
          obj_priority = 10000;
          slack_priority = 10000;
        } else if (ixxxxxx == 2) {
          obj_priority = 100;
          slack_priority = 100;
        } else if (ixxxxxx == 3) {
          obj_priority = 100;
          slack_priority = 10000;
        } else if (ixxxxxx == 4) {
          obj_priority = 10000;
          slack_priority = 100;
        } else if (ixxxxxx == 5) {
          obj_priority = 100;
          slack_priority = 200;
        } else if (ixxxxxx == 6) {
          obj_priority = 200;
          slack_priority = 100;
        } else {
          abort();
        }
      }
      if ((more2 & 512) != 0) {
        newPriorities[n++] = obj_priority;
      }
      if ((more2 & 1024) != 0) {
        for (int i = n; i < numberIntegers; i++)
          newPriorities[i] = slack_priority;
      }
#else
#define PRIORITY_TRY 0
#if PRIORITY_TRY == 0
#define OBJ_PRIORITY 1000
#define SLACK_PRIORITY 1000
#elif PRIORITY_TRY == 1
#define OBJ_PRIORITY 10000
#define SLACK_PRIORITY 10000
#elif PRIORITY_TRY == 2
#define OBJ_PRIORITY 100
#define SLACK_PRIORITY 100
#elif PRIORITY_TRY == 3
#define OBJ_PRIORITY 100
#define SLACK_PRIORITY 10000
#elif PRIORITY_TRY == 4
#define OBJ_PRIORITY 10000
#define SLACK_PRIORITY 100
#elif PRIORITY_TRY == 5
#define OBJ_PRIORITY 100
#define SLACK_PRIORITY 200
#elif PRIORITY_TRY == 6
#define OBJ_PRIORITY 200
#define SLACK_PRIORITY 100
#endif
      if ((more2 & 512) != 0) {
        newPriorities[n++] = OBJ_PRIORITY;
      }
      if ((more2 & 1024) != 0) {
        for (int i = n; i < numberIntegers; i++)
          newPriorities[i] = SLACK_PRIORITY;
      }
#endif
      babModel_->passInPriorities(newPriorities, false);
      delete[] newPriorities;
    }
#ifdef JJF_ZERO
    // TODO this doesn't look like it will build at the moment
    int extra5 = parameters[CbcParam::EXTRA5]->intVal();
    if (extra5 > 0) {
      int numberGenerators = babModel_->numberCutGenerators();
      for (int iGenerator = 0; iGenerator < numberGenerators;
        iGenerator++) {
        CbcCutGenerator *generator = babModel_->cutGenerator(iGenerator);
        CglGomory *gomory = dynamic_cast< CglGomory * >(generator->generator());
        if (gomory) {
          CglGomory gomory2(*gomory);
          gomory2.useAlternativeFactorization(
            !gomory->alternativeFactorization());
          babModel_->addCutGenerator(&gomory2, -99, "Gomory2");
        }
      }
    }
#endif
    int specialOptions = parameters[CbcParam::STRONGSTRATEGY]->intVal();
    if (specialOptions >= 0)
      babModel_->setStrongStrategy(specialOptions);
    if (parameters[CbcParam::CUTOFFCONSTRAINT]->modeVal()) {
      babModel_->setCutoffAsConstraint(true);
      int moreOptions = babModel_->moreSpecialOptions();
      if (parameters[CbcParam::CUTOFFCONSTRAINT]->modeVal() == CbcParameters::COConflict)
        babModel_->setMoreSpecialOptions(moreOptions | 4194304);
    }
    int multipleRoot = parameters[CbcParam::MULTIPLEROOTS]->intVal();
    if (multipleRoot < 10000) {
      babModel_->setMultipleRootTries(multipleRoot);
    } else {
      // will be doing repeated solves and saves
      int numberGoes = multipleRoot / 10000;
      multipleRoot -= 10000 * numberGoes;
      int moreOptions = babModel_->moreSpecialOptions();
      if (numberGoes < 100) {
        remove("global.cuts");
        remove("global.fix");
        moreOptions |= (67108864 | 134217728);
      } else {
        moreOptions |= 67108864 * (numberGoes / 100);
        numberGoes = numberGoes % 100;
      }
      babModel_->setMultipleRootTries(multipleRoot);
      babModel_->setMoreSpecialOptions(moreOptions);
      int numberColumns = babModel_->getNumCols();
      double *bestValues = new double[numberGoes];
      double **bestSolutions = new double *[numberGoes];
      int *which = new int[numberGoes];
      int numberSolutions = 0;
      buffer.str("");
      buffer << "Starting " << numberGoes << " passes each with "
             << multipleRoot % 10 << " solvers";
      printGeneralMessage(model_, buffer.str());
      for (int iGo = 0; iGo < numberGoes; iGo++) {
        buffer.str("");
        buffer << "Starting pass " << iGo + 1;
        printGeneralMessage(model_, buffer.str());
        CbcModel tempModel = *babModel_;
        tempModel.setMaximumNodes(0);
        // switch off cuts if none generated
        int numberGenerators = tempModel.numberCutGenerators();
        for (int iGenerator = 0; iGenerator < numberGenerators;
          iGenerator++) {
          CbcCutGenerator *generator = tempModel.cutGenerator(iGenerator);
          generator->setSwitchOffIfLessThan(1);
        }
        // random
        tempModel.setRandomSeed(tempModel.getRandomSeed() + 100000000 * (iGo + 1 + 5 * numberGoes));
        for (int i = 0; i < tempModel.numberHeuristics(); i++)
          tempModel.heuristic(i)->setSeed(
            tempModel.heuristic(i)->getSeed() + 100000000 * iGo);
#ifndef CBC_OTHER_SOLVER
        OsiClpSolverInterface *solver = getClpSolver(
          tempModel.solver());
        ClpSimplex *simplex = solver->getModelPtr();
        int solverSeed = simplex->randomNumberGenerator()->getSeed();
        simplex->setRandomSeed(solverSeed + 100000000 * (iGo + 1));
#endif
        tempModel.branchAndBound();
        if (tempModel.bestSolution()) {
          bestSolutions[numberSolutions] = CoinCopyOfArray(
            tempModel.bestSolution(), numberColumns);
          bestValues[numberSolutions] = -tempModel.getMinimizationObjValue();
          which[numberSolutions] = numberSolutions;
          numberSolutions++;
        }
      }
      // allow solutions
      double sense = babModel_->solver()->getObjSense();
      ;
      CoinSort_2(bestValues, bestValues + numberSolutions, which);
      babModel_->setMoreSpecialOptions(moreOptions & (~16777216));
      for (int i = 0; i < numberSolutions; i++) {
        int k = which[i];
        if (bestValues[i] < babModel_->getCutoff()) {
          babModel_->setBestSolution(bestSolutions[k],
            numberColumns,
            -bestValues[i] * sense, true);
          babModel_->incrementUsed(bestSolutions[k]);
        }
        delete[] bestSolutions[k];
      }
      babModel_->setMoreSpecialOptions(moreOptions);
      if (numberSolutions) {
        buffer.str("");
        buffer << "Ending major passes - best solution "
               << -bestValues[numberSolutions - 1];
      } else {
        buffer.str("");
        buffer << "Ending major passes - no solution found";
      }
      printGeneralMessage(model_, buffer.str());
      delete[] which;
      delete[] bestValues;
      delete[] bestSolutions;
    }
    if (biLinearProblem)
      babModel_->setSpecialOptions(babModel_->specialOptions() & (~(512 | 32768)));
    babModel_->setMoreSpecialOptions2(
      parameters[CbcParam::MOREMOREMIPOPTIONS]->intVal());
#ifdef CBC_HAS_NAUTY
    int nautyAdded = 0;
    {
      if (parameters[CbcParam::ORBITAL]->modeVal()) {
        int k = parameters[CbcParam::ORBITAL]->modeVal();
        if (k < CbcParameters::OBSimple) {
          babModel_->setMoreSpecialOptions2(
            babModel_->moreSpecialOptions2() | (k * 128));
        } else if (k == CbcParameters::OBSimple) {
#define MAX_NAUTY_PASS 2000
          nautyAdded = nautiedConstraints(*babModel_, MAX_NAUTY_PASS);
        } else {
          assert(k >= CbcParameters::OBOn && k <= CbcParameters::OBCutsLight);
          if (k == CbcParameters::OBOn)
            babModel_->setMoreSpecialOptions2(
              babModel_->moreSpecialOptions2() | 128 | 256 | 131072);
          else if (k == CbcParameters::OBLightweight)
            babModel_->setMoreSpecialOptions2(
              babModel_->moreSpecialOptions2() | 128 | 256 | 262144);
          else if (k == CbcParameters::OBMorePrinting)
            babModel_->setMoreSpecialOptions2(
              babModel_->moreSpecialOptions2() | 128 | 256 | 131072 | 262144);
          else if (k == CbcParameters::OBCuts)
            babModel_->setMoreSpecialOptions2(
              babModel_->moreSpecialOptions2() | 131072 | 1073741824);
          else
            babModel_->setMoreSpecialOptions2(
              babModel_->moreSpecialOptions2() | 262144 | 1073741824);
        }
      }
    }
#endif
    // preProcessPointer removed — was always NULL (dead code)
#ifndef CBC_OTHER_SOLVER
    {
      // OsiClpSolverInterface *solver = getClpSolver(babModel_->solver());
      // ClpSimplex *simplex = solver->getModelPtr();
      //  if wanted go back to old printing method
      double value = printFrequency; // simplex->getMinIntervalProgressUpdate();
      if (value <= 0.0) {
        babModel_->setSecsPrintFrequency(-1.0);
        if (value < -1.0) {
          babModel_->setPrintFrequency(static_cast< int >(-value));
        } else {
          if (babModel_->getNumCols() > 2000)
            babModel_->setPrintFrequency(100);
          else
            babModel_->setPrintFrequency(1000);
        }
      } else {
        babModel_->setSecsPrintFrequency(value);
      }
#ifdef CBC_EXPERIMENT_JJF
      // deal with experiment
      if (experimentValue > 0 && experimentValue < 5) {
        if (experimentValue > 1) {
          // go to end in strong branching
          solver->setSpecialOptions(solver->specialOptions() & ~32);
        }
      }
#endif
    }
#endif
    // if (callBack != NULL)
    // returnCode = callBack(babModel_, 13);
    if (returnCode) {
      // exit if user wants
      delete babModel_;
      babModel_ = NULL;
      return 3;
    }
    // for very fine tuning
    if (parameters[CbcParam::OPTIONS]->intVal()) {
      int addOptions = parameters[CbcParam::OPTIONS]->intVal();
      int options = babModel_->specialOptions();
      babModel_->setSpecialOptions(options | addOptions);
    }
#ifndef CBC_OTHER_SOLVER
    if (doVector) {
      OsiClpSolverInterface *solver = getClpSolver(babModel_->solver());
      ClpSimplex *lpSolver = solver->getModelPtr();
      applyVectorMode(lpSolver, true);
    }
#endif
    // Try and reduce timing calls
    if (!parameters[CbcParam::CHECKTIMEFREQ]->modeVal()) {
      OsiClpSolverInterface *solver = getClpSolver(babModel_->solver());
      if (solver) {
        ClpSimplex *lpSolver = solver->getModelPtr();
        lpSolver->setSpecialOptions(lpSolver->specialOptions() | 0x010000000);
      }
    }
    // Install structured B&B message handlers (FPump progress,
    // cut-generation table, B&B tree output, Nauty interception).
    // The RAII guard restores the original handler on scope exit.
    {
      BabHandlerGuard handlerGuard(*babModel_, model_, parameters, cbcLogLevel);
      babModel_->branchAndBound(doStatistics);
      OsiClpSolverInterface *solver = dynamic_cast< OsiClpSolverInterface * >(babModel_->solver());
      if (solver)
        lpSolver = solver->getModelPtr();
    }
#ifdef CBC_HAS_NAUTY
    if (nautyAdded) {
      int *which = new int[nautyAdded];
      int numberOldRows = babModel_->solver()->getNumRows() - nautyAdded;
      for (int i = 0; i < nautyAdded; i++)
        which[i] = i + numberOldRows;
      babModel_->solver()->deleteRows(nautyAdded, which);
      delete[] which;
      babModel_->solver()->resolve();
    }
#endif
    if (truncateColumns < babModel_->solver()->getNumCols()) {
      OsiSolverInterface *solverX = babModel_->solver();
      int numberColumns = solverX->getNumCols();
      int numberRows = solverX->getNumRows();
      int numberDelete = numberColumns - truncateColumns;
      int *delStuff = new int[numberDelete];
      for (int i = 0; i < numberDelete; i++)
        delStuff[i] = i + truncateColumns;
      solverX->deleteCols(numberDelete, delStuff);
      numberDelete = numberRows - truncateRows;
      for (int i = 0; i < numberDelete; i++)
        delStuff[i] = i + truncateRows;
      solverX->deleteRows(numberDelete, delStuff);
      delete[] delStuff;
      if (truncatedRhsLower) {
        numberRows = solverX->getNumRows();
        for (int i = 0; i < numberRows; i++) {
          solverX->setRowLower(i, truncatedRhsLower[i]);
          solverX->setRowUpper(i, truncatedRhsUpper[i]);
        }
        delete[] truncatedRhsLower;
        delete[] truncatedRhsUpper;
      }
    }
    // #define CLP_FACTORIZATION_INSTRUMENT
#ifdef CLP_FACTORIZATION_INSTRUMENT
    extern double factorization_instrument(int type);
    double facTime = factorization_instrument(0);
    printf("Factorization %g seconds\n", facTime);
#endif
#endif
#ifdef COIN_DEVELOP
    {
      int numberColumns = babModel_->getNumCols();
      const double *solution = babModel_->bestSolution();
      if (solution && numberColumns < 1000) {
        for (int i = 0; i < numberColumns; i++) {
          if (solution[i])
            printf("SOL %d %.18g\n", i, solution[i]);
        }
      }
    }
    void printHistory(const char *file /*,CbcModel * model*/);
    printHistory("branch.log" /*,babModel_*/);
#endif
    returnCode = 0;
    // Print conflict-graph ranker summary if active. This is diagnostic
    // detail about an internal branching heuristic, not something a typical
    // user needs to see -- gate it behind logLevel >= 2 (verbose) rather
    // than the default logLevel >= 1 so it doesn't clutter normal output.
    // babModel_ holds a copy of the ranker with accumulated counters.
    if (cbcLogLevel >= 2) {
      const CbcBranchingRanker *rk = babModel_->branchingRanker();
      if (rk && rk->isActive()) {
        char buf[512];
        char conflictPart[256] = "";
        char rangePart[256] = "";
        char nzPart[128] = "";
        if (rk->weightConflict_ > 0.0)
          std::snprintf(conflictPart, sizeof(conflictPart),
            " conflict:%lld boosts,%lld zero-score",
            rk->nBoostsApplied_, rk->nZeroScore_);
        if (rk->weightRange_ > 0.0)
          std::snprintf(rangePart, sizeof(rangePart),
            " range:%lld boosts", rk->nRangeBoostsApplied_);
        if (rk->weightNonzeros_ > 0.0)
          std::snprintf(nzPart, sizeof(nzPart),
            " nz:%lld boosts", rk->nNzBoostsApplied_);
        std::snprintf(buf, sizeof(buf),
          "RankConflict summary —%s%s%s",
          conflictPart, rangePart, nzPart);
        model_.messageHandler()->message(CBC_GENERAL, model_.messages())
          << buf << CoinMessageEol;
      }
    }
    if (callBack != NULL)
      returnCode = callBack(babModel_, 4);
    if (returnCode) {
      // exit if user wants
      model_.moveInfo(*babModel_);
      delete babModel_;
      babModel_ = NULL;
      return 3;
    }
#ifdef CLP_MALLOC_STATISTICS
    malloc_stats();
    malloc_stats2();
#endif
    checkSOS(babModel_, babModel_->solver());
  }
  currentBranchModel = NULL;
#ifndef CBC_OTHER_SOLVER
  osiclp = getClpSolver(babModel_->solver());
  if (parameters[CbcParam::DEBUGFILE]->fileName() == "createAfterPre" && babModel_->bestSolution()) {
    lpSolver = osiclp->getModelPtr();
    // move best solution (should be there -- but ..)
    int n = lpSolver->getNumCols();
    memcpy(lpSolver->primalColumnSolution(),
      babModel_->bestSolution(), n * sizeof(double));
    ClpParamUtils::saveSolution(osiclp->getModelPtr(), "debug.file");
  }
#endif
  statistics.cut_time = 0.0;
  double direction = babModel_->solver()->getObjSense();
  // "Cuts at root node..." and per-generator "was tried..." lines are
  // shown in our formatted cut generation section when cbcLogLevel >= 1.
  // Also suppress when there are no integer variables — all stats will
  // be zero and the new output already conveyed that info.
  const bool suppressCutStats = (cbcLogLevel >= 1);
  if (!suppressCutStats) {
    buffer.str("");
    buffer << "Cuts at root node changed objective from "
           << babModel_->getContinuousObjective() * direction
           << " to "
           << babModel_->rootObjectiveAfterCuts() * direction;
    printGeneralMessage(model_, buffer.str());
  }
  int numberGenerators = babModel_->numberCutGenerators();
  if (statistics.number_cuts != NULL)
    delete[] statistics.number_cuts;
  statistics.number_cuts = new int[numberGenerators];

  if (statistics.name_generators != NULL)
    delete[] statistics.name_generators;
  statistics.name_generators = new const char *[numberGenerators];

  if (statistics.time_generators != NULL)
    delete[] statistics.time_generators;
  statistics.time_generators = new double[numberGenerators];

  statistics.number_generators = numberGenerators;

  char timing[30];
  for (int iGenerator = 0; iGenerator < numberGenerators;
    iGenerator++) {
    CbcCutGenerator *generator = babModel_->cutGenerator(iGenerator);
    statistics.name_generators[iGenerator] = generator->cutGeneratorName();
    statistics.number_cuts[iGenerator] = generator->numberCutsInTotal();
    statistics.time_generators[iGenerator] = 0.0;
    buffer.str("");
    buffer << generator->cutGeneratorName() << " was tried "
           << generator->numberTimesEntered() << " times and created "
           << generator->numberCutsInTotal() + generator->numberColumnCuts()
           << " cuts";
    if (generator->timing()) {
      buffer << " (" << generator->timeInCutGenerator() << " seconds)";
      statistics.cut_time += generator->timeInCutGenerator();
      statistics.time_generators[iGenerator] = generator->timeInCutGenerator();
    }
    CglStored *stored = dynamic_cast< CglStored * >(generator->generator());
    if (stored && !generator->numberCutsInTotal()) {
      continue;
    }
#ifndef CLP_INVESTIGATE
    CglImplication *implication = dynamic_cast< CglImplication * >(generator->generator());
    if (implication && !generator->numberCutsInTotal())
      continue;
#endif
    if (!suppressCutStats)
      printGeneralMessage(model_, buffer.str());
    const CglKnapsackCover *knapsack = dynamic_cast< const CglKnapsackCover * >(generator->generator());
    if (knapsack && knapsack->getConflictMode()) {
      statistics.knapconf_cuts = knapsack->numberConflictCuts();
      statistics.knapconf_rows = knapsack->numberConflictRowsChecked();
      statistics.knapconf_grouped = knapsack->numberConflictRowsGrouped();
      statistics.knapconf_time = knapsack->conflictSeparationTime();
      buffer.str("");
      buffer << "KnapsackCover conflict-aware: " << knapsack->numberConflictCuts()
             << " cuts, " << knapsack->numberConflictRowsGrouped() << " of "
             << knapsack->numberConflictRowsChecked() << " rows with conflicts, "
             << knapsack->conflictSeparationTime() << " seconds";
      printGeneralMessage(model_, buffer.str());
    }
  }
  // The formatted root section shows the root only. When there was a tree,
  // show what each generator did over the whole search (the old "was tried"
  // lines above, which that section replaces, did).
  if (suppressCutStats && babModel_->getNodeCount() > 0) {
    FILE *fp = babModel_->messageHandler()->filePointer();
    CbcOutput::printCutGeneratorTotals(fp ? fp : stdout, CbcOutput::useUtf8(),
      *babModel_);
  }
  // Capture cgraph stats if built lazily by cut generators
  // (only if not already captured from explicit buildConflictGraph calls)
  if (statistics.cgraph_time == 0.0 && statistics.cgraph_density == 0.0) {
    statistics.cgraph_time = babModel_->solver()->getCGraphBuildTime();
    statistics.cgraph_density = babModel_->solver()->getCGraphDensity();
  }
  if (babModel_->logLevel() > 1) {
    for (int iHeur = 0; iHeur < babModel_->numberHeuristics(); iHeur++) {
      const CbcHeuristic *heuristic = babModel_->heuristic(iHeur);
      const CbcHeuristicControl &hc = heuristic->control();
      if (hc.runs == 0 && hc.skippedPaused + hc.skippedTime + hc.skippedSchedule == 0)
        continue;
      buffer.str("");
      buffer << "Heuristic " << heuristic->heuristicName() << ": " << hc.runs << " runs, "
             << hc.successes << " improved, " << hc.seconds << "s, " << hc.backoffs
             << " back-offs, skipped " << hc.skippedSchedule << " (schedule) "
             << hc.skippedPaused << " (paused) " << hc.skippedTime << " (time share); "
             << hc.describe();
      printGeneralMessage(model_, buffer.str());
    }
  }
  // adjust time to allow for children on some systems
  time2 = CoinCpuTime() + CoinCpuTimeJustChildren();
  totalTime += time2 - time1;
  // For best solution
  double *bestSolution = NULL;
  // Say in integer
  if (babModel_->status()) {
    // treat as stopped
    integerStatus = 3;
  } else {
    if (babModel_->isProvenOptimal()) {
      integerStatus = 0;
    } else if (!babModel_->bestSolution()) {
      // infeasible
      integerStatus = 6;
      delete saveSolver;
      saveSolver = NULL;
    }
  }
  {
    int ppStatus = postprocess(process, clpSolver, lpSolver,
      originalSolver, statistics, time1, time1Elapsed,
      returnCode, callBack, info);
    if (ppStatus == 3)
      return 3;
    lpSolver = originalSolver->getModelPtr();
  }
  return 0;
}

int CbcSolver::configureHeuristics(CbcModel *model, int type)
{
  int result = doHeuristics(model, type, parameters_, parameters_.noPrinting(),
    initialPumpTune_, sppGraspOriginal_, sppGraspOriginalSolution_);
  const double totalWork = 1.0e6 * parameters_[CbcParam::SPPGRASPWORK]->dblVal();
  if (model
    && parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->modeVal() == CbcParameters::SppSeqSppFpumpStaged
    && model->sppGraspRootSequence()
    && totalWork > 0.0) {
    if (!model->sppGraspStagedWorkEnabled())
      model->setSppGraspStagedWork(totalWork,
        model_.sppGraspStagedWorkUsed());
    else
      model->seedSppGraspStagedWork(model_.sppGraspStagedWorkUsed());
  }
  return result;
}

// Certificate-only pass: no LP information, artificials, or search.
static bool cbcNativePreLp(CbcModel &model, CbcModel *babModel,
  CbcParameters &parameters, std::string &reason)
{
  auto skip = [&](const std::string &why) {
    reason = why;
    return false;
  };
  if (!parameters[CbcParam::SPPGRASP]->modeVal())
    return skip("sppGrasp is off");
  if (model.getEventHandler() || model.numberCutGenerators())
    return skip("custom event handler or cut generators");
  if (model.getProgressElapsedSeconds() >= model.getMaximumSeconds())
    return skip("time limit reached");
  const double started = model.getProgressElapsedSeconds();
  for (int i = 0; i < model.numberObjects(); ++i)
    if (!dynamic_cast< const CbcSimpleInteger * >(model.object(i)))
      return skip("noninteger branching objects");
  const int sequence = parameters[CbcParam::SPPGRASPROOTSEQUENCE]->modeVal();
  if (sequence != CbcParameters::SppSeqLegacy)
    return skip("nonlegacy root sequence");
  OsiSolverInterface *solver = model.solver();
  if (!solver || solver->getObjSense() != 1.0
    || (babModel && babModel->getNumCols() != solver->getNumCols()))
    return skip("requires a matching minimization model");
  if (solver->numberObjects())
    return skip("solver branching objects");
#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *clp = getClpSolver(solver);
  if (!clp || clp->numberSOS()
    || clp->getModelPtr()->objectiveAsObject()->type() > 1)
    return skip("requires a linear model without SOS");
#endif
  CbcSppGrasp grasp;
  // tooRestricted() limits search effort, not this validated completion.
  if (!grasp.load(*solver))
    return skip(grasp.reason());
  if (!grasp.meetsNativeCoverage(1.0, &reason))
    return false;
  const int n = solver->getNumCols();
  std::vector< char > best(n, 0);
  std::vector< double > solution(n), activity(solver->getNumRows(), 0.0);
  grasp.toOriginal(best, &solution[0]);
  const double *lower = solver->getColLower();
  const double *upper = solver->getColUpper();
  const double *cost = solver->getObjCoefficients();
  const CoinPackedMatrix *matrix = solver->getMatrixByCol();
  const CoinBigIndex *starts = matrix->getVectorStarts();
  const int *lengths = matrix->getVectorLengths();
  const int *rows = matrix->getIndices();
  const double *elements = matrix->getElements();
  const double *rowLower = solver->getRowLower();
  const double *rowUpper = solver->getRowUpper();
  const double infinity = solver->getInfinity();
  for (int j = 0; j < n; ++j)
    if (solution[j] != 0.0)
      for (CoinBigIndex k = starts[j]; k < starts[j] + lengths[j]; ++k)
        activity[rows[k]] += elements[k] * solution[j];
  std::vector< char > needed(solver->getNumRows(), 0);
  std::vector< int > choice(solver->getNumRows(), -1);
  int required = 0;
  for (int i = 0; i < solver->getNumRows(); ++i)
    if (rowLower[i] - activity[i] > 1.0e-6
      && fabs(rowUpper[i] - activity[i] - 1.0) < 1.0e-8) {
      needed[i] = 1;
      ++required;
    }
  if (required != grasp.numberPartitioningRows())
    return skip("partitioning rows need unsupported residual activity");
  // Choose genuine private alternatives across ALL active rows, including
  // benign restricting rows omitted by the search representation.
  for (int j = 0; j < n; ++j) {
    const double target = 1.0 - solution[j];
    if (target < lower[j] - 1.0e-8 || target > upper[j] + 1.0e-8)
      continue;
    int row = -1;
    double coefficient = 0.0;
    for (CoinBigIndex k = starts[j]; k < starts[j] + lengths[j]; ++k)
      if (elements[k] != 0.0
        && (rowLower[rows[k]] > -infinity || rowUpper[rows[k]] < infinity)) {
        if (row >= 0) {
          row = -2;
          break;
        }
        row = rows[k];
        coefficient = elements[k];
      }
    if (row < 0 || !needed[row]
      || fabs(coefficient * (target - solution[j]) - 1.0) > 1.0e-8)
      continue;
    const int old = choice[row];
    const double change = cost[j] * (target - solution[j]);
    if (old < 0 || change < cost[old] * (1.0 - 2.0 * solution[old]))
      choice[row] = j;
  }
  for (int i = 0; i < solver->getNumRows(); ++i)
    if (needed[i]) {
      if (choice[i] < 0)
        return skip("partitioning row without a strictly private real column");
      best[choice[i]] = 1;
    }
  if (grasp.numberArtificial() || !(grasp.evaluate(best, false) < COIN_DBL_MAX))
    return skip("completion fails normalized feasibility");
  grasp.toOriginal(best, &solution[0]);
  std::fill(activity.begin(), activity.end(), 0.0);
  double offset = 0.0;
  solver->getDblParam(OsiObjOffset, offset);
  double objective = -offset;
  for (int j = 0; j < n; ++j) {
    const double value = solution[j];
    if (!std::isfinite(value) || value < lower[j] - 1.0e-8
      || value > upper[j] + 1.0e-8
      || !std::isfinite(lower[j]) || !std::isfinite(upper[j])
      || (solver->isInteger(j) && fabs(value - floor(value + 0.5)) > 1.0e-8))
      return skip("completion fails column bounds or integrality");
    objective += cost[j] * value;
    if (value != 0.0 || best[j]) {
      int degree = 0;
      for (CoinBigIndex k = starts[j]; k < starts[j] + lengths[j]; ++k) {
        if (elements[k] != 0.0
          && (rowLower[rows[k]] > -infinity || rowUpper[rows[k]] < infinity))
          ++degree;
        activity[rows[k]] += elements[k] * value;
      }
      if (best[j] && degree != 1)
        return skip("selected column is not strictly private");
    }
  }
  for (int i = 0; i < solver->getNumRows(); ++i)
    if (!std::isfinite(activity[i]) || std::isnan(rowLower[i]) || std::isnan(rowUpper[i])
      || activity[i] < rowLower[i] - 1.0e-8
      || activity[i] > rowUpper[i] + 1.0e-8)
      return skip("completion fails actual row feasibility");
  objective *= solver->getObjSense();
  if (!std::isfinite(objective))
    return skip("nonfinite completion objective");
  if (objective >= model.getCutoff()
    || (model.bestSolution() && objective >= model.getMinimizationObjValue() - 1.0e-8))
    return skip("completion does not improve the incumbent or cutoff");
  if (model.getProgressElapsedSeconds() >= model.getMaximumSeconds())
    return skip("time limit reached during completion");
  const double cutoff = std::min(model.getCutoff(), objective + 1.0e-4);
  model.setBestSolution(&solution[0], n, objective, false);
  model.setCutoff(cutoff);
  model.setSolutionCount(std::max(1, model.getSolutionCount()));
  if (babModel) {
    babModel->setBestSolution(&solution[0], n, objective, false);
    babModel->setCutoff(cutoff);
    babModel->setSolutionCount(std::max(1, babModel->getSolutionCount()));
    babModel->recordPreSearchIncumbent(objective, "SppGraspNativePreLp");
  }
  model.recordPreSearchIncumbent(objective, "SppGraspNativePreLp");
  std::ostringstream message;
  message << "SppGrasp native pre-LP: real feasible certificate, objective "
          << model.getObjValue() << ", elapsed " << model.getProgressElapsedSeconds()
          << ", nativeRows " << required << ", certificateSeconds "
          << model.getProgressElapsedSeconds() - started;
  if (!parameters.noPrinting())
    printGeneralMessage(model, message.str());
  return true;
}

void CbcSolver::babRunSppGraspOriginal(bool skip)
{
  CbcParameters &parameters = parameters_;
  sppGraspOriginal_ = 0;
  sppGraspOriginalSolution_ = false;
  const int rootSequence = parameters[CbcParam::SPPGRASPROOTSEQUENCE]->modeVal();
  const double totalWork = 1.0e6 * parameters[CbcParam::SPPGRASPWORK]->dblVal();
  const bool effortControlled = rootSequence >= CbcParameters::SppSeqSppFpumpStaged && rootSequence <= CbcParameters::SppSeqSppFpumpShort
    && parameters[CbcParam::SPPGRASP]->modeVal() != 0
    && totalWork > 0.0;
  const bool stagedRequested = effortControlled && rootSequence == CbcParameters::SppSeqSppFpumpStaged;
  model_.setSppGraspStagedWork(effortControlled ? totalWork : 0.0, 0.0);
  if (skip || !parameters[CbcParam::SPPGRASP]->modeVal() || !babModel_)
    return;
  if (rootSequence != CbcParameters::SppSeqLegacy && rootSequence < CbcParameters::SppSeqSppFpumpStaged
    && !parameters[CbcParam::SPPGRASPROOTKEEPORIGINAL]->modeVal()) {
    const int fpumpMode = parameters[CbcParam::FPUMP]->modeVal();
    if (fpumpMode >= CbcParameters::CGOn && fpumpMode <= CbcParameters::CGRoot)
      return;
  }
  OsiSolverInterface *solver = model_.solver();
  if (!solver || babModel_->getNumCols() != solver->getNumCols())
    return;
  std::string reason;
  const double artificial = parameters[CbcParam::SPPGRASPARTIFICIAL]->dblVal();
  const double minimumNativeCoverage = parameters[CbcParam::SPPGRASPMINNATIVECOVERAGE]->dblVal();
  const int applicability = CbcHeuristicSppGrasp::applicability(*solver, artificial, &reason, minimumNativeCoverage);
  if (minimumNativeCoverage > 0.0 && model_.messageHandler()->logLevel() > 1 && !parameters.noPrinting())
    model_.messageHandler()->message(CBC_GENERAL, model_.messages())
      << "SppGrasp original-entry " + reason << CoinMessageEol;
  if (!applicability) {
    sppGraspOriginal_ = -1;
    if (model_.messageHandler()->logLevel() > 1 && !parameters.noPrinting()) {
      model_.messageHandler()->message(CBC_GENERAL, model_.messages())
        << "SppGrasp not applicable: " + reason << CoinMessageEol;
    }
    return;
  }
  // 2: with artificial slacks
  sppGraspOriginal_ = applicability;
  CbcHeuristicSppGrasp heuristic(model_);
  heuristic.setRootThreadLimit(parameters[CbcParam::SPPGRASPTHREADS]->intVal());
  heuristic.setMinimumNativeCoverage(minimumNativeCoverage);
  if (applicability == 2)
    heuristic.setArtificialSlacks(artificial);
  heuristic.setMaxTime(parameters[CbcParam::SPPGRASPTIME]->dblVal());
  const int firstPercent = parameters[CbcParam::SPPGRASPSTAGEFIRSTPERCENT]->intVal();
  const double initialAllocation = rootSequence == CbcParameters::SppSeqSppFpumpUpfront
    ? totalWork
    : (rootSequence == CbcParameters::SppSeqSppFpumpStaged || rootSequence == CbcParameters::SppSeqSppFpumpShort)
    ? totalWork * firstPercent / 100.0
    : totalWork;
  heuristic.setMaxWork(effortControlled ? 0.0 : totalWork);
  heuristic.setMaxNoImprove(parameters[CbcParam::SPPGRASPNOIMPROVE]->intVal());
  CbcSppGrasp::RunParams sppParams = heuristic.runParams();
  sppParams.destroyRows = parameters[CbcParam::SPPGRASPDESTROYROWS]->intVal();
  sppParams.stallIterations = parameters[CbcParam::SPPGRASPSTALL]->intVal();
  sppParams.destroyGrowProbability = parameters[CbcParam::SPPGRASPDESTROYGROW]->dblVal();
  sppParams.relatedRowProbability = parameters[CbcParam::SPPGRASPRELATEDROWS]->dblVal();
  sppParams.maxRealStallWork = 1.0e6 * parameters[CbcParam::SPPGRASPREALSTALLWORK]->dblVal();
  if (effortControlled) {
    sppParams.maxWork = 0.0;
    sppParams.totalWorkLimit = initialAllocation;
  }
  sppParams.relatedAfterFeasible = true;
  heuristic.setRunParams(sppParams);
  configureSppGraspCoverageTuning(heuristic, parameters, "original");
  const int numberColumns = solver->getNumCols();
  std::vector< double > x(numberColumns, 0.0);
  double obj = model_.getCutoff();
  int availableThreads = 1;
#ifdef CBC_THREAD
  availableThreads = parameters[CbcParam::THREADS]->intVal() % 100;
#endif
  const bool found = heuristic.solution(obj, x.data(), !parameters.noPrinting(),
    availableThreads);
  if (effortControlled && model_.messageHandler()->logLevel() > 0) {
    char line[192];
    if (stagedRequested) {
      sprintf(line, "SppGrasp stage 1 used %.0f of %.0f work (allocation %d%%)",
        model_.sppGraspStagedWorkUsed(), totalWork, firstPercent);
    } else {
      sprintf(line, "SppGrasp initial effort pass used %.0f of %.0f work",
        model_.sppGraspStagedWorkUsed(), initialAllocation);
    }
    model_.messageHandler()->message(CBC_GENERAL, model_.messages())
      << line << CoinMessageEol;
  }
  if (!found)
    return;
  sppGraspOriginalSolution_ = true;
  double newCutoff = std::min(babModel_->getCutoff(), obj + 1.0e-4);
  babModel_->setBestSolution(&x[0], numberColumns, obj, false);
  babModel_->setCutoff(newCutoff);
  babModel_->setSolutionCount(1);
  model_.setBestSolution(&x[0], numberColumns, obj, false);
  model_.setCutoff(newCutoff);
  model_.setSolutionCount(1);
  babModel_->recordPreSearchIncumbent(obj, "SppGraspOriginal");
}

void CbcSolver::configureCutGenerators(CbcModel &babModel,
  CoinBronKerbosch::PivotingStrategy bkPivotingStrategy,
  std::string *switchOffChoice)
{
  installCutGenerators(babModel, parameters_, complicatedInteger_,
    dominatedCuts_, cgraphMode_, oldCliqueMode_, maxCallsBK_,
    bkClqExtMethod_, bkPivotingStrategy, oddWExtMethod_,
    mixedRoundStrategy_, switchOffChoice);
}

// ###########################################################################
//  CbcMain 1
//  Meaning of whereFrom:
//    1 after initial solve by dualsimplex etc
//    2 after preprocessing
//    3 just before branchAndBound (so user can override)
//    4 just after branchAndBound (before postprocessing)
//    5 after postprocessing
//    6 after a user called heuristic phase
// ###########################################################################

// The MIPLIB 3 / sample-problem test behind -unitTest (unitTestClp.cpp)
int CbcClpUnitTest(const CbcModel &saveModel, const std::string &dirMiplib,
  int testSwitch, const double *stuff, std::deque< std::string > inputQueue,
  int callBack(CbcModel *currentSolver, int whereFrom),
  CbcParameters &parameters);

int CbcSolver::run(std::deque< std::string > inputQueue,
  int callBack(CbcModel *currentSolver, int whereFrom),
  ampl_info *info)
{
  CbcParameters &parameters = parameters_;
  ClpParameters &clpParameters = parameters.clpParameters();

  std::ostringstream buffer;
  std::string field, message, fileName;
  FILE *fp;
  // 1 after an error on the command line (see commandLineError)
  int runStatus = 0;
#ifdef DEBUG_CBC_PYTHON
  // Probably being stupid but finding it difficult to debug from python
  static int startedPython = 0;
  if (!startedPython) {
    printf("debug python:");
    getchar();
    startedPython = 1;
  }
#endif

  double totalTime = parameters.getTotalTime();
  bool useSignalHandler = parameters.useSignalHandler();
  // model_ is the class member; 'model' alias for code that uses it without underscore
  CbcModel &model = model_;
  // preProcessPointer removed — was always NULL (dead code)
  // saveSolver_ is a class member
  // Preprocessing of the current solve; each solve gets a new one (see
  // case CbcParam::BAB)
  std::unique_ptr< CglPreProcess > process(new CglPreProcess);
  // Save a copy of input for unit testing
  // Could also be used for friendly error messages?
  saveInputQueue_ = inputQueue;
  // copy if we are reading from option file
  std::deque< std::string > partInputQueue;
  // Meaning 0 - start at very beginning
  // 1 start at beginning of preprocessing
  // 2 start at beginning of branch and bound
  // Default to elapsed (wall-clock) time mode - overridable with -timeM cpu.
  model_.setUseElapsedTime(true);
#ifndef CBC_USE_INITIAL_TIME
#define CBC_USE_INITIAL_TIME 1
#endif
#if CBC_USE_INITIAL_TIME == 0
  if (model_.useElapsedTime())
    model_.setDblParam(CbcModel::CbcStartSeconds, CoinGetTimeOfDay());
  else
    model_.setDblParam(CbcModel::CbcStartSeconds, CoinCpuTime());
#endif
  babModel_ = NULL;
#ifdef COINUTILS_HAS_GLPK
  coin_glp_tran_ = NULL;
  coin_glp_prob_ = NULL;
  glp_tran *&coin_glp_tran = coin_glp_tran_;
  glp_prob *&coin_glp_prob = coin_glp_prob_;
#endif
  returnMode_ = 1;
  // statusUserFunction_ and numberUserFunctions_ are class members
  // but CbcMain1 used stack-local versions; keep a local for AMPL compat
  int numberUserFunctions_local = 1; // to allow for ampl
  // statusUserFunction_ is allocated array so local must also be
  int *statusUserFunction_local = new int[numberUserFunctions_local];
  // The body code uses statusUserFunction_[0] — shadow the member with local
  int *statusUserFunction_save = statusUserFunction_;
  statusUserFunction_ = statusUserFunction_local;
  //
  // Statistics
  statistics_ = CbcSolverStatistics();

  currentBestSolution_ = 0;
  memset(statusUserFunction_local, 0, numberUserFunctions_local * sizeof(int));
  /* Note
       This is meant as a stand-alone executable to do as much of coin as
     possible. It should only have one solver known to it.
    */
  CoinMessageHandler *generalMessageHandler = model_.messageHandler();
  generalMessageHandler->setPrefix(false);
  numberLotSizing_ = 0;
  typedef struct {
    double low;
    double high;
    int column;
  } lotStruct;
  // lotsize_ is a class member (LotStruct *), but the local code uses lotStruct
  // We keep a local alias for the code that uses 'lotsize'
  delete[] lotsize_;
  lotsize_ = NULL;
  // lotStruct and LotStruct have identical layout
  lotStruct *&lotsize = reinterpret_cast< lotStruct *& >(lotsize_);
  typedef struct {
    lotStruct *lotsize;
    int numberLotSizing;
  } lotStruct2;
  lotStruct2 passSCtopreprocess;
#ifndef CBC_OTHER_SOLVER
  OsiClpSolverInterface *originalSolver = getClpSolver(model_.solver());
  assert(originalSolver);
  // Move handler across if not default
  if (!originalSolver->defaultHandler() && originalSolver->getModelPtr()->defaultHandler())
    originalSolver->getModelPtr()->passInMessageHandler(
      originalSolver->messageHandler());
  CoinMessages generalMessages = originalSolver->getModelPtr()->messages();
  if (originalSolver->getModelPtr()->logLevel() == 0) {
    generalMessageHandler->setLogLevel(0);
    parameters.disableWelcomePrinting();
  }
#elif CBC_OTHER_SOLVER == 1
  /*
    The only other solver that's ever been used is cplex, and the use is
    limited -- do the root with clp and all the cbc smarts, then give the
    problem over to cplex to finish. Although the defines can be read in some
    places to allow other options, nothing's been tested and success is
    unlikely.
  */
  OsiCpxSolverInterface *originalSolver = dynamic_cast< OsiCpxSolverInterface * >(model_.solver());
  assert(originalSolver);
  OsiClpSolverInterface dummySolver;
  OsiCpxSolverInterface *clpSolver = originalSolver;
  CoinMessages generalMessages = dummySolver.getModelPtr()->messages();
  parameters.enablePrinting();
#endif
  // Say not in integer
  integerStatus_ = -1;
  // Say no resolve after cuts
  model_.setResolveAfterTakeOffCuts(false);
  time0Elapsed_ = CoinGetTimeOfDay();
  {
    double time1 = CoinCpuTime(), time2;
    time0_ = time1;
    double time1Elapsed = time0Elapsed_;
    goodModel_ = (originalSolver->getNumCols()) ? true : false;

    // register signal handler
    // CoinSighandler_t saveSignal=signal(SIGINT,signal_handler);
#if CBC_QUIET < 2
    if (useSignalHandler)
      signal(SIGINT, signal_handler);
#endif
    // Set up all non-standard stuff
    tunePreProcess_ = 0;
    testOsiParameters_ = -1;
    // 0 normal, 1 from ampl or MIQP etc (2 allows cuts)
    complicatedInteger_ = 0;
    OsiSolverInterface *solver = model_.solver();
#ifndef CBC_OTHER_SOLVER
    OsiClpSolverInterface *clpSolver = getClpSolver(solver);
    ClpSimplex *lpSolver = clpSolver->getModelPtr();
    if (parameters.noPrinting()) {
      lpSolver->setLogLevel(0);
    }
#else
    ClpSimplex *lpSolver = NULL;
#endif
    // For priorities etc — use member pointers
    priorities_ = NULL;
    branchDirection_ = NULL;
    pseudoDown_ = NULL;
    pseudoUp_ = NULL;
    solutionIn_ = NULL;
    prioritiesIn_ = NULL;
    mipStart_.clear();
    mipStartBefore_.clear();
    mipStartFile_.clear();
    numberSOS_ = 0;
    sosStart_ = NULL;
    sosIndices_ = NULL;
    sosType_ = NULL;
    sosReference_ = NULL;
    cut_ = NULL;
    sosPriority_ = NULL;
    CglStored storedAmpl;
    CoinModel *coinModel = NULL;
    CoinModel saveCoinModel;
    CoinModel saveTightenedModel;
    // knapsack arrays are class members; use local aliases
    whichColumn_ = NULL;
    knapsackStart_ = NULL;
    knapsackRow_ = NULL;
    numberKnapsack_ = 0;
    int *&whichColumn = whichColumn_;
    int *&knapsackStart = knapsackStart_;
    int *&knapsackRow = knapsackRow_;
    int &numberKnapsack = numberKnapsack_;
    // default action on import — use member-backed aliases
    allowImportErrors_ = 0;
    keepImportNames_ = 1;
    doIdiot_ = -1;
    outputFormat_ = 2;
    slpValue_ = -1;
    cppValue_ = -1;
    printOptions_ = 0;
    printMode_ = CbcParameters::PMNormal;
    presolveOptions_ = 0;
    substitution_ = 3;
    dualize_ = 3;
    doCrash_ = 0;
    doVector_ = 0;
    doSprint_ = -1;
    doScaling_ = 4;
    int &allowImportErrors = allowImportErrors_;
    int &keepImportNames = keepImportNames_;
    int &doIdiot = doIdiot_;
    int &outputFormat = outputFormat_;
    int &slpValue = slpValue_;
    int &cppValue = cppValue_;
    int &printOptions = printOptions_;
    int &printMode = printMode_;
    int &presolveOptions = presolveOptions_;
    int &substitution = substitution_;
    int &dualize = dualize_;
    int &doCrash = doCrash_;
    int &doVector = doVector_;
    int &doSprint = doSprint_;
    int &doScaling = doScaling_;

    if (info) {
      parameters[CbcParam::LOGLEVEL]->setVal(info->logLevel);
      goodModel_ = true;
      CbcOutput::printProblemSummary(model_, *solver);
      // FIXME Do we really need this? Seems to just mean that AMPL is being used
      statusUserFunction_local[0] = 1;
      if (info->numberSos) {
        numberSOS_ = info->numberSos;
        sosStart_ = info->sosStart;
        sosIndices_ = info->sosIndices;
        sosType_ = info->sosType;
        sosReference_ = info->sosReference;
        sosPriority_ = info->sosPriority;
      }
      if (info->cut) {
        int numberRows = info->numberRows;
        int *whichRow = new int[numberRows];
        // Row copy
        const CoinPackedMatrix *matrixByRow = solver->getMatrixByRow();
        const double *elementByRow = matrixByRow->getElements();
        const int *column = matrixByRow->getIndices();
        const CoinBigIndex *rowStart = matrixByRow->getVectorStarts();
        const int *rowLength = matrixByRow->getVectorLengths();

        const double *rowLower = solver->getRowLower();
        const double *rowUpper = solver->getRowUpper();
        int nDelete = 0;
        for (int iRow = 0; iRow < numberRows; iRow++) {
          if (info->cut[iRow]) {
            whichRow[nDelete++] = iRow;
            int start = rowStart[iRow];
            storedAmpl.addCut(rowLower[iRow], rowUpper[iRow],
              rowLength[iRow], column + start,
              elementByRow + start);
          }
        }
        solver->deleteRows(nDelete, whichRow);
        delete[] whichRow;
      }
      solver->loadProblem(
        info->numberColumns, info->numberRows,
        reinterpret_cast< const CoinBigIndex * >(info->starts), info->rows,
        info->elements, info->columnLower, info->columnUpper, info->objective,
        info->rowLower, info->rowUpper);
      // take off cuts if ampl wants that
      if (info->cut && 0) {
        printf("AMPL CUTS OFF until global cuts fixed\n");
        info->cut = NULL;
      }

      // FIXME A big block was deleted which seemed as though it should never be entered.
      //       Check that.

      // If we had a solution use it
      if (info->primalSolution) {
        solver->setColSolution(info->primalSolution);
      }
      // status
      if (info->rowStatus) {
        unsigned char *statusArray = lpSolver->statusArray();
        int i;
        for (i = 0; i < info->numberColumns; i++)
          statusArray[i] = static_cast< unsigned char >(info->columnStatus[i]);
        statusArray += info->numberColumns;
        for (i = 0; i < info->numberRows; i++)
          statusArray[i] = static_cast< unsigned char >(info->rowStatus[i]);
        CoinWarmStartBasis *basis = lpSolver->getBasis();
        solver->setWarmStart(basis);
        delete basis;
      }
      freeArrays1(info);
      // modify objective if necessary
      solver->setObjSense(info->direction);
      solver->setDblParam(OsiObjOffset, -info->offset);
      if (info->offset) {
        buffer.str("");
        buffer << "Ampl objective offset is " << info->offset;
        printGeneralMessage(model, buffer.str());
      }
      // Set integer variables (unless nonlinear when set)
      if (!info->nonLinear) {
        for (int i = info->numberColumns - info->numberIntegers;
          i < info->numberColumns; i++)
          solver->setInteger(i);
      }
    }

    // set reasonable defaults — use member-backed aliases
    preSolve_ = 5;
    preProcess_ = 4;
    useStrategy_ = false;
    preSolveFile_ = false;
    strongChanged_ = false;
    pumpChanged_ = false;

    djFix_ = 1.0e100;
    tightenFactor_ = 0.0;
    const char dirsep = CoinFindDirSeparator();
    debugValues_ = NULL;
    numberDebugValues_ = -1;
    basisHasValues_ = 0;
#ifndef CBC_OTHER_SOLVER
    normalIncrement_ = model_.getCutoffIncrement();
    ;
#endif
    if (testOsiParameters_ >= 0) {
      // trying nonlinear - switch off some stuff
      preProcess_ = 0;
    }
    // Set up likely cut generators and defaults
    nodeStrategy_ = 0;
    dominatedCuts_ = false;
    doSOS_ = 1;
    verbose_ = 0;
    // Local reference aliases so the rest of the code compiles unchanged
    int &preSolve = preSolve_;
    int &preProcess = preProcess_;
    bool &useStrategy = useStrategy_;
    bool &preSolveFile = preSolveFile_;
    bool &strongChanged = strongChanged_;
    bool &pumpChanged = pumpChanged_;
    double &djFix = djFix_;
    double &tightenFactor = tightenFactor_;
    double *&debugValues = debugValues_;
    int &numberDebugValues = numberDebugValues_;
    int &basisHasValues = basisHasValues_;
    double &normalIncrement = normalIncrement_;
    int &nodeStrategy = nodeStrategy_;
    bool &dominatedCuts = dominatedCuts_;
    int &doSOS = doSOS_;
    int &verbose = verbose_;
    int &testOsiParameters = testOsiParameters_;
    int &complicatedInteger = complicatedInteger_;
    int &tunePreProcess = tunePreProcess_;
    int &integerStatus = integerStatus_;
    int &returnMode = returnMode_;
    int &currentBestSolution = currentBestSolution_;
    int &numberGoodCommands = numberGoodCommands_;
    bool &defaultSettings = defaultSettings_;
    bool &goodModel = goodModel_;
    bool &interactiveMode = interactiveMode_;
    double &time0 = time0_;
    double &time0Elapsed = time0Elapsed_;
    int *&priorities = priorities_;
    int *&branchDirection = branchDirection_;
    double *&pseudoDown = pseudoDown_;
    double *&pseudoUp = pseudoUp_;
    double *&solutionIn = solutionIn_;
    int *&prioritiesIn = prioritiesIn_;
    std::vector< std::pair< std::string, double > > &mipStart = mipStart_;
    std::vector< std::pair< std::string, double > > &mipStartBefore = mipStartBefore_;
    std::string &mipStartFile = mipStartFile_;
    int &numberSOS = numberSOS_;
    int *&sosStart = sosStart_;
    int *&sosIndices = sosIndices_;
    char *&sosType = sosType_;
    double *&sosReference = sosReference_;
    int *&sosPriority = sosPriority_;
    int *&cut = cut_;
    int &numberLotSizing = numberLotSizing_;
    int &lengthName = lengthName_;
    std::vector< std::string > &rowNames = rowNames_;
    std::vector< std::string > &columnNames = columnNames_;
    std::deque< std::string > &saveInputQueue = saveInputQueue_;
    CbcSolverStatistics &statistics = statistics_;
    OsiSolverInterface *&saveSolver = saveSolver_;
    CglGomory gomoryGen;
    // try larger limit
    gomoryGen.setLimitAtRoot(1000);
    gomoryGen.setLimit(50);
    // set default action (0=off,1=on,2=root,3=ifmove)
    gomoryMode_ = CbcParameters::CGIfMove;
    int &gomoryMode = gomoryMode_;
    assert(parameters[CbcParam::GOMORYCUTS]->modeVal() == gomoryMode);

    CglProbing probingGen;
    probingGen.setUsingObjective(1);
    probingGen.setMaxPass(1);
    probingGen.setMaxPassRoot(1);
    // Number of unsatisfied variables to look at
    probingGen.setMaxProbe(10);
    probingGen.setMaxProbeRoot(50);
    // How far to follow the consequences
    probingGen.setMaxLook(10);
    probingGen.setMaxLookRoot(50);
    probingGen.setMaxLookRoot(10);
    // Only look at rows with fewer than this number of elements
    probingGen.setMaxElements(200);
    probingGen.setMaxElementsRoot(300);
    // -3: do both row-cut types at root; in tree, column-bound fixes only.
    // Using +3 allows in-tree row strengthening cuts derived from locally-tightened
    // bounds, which are node-local and can cut off the global optimal solution.
    probingGen.setRowCuts(-3);
    // set default action (0=off,1=on,2=root,3=ifmove)
    probingMode_ = CbcParameters::CGIfMove;
    int &probingMode = probingMode_;
    assert(parameters[CbcParam::PROBINGCUTS]->modeVal() == probingMode);

    CglKnapsackCover knapsackGen;
    knapsackMode_ = CbcParameters::CGIfMove;
    int &knapsackMode = knapsackMode_;
    assert(parameters[CbcParam::KNAPSACKCUTS]->modeVal() == knapsackMode);

    CglRedSplit redsplitGen;
    redsplitMode_ = CbcParameters::CGOff;
    int &redsplitMode = redsplitMode_;
    assert(parameters[CbcParam::REDSPLITCUTS]->modeVal() == redsplitMode);

    CglRedSplit2 redsplit2Gen;
    redsplit2Mode_ = CbcParameters::CGRoot;
    int &redsplit2Mode = redsplit2Mode_;
    assert(parameters[CbcParam::REDSPLIT2CUTS]->modeVal() == redsplit2Mode);

    CglGMI GMIGen;
    GMIMode_ = parameters[CbcParam::GMICUTS]->modeVal();
    int &GMIMode = GMIMode_;

    cgraphMode_ = "on";
    clqstrMode_ = "both";
    std::string &cgraphMode = cgraphMode_;
    std::string &clqstrMode = clqstrMode_;
    // Conflict-graph branching ranker configuration (collected from params,
    // applied to model_ before babModel_ is constructed).
    double rankConflictWeight = 0.2;
    std::string rankConflictType = "sum";
    double rankConflictPowerTrusted = 0.5;
    double rankConflictPowerUntrusted = 1.0;
    double rankRangeWeight = 0.0;
    double rankRangePowerTrusted = 0.5;
    double rankRangePowerUntrusted = 1.0;
    double rankRangeMax = 10.0;
    double rankNzWeight = 0.0;
    double rankNzPowerTrusted = 0.25;
    double rankNzPowerUntrusted = 0.5;
    double rankObjCoeffWeight = 0.0;
    double rankObjCoeffPowerTrusted = 0.1;
    double rankObjCoeffPowerUntrusted = 0.2;
    double rankConflictMaxPercBin = 97.0;
    CglBKClique bkCliqueGen;
    bkPivotingStrategy_ = 3;
    CoinBronKerbosch::PivotingStrategy bkPivotingStrategy = CoinBronKerbosch::PivotingStrategy::Weight;
    maxCallsBK_ = 1000;
    bkClqExtMethod_ = 4;
    int &maxCallsBK = maxCallsBK_;
    int &bkClqExtMethod = bkClqExtMethod_;
    cliqueMode_ = parameters[CbcParam::CLIQUECUTS]->modeVal();
    oldCliqueMode_ = cliqueMode_;
    int &cliqueMode = cliqueMode_;
    int &oldCliqueMode = oldCliqueMode_;
    CglOddWheel oddWheelGen;
    oddWheelMode_ = parameters[CbcParam::ODDWHEELCUTS]->modeVal();
    oddWExtMethod_ = 2;
    int &oddWheelMode = oddWheelMode_;
    int &oddWExtMethod = oddWExtMethod_;
    assert(parameters[CbcParam::ODDWHEELCUTS]->modeVal() == oddWheelMode);

    // maxaggr,multiply,criterion(1-3)
    CglMixedIntegerRounding2 mixedGen(1, true, 1);
    mixedMode_ = CbcParameters::CGIfMove;
    mixedRoundStrategy_ = 1;
    int &mixedMode = mixedMode_;
    int &mixedRoundStrategy = mixedRoundStrategy_;
    assert(parameters[CbcParam::MIRCUTS]->modeVal() == mixedMode);
    mixedGen.setDoPreproc(1); // safer (and better)

    CglFlowCover flowGen;
    flowMode_ = CbcParameters::CGIfMove;
    int &flowMode = flowMode_;
    assert(parameters[CbcParam::FLOWCUTS]->modeVal() == flowMode);

    CglTwomir twomirGen;
    twomirGen.setMaxElements(250);
    twomirMode_ = CbcParameters::CGIfMove;
    int &twomirMode = twomirMode_;
    assert(parameters[CbcParam::TWOMIRCUTS]->modeVal() == twomirMode);
#ifndef DEBUG_MALLOC
    CglLandP landpGen;
    landpGen.parameter().maximumCutLength = 200;
    landpGen.validator().setMinViolation(1.0e-4);
#endif
    landpMode_ = CbcParameters::CGRoot;
    int &landpMode = landpMode_;
    assert(parameters[CbcParam::LANDPCUTS]->modeVal() == landpMode);
    CglResidualCapacity residualCapacityGen;
    residualCapacityGen.setDoPreproc(1); // always preprocess
    residualCapacityMode_ = CbcParameters::CGOff;
    int &residualCapacityMode = residualCapacityMode_;
    assert(parameters[CbcParam::RESIDCAPCUTS]->modeVal() == residualCapacityMode);

    CglZeroHalf zerohalfGen;
    zerohalfGen.setSepGraphSparseThreshold(parameters[CbcParam::ZEROHALFSPARSETHRESH]->intVal());
    zerohalfGen.setRowMaxPairCount(parameters[CbcParam::ZEROHALFROWMAXPAIRCOUNT]->intVal());
    zerohalfGen.setRowMaxFractionalCount(parameters[CbcParam::ZEROHALFROWMAXFRACTIONALCOUNT]->intVal());
    // zerohalfGen.switchOnExpensive();
    // set default action (0=off,1=on,2=root,3=ifmove)
    assert(parameters[CbcParam::ZEROHALFCUTS]->modeVal() == zerohalfMode_);

    // Stored cuts
    // bool storedCuts = false;

    zerohalfMode_ = CbcParameters::CGIfMove;
    int &zerohalfMode = zerohalfMode_;

    useCosts_ = 0;
    int &useCosts = useCosts_;
    // don't use input solution
    useSolution_ = -1;
    int &useSolution = useSolution_;

    // total number of commands read
    numberGoodCommands = 0;
    // Set false if user does anything advanced
    defaultSettings = true;

    // Hidden stuff for barrier
    choleskyType_ = 0;
    gamma_ = 0;
    scaleBarrier_ = 0;
    doKKT_ = 0;
    crossover_ = 2; // do crossover unless quadratic
    biLinearProblem_ = false;
    int &choleskyType = choleskyType_;
    int &gamma = gamma_;
    int &scaleBarrier = scaleBarrier_;
    int &doKKT = doKKT_;
    int &crossover = crossover_;
    bool &biLinearProblem = biLinearProblem_;
    // For names
    lengthName = 0;
    rowNames.clear();
    columnNames.clear();
    // Default strategy stuff
    {
      // try changing tolerance at root
#define MORE_CUTS
#ifdef MORE_CUTS
      gomoryGen.setAwayAtRoot(0.005);
      twomirGen.setAwayAtRoot(0.005);
      twomirGen.setAway(0.01);
      // twomirGen.setMirScale(1,1);
      // twomirGen.setTwomirScale(1,1);
      // twomirGen.setAMax(2);
#else
      gomoryGen.setAwayAtRoot(0.01);
      twomirGen.setAwayAtRoot(0.01);
      twomirGen.setAway(0.01);
#endif
      // TODO: See what's going on with these free-standing parameters
      initialPumpTune_ = 1005043;
      tunePreProcess = 6|512; // hopefully mip-start test now OK);
      probingMode = CbcParameters::CGIfMove;
      parameters[CbcParam::DIVEOPT]->setVal(2);
      // Only apply the strategy default for FPUMPITS if the user hasn't set it
      // (constructor default is 0; 0 here means "not user-set").
      if (parameters[CbcParam::FPUMPITS]->intVal() == 0)
        parameters[CbcParam::FPUMPITS]->setVal(30);
      parameters[CbcParam::FPUMPTUNE]->setVal(1005043);
      // show the value preprocessing uses (tunePreProcess above)
      parameters[CbcParam::PROCESSTUNE]->setVal(6 | 512);
      parameters[CbcParam::PROBINGCUTS]->setVal("ifmove");
      // parameters[iParam]->setVal("forceOnStrong");
      // probingMode = 8;
    }

    interactiveMode = false;
    bool canOpen;

    int status, iValue;
    double dValue;
    std::string prompt = "Cbc: ";

#if CBC_QUIET == 0
    if (parameters.printWelcome()) {
      // Pre-scan the input queue for explicit -log and -utf8 overrides so that
      // e.g. "cbc -log 0 file.mps -solve" suppresses the header even before
      // the command loop processes the -log token.
      int preScannedLogLevel = model_.messageHandler()->logLevel();
      int preScannedUtf8 = -1; // -1 = auto-detect
      int preScannedCompact = -1; // -1 = not set, 0 = false, 1 = true
      for (int i = 0; i + 1 < (int)inputQueue.size(); i++) {
        const std::string &tok = inputQueue[i];
        if (tok == "-log" || tok == "log" || tok == "-loglevel" || tok == "loglevel") {
          try {
            preScannedLogLevel = std::stoi(inputQueue[i + 1]);
          } catch (...) {
          }
        } else if (tok == "-useUTF8" || tok == "useUTF8" || tok == "-utf8" || tok == "utf8") {
          try {
            preScannedUtf8 = std::stoi(inputQueue[i + 1]);
          } catch (...) {
          }
        } else if (tok == "-compactTables" || tok == "compactTables" || tok == "-compact" || tok == "compact") {
          try {
            preScannedCompact = std::stoi(inputQueue[i + 1]) ? 1 : 0;
          } catch (...) {
          }
        }
      }
      if (preScannedUtf8 >= 0) {
        CbcOutput::setUtf8(preScannedUtf8 != 0);
#ifndef CLP_OLD_STYLE
        ClpOutput::setUtf8(preScannedUtf8 != 0);
#endif
      }
      if (preScannedCompact >= 0) {
        CbcOutput::setCompact(preScannedCompact != 0);
#ifndef CLP_OLD_STYLE
        ClpOutput::setCompact(preScannedCompact != 0);
#endif
      }

      if (preScannedLogLevel >= 1) {
        // Build args string from the input queue
        std::string args;
        bool foundStrategy = false;
        for (int i = 0; i < (int)inputQueue.size(); i++) {
          if (inputQueue[i].find("strat") != std::string::npos)
            foundStrategy = true;
          args += " ";
          args += inputQueue[i];
        }
        std::string strategyNote;
        if (!foundStrategy)
          strategyNote = "default strategy 1";
        CbcOutput::printSolverHeader(model_, args, strategyNote);
      }
    }
#endif

    // If no arguments, just go into interactive mode
    if (!inputQueue.size()) {
      // see if AMPL
      if (!info) {
        interactiveMode = true;
        // let's give the sucker a hint
        std::cout
          << "Cbc takes input from arguments ( - switches to stdin)"
          << std::endl
          << "Enter ? for list of commands or help" << std::endl;
      } else {
        numberGoodCommands = 1;
      }
    }

    // The last command, and the size of inputQueue when it started (to see
    // whether it read a value)
    CoinParam *lastCommand = NULL;
    size_t queueSizeAtLastCommand = 0;
    // On the command line, a word without '-' is a file name (-import name)
    // only if it comes first: the next word is the first, the last command
    // was such a file name
    bool firstWord = true;
    bool lastWasImplicitImport = false;
    // AMPL options, a .par file and CBC_ENVIRONMENT follow the rules of the
    // prompt, as in 2.10: commands don't need '-'
    bool dashOptional = (info != NULL);
    // An error on the command line (or in an option file) stops the run, as
    // what would run is probably not what was asked for
    bool commandLineError = false;
    while (1) {
      // A solve that stopped before postprocessing leaves the rows changed by
      // its pre-root steps: put the user's rows back before the next command.
      if (userRowsSolver_)
        restoreUserRows(getClpSolver(model_.solver()));
      if (commandLineError) {
        commandLineError = false;
        if (!interactiveMode) {
          // name the command whose value was refused: printGeneralMessage()
          // says why only at log levels above 0
          if (lastCommand)
            std::cout << "Exiting because of the error in '" << lastCommand->name()
                      << "'" << std::endl;
          else
            std::cout << "Exiting because of the error above" << std::endl;
          runStatus = 1;
          if (statusUserFunction_[0]) {
            writeAmpl(info);
            freeArrays2(info);
            freeArgs(info);
          }
          break;
        }
      }
      // Whether the last command read a value. A word after an action that
      // read none ('-stat=1' is read as '-stat 1') is the next command; if it
      // isn't one, the messages say why it was read. (An empty queue means the
      // next word comes from a new line of input, so it isn't the action's
      // value.)
      const bool previousTookValue = lastCommand
        && inputQueue.size() < queueSizeAtLastCommand;
      CoinParam *actionBefore = (lastCommand
                                  && lastCommand->type() == CoinParam::paramAct
                                  && !inputQueue.empty() && !previousTookValue)
        ? lastCommand
        : NULL;
      lastCommand = NULL;
      const bool afterImplicitImport = lastWasImplicitImport;
      lastWasImplicitImport = false;
      // Reset time
      time1 = CoinCpuTime();
      time1Elapsed = CoinGetTimeOfDay();

      field = CoinParamUtils::getNextField(inputQueue, interactiveMode, prompt);
      const bool isFirstWord = firstWord;
      firstWord = false;
      bool typedWithDash = false;

      // exit if null or similar
      if (!field.length()) {
        if (numberGoodCommands == 1 && goodModel) {
          // we just had file name - do branch and bound
          field = "-solve";
        } else {
          if (!partInputQueue.size())
            break;
          // switch back to original queue
          inputQueue = partInputQueue;
          std::deque< std::string > tempQueue;
          partInputQueue = tempQueue;
          continue;
        }
      }

      // These are some special case we deal with separately
      // (only in non-interactive mode)
      if (!interactiveMode) {
        if (field == "-") {
          std::cout << "Switching to line mode" << std::endl;
          interactiveMode = true;
          while (!inputQueue.empty())
            inputQueue.pop_front();
          field = CoinParamUtils::getNextField(inputQueue, interactiveMode, prompt);
        } else if (field[0] != '-') {
          int matchNdx, shortCount;
          if (dashOptional) {
            // a command: look it up below
          } else if (isFirstWord) {
            // special dispensation - a file name first is taken as -import
            // name, put name back on queue
            inputQueue.push_front(field);
            field = "import";
            lastWasImplicitImport = true;
          } else if (afterImplicitImport && goodModel
            && CoinParamUtils::matchParam(parameters.paramVec(), field,
                 matchNdx, shortCount) == 1
            && matchNdx == CbcParam::BAB) {
            // 'cbc model.mps solve', as in 2.10: the one command still
            // allowed without '-'
            field = "solve";
          } else {
            // no parameter took the word as its value
            reportStrayWord(field, actionBefore, parameters);
            commandLineError = true;
            continue;
          }
        } else {
          typedWithDash = true;
          if (field != "--") {
            // take off leading '-' (or '--' for GNU-style long options)
            field = field.substr(1);
            if (!field.empty() && field[0] == '-')
              field = field.substr(1);
            if (field == "optionfile") {
              if (!inputQueue.empty()) {
                field = CoinParamUtils::getNextField(inputQueue, interactiveMode, prompt);
                partInputQueue = inputQueue;
                if (loadOptionFileIntoQueue(field, inputQueue, partInputQueue)) {
                  continue;
                }
                continue;
              } else if (partInputQueue.size()) {
                inputQueue = partInputQueue;
                continue;
              }
            }
          } else {
            // special dispensation - '--' is '-import stdin': read the model
            // from standard input
            inputQueue.push_front("stdin");
            field = "import";
          }
        }
      }

      // find out if valid command
      // A name that one list matches fully and the other only as a short
      // prefix ('max': Cbc's maximize, Clp's maxFactor and maxIterations)
      // belongs to the first list, so don't look it up in the other one,
      // which would print "Multiple matches".
      bool lookInClp = true, lookInCbc = true;
      if (field.find('?') == std::string::npos) {
        int matchNdx, shortCount;
        int fullClp = CoinParamUtils::matchParam(clpParameters.paramVec(),
          field, matchNdx, shortCount);
        int fullCbc = CoinParamUtils::matchParam(parameters.paramVec(),
          field, matchNdx, shortCount);
        lookInClp = !(fullCbc == 1 && !fullClp);
        lookInCbc = !(fullClp == 1 && !fullCbc);
      }
      // ? would it be better to do Cbc first ?
      int numberClpMatches(0), numberClpShortMatches(0), numberClpQuery(999);
      int clpParamCode = -3; // lookupParam()'s "no match"
      if (lookInClp)
        clpParamCode = CoinParamUtils::lookupParam(field,
          clpParameters.paramVec(),
          &numberClpMatches,
          &numberClpShortMatches,
          &numberClpQuery);
      else
        numberClpQuery = 0;

      int numberCbcMatches(0), numberCbcShortMatches(0), numberCbcQuery(0);
      if (numberClpQuery > 0)
        numberCbcQuery = 999; // so won't complain if no matches
      int cbcParamCode = -3;
      if (lookInCbc)
        cbcParamCode = CoinParamUtils::lookupParam(field,
          parameters.paramVec(),
          &numberCbcMatches,
          &numberCbcShortMatches,
          &numberCbcQuery);

      int numberMatches(numberClpMatches + numberCbcMatches);
      int numberShortMatches(numberClpShortMatches + numberCbcShortMatches);
      int numberQuery(numberClpQuery + numberCbcQuery);

      if (numberQuery > 0 || (numberShortMatches > 0 && !numberMatches)) {
        // a name too short to say which parameter it is
        if (!numberQuery)
          commandLineError = true;
        continue;
      }
      if (!numberMatches) {
        std::string why;
        if (actionBefore && !typedWithDash)
          why = " ('" + actionBefore->name()
            + "' is an action that takes no argument)";
        if (!interactiveMode) {
          std::cout << "Unrecognized parameter - " << field << why
                    << std::endl;
          commandLineError = true;
          continue;
        } else {
          std::cout << "Unrecognized parameter - " << field << why
                    << " - enter valid command or end to exit"
                    << std::endl;
          continue;
        }
      }

      // Do some translation for backwards compatibility
      switch (cbcParamCode) {
      case CbcParam::READMODEL_OLD:
        cbcParamCode = CbcParam::READMODEL;
        break;
      case CbcParam::WRITEGMPLSOL_OLD:
        cbcParamCode = CbcParam::WRITEGMPLSOL;
        break;
      case CbcParam::WRITEMODEL_OLD:
        cbcParamCode = CbcParam::WRITEMODEL;
        break;
      case CbcParam::WRITESOL_OLD:
        cbcParamCode = CbcParam::WRITESOL;
        break;
      case CbcParam::WRITESOLBINARY_OLD:
        cbcParamCode = CbcParam::WRITESOLBINARY;
        break;
      default:
        break;
      }

      CbcParam *cbcParam = parameters[CbcParam::INVALID];
      ClpParam *clpParam = clpParameters[ClpParam::INVALID];

      if (cbcParamCode >= 0) {
        cbcParam = parameters[cbcParamCode];
        clpParamCode = ClpParam::INVALID;
      } else {
        clpParam = clpParameters[clpParamCode];
      }

      // found
      int status;
      numberGoodCommands++;
      lastCommand = cbcParamCode >= 0
        ? static_cast< CoinParam * >(cbcParam)
        : static_cast< CoinParam * >(clpParam);
      queueSizeAtLastCommand = inputQueue.size();
      if (cbcParamCode == CbcParam::BAB && goodModel) {
#if CBC_USE_INITIAL_TIME == 1
        if (model_.useElapsedTime())
          model_.setDblParam(CbcModel::CbcStartSeconds, CoinGetTimeOfDay());
        else
          model_.setDblParam(CbcModel::CbcStartSeconds, CoinCpuTime());
#endif
        // Start the full-solve progress clock on model_, which survives the
        // BAB model being rebuilt from it after the root LP. Starting it on
        // the current babModel_ here loses the origin when that object is
        // replaced, causing pre-search incumbents to be timestamped at zero.
        if (!model_.takeStandaloneProgress())
          model_.startProgressClock();

        biLinearProblem = false;
        // check if any integers
#ifndef CBC_OTHER_SOLVER
        if (info && info->numberSos && doSOS && statusUserFunction_[0]) {
          // SOS
          numberSOS = info->numberSos;
        }
        lpSolver = clpSolver->getModelPtr();
        if (!lpSolver->integerInformation() && !numberSOS && !clpSolver->numberSOS() && !model_.numberObjects() && !clpSolver->numberObjects()) {
          clpParamCode = ClpParam::DUALSIMPLEX;
          cbcParamCode = CbcParam::LASTACTIONPARAM; // acts like dummy
          clpParam = clpParameters[clpParamCode];
#ifdef CBC_MAXIMUM_BOUND
        } else {
          double *lower = lpSolver->columnLower();
          double *upper = lpSolver->columnUpper();
          int numberColumns = lpSolver->numberColumns();
          for (int i = 0; i < numberColumns; i++) {
            lower[i] = std::max(lower[i], -CBC_MAXIMUM_BOUND);
            upper[i] = std::min(upper[i], CBC_MAXIMUM_BOUND);
          }
#endif
        }
#endif
      }
      if (cbcParamCode == CbcParam::GENERALQUERY || cbcParamCode == CbcParam::FULLGENERALQUERY) {
        // TODO This should be made more transparent
        // bool evenHidden = false;
        int commandPrintLevel = parameters[CbcParam::COMMANDPRINTLEVEL]->modeVal();
        if (cbcParamCode == CbcParam::FULLGENERALQUERY) {
          verbose = 1;
          commandPrintLevel = 1;
        }
        printGeneralQueryHelp(verbose, commandPrintLevel, parameters, clpParameters);
        continue;
      }

      if (cbcParam->type() == CoinParam::paramDbl) {
        if ((status = cbcParam->readValue(inputQueue, dValue, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        if (cbcParam->setVal(dValue, &message)) {
          printGeneralWarning(model_, message);
          commandLineError = true;
          continue;
        } else {
          cbcParam->markCoverageTuningOverride();
          if (!message.empty())
            paramChanges_.push_back(message);
        }
        // TODO: These should be moved to the push function
        switch (cbcParamCode) {
        case CbcParam::DJFIX:
          djFix = dValue;
#ifndef CBC_OTHER_SOLVER
          if (goodModel && djFix < 1.0e20) {
            // do some fixing
            clpSolver = getClpSolver(model_.solver());
            clpSolver->initialSolve();
            lpSolver = clpSolver->getModelPtr();
            int numberColumns = lpSolver->numberColumns();
            int i;
            const char *type = lpSolver->integerInformation();
            double *lower = lpSolver->columnLower();
            double *upper = lpSolver->columnUpper();
            double *solution = lpSolver->primalColumnSolution();
            double *dj = lpSolver->dualColumnSolution();
            int numberFixed = 0;
            double dextra4 = parameters[CbcParam::DEXTRA4]->dblVal();
            if (dextra4)
              printf("Multiple for continuous dj fixing is %g\n",
                dextra4);
            for (i = 0; i < numberColumns; i++) {
              double djValue = dj[i];
              if (!type[i])
                djValue *= dextra4;
              if (type[i] || dextra4) {
                double value = solution[i];
                if (value < lower[i] + 1.0e-5 && djValue > djFix) {
                  solution[i] = lower[i];
                  upper[i] = lower[i];
                  numberFixed++;
                } else if (value > upper[i] - 1.0e-5 && djValue < -djFix) {
                  solution[i] = upper[i];
                  lower[i] = upper[i];
                  numberFixed++;
                }
              }
            }
            buffer.str("");
            buffer << numberFixed << " columns fixed" << std::endl;
            printGeneralMessage(model_, buffer.str());
          }
#endif
          break;
        case CbcParam::TIGHTENFACTOR:
          tightenFactor = dValue;
          if (!complicatedInteger)
            defaultSettings = false; // user knows what she is doing
          break;
        case CbcParam::RANKCONFLICT:
          rankConflictWeight = dValue;
          break;
        case CbcParam::RANKCONFLICTPOWERTRUSTED:
          rankConflictPowerTrusted = dValue;
          break;
        case CbcParam::RANKCONFLICTPOWERUNTRUSTED:
          rankConflictPowerUntrusted = dValue;
          break;
        case CbcParam::RANKRANGE:
          rankRangeWeight = dValue;
          break;
        case CbcParam::RANKRANGEPOWERTRUSTED:
          rankRangePowerTrusted = dValue;
          break;
        case CbcParam::RANKRANGEPOWERUNTRUSTED:
          rankRangePowerUntrusted = dValue;
          break;
        case CbcParam::RANKRANGEMAXRANGE:
          rankRangeMax = dValue;
          break;
        case CbcParam::RANKOBJCOEFF:
          rankObjCoeffWeight = dValue;
          break;
        case CbcParam::RANKOBJCOEFFPOWERTRUSTED:
          rankObjCoeffPowerTrusted = dValue;
          break;
        case CbcParam::RANKOBJCOEFFPOWERUNTRUSTED:
          rankObjCoeffPowerUntrusted = dValue;
          break;
        case CbcParam::RANKNONZEROS:
          rankNzWeight = dValue;
          break;
        case CbcParam::RANKNONZEROSPOWERTRUSTED:
          rankNzPowerTrusted = dValue;
          break;
        case CbcParam::RANKNONZEROSPOWERUNTRUSTED:
          rankNzPowerUntrusted = dValue;
          break;
        case CbcParam::RANKCONFLICTMAXPERCBIN:
          rankConflictMaxPercBin = dValue;
          break;
        default:
          break;
        }
      } else if (clpParam->type() == CoinParam::paramDbl) {
        if ((status = clpParam->readValue(inputQueue, dValue, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        // We have a Clp parameter
        if (clpParam->setVal(dValue, &message)) {
          printGeneralMessage(model_, message);
          commandLineError = true;
          continue;
        }
        clpParamsSetByUser_.push_back(clpParamCode);
        if (clpParamCode == ClpParam::PROGRESS) {
          printFrequency = dValue;
        }
      } else if (cbcParam->type() == CoinParam::paramInt) {
        if ((status = cbcParam->readValue(inputQueue, iValue, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        if (cbcParamCode == CbcParam::LPLOGLEVEL) {
          clpSolver->messageHandler()->setLogLevel(iValue); // as well
          clpParameters[ClpParam::LOGLEVEL]->setVal(iValue, &message);
          if (cbcParam->setVal(iValue, &message)) {
            printGeneralWarning(model_, message);
            commandLineError = true;
            continue;
          }
          if (!message.empty())
            paramChanges_.push_back(message);
        } else {
          if (cbcParam->setVal(iValue, &message)) {
            printGeneralWarning(model_, message);
            commandLineError = true;
            continue;
          }
          cbcParam->markCoverageTuningOverride();
          if (!message.empty())
            paramChanges_.push_back(message);
          if (cbcParamCode == CbcParam::USESOLUTION) {
            useSolution = iValue;
          } else if (cbcParamCode == CbcParam::STRONGBRANCHING || cbcParamCode == CbcParam::NUMBERBEFORE) {
            strongChanged = true;
          } else if (cbcParamCode == CbcParam::FPUMPTUNE || cbcParamCode == CbcParam::FPUMPTUNE2 || cbcParamCode == CbcParam::FPUMPITS) {
            pumpChanged = true;
          } else if (cbcParamCode == CbcParam::AGGREGATEMIXED) {
            mixedRoundStrategy = iValue;
          } else if (cbcParamCode == CbcParam::BKPIVOTINGSTRATEGY) {
            bkPivotingStrategy = static_cast< CoinBronKerbosch::PivotingStrategy >(iValue);
          } else if (cbcParamCode == CbcParam::BKMAXCALLS) {
            maxCallsBK = iValue;
          } else if (cbcParamCode == CbcParam::BKCLQEXTMETHOD) {
            bkClqExtMethod = iValue;
          } else if (cbcParamCode == CbcParam::ODDWEXTMETHOD) {
            oddWExtMethod = iValue;
          } else if (cbcParamCode == CbcParam::LOGLEVEL) {
            model_.messageHandler()->setLogLevel(std::abs(iValue));
          } else if (cbcParamCode == CbcParam::USEUTF8) {
            if (iValue >= 0) {
              CbcOutput::setUtf8(iValue != 0);
#ifndef CLP_OLD_STYLE
              ClpOutput::setUtf8(iValue != 0);
#endif
            }
          } else if (cbcParamCode == CbcParam::COMPACTTABLES) {
            CbcOutput::setCompact(iValue != 0);
#ifndef CLP_OLD_STYLE
            ClpOutput::setCompact(iValue != 0);
#endif
          } else if (cbcParamCode == CbcParam::MAXNODES) {
            model_.setIntParam(CbcModel::CbcMaxNumNode, iValue);
          } else if (cbcParamCode == CbcParam::MAXSOLS) {
            model_.setIntParam(CbcModel::CbcMaxNumSol, iValue);
          } else if (cbcParamCode == CbcParam::STRONGBRANCHING) {
            model_.setNumberStrong(iValue);
          } else if (cbcParamCode == CbcParam::PROCESSTUNE) {
            tunePreProcess = iValue;
          } else if (cbcParamCode == CbcParam::PRINTOPTIONS) {
            printOptions = iValue;
          } else if (cbcParamCode == CbcParam::VERBOSE) {
            verbose = iValue;
          } else if (cbcParamCode == CbcParam::EXPERIMENT && iValue < 10000) {
            int addFlags = 0;
            // switch on some later features if >999
            if (iValue > 999) {
              int switchValue = iValue / 1000;
              iValue -= 1000 * switchValue;
              parameters[CbcParam::EXPERIMENT]->setVal(0 /*value*/);
              switch (switchValue) {
              default:
              case 4:
                // hotstart 500, -200 cut passes
                parameters[CbcParam::MAXHOTITS]->setVal(500, &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
                parameters[CbcParam::CUTPASS]->setVal(-200, &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
              case 3:
                // multiple 4
                parameters[CbcParam::MULTIPLEROOTS]->setVal(4, &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
              case 2:
                // rens plus all diving at root
                parameters[CbcParam::DIVEOPT]->setVal(16, &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
                model_.setNumberAnalyzeIterations(-iValue);
                // -tune 7 zero,lagomory,gmi at root - probing on
              case 1:
                tunePreProcess = 7;
                parameters[CbcParam::PROCESSTUNE]->setVal(7, &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
                // message =
                // parameters[CbcParam::MIPOPTIONS,
                // parameters)]->setValWithMessage(1025); if
                // (!noPrinting_&&message)
                //    generalMessageHandler->message(CLP_GENERAL,
                //    generalMessages)
                //  << message << CoinMessageEol;
                parameters[CbcParam::PROBINGCUTS]->setVal("on", &message);
                probingMode = CbcParameters::CGOn;
                printGeneralMessage(model_, message, CBC_GENERAL2);
                parameters[CbcParam::ZEROHALFCUTS]->setVal("root", &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
                parameters[CbcParam::LAGOMORYCUTS]->setVal("root", &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
                GMIMode = CbcParameters::CGRoot;
                parameters[CbcParam::GMICUTS]->setVal("root", &message);
                printGeneralMessage(model_, message, CBC_GENERAL2);
              }
              iValue = 0;
            }
            if (iValue >= 10) {
              addFlags = 1048576 * (iValue / 10);
              iValue = iValue % 10;
              parameters[CbcParam::EXPERIMENT]->setVal(iValue);
            }
#ifndef CBC_EXPERIMENT_JJF
            if (iValue == 1) {
              // just experimental preprocessing and more restarts
              tunePreProcess |= 8192;
              model_.setSpecialOptions(model_.specialOptions() | (512 | 32768));
            }
#else
            experimentValue = iValue; // save
            if (iValue > 0 && iValue < 5) {
              // more restarts
              // >1 go to end in strong branching
              // >2 experimental preprocessing
              // 4 try ranging before strong branching
              model_.setSpecialOptions(model_.specialOptions() | (512 | 32768));
#ifndef CBC_OTHER_SOLVER
              if (iValue > 1) {
                OsiClpSolverInterface *osiclp = getClpSolver(model_.solver());
                osiclp->setSpecialOptions(osiclp->specialOptions() & ~32);
              }
#endif
              if (iValue > 2)
                tunePreProcess |= 8198; // was 8199;
              if (iValue == 4) {
                int more2 = parameters[CbcParam::MOREMOREMIPOPTIONS]->intVal();
                parameters[CbcParam::MOREMOREMIPOPTIONS]->setVal(more2 | 1048576);
              }
              iValue = 1;
            }
#endif
            if (iValue > 1) {
              int values[] = { 24003, 280003, 792003, 24003, 24003 };
              if (iValue >= 2 && iValue <= 3) {
                // swap default diving
                parameters[CbcParam::DIVINGC]->setVal("off");
                parameters[CbcParam::DIVINGP]->setVal("on");
              }
              int extra4 = values[iValue - 1] + addFlags;
              parameters[CbcParam::EXTRA4]->setVal(extra4);
              buffer.str("");
              buffer << "switching on global root cuts for gomory and "
                     << "knapsack" << std::endl;
              // buffer << "using OSL factorization" << std::endl;
              buffer << "extra options - -rens on -extra4 " << extra4
                     << " -passc 1000!" << std::endl;
              printGeneralMessage(model_, buffer.str());
              parameters[CbcParam::PROBINGCUTS]->setVal("forceOnStrong");
              probingMode = CbcParameters::CGForceOnStrong;
              parameters[CbcParam::GOMORYCUTS]->setVal("onGlobal");
              gomoryMode = CbcParameters::CGOnGlobal;
              parameters[CbcParam::KNAPSACKCUTS]->setVal("onGlobal");
              knapsackMode = CbcParameters::CGOnGlobal;
              clpParameters[ClpParam::FACTORIZATION]->setVal("osl");
              // lpSolver->factorization()->forceOtherFactorization(3);
              parameters[CbcParam::MAXHOTITS]->setVal(100);
              parameters[CbcParam::CUTPASS]->setVal(1000);
              parameters[CbcParam::RENS]->setVal("on");
            }
          } else if (cbcParamCode == CbcParam::STRATEGY) {
            if (iValue == 0) {
              gomoryGen.setAwayAtRoot(0.05);
              parameters[CbcParam::DIVEOPT]->setVal(-1);
              parameters[CbcParam::FPUMPITS]->setVal(20);
              parameters[CbcParam::FPUMPTUNE]->setVal(1003);
              initialPumpTune_ = 1003;
              parameters[CbcParam::PROCESSTUNE]->setVal(0);
              tunePreProcess = 0;
              parameters[CbcParam::DIVINGC]->setVal("off");
              parameters[CbcParam::RINS]->setVal("off");
              // but not if cuts off
              if (parameters[CbcParam::CUTSTRATEGY]->modeVal()) {
                parameters[CbcParam::PROBINGCUTS]->setVal("on");
                probingMode = CbcParameters::CGOn;
              } else {
                parameters[CbcParam::PROBINGCUTS]->setVal("off");
                probingMode = CbcParameters::CGOff;
              }
            }
          }
        }
      } else if (clpParam->type() == CoinParam::paramInt) {
        if ((status = clpParam->readValue(inputQueue, iValue, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        if (clpParam->setVal(iValue, &message)) {
          printGeneralWarning(model_, message);
          commandLineError = true;
          continue;
        } else {
          if (!message.empty())
            paramChanges_.push_back(message);
        }
        clpParamsSetByUser_.push_back(clpParamCode);
        if (clpParamCode == ClpParam::PRESOLVEPASS) {
          preSolve = iValue;
        } else if (clpParamCode == ClpParam::IDIOT) {
          doIdiot = iValue;
        } else if (clpParamCode == ClpParam::SPRINT) {
          doSprint = iValue;
        } else if (clpParamCode == ClpParam::OUTPUTFORMAT) {
          outputFormat = iValue;
        } else if (clpParamCode == ClpParam::SLPVALUE) {
          slpValue = iValue;
        } else if (clpParamCode == ClpParam::CPP) {
          cppValue = iValue;
        } else if (clpParamCode == ClpParam::PRESOLVEOPTIONS) {
          presolveOptions = iValue;
        } else if (clpParamCode == ClpParam::PRINTOPTIONS) {
          printOptions = iValue;
        } else if (clpParamCode == ClpParam::SUBSTITUTION) {
          substitution = iValue;
        } else if (clpParamCode == ClpParam::DUALIZE) {
          dualize = clpParameters[ClpParam::DUALIZE]->isAuto() ? 3 : iValue;
        } else if (clpParamCode == ClpParam::PERTVALUE) {
          // Apply PERTVALUE immediately so both CLP-handler and applyLpMethod()
          // paths see the user's setting.  PERTVALUE and PERTURBATION (the mode
          // switch) share the same underlying lpSolver field; PERTVALUE always
          // wins since it is the more specific numeric control.
          lpSolver->setPerturbation(iValue);
        } else if (clpParamCode == ClpParam::MORESPECIALOPTIONS) {
          // As in 2.10, give the option to the LP solver now: the root LP
          // is solved on it. The bits are added to those already set rather
          // than replacing them, since Cbc sets some itself. Bit 1 makes Clp
          // stop as soon as presolve finds the problem infeasible, instead of
          // solving it again without presolve to show why (#381).
          lpSolver->setMoreSpecialOptions(lpSolver->moreSpecialOptions() | iValue);
        }
      } else if (cbcParam->type() == CoinParam::paramKwd) {
        if ((status = cbcParam->readValue(inputQueue, field, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        if (cbcParam->setVal(field, &message)) {
          printGeneralWarning(model_, message);
          commandLineError = true;
          continue;
        }
        if (!message.empty())
          paramChanges_.push_back(message);
        int mode = cbcParam->modeVal();
        // TODO: this should be part of the push method
        switch (cbcParamCode) {
        case CbcParam::DIRECTION:
          if (mode == CbcParameters::OptDirMinimize)
            lpSolver->setOptimizationDirection(1);
          else if (mode == CbcParameters::OptDirMaximize)
            lpSolver->setOptimizationDirection(-1);
          else
            lpSolver->setOptimizationDirection(0);
          break;
        case CbcParam::ERRORSALLOWED:
          allowImportErrors = mode;
          break;
        case CbcParam::INTPRINT:
          printMode = mode;
          break;
          // case CbcParam::CLP_PARAM_NOTUSED_ALGORITHM:
          // algorithm  = mode;
          // defaultSettings=false; // user knows what she is doing
          // abort();
          // break;
        case CbcParam::SOS:
          doSOS = mode;
          break;
        case CbcParam::CLQSTRENGTHENING:
          clqstrMode = field;
          break;
        case CbcParam::USECGRAPH:
          cgraphMode = field;
          break;
        case CbcParam::RANKCONFLICTTYPE:
          rankConflictType = field;
          break;
        case CbcParam::CLIQUECUTS:
          defaultSettings = false; // user knows what she is doing
          cliqueMode = mode;
          oldCliqueMode = cliqueMode;
          break;
        case CbcParam::ODDWHEELCUTS:
          defaultSettings = false; // user knows what she is doing
          oddWheelMode = mode;
          break;
        case CbcParam::IMPLIEDCLIQUECUTS:
          defaultSettings = false; // user knows what she is doing
          break;
        case CbcParam::GOMORYCUTS:
          defaultSettings = false; // user knows what she is doing
          gomoryMode = mode;
          break;
        case CbcParam::PROBINGCUTS:
          defaultSettings = false; // user knows what she is doing
          probingMode = mode;
          break;
        case CbcParam::KNAPSACKCUTS:
          defaultSettings = false; // user knows what she is doing
          knapsackMode = mode;
          break;
        case CbcParam::REDSPLITCUTS:
          defaultSettings = false; // user knows what she is doing
          redsplitMode = mode;
          break;
        case CbcParam::REDSPLIT2CUTS:
          defaultSettings = false; // user knows what she is doing
          redsplit2Mode = mode;
          break;
        case CbcParam::GMICUTS:
          defaultSettings = false; // user knows what she is doing
          GMIMode = mode;
          break;
        case CbcParam::FLOWCUTS:
          defaultSettings = false; // user knows what she is doing
          flowMode = mode;
          break;
        case CbcParam::MIRCUTS:
          defaultSettings = false; // user knows what she is doing
          mixedMode = mode;
          break;
        case CbcParam::TWOMIRCUTS:
          defaultSettings = false; // user knows what she is doing
          twomirMode = mode;
          break;
        case CbcParam::LANDPCUTS:
          defaultSettings = false; // user knows what she is doing
          landpMode = mode;
          break;
        case CbcParam::RESIDCAPCUTS:
          defaultSettings = false; // user knows what she is doing
          residualCapacityMode = mode;
          break;
        case CbcParam::ZEROHALFCUTS:
          defaultSettings = false; // user knows what she is doing
          zerohalfMode = mode;
          break;
        case CbcParam::ROUNDING:
          defaultSettings = false; // user knows what she is doing
          break;
        case CbcParam::FPUMP:
          defaultSettings = false; // user knows what she is doing
          break;
        case CbcParam::RINS:
          break;
        case CbcParam::DINS:
          break;
        case CbcParam::RENS:
          break;
        case CbcParam::FEASIBILITYJUMP:
          break;
        case CbcParam::KERNELPUMP:
          break;
        case CbcParam::CUTSTRATEGY:
          gomoryMode = mode;
          probingMode = mode;
          knapsackMode = mode;
          cliqueMode = mode;
          flowMode = mode;
          mixedMode = mode;
          twomirMode = mode;
          zerohalfMode = mode;
          oddWheelMode = mode;
          parameters[CbcParam::GOMORYCUTS]->setVal(mode);
          parameters[CbcParam::PROBINGCUTS]->setVal(mode);
          parameters[CbcParam::KNAPSACKCUTS]->setVal(mode);
          parameters[CbcParam::CLIQUECUTS]->setVal(mode);
          parameters[CbcParam::FLOWCUTS]->setVal(mode);
          parameters[CbcParam::MIRCUTS]->setVal(mode);
          parameters[CbcParam::TWOMIRCUTS]->setVal(mode);
          parameters[CbcParam::ZEROHALFCUTS]->setVal(mode);
          parameters[CbcParam::ODDWHEELCUTS]->setVal(mode);
          if (!mode) {
            // "off" means all cuts, as in 2.10: also the generators that
            // default to the root (GMI, reduce-and-split 2, lift-and-project)
            // and those the list above leaves out
            redsplitMode = mode;
            redsplit2Mode = mode;
            GMIMode = mode;
            landpMode = mode;
            residualCapacityMode = mode;
            parameters[CbcParam::REDSPLITCUTS]->setVal(mode);
            parameters[CbcParam::REDSPLIT2CUTS]->setVal(mode);
            parameters[CbcParam::GMICUTS]->setVal(mode);
            parameters[CbcParam::LANDPCUTS]->setVal(mode);
            parameters[CbcParam::RESIDCAPCUTS]->setVal(mode);
            parameters[CbcParam::IMPLIEDCLIQUECUTS]->setVal(mode);
            // switch off clique strengthening
            clqstrMode = "off";
            cgraphMode = "off";
          }
          break;
        case CbcParam::HEURISTICSTRATEGY:
          parameters[CbcParam::ROUNDING]->setVal(mode);
          parameters[CbcParam::SPPGRASP]->setVal(mode);
          parameters[CbcParam::GREEDY]->setVal(mode);
          parameters[CbcParam::COMBINE]->setVal(mode);
          // parameters[CbcParam::LOCALTREE,numberParameters_,parameters)]->setVal(mode);
          parameters[CbcParam::FPUMP]->setVal(mode);
          parameters[CbcParam::DIVINGC]->setVal(mode);
          parameters[CbcParam::RINS]->setVal(mode);
          break;
        case CbcParam::GREEDY:
        case CbcParam::DIVINGS:
        case CbcParam::DIVINGC:
        case CbcParam::DIVINGF:
        case CbcParam::DIVINGG:
        case CbcParam::DIVINGL:
        case CbcParam::DIVINGP:
        case CbcParam::DIVINGV:
        case CbcParam::COMBINE:
        case CbcParam::PIVOTANDCOMPLEMENT:
        case CbcParam::PIVOTANDFIX:
        case CbcParam::RANDROUND:
        case CbcParam::LOCALTREE:
        case CbcParam::NAIVE:
        case CbcParam::CPX:
          defaultSettings = false; // user knows what she is doing
          break;
        case CbcParam::BRANCHPRIORITY:
          useCosts = mode;
          break;
        case CbcParam::NODESTRATEGY:
          nodeStrategy = mode;
          break;
        case CbcParam::PREPROCESS:
          preProcess = mode;
          break;
        case CbcParam::TIMEMODE:
          model_.setUseElapsedTime(mode != 0);
          break;
        default:
          // abort();
          break;
        }
      } else if (clpParam->type() == CoinParam::paramKwd) {
        if ((status = clpParam->readValue(inputQueue, field, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        if (clpParam->setVal(field, &message)) {
          printGeneralMessage(model_, message);
          commandLineError = true;
          continue;
        }
        int mode = clpParam->kwdToMode(field);
        // for now hard wired
        switch (clpParamCode) {
        case ClpParam::DUALPIVOT:
          if (mode == 0) {
            ClpDualRowSteepest steep(3);
            lpSolver->setDualRowPivotAlgorithm(steep);
          } else if (mode == 1) {
            ClpDualRowDantzig dantzig;
            // ClpDualRowSteepest dantzig(5);
            lpSolver->setDualRowPivotAlgorithm(dantzig);
          } else if (mode == 2) {
            // partial steep
            ClpDualRowSteepest steep(2);
            lpSolver->setDualRowPivotAlgorithm(steep);
          } else if (mode == 3) {
            ClpDualRowSteepest steep;
            lpSolver->setDualRowPivotAlgorithm(steep);
          } else if (mode == 4) {
            // Positive edge steepest
            ClpPEDualRowSteepest p(fabs(clpParameters[ClpParam::PSI]->dblVal()));
            lpSolver->setDualRowPivotAlgorithm(p);
          } else if (mode == 5) {
            // Positive edge Dantzig
            ClpPEDualRowDantzig p(fabs(clpParameters[ClpParam::PSI]->dblVal()));
            lpSolver->setDualRowPivotAlgorithm(p);
          }
          break;
        case ClpParam::PRIMALPIVOT:
          if (mode == 0) {
            ClpPrimalColumnSteepest steep(3);
            lpSolver->setPrimalColumnPivotAlgorithm(steep);
          } else if (mode == 1) {
            ClpPrimalColumnSteepest steep(0);
            lpSolver->setPrimalColumnPivotAlgorithm(steep);
          } else if (mode == 2) {
            ClpPrimalColumnDantzig dantzig;
            lpSolver->setPrimalColumnPivotAlgorithm(dantzig);
          } else if (mode == 3) {
            ClpPrimalColumnSteepest steep(4);
            lpSolver->setPrimalColumnPivotAlgorithm(steep);
          } else if (mode == 4) {
            ClpPrimalColumnSteepest steep(1);
            lpSolver->setPrimalColumnPivotAlgorithm(steep);
          } else if (mode == 5) {
            ClpPrimalColumnSteepest steep(2);
            lpSolver->setPrimalColumnPivotAlgorithm(steep);
          } else if (mode == 6) {
            ClpPrimalColumnSteepest steep(10);
            lpSolver->setPrimalColumnPivotAlgorithm(steep);
          } else if (mode == 7) {
            // Positive edge steepest
            ClpPEPrimalColumnSteepest p(fabs(clpParameters[ClpParam::PSI]->dblVal()));
            lpSolver->setPrimalColumnPivotAlgorithm(p);
          } else if (mode == 8) {
            // Positive edge Dantzig
            ClpPEPrimalColumnDantzig p(fabs(clpParameters[ClpParam::PSI]->dblVal()));
            lpSolver->setPrimalColumnPivotAlgorithm(p);
          }
          break;
        case ClpParam::SCALING:
          lpSolver->scaling(mode);
          solver->setHintParam(OsiDoScale, mode != 0, OsiHintTry);
          doScaling = mode;
          break;
        case ClpParam::AUTOSCALE:
          lpSolver->setAutomaticScaling(mode != 0);
          break;
        case ClpParam::SPARSEFACTOR:
          lpSolver->setSparseFactorization((1 - mode) != 0);
          break;
        case ClpParam::BIASLU:
          lpSolver->factorization()->setBiasLU(mode);
          break;
        case ClpParam::PERTURBATION:
          if (mode == 1) {
            if (lpSolver->perturbation() == 100)
              lpSolver->setPerturbation(50);
          } else {
            lpSolver->setPerturbation(100);
          }
          // Sync PERTVALUE so that applyLpMethod() always uses the correct value
          // regardless of whether the user changed perturbation via -perturbation
          // (mode switch) or via -pertValue (numeric control).
          clpParameters[ClpParam::PERTVALUE]->setVal(lpSolver->perturbation());
          break;
        case ClpParam::KEEPNAMES:
          keepImportNames = mode;
          break;
        case ClpParam::PRESOLVE:
          if (mode == 0)
            preSolve = 5;
          else if (mode == 1)
            preSolve = 0;
          else if (mode == 2)
            preSolve = 10;
          else
            preSolveFile = true;
          break;
        case ClpParam::PFI:
          lpSolver->factorization()->setForrestTomlin(mode == 0);
          break;
        case ClpParam::FACTORIZATION:
          lpSolver->factorization()->forceOtherFactorization(mode);
          break;
        case ClpParam::CRASH:
          doCrash = mode;
          break;
        case ClpParam::VECTOR:
          doVector = mode;
          break;
        case ClpParam::MESSAGES:
          lpSolver->messageHandler()->setPrefix(false);
          break;
        case ClpParam::CHOLESKY:
          choleskyType = mode;
          break;
        case ClpParam::GAMMA:
          gamma = mode;
          break;
        case ClpParam::BARRIERSCALE:
          scaleBarrier = mode;
          break;
        case ClpParam::KKT:
          doKKT = mode;
          break;
        case ClpParam::CROSSOVER:
          crossover = mode;
          break;
        default:
          // abort();
          break;
        }
      } else if (cbcParam->type() == CoinParam::paramDir) {
        if ((status = cbcParam->readValue(inputQueue, field, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        if (cbcParam->setVal(field, &message)) {
          printGeneralMessage(model_, message);
          commandLineError = true;
          continue;
        }
      } else if (cbcParam->type() == CoinParam::paramFile) {
        if ((status = cbcParam->readValue(inputQueue, field, &message))) {
          printGeneralMessage(model_, message);
          if (status == 1)
            commandLineError = true;
          continue;
        }
        if (cbcParam->setVal(field, &message)) {
          printGeneralMessage(model_, message);
          commandLineError = true;
          continue;
        }
        // In 2.10, csvStatistics wrote the statistics itself ("cbc model.mps
        // -solve -csv stats.csv"). It still does once a solve has finished;
        // before that it only sets the file for a later writeStatistics.
        if (cbcParamCode == CbcParam::CSVSTATSFILE && statistics.hasResult()) {
          fileName = cbcParam->fileName();
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName());
          if (!statistics.writeCsv(parameters, fileName, saveInputQueue)) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
          }
        }
      } else {
        // action
        if (cbcParamCode == CbcParam::EXIT || cbcParamCode == CbcParam::STOP || cbcParamCode == CbcParam::QUIT || cbcParamCode == CbcParam::END) {
          if (statusUserFunction_[0]) {
            if (info && (info->numberIntegers || info->numberBinary)) {
              // integer
            } else {
              // linear
            }
            writeAmpl(info);
            freeArrays2(info);
            freeArgs(info);
          }
          break; // stop all
        }

        switch (clpParamCode) {
        case ClpParam::DUALSIMPLEX:
        case ClpParam::PRIMALSIMPLEX:
        case ClpParam::BARRIER: {
          // Solve the LP relaxation with a forced method, via
          // runSolveContinuous()/applyLpMethod() — this used to keep its own
          // copy of the option-setting/progress-handler/status-mapping
          // sequence now shared with SOLVECONTINUOUS.
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          // Say not in integer
          integerStatus = -1;
          int forcedMethod = (clpParamCode == ClpParam::DUALSIMPLEX)
            ? static_cast< int >(CbcParameters::LPDual)
            : (clpParamCode == ClpParam::PRIMALSIMPLEX)
            ? static_cast< int >(CbcParameters::LPPrimal)
            : static_cast< int >(CbcParameters::LPBarrier);
          int dsReturnCode = 0;
          if (runSolveContinuous(forcedMethod, callBack, info, dsReturnCode) == 3)
            return dsReturnCode;
        } break;
        case ClpParam::TIGHTEN: {
          if (!goodModel) {
            printGeneralMessage(model_, "** Current model not valid\n");
            continue;
          }
          int numberInfeasibilities = lpSolver->tightenPrimalBounds();
          if (numberInfeasibilities) {
            printGeneralMessage(model_,
              "** Analysis indicates model infeasible");
          }
        } break;
        case ClpParam::PLUSMINUS: {
          if (goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          ClpMatrixBase *saveMatrix = lpSolver->clpMatrix();
          ClpPackedMatrix *clpMatrix = dynamic_cast< ClpPackedMatrix * >(saveMatrix);
          if (clpMatrix) {
            ClpPlusMinusOneMatrix *newMatrix = new ClpPlusMinusOneMatrix(*(clpMatrix->matrix()));
            if (newMatrix->getIndices()) {
              lpSolver->replaceMatrix(newMatrix);
              delete saveMatrix;
              printGeneralMessage(model_,
                "Matrix converted to +- one matrix");
            } else {
              printGeneralMessage(model_,
                "Matrix can not be converted to +- 1 matrix");
            }
          } else {
            printGeneralMessage(model_, "Matrix not a ClpPackedMatrix");
          }
        } break;
        case ClpParam::OUTDUPROWS:
          dominatedCuts = true;
#ifdef JJF_ZERO
          if (goodModel) {
            int numberRows = clpSolver->getNumRows();
            // int nOut = outDupRow(clpSolver);
            CglDuplicateRow dupcuts(clpSolver);
            storedCuts = dupcuts.outDuplicates(clpSolver) != 0;
            int nOut = numberRows - clpSolver->getNumRows();
            if (nOut) {
              buffer.str("");
              buffer << nOut << " rows eliminated";
              printGeneralMessage(model_, buffer.str());
            }
          } else {
            printGeneralMessage(model_, "** Current model not valid\n");
          }
#endif
          break;
        case ClpParam::NETWORK: {
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          ClpMatrixBase *saveMatrix = lpSolver->clpMatrix();
          ClpPackedMatrix *clpMatrix = dynamic_cast< ClpPackedMatrix * >(saveMatrix);
          if (clpMatrix) {
            ClpNetworkMatrix *newMatrix = new ClpNetworkMatrix(*(clpMatrix->matrix()));
            if (newMatrix->getIndices()) {
              lpSolver->replaceMatrix(newMatrix);
              delete saveMatrix;
              printGeneralMessage(model_,
                "Matrix converted to network matrix");
            } else {
              printGeneralMessage(model_,
                "Matrix can not be converted to network matrix");
            }
          } else {
            printGeneralMessage(model_, "Matrix not a ClpPackedMatrix");
          }
        } break;
        case ClpParam::BASISIN: {
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          clpParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName(),
            &canOpen);
          if (!canOpen) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
          if (fileName == "") {
            fileName = clpParameters[ClpParam::BASISFILE]->fileName();
          } else {
            clpParameters[ClpParam::BASISFILE]->setFileName(fileName);
          }
#ifndef CBC_OTHER_SOLVER
          int values = lpSolver->readBasis(fileName.c_str());
          if (values == 0)
            basisHasValues = -1;
          else
            basisHasValues = 1;
          assert(lpSolver == clpSolver->getModelPtr());
          clpSolver->setWarmStart(NULL);
#endif
        } break;
        case ClpParam::BASISOUT: {
          if (!goodModel) {
            printGeneralMessage(model_, "** Current model not valid\n");
            continue;
          }
          clpParam->readValue(inputQueue, fileName, &message);
          // An output file: don't ask whether it can be read (it usually
          // doesn't exist yet), as the other write commands don't.
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName());
          if (fileName == "") {
            fileName = clpParameters[ClpParam::BASISFILE]->fileName();
          } else {
            clpParameters[ClpParam::BASISFILE]->setFileName(fileName);
          }
          ClpSimplex *model2 = lpSolver;
          if (model2->writeBasis(fileName.c_str(), outputFormat > 1,
                outputFormat - 2)) {
            buffer.str("");
            buffer << "Unable to write basis file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
          }
          time2 = CoinCpuTime();
          totalTime += time2 - time1;
          time1 = time2;
        } break;
        case ClpParam::ALLSLACK:
          lpSolver->allSlackBasis(true);
          break;
        case ClpParam::NETLIB_DUAL:
        case ClpParam::NETLIB_EITHER:
        case ClpParam::NETLIB_BARRIER:
        case ClpParam::NETLIB_PRIMAL:
        case ClpParam::NETLIB_TUNE: {
          printf("unit test is now only from clp - does same thing\n");
          // return(22);
        } break;
        case ClpParam::FAKEBOUND: {
          if (!goodModel) {
            continue;
          }
          // get bound
          if ((status = clpParam->readValue(inputQueue, dValue, &message))) {
            std::cout << "Must enter value for " << clpParam->name()
                      << std::endl;
            commandLineError = true;
            continue;
          }
          buffer.str("");
          buffer << "Setting " << clpParam->name() << " to DEBUG " << dValue
                 << std::endl;
          printGeneralMessage(model_, buffer.str());
          int iRow;
          int numberRows = lpSolver->numberRows();
          double *rowLower = lpSolver->rowLower();
          double *rowUpper = lpSolver->rowUpper();
          for (iRow = 0; iRow < numberRows; iRow++) {
            // leave free ones for now
            if (rowLower[iRow] > -1.0e20 || rowUpper[iRow] < 1.0e20) {
              rowLower[iRow] = std::max(rowLower[iRow], -dValue);
              rowUpper[iRow] = std::min(rowUpper[iRow], dValue);
            }
          }
          int iColumn;
          int numberColumns = lpSolver->numberColumns();
          double *columnLower = lpSolver->columnLower();
          double *columnUpper = lpSolver->columnUpper();
          for (iColumn = 0; iColumn < numberColumns; iColumn++) {
            // leave free ones for now
            if (columnLower[iColumn] > -1.0e20 || columnUpper[iColumn] < 1.0e20) {
              columnLower[iColumn] = std::max(columnLower[iColumn], -dValue);
              columnUpper[iColumn] = std::min(columnUpper[iColumn], dValue);
            }
          }
        } break;
        case ClpParam::REALLY_SCALE:
          if (goodModel) {
            ClpSimplex newModel(*lpSolver, lpSolver->scalingFlag());
            printf("model really really scaled\n");
            *lpSolver = newModel;
          }
          break;
        case ClpParam::USERCLP:
#ifdef USER_HAS_FAKE_CLP
          // Replace the sample code by whatever you want
          if (goodModel) {
            // Way of using an existing piece of code
            OsiClpSolverInterface *clpSolver = getClpSolver(model_.solver());
            ClpSimplex *lpSolver = clpSolver->getModelPtr();
            // Propagate remaining time to LP solver, honouring time mode.
            applyClpTimeLimit(model_, lpSolver);
            int extra1 = parameters[CbcParam::EXTRA1]->intVal();
            fakeMain2(*lpSolver, *clpSolver, extra1);
            lpSolver = clpSolver->getModelPtr();
            clearClpTimeLimits(lpSolver);
            // My actual usage has objective only in clpSolver
            // double objectiveValue=clpSolver->getObjValue();
            // int iStat = lpSolver->status();
            // int iStat2 = lpSolver->secondaryStatus();
          }
#endif
          break;
        case ClpParam::PARAMETRICS: {
          if (!goodModel) {
            printGeneralMessage(model_, "** Current model not valid\n");
          }
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName(),
            &canOpen);
          if (!canOpen) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
          if (fileName == "") {
            fileName = parameters[CbcParam::EXPORTFILE]->fileName();
          } else {
            parameters[CbcParam::EXPORTFILE]->setFileName(fileName);
          }
          static_cast< ClpSimplexOther * >(lpSolver)->parametrics(
            fileName.c_str());
          time2 = CoinCpuTime();
          totalTime += time2 - time1;
          time1 = time2;
        } break;
        case ClpParam::GUESS:
          if (goodModel && model_.solver()) {
            OsiClpSolverInterface *clpSolver = getClpSolver(model_.solver());
            assert(clpSolver);
            lpSolver = clpSolver->getModelPtr();
            assert(lpSolver);
            ClpSimplexOther *model2 = static_cast< ClpSimplexOther * >(lpSolver);
            // This is an ugly hack to make this compile, but we'll be getting rid of
            // this soon anyway.
            std::string input = model2->guess(0);
            if (input != "") {
              while (!inputQueue.empty()) {
                inputQueue.pop_front();
              }
              std::istringstream inputStream(input);
              CoinParamUtils::readFromStream(inputQueue, inputStream);
            } else {
              printGeneralWarning(model,
                "** Guess unable to generate commands\n");
            }
          } else {
            printGeneralWarning(model, "** Guess needs a valid model\n");
          }
          break;
        default:
          // abort();
          break;
        }

        switch (cbcParamCode) {
        case CbcParam::SOLVECONTINUOUS: {
          // Solve the LP relaxation via runSolveContinuous()/applyLpMethod(),
          // which applies model-level LP settings, LP racing, and the full
          // configured ClpSolve solve using the same state as -solve (BAB).
          // CBC MIP strengthening is skipped unless -rowReductions force
          // explicitly requests the modified root LP.
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          printParamChanges();
          integerStatus = -1;
          int scReturnCode = 0;
          if (runSolveContinuous(-1, callBack, info, scReturnCode) == 3)
            return scReturnCode;
          continue;
        }
        case CbcParam::STATISTICS: {
          if (!goodModel) {
            printGeneralMessage(model_, "** Current model not valid\n");
            continue;
          }
          // If presolve on look at presolved
          bool deleteModel2 = false;
          ClpSimplex *model2 = lpSolver;
          if (preSolve) {
            ClpPresolve pinfo;
            int presolveOptions2 = presolveOptions & ~0x40000000;
            if ((presolveOptions2 & 0xffff) != 0)
              pinfo.setPresolveActions(presolveOptions2);
            pinfo.setSubstitution(substitution);
            if ((printOptions & 1) != 0)
              pinfo.statistics();
            double presolveTolerance = clpParameters[ClpParam::PRESOLVETOLERANCE]->dblVal();
            model2 = pinfo.presolvedModel(*lpSolver, presolveTolerance,
              true, preSolve);
            if (model2) {
              printf("Statistics for presolved model\n");
              deleteModel2 = true;
            } else {
              printf("Presolved model looks infeasible - will use "
                     "unpresolved\n");
              model2 = lpSolver;
            }
          } else {
            printf("Statistics for unpresolved model\n");
            model2 = lpSolver;
          }
          clpStatistics(lpSolver, model2);
          if (deleteModel2)
            delete model2;
        } break;
        case CbcParam::BAB: {
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            break;
          }
          startSolveFromUserModel();
          const bool skipStandaloneSpp = standaloneSppAttempted_ && model_.bestSolution();
          standaloneSppAttempted_ = false;
          // The last solve's CglPreProcess holds its cut generators (preprocess()
          // adds new ones each time) and its models. Its CglProbing, sized for that
          // solve's model, would write past its arrays on a larger one.
          process.reset(new CglPreProcess);
          printParamChanges();
#ifdef CBC_CLUMSY_CODING
          parameters.setModel(&model_);
          parameters.setGoodModel(true);
          parameters.synchronizeModel();
#endif
#ifndef CBC_OTHER_SOLVER
          // synchronizeModel() gives the Clp values to the model it was set
          // up with, not to the solver read since, so hand an explicit
          // maxFactor / dualBound, and the Clp values given on the command
          // line, to the solver branch and bound clones
          if (OsiClpSolverInterface *babClp = getClpSolver(model_.solver())) {
            ClpSimplex *babLp = babClp->getModelPtr();
            if (!clpParameters[ClpParam::MAXFACTOR]->isAuto())
              babLp->setExactFactorizationFrequency(
                clpParameters[ClpParam::MAXFACTOR]->intVal());
            if (!clpParameters[ClpParam::DUALBOUND]->isAuto())
              babLp->setExactDualBound(
                clpParameters[ClpParam::DUALBOUND]->dblVal());
            // Not maxIterations or lpSeconds: a node LP stopped by either is
            // read as the whole search running out. Not the special option
            // masks either: they replace bits the code itself sets.
            for (int code : clpParamsSetByUser_) {
              switch (code) {
              case ClpParam::DUALTOLERANCE:
                babLp->setDualTolerance(clpParameters[code]->dblVal());
                break;
              case ClpParam::PRIMALTOLERANCE:
                babLp->setPrimalTolerance(clpParameters[code]->dblVal());
                break;
              case ClpParam::ZEROTOLERANCE:
                babLp->setSmallElementValue(clpParameters[code]->dblVal());
                break;
              case ClpParam::PRIMALWEIGHT:
                babLp->setInfeasibilityCost(clpParameters[code]->dblVal());
                break;
              case ClpParam::OBJSCALE:
                babLp->setObjectiveScale(clpParameters[code]->dblVal());
                break;
              case ClpParam::RHSSCALE:
                babLp->setRhsScale(clpParameters[code]->dblVal());
                break;
              case ClpParam::RANDOMSEED:
                // branchAndBound() seeds the solver itself, so give it this
                // seed instead of 1234567
                babLp->setRandomSeed(clpParameters[code]->intVal());
                model_.setSolverRandomSeed(clpParameters[code]->intVal());
                break;
              default:
                break;
              }
            }
          }
#endif
          int logLevel = parameters[CbcParam::LPLOGLEVEL]->intVal();
          int cbcLogLevel = parameters[CbcParam::LOGLEVEL]->intVal();
          int truncateColumns = COIN_INT_MAX;
          int truncateRows = -1;
          bool redoSOS = false;
          double *truncatedRhsLower = NULL;
          double *truncatedRhsUpper = NULL;
          int *newPriorities = NULL;
          int returnCode = 0;
          {
            // The pre-root steps change the rows of model_'s solver, the
            // user's model, in place. Keep a copy, to put the user's rows
            // back once the solve is over (restoreUserRows()) and to check
            // the solution against (postprocess()).
            delete userRowsSolver_;
            userRowsSolver_ = nullptr;
            OsiClpSolverInterface *userSolver = getClpSolver(model_.solver());
            if (userSolver && parameters_[CbcParam::PREROOTLPSTRENGTHENING]->modeVal())
              userRowsSolver_ = dynamic_cast< OsiClpSolverInterface * >(userSolver->clone());
            int rc = babPreRootLPStrenghtening(logLevel, cbcLogLevel);
            if (userRowsSolver_) {
              // Keep the copy only if a row changed (bounds may change too,
              // but only by tightening, which no solution can violate).
              bool rowsChanged = userRowsSolver_->getNumRows() != userSolver->getNumRows();
              const int numberRows = userSolver->getNumRows();
              for (int i = 0; i < numberRows && !rowsChanged; i++)
                rowsChanged = userRowsSolver_->getRowLower()[i] != userSolver->getRowLower()[i]
                  || userRowsSolver_->getRowUpper()[i] != userSolver->getRowUpper()[i];
              if (!rowsChanged)
                rowsChanged = !userRowsSolver_->getMatrixByCol()->isEquivalent(
                  *userSolver->getMatrixByCol());
              if (!rowsChanged) {
                delete userRowsSolver_;
                userRowsSolver_ = nullptr;
              }
            }
            if (rc == 2) {
              restoreUserRows(userSolver);
              continue;
            }
          }
          {
            bool nativePreLp = false;
            if (parameters[CbcParam::SPPGRASPNATIVEPRELP]->modeVal()) {
              std::string reason;
              if (skipStandaloneSpp)
                reason = "standalone SppGrasp already ran";
              else if (numberSOS || (callBack && callBack != dummyCallback) || info)
                reason = "SOS, custom solver callback or AMPL model";
              else if (!mipStart.empty() || !mipStartBefore.empty()
                || !model_.getMIPStart().empty() || model_.hotstartSolution())
                reason = "pending MIP start or hot start";
              else
                nativePreLp = cbcNativePreLp(model_, babModel_, parameters, reason);
              if (!nativePreLp && cbcLogLevel > 1 && !parameters.noPrinting())
                printGeneralMessage(model_, "SppGrasp native pre-LP: skipped: " + reason);
            }
            int rc = babSetupAndRootLp(logLevel, cbcLogLevel,
              clpSolver, lpSolver, storedAmpl, coinModel, statistics,
              returnCode, callBack);
            if (rc == 1) {
              if (nativePreLp && model_.bestSolution()) {
                statistics.obj = model_.getObjValue();
                if (model_.status() == 1 || model_.status() == 2) {
                  // B&B did not run, so transfer the saved integer vector here.
                  integerStatus_ = 3;
                  model_.solver()->setColSolution(model_.bestSolution());
                }
              }
              model_.setProgressCsv(parameters[CbcParam::PROGRESSCSVFILE]->fileName(),
                parameters[CbcParam::PROGRESSMINCHANGE]->dblVal(),
                parameters[CbcParam::PROGRESSINTERVAL]->dblVal());
              model_.finishPreSearchProgress();
              break;
            }
            if (rc == 2)
              continue;
            if (rc == 3)
              return returnCode;
          }
          int numberOriginalColumns = 0;
          bool integersOK = true;
          RankerConfig rankerConfig;
          rankerConfig.rankConflictWeight = rankConflictWeight;
          rankerConfig.rankConflictType = rankConflictType;
          rankerConfig.rankConflictPowerTrusted = rankConflictPowerTrusted;
          rankerConfig.rankConflictPowerUntrusted = rankConflictPowerUntrusted;
          rankerConfig.rankRangeWeight = rankRangeWeight;
          rankerConfig.rankRangePowerTrusted = rankRangePowerTrusted;
          rankerConfig.rankRangePowerUntrusted = rankRangePowerUntrusted;
          rankerConfig.rankRangeMax = rankRangeMax;
          rankerConfig.rankNzWeight = rankNzWeight;
          rankerConfig.rankNzPowerTrusted = rankNzPowerTrusted;
          rankerConfig.rankNzPowerUntrusted = rankNzPowerUntrusted;
          rankerConfig.rankObjCoeffWeight = rankObjCoeffWeight;
          rankerConfig.rankObjCoeffPowerTrusted = rankObjCoeffPowerTrusted;
          rankerConfig.rankObjCoeffPowerUntrusted = rankObjCoeffPowerUntrusted;
          rankerConfig.rankConflictMaxPercBin = rankConflictMaxPercBin;
          {
            int rc = babConfigureBabModel(logLevel, clpSolver,
              lpSolver, storedAmpl, time1, time2, totalTime, rankerConfig,
              numberOriginalColumns);
            if (rc == 1)
              break;
          }
          if (mipStartBefore.size()) {
            // make sure model knows min/max
            babModel_->setObjSense(babModel_->solver()->getObjSense());
            model_.setObjSense(model_.solver()->getObjSense());
            CbcModel tempModel = *babModel_;
            assert(babModel_->getNumCols() == model_.getNumCols());
            std::vector< std::string > colNames;
            for (int i = 0; (i < model_.solver()->getNumCols()); ++i)
              colNames.push_back(model_.solver()->getColName(i));
            std::vector< double > x(model_.getNumCols(), 0.0);
            double obj;
            int status = CbcMipStart::computeCompleteSolution(
              &tempModel, tempModel.solver(), colNames, mipStartBefore,
              &x[0], obj, 0, tempModel.messageHandler(),
              tempModel.messagesPointer(), parameters.getMipStartFixMode());
            // set cutoff ( a trifle high)
            if (!status) {
              double newCutoff = babModel_->getCutoff();
              babModel_->setBestSolution(&x[0], static_cast< int >(x.size()),
                obj, false);
              double obj2;
              if (babModel_->getObjSense() != -1.0) {
                newCutoff = std::min(newCutoff, obj + 1.0e-4);
                obj2 = obj;
              } else {
                obj2 = -obj;
                newCutoff = std::min(newCutoff, obj2 + 1.0e-4);
              }
              babModel_->setCutoff(newCutoff);
              babModel_->setMinimizationObjValue(obj2);
              babModel_->setSolutionCount(1);
              model_.setBestSolution(&x[0], static_cast< int >(x.size()), obj,
                false);
              model_.setCutoff(newCutoff);
              model_.setMinimizationObjValue(obj2);
              model_.setSolutionCount(1);
              babModel_->recordPreSearchIncumbent(obj, "mipstart", true);
            }
          }
          babRunSppGraspOriginal(skipStandaloneSpp);
          // Do heuristics if asked for
          // HEURSTART
          // Do heuristics if asked for
          if (parameters[CbcParam::DOHEURISTIC]->modeVal()) {
#if CBC_USE_INITIAL_TIME == 1
            if (model_.useElapsedTime())
              model_.setDblParam(CbcModel::CbcStartSeconds,
                CoinGetTimeOfDay());
            else
              model_.setDblParam(CbcModel::CbcStartSeconds, CoinCpuTime());
#endif
            int vubMode = parameters[CbcParam::VUBTRY]->intVal();
            if (vubMode != -1) {
              // look at vubs
              // extra1 is number of ints to leave free
              // Just ones which affect >= extra3
              int extra3 = parameters[CbcParam::EXTRA3]->intVal();
              /* 2 is cost above which to fix if feasible
                 3 is fraction of integer variables fixed if
                 relaxing (0.97) 4 is fraction of all variables fixed if
                 relaxing (0.0)
              */
              double dextra[6];
              int extra[5];
              extra[1] = parameters[CbcParam::EXTRA1]->intVal();
              int exp1 = parameters[CbcParam::EXPERIMENT]->intVal();
              if (exp1 == 4 && extra[1] == -1)
                extra[1] = 999998;
              dextra[1] = parameters[CbcParam::FAKEINCREMENT]->dblVal();
              dextra[2] = parameters[CbcParam::FAKECUTOFF]->dblVal();
              dextra[3] = parameters[CbcParam::DEXTRA3]->dblVal();
              dextra[4] = parameters[CbcParam::DEXTRA4]->dblVal();
              dextra[5] = parameters[CbcParam::DEXTRA5]->dblVal();
              if (!dextra[3])
                dextra[3] = 0.97;
              // OsiClpSolverInterface * newSolver =
              fixVubs(model_, extra3, vubMode, generalMessageHandler,
                debugValues, dextra, extra);
              // assert (!newSolver);
            }
            // Actually do heuristics
            // may need to flip objective
            bool needFlip = model_.solver()->getObjSense() < 0.0;
            if (needFlip)
              model_.flipModel();
            // if we do then - fix priorities in
            // clonebutmodel_.convertToDynamic();
            bool objectsExist = model_.objects() != NULL;
            if (!objectsExist) {
              model_.findIntegers(false);
              model_.convertToDynamic();
            }
            // set priorities etc
            if (priorities) {
              OsiObject **objects = model_.objects();
              int numberObjects = model_.numberObjects();
              for (int iObj = 0; iObj < numberObjects; iObj++) {
                CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(objects[iObj]);
                if (!obj)
                  continue;
                int iColumn = obj->columnNumber();
                if (branchDirection) {
                  obj->setPreferredWay(branchDirection[iColumn]);
                }
                if (priorities) {
                  int iPriority = priorities[iColumn];
                  if (iPriority > 0)
                    obj->setPriority(iPriority);
                }
                if (pseudoUp && pseudoUp[iColumn]) {
                  CbcSimpleIntegerPseudoCost *obj1a = dynamic_cast< CbcSimpleIntegerPseudoCost * >(
                    objects[iObj]);
                  assert(obj1a);
                  if (pseudoDown[iColumn] > 0.0)
                    obj1a->setDownPseudoCost(pseudoDown[iColumn]);
                  if (pseudoUp[iColumn] > 0.0)
                    obj1a->setUpPseudoCost(pseudoUp[iColumn]);
                }
              }
            }
            configureHeuristics(&model_, 2);
            if (!objectsExist) {
              model_.deleteObjects(false);
            }
            if (needFlip)
              model_.flipModel();
            if (model_.bestSolution()) {
              model_.setProblemStatus(1);
              model_.setSecondaryStatus(6);
              if (statusUserFunction_[0] && info) {
                double value = model_.getObjValue();
                char buf[300];
                int pos = 0;
                pos += sprintf(buf + pos, "feasible,");
                info->problemStatus = 0;
                info->objValue = value;
                pos += sprintf(buf + pos, " objective %.*g", ampl_obj_prec(),
                  value);
                sprintf(buf + pos, "\n0 iterations");
                free(info->primalSolution);
                int numberColumns = lpSolver->numberColumns();
                info->primalSolution = reinterpret_cast< double * >(
                  malloc(numberColumns * sizeof(double)));
                CoinCopyN(model_.bestSolution(), numberColumns,
                  info->primalSolution);
                int numberRows = lpSolver->numberRows();
                free(info->dualSolution);
                info->dualSolution = reinterpret_cast< double * >(
                  malloc(numberRows * sizeof(double)));
                CoinZeroN(info->dualSolution, numberRows);
                CoinWarmStartBasis *basis = lpSolver->getBasis();
                free(info->rowStatus);
                info->rowStatus = reinterpret_cast< int * >(malloc(numberRows * sizeof(int)));
                free(info->columnStatus);
                info->columnStatus = reinterpret_cast< int * >(
                  malloc(numberColumns * sizeof(int)));
                // Put basis in
                int i;
                // free,basic,ub,lb are 0,1,2,3
                for (i = 0; i < numberRows; i++) {
                  CoinWarmStartBasis::Status status = basis->getArtifStatus(i);
                  info->rowStatus[i] = status;
                }
                for (i = 0; i < numberColumns; i++) {
                  CoinWarmStartBasis::Status status = basis->getStructStatus(i);
                  info->columnStatus[i] = status;
                }
                // put buffer into info
                strcpy(info->buffer, buf);
                delete basis;
              }
            }
            int returnCode = callBack(&model, 6);
            if (returnCode) {
              // exit if user wants
              delete babModel_;
              babModel_ = NULL;
              return returnCode;
            }
          }
          // HEUREND
          // Preprocessing output handler (installed on CglPreProcess if preProcess is on)
          CbcPreprocHandler *preprocHandler = nullptr;
          double preprocStart = 0.0;
          bool hasTimePreproc = !babModel_->maximumSecondsReached();
          if (!hasTimePreproc)
            preProcess = 0;
          // See if we need to skip preprocessing
          if (preProcess) {
            int numberGenerators = model_.numberCutGenerators();
            int iGenerator;
            for (iGenerator = 0; iGenerator < numberGenerators;
              iGenerator++) {
              CglCutGenerator *generator = babModel_->cutGenerator(iGenerator)->generator();

              if (generator->needsOriginalModel())
                break;
            }
            if (iGenerator < numberGenerators) {
              preProcess = 0;
              printGeneralMessage(model_,
                "PreProcessing switched off due to lazy constraints");
            }
          }
          if (preProcess && cbcParamCode == CbcParam::BAB) {
            int ppStatus = preprocess(*process, clpSolver, lpSolver,
              originalSolver, statistics, returnCode, callBack, info,
              truncateColumns, truncateRows, redoSOS,
              truncatedRhsLower, truncatedRhsUpper, newPriorities,
              integersOK, numberOriginalColumns,
              preprocHandler, preprocStart);
            if (ppStatus == 1)
              break;
            if (ppStatus == 3)
              return returnCode;
          }

          {
            int rc = babPostPreprocessCleanup(*process, twomirGen,
              preprocHandler, preprocStart, statistics);
            if (rc == 1)
              break;
          }
          int testOsiOptions = 0;
          babConfigureSearchModel(cbcParamCode, clpSolver, lpSolver,
            *process, storedAmpl, saveCoinModel, saveTightenedModel,
            bkPivotingStrategy, newPriorities, testOsiOptions, integersOK,
            info);
          {
            int rc = babExecuteSearchAndPostprocess(cbcParamCode,
              cbcLogLevel, testOsiOptions, clpSolver, lpSolver,
              originalSolver, *process, storedAmpl, statistics, time1,
              time1Elapsed, time2, totalTime, truncateColumns,
              truncateRows, redoSOS, truncatedRhsLower, truncatedRhsUpper,
              newPriorities, integersOK, numberOriginalColumns, returnCode,
              callBack, info);
            if (rc == 3)
              return returnCode;
          }
        } break;
        case CbcParam::IMPORT: {
          // 'model.mps solve' is taken as '-solve' only after a model was
          // read, so the implicit import has to have worked
          // A model that can't be read stops the run (see commandLineError).
          // Words in the queue after the last word was imported come from
          // model.par ("cbc model.mps" reads it), which follows the rules of
          // the prompt.
          const bool fileNameLast = inputQueue.size() <= 1;
          if (!importModel(inputQueue, clpSolver, lpSolver, time1, totalTime,
                lastWasImplicitImport)) {
            lastWasImplicitImport = false;
            commandLineError = true;
          } else if (fileNameLast && !inputQueue.empty()) {
            dashOptional = true;
          }
        } break;
        case CbcParam::EXPORT: {
          if (!goodModel) {
            printGeneralMessage(model_, "** Current model not valid\n");
            continue;
          }
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName());
          if (fileName == "") {
            fileName = parameters[CbcParam::EXPORTFILE]->fileName();
          } else {
            parameters[CbcParam::EXPORTFILE]->setFileName(fileName);
          }
          // If presolve on then save presolved
          bool deleteModel2 = false;
          ClpSimplex *model2 = lpSolver;
          if (dualize && dualize < 3) {
            model2 = static_cast< ClpSimplexOther * >(model2)->dualOfModel();
            buffer.str("");
            buffer << "Dual of model has " << model2->numberRows() << " rows and "
                   << model2->numberColumns() << " columns";
            printGeneralMessage(model_, buffer.str());
            model2->setOptimizationDirection(1.0);
          }
#ifndef CBC_OTHER_SOLVER
          if (info && info->numberSos && doSOS && statusUserFunction_[0]) {
            // SOS
            numberSOS = info->numberSos;
            sosStart = info->sosStart;
            sosIndices = info->sosIndices;
            sosReference = info->sosReference;
            clpSolver->setSOSData(numberSOS, info->sosType, sosStart,
              sosIndices, sosReference);
          }
          numberSOS = clpSolver->numberSOS();
          if (numberSOS || lotsize)
            preSolve = false;
#endif
          if (preSolve) {
            ClpPresolve pinfo;
            int presolveOptions2 = presolveOptions & ~0x40000000;
            if ((presolveOptions2 & 0xffff) != 0)
              pinfo.setPresolveActions(presolveOptions2);
            if ((printOptions & 1) != 0)
              pinfo.statistics();
            double presolveTolerance = clpParameters[ClpParam::PRESOLVETOLERANCE]->dblVal();
            model2 = pinfo.presolvedModel(*lpSolver, presolveTolerance,
              true, preSolve);
            if (model2) {
              printf("Saving presolved model on %s\n", fileName.c_str());
              deleteModel2 = true;
            } else {
              printf("Presolved model looks infeasible - saving original "
                     "on %s\n",
                fileName.c_str());
              deleteModel2 = false;
              model2 = lpSolver;
            }
            // see if extension lp
            bool writeLp = false;
            {
              int lengthName = strlen(fileName.c_str());
              if (lengthName > 3 && !strcmp(fileName.c_str() + lengthName - 3, ".lp"))
                writeLp = true;
            }
            if (!writeLp) {
              model2->writeMps(fileName.c_str(), (outputFormat - 1) / 2,
                1 + ((outputFormat - 1) & 1));
            } else {
              fp = fopen(fileName.c_str(), "w");
              if (!fp) {
                buffer.str("");
                buffer << "Unable to open file " << fileName.c_str();
                printGeneralMessage(model_, buffer.str());
                continue;
              }
              OsiClpSolverInterface solver(model2);
              solver.writeLp(fp, 1.0e-12, 10, 10);
              fclose(fp);
            }
            if (deleteModel2)
              delete model2;
          } else {
            printf("Saving model on %s\n", fileName.c_str());
#ifdef COIN_HAS_LINK
            OsiSolverLink *linkSolver = dynamic_cast< OsiSolverLink * >(clpSolver);
            if (!linkSolver || !linkSolver->quadraticModel()) {
#endif
              // Convert names
              int iRow;
              int numberRows = model2->numberRows();
              int iColumn;
              int numberColumns = model2->numberColumns();

              char **rowNames = NULL;
              char **columnNames = NULL;
              if (model2->lengthNames()) {
                rowNames = new char *[numberRows];
                for (iRow = 0; iRow < numberRows; iRow++) {
                  rowNames[iRow] = CoinStrdup(model2->rowName(iRow).c_str());
                }

                columnNames = new char *[numberColumns];
                for (iColumn = 0; iColumn < numberColumns; iColumn++) {
                  columnNames[iColumn] = CoinStrdup(model2->columnName(iColumn).c_str());
                }
              }
              // see if extension lp
              bool writeLp = false;
              {
                int lengthName = strlen(fileName.c_str());
                if (lengthName > 3 && !strcmp(fileName.c_str() + lengthName - 3, ".lp"))
                  writeLp = true;
              }
              if (lotsize) {
                for (int i = 0; i < numberLotSizing; i++) {
                  int iColumn = lotsize[i].column;
                  double low = lotsize[i].low;
                  if (low != 1.0)
                    clpSolver->setColLower(iColumn, low);
                  int type;
                  if (clpSolver->isInteger(iColumn))
                    type = 4;
                  else
                    type = 3;
                  clpSolver->setColumnType(iColumn, type);
                }
              }
              if (!writeLp) {
                remove(fileName.c_str());
                // model_.addSOSEtcToSolver();
                clpSolver->writeMpsNative(
                  fileName.c_str(), const_cast< const char ** >(rowNames),
                  const_cast< const char ** >(columnNames),
                  (outputFormat - 1) / 2, 1 + ((outputFormat - 1) & 1));
              } else {
                fp = fopen(fileName.c_str(), "w");
                if (!fp) {
                  buffer.str("");
                  buffer << "Unable to open file " << fileName.c_str();
                  printGeneralMessage(model_, buffer.str());
                  continue;
                }
                clpSolver->writeLp(fp, 1.0e-12, 10, 10);
              }
              if (rowNames) {
                for (iRow = 0; iRow < numberRows; iRow++) {
                  free(rowNames[iRow]);
                }
                delete[] rowNames;
                for (iColumn = 0; iColumn < numberColumns; iColumn++) {
                  free(columnNames[iColumn]);
                }
                delete[] columnNames;
              }
              if (lotsize) {
                for (int i = 0; i < numberLotSizing; i++) {
                  int iColumn = lotsize[i].column;
                  int itype = clpSolver->integerType(iColumn);
                  clpSolver->setColLower(iColumn, 0.0);
                  if (itype == 3)
                    clpSolver->setContinuous(iColumn);
                  else
                    clpSolver->setInteger(iColumn);
                }
              }
#ifdef COIN_HAS_LINK
            } else {
              linkSolver->quadraticModel()->writeMps(
                fileName.c_str(), (outputFormat - 1) / 2,
                1 + ((outputFormat - 1) & 1));
            }
#endif
          }
          time2 = CoinCpuTime();
          totalTime += time2 - time1;
          time1 = time2;
        } break;
        case CbcParam::READPRIORITIES: {
          if (!goodModel) {
            printGeneralMessage(model_, "** Current model not valid\n");
            continue;
          }
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName(),
            &canOpen);
          if (!canOpen) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
          if (fileName == "") {
            fileName = parameters[CbcParam::PRIORITYFILE]->fileName();
          } else {
            parameters[CbcParam::PRIORITYFILE]->setFileName(fileName);
          }
          fp = fopen(fileName.c_str(), "r");
          std::string headings[] = { "name", "number", "direction",
            "priority", "up", "down",
            "solution", "priin" };
          int got[] = { -1, -1, -1, -1, -1, -1, -1, -1 };
          int order[8];
          bool useMasks = false;
          if (strstr(fileName.c_str(), "mask_")) {
            // look more closely
            const char *name = fileName.c_str();
            int length = strlen(name);
            for (int i = length - 1; i >= 0; i--) {
              if (name[i] == dirsep) {
                name += i + 1;
                break;
              }
            }
            useMasks = !strncmp(name, "mask_", 5);
          }
          assert(sizeof(got) == sizeof(order));
          int nAcross = 0;
          char line[1000];
          int numberColumns = lpSolver->numberColumns();
          if (!fgets(line, 1000, fp)) {
            std::cout << "Odd file " << fileName << std::endl;
          } else {
            char *pos = line;
            char *put = line;
            while (*pos >= ' ' && *pos != '\n') {
              if (*pos != ' ' && *pos != '\t') {
                *put = static_cast< char >(tolower(*pos));
                put++;
              }
              pos++;
            }
            *put = '\0';
            pos = line;
            int i;
            bool good = true;
            while (pos) {
              char *comma = strchr(pos, ',');
              if (comma)
                *comma = '\0';
              for (i = 0; i < static_cast< int >(sizeof(got) / sizeof(int));
                i++) {
                if (headings[i] == pos) {
                  if (got[i] < 0) {
                    order[nAcross] = i;
                    got[i] = nAcross++;
                  } else {
                    // duplicate
                    good = false;
                  }
                  break;
                }
              }
              if (i == static_cast< int >(sizeof(got) / sizeof(int)))
                good = false;
              if (comma) {
                *comma = ',';
                pos = comma + 1;
              } else {
                break;
              }
            }
            if (got[0] < 0 && got[1] < 0)
              good = false;
            if (got[0] >= 0 && got[1] >= 0)
              good = false;
            if (got[0] >= 0 && !lpSolver->lengthNames())
              good = false;
            int numberFields = 99;
            if (good && (strstr(fileName.c_str(), ".mst") || strstr(fileName.c_str(), ".MST") || strstr(fileName.c_str(), ".csv"))) {
              numberFields = 0;
              for (i = 2; i < static_cast< int >(sizeof(got) / sizeof(int));
                i++) {
                if (got[i] >= 0)
                  numberFields++;
              }
              if (!numberFields) {
                // Like Cplex format
                order[nAcross] = 6;
                got[6] = nAcross++;
              }
            }
            if (good) {
              char **columnNames = new char *[numberColumns];
              // pseudoDown = NULL;
              // pseudoUp = NULL;
              // branchDirection = NULL;
              // if (got[5]!=-1)
              pseudoDown = reinterpret_cast< double * >(
                malloc(numberColumns * sizeof(double)));
              // if (got[4]!=-1)
              pseudoUp = reinterpret_cast< double * >(
                malloc(numberColumns * sizeof(double)));
              // if (got[2]!=-1)
              branchDirection = reinterpret_cast< int * >(
                malloc(numberColumns * sizeof(int)));
              priorities = reinterpret_cast< int * >(
                malloc(numberColumns * sizeof(int)));
              free(solutionIn);
              solutionIn = NULL;
              free(prioritiesIn);
              prioritiesIn = NULL;
              int iColumn;
              if (got[6] >= 0) {
                solutionIn = reinterpret_cast< double * >(
                  malloc(numberColumns * sizeof(double)));
                for (iColumn = 0; iColumn < numberColumns; iColumn++)
                  solutionIn[iColumn] = -COIN_DBL_MAX;
              }
              if (got[7] >= 0 || !numberFields) {
                prioritiesIn = reinterpret_cast< int * >(
                  malloc(numberColumns * sizeof(int)));
                for (iColumn = 0; iColumn < numberColumns; iColumn++)
                  prioritiesIn[iColumn] = 10000;
              }
              for (iColumn = 0; iColumn < numberColumns; iColumn++) {
                columnNames[iColumn] = CoinStrdup(lpSolver->columnName(iColumn).c_str());
                // if (got[5]!=-1)
                pseudoDown[iColumn] = 0.0;
                // if (got[4]!=-1)
                pseudoUp[iColumn] = 0.0;
                // if (got[2]!=-1)
                branchDirection[iColumn] = 0;
                priorities[iColumn] = useMasks ? -123456789 : 0;
              }
              int nBadPseudo = 0;
              int nBadDir = 0;
              int nBadPri = 0;
              int nBadName = 0;
              int nBadLine = 0;
              int nLine = 0;
              iColumn = -1;
              int lowestPriority = -COIN_INT_MAX;
              bool needCard = true;
              while (!needCard || fgets(line, 1000, fp)) {
                if (!strncmp(line, "ENDATA", 6) || !strncmp(line, "endata", 6))
                  break;
                nLine++;
                if (!useMasks)
                  iColumn = -1;
                else
                  needCard = false;
                double up = 0.0;
                double down = 0.0;
                int pri = 0;
                int dir = 0;
                double solValue = COIN_DBL_MAX;
                int priValue = 1000000;
                char *pos = line;
                char *put = line;
                if (!numberFields) {
                  // put in ,
                  for (i = 4; i < 100; i++) {
                    if (line[i] == ' ' || line[i] == '\t') {
                      line[i] = ',';
                      break;
                    }
                  }
                }
                while (*pos >= ' ' && *pos != '\n') {
                  if (*pos != ' ' && *pos != '\t') {
                    *put = *pos;
                    put++;
                  }
                  pos++;
                }
                *put = '\0';
                pos = line;
                for (int i = 0; i < nAcross; i++) {
                  char *comma = strchr(pos, ',');
                  if (comma) {
                    *comma = '\0';
                  } else if (i < nAcross - 1) {
                    nBadLine++;
                    break;
                  }
                  switch (order[i]) {
                    // name
                  case 0:
                    iColumn++;
                    for (; iColumn < numberColumns; iColumn++) {
                      if (priorities[iColumn] != -123456789) {
                        if (!strcmp(columnNames[iColumn], pos))
                          break;
                      } else {
                        // mask (at present ? and trailing *)
                        const char *name = columnNames[iColumn];
                        int length = strlen(name);
                        int lengthMask = strlen(pos);
                        bool asterisk = pos[lengthMask - 1] == '*';
                        if (asterisk)
                          length = lengthMask - 1;
                        int i;
                        for (i = 0; i < length; i++) {
                          if (name[i] != pos[i]) {
                            if (pos[i] != '?')
                              break;
                          }
                        }
                        if (i == length)
                          break;
                      }
                    }
                    if (iColumn == numberColumns) {
                      iColumn = -1;
                      needCard = true;
                    }
                    break;
                    // number
                  case 1:
                    iColumn = atoi(pos);
                    if (iColumn < 0 || iColumn >= numberColumns)
                      iColumn = -1;
                    break;
                    // direction
                  case 2:
                    if (*pos == 'D')
                      dir = -1;
                    else if (*pos == 'U')
                      dir = 1;
                    else if (*pos == 'N')
                      dir = 0;
                    else if (*pos == '1' && *(pos + 1) == '\0')
                      dir = 1;
                    else if (*pos == '0' && *(pos + 1) == '\0')
                      dir = 0;
                    else if (*pos == '1' && *(pos + 1) == '1' && *(pos + 2) == '\0')
                      dir = -1;
                    else
                      dir = -2; // bad
                    break;
                    // priority
                  case 3:
                    pri = atoi(pos);
                    lowestPriority = std::max(lowestPriority, pri);
                    break;
                    // up
                  case 4:
                    up = atof(pos);
                    break;
                    // down
                  case 5:
                    down = atof(pos);
                    break;
                    // sol value
                  case 6:
                    solValue = atof(pos);
                    break;
                    // priority in value
                  case 7:
                    priValue = atoi(pos);
                    break;
                  }
                  if (comma) {
                    *comma = ',';
                    pos = comma + 1;
                  }
                }
                if (iColumn >= 0) {
                  if (down < 0.0) {
                    nBadPseudo++;
                    down = 0.0;
                  }
                  if (up < 0.0) {
                    nBadPseudo++;
                    up = 0.0;
                  }
                  if (!up)
                    up = down;
                  if (!down)
                    down = up;
                  if (dir < -1 || dir > 1) {
                    nBadDir++;
                    dir = 0;
                  }
                  if (pri < 0) {
                    nBadPri++;
                    pri = 0;
                  }
                  // if (got[5]!=-1)
                  pseudoDown[iColumn] = down;
                  // if (got[4]!=-1)
                  pseudoUp[iColumn] = up;
                  // if (got[2]!=-1)
                  branchDirection[iColumn] = dir;
                  priorities[iColumn] = pri;
                  if (solValue != COIN_DBL_MAX) {
                    assert(solutionIn);
                    solutionIn[iColumn] = solValue;
                  }
                  if (priValue != 1000000) {
                    assert(prioritiesIn);
                    prioritiesIn[iColumn] = priValue;
                  }
                } else if (!useMasks) {
                  nBadName++;
                }
              }
              for (iColumn = 0; iColumn < numberColumns; iColumn++) {
                if (priorities[iColumn] == -123456789)
                  priorities[iColumn] = lowestPriority + 1;
              }
              if (!parameters.noPrinting()) {
                printf("%d fields and %d records", nAcross, nLine);
                if (nBadPseudo)
                  printf(" %d bad pseudo costs", nBadPseudo);
                if (nBadDir)
                  printf(" %d bad directions", nBadDir);
                if (nBadPri)
                  printf(" %d bad priorities", nBadPri);
                if (nBadName)
                  printf(" ** %d records did not match on name/sequence",
                    nBadName);
                printf("\n");
              }
              for (iColumn = 0; iColumn < numberColumns; iColumn++) {
                free(columnNames[iColumn]);
              }
              delete[] columnNames;
            } else {
              std::cout << "Duplicate or unknown keyword - or "
                           "name/number fields wrong"
                        << line << std::endl;
            }
          }
          fclose(fp);
        } break;
        case CbcParam::READMIPSTART:
        case CbcParam::READSOL: {
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName(),
            &canOpen);
          if (fileName == "") {
            fileName = parameters[CbcParam::MIPSTARTFILE]->fileName();
          } else {
            parameters[CbcParam::MIPSTARTFILE]->setFileName(fileName);
          }
          mipStartFile = fileName;
          buffer.str("");
          if (canOpen) {
            buffer << "opening mipstart file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
          } else {
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
          double msObj;

          CbcMipStart::read(model_.solver(), fileName.c_str(), mipStart,
            msObj, model_.messageHandler(),
            model_.messagesPointer());
          // copy to before preprocess if has .before.
          if (strstr(fileName.c_str(), ".before.")) {
            mipStartBefore = mipStart;
            buffer.str("");
            buffer << "file " << fileName.c_str() << " will be used before preprocessing.";
            printGeneralMessage(model_, buffer.str());
          }
        } break;
        case CbcParam::DEBUG: {
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          delete[] debugValues;
          debugValues = NULL;
          cbcParam->readValue(inputQueue, fileName, &message);
          if (fileName == "create" || fileName == "createAfterPre") {
            parameters[CbcParam::DEBUGFILE]->setFileName(fileName);
            printGeneralMessage(model_, "Will create a debug file so "
                                        "this run should be a good one");
            break;
          } else if (fileName == "unitTest") {
            printGeneralMessage(model_, "debug will be done using file "
                                        "name of model");
            parameters[CbcParam::DEBUGFILE]->setFileName(fileName);
            break;
          }
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName(),
            &canOpen);
          if (!canOpen) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
          if (fileName == "") {
            fileName = parameters[CbcParam::DEBUGFILE]->fileName();
          } else {
            parameters[CbcParam::DEBUGFILE]->setFileName(fileName);
          }
          fp = fopen(fileName.c_str(), "rb");
          // can open - lets go for it
          int numRows;
          double obj;
          size_t nRead;
          nRead = fread(&numRows, sizeof(int), 1, fp);
          if (nRead != 1)
            throw("Error in fread");
          nRead = fread(&numberDebugValues, sizeof(int), 1, fp);
          if (nRead != 1)
            throw("Error in fread");
          nRead = fread(&obj, sizeof(double), 1, fp);
          if (nRead != 1)
            throw("Error in fread");
          debugValues = new double[numberDebugValues + numRows];
          nRead = fread(debugValues, sizeof(double), numRows, fp);
          if (nRead != static_cast< size_t >(numRows))
            throw("Error in fread");
          nRead = fread(debugValues, sizeof(double), numRows, fp);
          if (nRead != static_cast< size_t >(numRows))
            throw("Error in fread");
          nRead = fread(debugValues, sizeof(double), numberDebugValues, fp);
          if (nRead != static_cast< size_t >(numberDebugValues))
            throw("Error in fread");
          printf("%d doubles read into debugValues\n", numberDebugValues);
#if DEBUG_PREPROCESS > 1
          debugSolution = debugValues;
          debugNumberColumns = numberDebugValues;
#endif
          if (numberDebugValues < 200) {
            for (int i = 0; i < numberDebugValues; i++) {
              if (clpSolver->isInteger(i) && debugValues[i])
                printf("%d %g\n", i, debugValues[i]);
            }
          }
        } break;
        case CbcParam::DEBUGCUTS: {
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName(),
            &canOpen);
          if (!canOpen) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
          // Parse the .sol file using the mipstart reader
          std::vector< std::pair< std::string, double > > dbgColValues;
          double dbgObj = COIN_DBL_MAX;
          CbcMipStart::read(model_.solver(), fileName.c_str(), dbgColValues,
            dbgObj, model_.messageHandler(), model_.messagesPointer());
          if (dbgColValues.empty()) {
            printGeneralWarning(model_,
              "debugCuts: no solution values read — check file format\n");
            continue;
          }
          // Build name -> column-index map from the current (original,
          // pre-preprocessing) solver. debugValues_/numberDebugValues_ are
          // consumed later (see babPostPreprocessCleanup()/
          // babConfigureSearchModel() in this file) against the ORIGINAL
          // column count and, when preprocessing shrinks/renumbers columns,
          // are remapped there via process.originalColumns() (an index-based
          // mapping, not name-based) -- so this name lookup only needs to
          // happen once, here, against the model as loaded, regardless of
          // whether -preprocess/-preprocNames is later turned on or off.
          int nOrigCols = model_.solver()->getNumCols();
          std::map< std::string, int > colNameMap;
          for (int i = 0; i < nOrigCols; i++)
            colNameMap[model_.solver()->getColName(i)] = i;
          // Populate debugValues (zero = variable at zero, not in file)
          delete[] debugValues;
          debugValues = new double[nOrigCols]();
          numberDebugValues = nOrigCols;
          int matched = 0;
          for (const auto &cv : dbgColValues) {
            auto it = colNameMap.find(cv.first);
            if (it != colNameMap.end()) {
              debugValues[it->second] = cv.second;
              ++matched;
            }
          }
#if DEBUG_PREPROCESS > 1
          // Also feed the global debugSolution/debugNumberColumns (defined in
          // Osi/src/Osi/OsiPresolve.cpp) so CglPreProcess's own internal
          // DEBUG_PREPROCESS instrumentation (writeDebugMps()'s
          // fix-integers-and-resolve check, and the analogous check in
          // OsiPresolve.cpp) can validate the reference solution through
          // every intermediate presolve/preprocessing step, not just the
          // final processed model reached by the babPostPreprocessCleanup()
          // remap below. debugValues is already indexed in the ORIGINAL
          // (pre-preprocessing) column space, matching what those checks
          // expect at the start of preprocessing.
          delete[] debugSolution;
          debugSolution = CoinCopyOfArray(debugValues, nOrigCols);
          debugNumberColumns = nOrigCols;
#endif
          buffer.str("");
          buffer << "debugCuts: loaded " << matched << " of "
                 << static_cast< int >(dbgColValues.size())
                 << " values from " << fileName;
          printGeneralMessage(model_, buffer.str());
        } break;
        case CbcParam::PRINTMASK:
          if ((status = cbcParam->readValue(inputQueue, field, &message))) {
            printGeneralMessage(model_, message);
            if (status == 1)
              commandLineError = true;
            continue;
          }
          if (cbcParam->setVal(field, &message)) {
            printGeneralMessage(model_, message);
            commandLineError = true;
            continue;
          } else if (!message.empty()) {
            paramChanges_.push_back(message);
          }
          break;
        case CbcParam::OUTPUTPRECISION:
          if ((status = cbcParam->readValue(inputQueue, field, &message))) {
            printGeneralMessage(model_, message);
            if (status == 1)
              commandLineError = true;
            continue;
          }
          if (cbcParam->setVal(field, &message)) {
            printGeneralMessage(model_, message);
            commandLineError = true;
            continue;
          } else if (!message.empty()) {
            paramChanges_.push_back(message);
          }
          break;
        case CbcParam::MAXMEMORY:
          if ((status = cbcParam->readValue(inputQueue, field, &message))) {
            printGeneralMessage(model_, message);
            if (status == 1)
              commandLineError = true;
            continue;
          }
          if (cbcParam->setVal(field, &message)) {
            printGeneralMessage(model_, message);
            commandLineError = true;
            continue;
          } else if (!message.empty()) {
            paramChanges_.push_back(message);
          }
          break;
        case CbcParam::CUTSWITCHOFF: {
          if ((status = cbcParam->readValue(inputQueue, field, &message))) {
            printGeneralMessage(model_, message);
            if (status == 1)
              commandLineError = true;
            continue;
          }
          CbcCutSwitchOff parsed;
          if (!parseCutSwitchOff(field, parsed, &message)) {
            printGeneralMessage(model_, message);
            commandLineError = true;
            continue;
          }
          if (cbcParam->setVal(field, &message)) {
            printGeneralMessage(model_, message);
            commandLineError = true;
            continue;
          } else if (!message.empty()) {
            paramChanges_.push_back(message);
          }
        } break;
        case CbcParam::PUMPROOTPLACES:
        case CbcParam::JUMPROOTPLACES:
        case CbcParam::KERNELPUMPROOTPLACES:
        case CbcParam::SPPGRASPTUNINGPROFILE:
          if ((status = cbcParam->readValue(inputQueue, field, &message))) {
            printGeneralMessage(model_, message);
            if (status == 1)
              commandLineError = true;
            continue;
          }
          if (cbcParam->setVal(field, &message)) {
            printGeneralMessage(model_, message);
            commandLineError = true;
            continue;
          } else if (!message.empty()) {
            paramChanges_.push_back(message);
          }
          break;
        case CbcParam::WRITEMODEL:
        case CbcParam::WRITEPRESOLVEDMODEL: {
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName());
          if (fileName == "") {
            fileName = parameters[CbcParam::MODELFILE]->fileName();
          } else {
            parameters[CbcParam::MODELFILE]->setFileName(fileName);
          }
          // The file holds the matrix, bounds, objective, integer variables,
          // names and basis, but not SOS sets or lot sizes
          bool notSaved = numberSOS_ > 0 || clpSolver->numberSOS() > 0 || numberLotSizing_ > 0;
          if (notSaved)
            printf("The file can't hold SOS sets or lot sizes - they are not saved\n");
          int status;
          bool deleteModel2 = false;
          ClpSimplex *model2 = lpSolver;
          if (cbcParamCode == CbcParam::WRITEMODEL) {
            printf("Saving model on %s\n", fileName.c_str());
          } else if (!preSolve) {
            printf("Presolve is off - saving model as given on %s\n",
              fileName.c_str());
          } else if (notSaved) {
            // Clp's presolve doesn't know about them; -solve doesn't use it
            // for such models either
            printf("Presolve would ignore the SOS sets or lot sizes - saving model as given on %s\n",
              fileName.c_str());
          } else {
            ClpPresolve pinfo;
            double presolveTolerance = clpParameters[ClpParam::PRESOLVETOLERANCE]->dblVal();
            model2 = pinfo.presolvedModel(*lpSolver, presolveTolerance,
              true, preSolve);
            if (!model2) {
              printf("Presolved model looks infeasible - saving model as given on %s\n",
                fileName.c_str());
              model2 = lpSolver;
            } else if (!model2->numberColumns()) {
              // ClpSimplex::saveModel() can't write a model without columns
              printf("Presolve removed every column - saving model as given on %s\n",
                fileName.c_str());
              delete model2;
              model2 = lpSolver;
            } else {
              printf("Saving presolved model on %s\n",
                fileName.c_str());
              deleteModel2 = true;
            }
          }
          status = model2->saveModel(fileName.c_str());
          if (deleteModel2)
            delete model2;
          if (!status) {
            goodModel = true;
            time2 = CoinCpuTime();
            totalTime += time2 - time1;
            time1 = time2;
          } else {
            // errors
            printGeneralMessage(model_, "There were errors on output");
          }
        } break;

        case CbcParam::READMODEL: {

          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName(),
            &canOpen);
          if (!canOpen) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
          if (fileName == "") {
            fileName = parameters[CbcParam::MODELFILE]->fileName();
          } else {
            parameters[CbcParam::MODELFILE]->setFileName(fileName);
          }
          // Read the file into a separate model first. restoreModel() deletes
          // the model it reads into before it reads the file, so a file it
          // can't read (one saved by another version, for example) would
          // leave the current model half replaced.
          int status;
          {
            ClpSimplex restored;
            status = restored.restoreModel(fileName.c_str());
            if (!status) {
              // OsiClpSolverInterface keeps its own integer information,
              // cached results and basis for the model under it. Loading the
              // problem through it drops them.
              clpSolver->loadProblem(*restored.matrix(), restored.columnLower(),
                restored.columnUpper(), restored.objective(),
                restored.rowLower(), restored.rowUpper());
            }
          }
          // Then read the rest of the file (names, basis, solution, options)
          // into the model under OsiClpSolverInterface, and give it the
          // integer variables.
          if (!status)
            status = lpSolver->restoreModel(fileName.c_str());
          if (!status) {
            int numberColumns = lpSolver->numberColumns();
            for (int i = 0; i < numberColumns; i++) {
              if (lpSolver->isInteger(i))
                clpSolver->setInteger(i);
            }
            goodModel = true;
            forgetPreviousSolve();
            forgetModelData();
            CbcOutput::printProblemSummary(model_, *clpSolver);
            time2 = CoinCpuTime();
            totalTime += time2 - time1;
            time1 = time2;
          } else {
            // errors
            buffer.str("");
            buffer << "There were errors on input";
            printGeneralMessage(model_, buffer.str());
          }
        } break;
        case CbcParam::MAXIMIZE:
          lpSolver->setOptimizationDirection(-1);
          break;
        case CbcParam::MINIMIZE:
          lpSolver->setOptimizationDirection(1);
          break;
        case CbcParam::REVERSE: {
          if (!goodModel) {
            continue;
          }
          int iColumn;
          int numberColumns = lpSolver->numberColumns();
          double *dualColumnSolution = lpSolver->dualColumnSolution();
          ClpObjective *obj = lpSolver->objectiveAsObject();
          assert(dynamic_cast< ClpLinearObjective * >(obj));
          double offset;
          double *objective = obj->gradient(NULL, NULL, offset, true);
          for (iColumn = 0; iColumn < numberColumns; iColumn++) {
            dualColumnSolution[iColumn] = dualColumnSolution[iColumn];
            objective[iColumn] = -objective[iColumn];
          }
          int iRow;
          int numberRows = lpSolver->numberRows();
          double *dualRowSolution = lpSolver->dualRowSolution();
          for (iRow = 0; iRow < numberRows; iRow++)
            dualRowSolution[iRow] = dualRowSolution[iRow];
        } break;
        case CbcParam::STDIN:
          interactiveMode = true;
          while (!inputQueue.empty())
            inputQueue.pop_front();
          break;
        case CbcParam::UNITTEST: {
          int returnCode = -1;
          std::string dirMiplib = parameters[CbcParam::DIRMIPLIB]->dirName();
          std::string dirSample = parameters[CbcParam::DIRSAMPLE]->dirName();
          if (dirMiplib != "") {
            /* If inputQueue not empty -
               modify queue so can carry on after unittest */
            if (!inputQueue.empty()) {
              for (int i = 0; i < inputQueue.size(); i++)
                saveInputQueue.pop_back();
            }
            returnCode = CbcClpUnitTest(model_, dirMiplib, -3, NULL,
              saveInputQueue, callBack, parameters);
            if (!inputQueue.empty())
              break; // to carry on
          } else if (dirSample != "") {
            returnCode = CbcClpUnitTest(model_, dirSample, -2, NULL,
              saveInputQueue, callBack, parameters);
          } else {
            printGeneralMessage(model_,
              "No directory for -unitTest: set one with -dirMiplib or -dirSample");
          }
          babModel_ = NULL;
          return returnCode;
        }
        case CbcParam::USERCBC: {
#ifdef USER_HAS_FAKE_CBC
          // Replace the sample code by whatever you want
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          // Way of using an existing piece of code
          OsiClpSolverInterface *clpSolver = getClpSolver(model_.solver());
          ClpSimplex *lpSolver = clpSolver->getModelPtr();
          // Propagate remaining time to LP solver, honouring time mode.
          applyClpTimeLimit(model_, lpSolver);
          fakeMain(*lpSolver, *clpSolver, model);
          // make sure solution back in correct place
          clpSolver = getClpSolver(model_.solver());
          lpSolver = clpSolver->getModelPtr();
          clearClpTimeLimits(lpSolver);
          double objectiveValue = clpSolver->getObjValue();
          int iStat = lpSolver->status();
          int iStat2 = lpSolver->secondaryStatus();
          if (info && statusUserFunction_[0]) {
            int n = clpSolver->getNumCols();
            double value = objectiveValue * lpSolver->getObjSense();
            char buf[300];
            int pos = 0;
            std::string minor[] = { "", "", "gap", "nodes",
              "time", "", "solutions", "user ctrl-c" };
            if (iStat == 0) {
              if (objectiveValue < 1.0e40) {
                pos += sprintf(buf + pos, "optimal,");
              } else {
                // infeasible
                iStat = 1;
                pos += sprintf(buf + pos, "infeasible,");
              }
            } else if (iStat == 1) {
              if (iStat2 != 6)
                iStat = 3;
              else
                iStat = 4;
              pos += sprintf(buf + pos, "stopped on %s,",
                minor[iStat2].c_str());
            } else if (iStat == 2) {
              iStat = 7;
              pos += sprintf(buf + pos, "stopped on difficulties,");
            } else if (iStat == 5) {
              iStat = 3;
              pos += sprintf(buf + pos, "stopped on ctrl-c,");
            } else if (iStat == 6) {
              // bab infeasible
              pos += sprintf(buf + pos, "integer infeasible,");
              iStat = 1;
            } else {
              pos += sprintf(buf + pos, "status unknown,");
              iStat = 6;
            }
            info->problemStatus = iStat;
            info->objValue = value;
            if (objectiveValue < 1.0e40)
              pos += sprintf(buf + pos, " objective %.*g", ampl_obj_prec(),
                value);
            sprintf(buf + pos, "\n%d nodes, %d iterations",
              model_.getNodeCount(), model_.getIterationCount());
            if (objectiveValue < 1.0e50) {
              free(info->primalSolution);
              info->primalSolution = (double *)malloc(n * sizeof(double));
              CoinCopyN(lpSolver->primalColumnSolution(), n,
                info->primalSolution);
              int numberRows = lpSolver->numberRows();
              free(info->dualSolution);
              info->dualSolution = (double *)malloc(numberRows * sizeof(double));
              CoinCopyN(lpSolver->dualRowSolution(), numberRows,
                info->dualSolution);
            } else {
              info->primalSolution = NULL;
              info->dualSolution = NULL;
            }
            // put buffer into info
            strcpy(info->buffer, buf);
          }
#endif
        } break;
        case CbcParam::HELP:
          printHelp(parameters, clpParameters);
          break;
        case CbcParam::PRINTVERSION:
          CbcParamUtils::doVersionParam(*cbcParam);
          return 0;
        case CbcParam::WRITESTATS: {
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName());
          if (fileName == "") {
            fileName = parameters[CbcParam::CSVSTATSFILE]->fileName();
          } else {
            parameters[CbcParam::CSVSTATSFILE]->setFileName(fileName);
          }
          if (!statistics.writeCsv(parameters, fileName, saveInputQueue)) {
            buffer.str("");
            buffer << "Unable to open file " << fileName.c_str();
            printGeneralMessage(model_, buffer.str());
            continue;
          }
        } break;
        case CbcParam::WRITEFEATURES: {
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName());
          if (fileName == "") {
            fileName = parameters[CbcParam::CSVFEATURESFILE]->fileName();
          } else {
            parameters[CbcParam::CSVFEATURESFILE]->setFileName(fileName);
          }
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          {
            double featTime = CoinCpuTime();
            CbcInstanceFeatures instanceFeatures;
            instanceFeatures.extract(model_.solver());
            featTime = CoinCpuTime() - featTime;
            if (!instanceFeatures.writeCsv(parameters, fileName)) {
              buffer.str("");
              buffer << "Unable to open file " << fileName.c_str();
              printGeneralMessage(model_, buffer.str());
              continue;
            }
            model_.messageHandler()->message(CBC_INSTANCE_FEATURES, model_.messages())
              << featTime << fileName.c_str() << CoinMessageEol;
          }
        } break;
        case CbcParam::BOUNDPROP: {
          if (runBoundPropagation())
            continue;
        } break;
        case CbcParam::CLIQUESTRENGTHEN: {
          if (runCliqueStrengthening())
            continue;
        } break;
        case CbcParam::STRENGTHENMODEL: {
          if (!standaloneUserRowsSolver_) {
            OsiClpSolverInterface *user = getClpSolver(model_.solver());
            if (user)
              standaloneUserRowsSolver_ = new OsiClpSolverInterface(*user);
          }
          if (!goodModel || strengthenModel() != 0)
            continue;
        } break;
        case CbcParam::RUNSPPGRASP: {
          if (!goodModel || runSppGrasp() < 0)
            continue;
        } break;
        case CbcParam::DUMPPARAMS: {
          dumpParametersAsJson(parameters, clpParameters, std::cout);
        } break;
        case CbcParam::CHECKSOLUTION: {
          if (runCheckSolution(cbcParam, inputQueue))
            continue;
        } break;
        case CbcParam::PRINTSOL:
        case CbcParam::WRITESOL:
        case CbcParam::WRITENEXTSOL:

        case CbcParam::WRITEGMPLSOL: {
          writeSolution(cbcParamCode, inputQueue, clpSolver, lpSolver);
        } break;
        case CbcParam::WRITESOLBINARY:
          if (!goodModel) {
            printGeneralWarning(model_, "** Current model not valid\n");
            continue;
          }
          cbcParam->readValue(inputQueue, fileName, &message);
          CoinParamUtils::processFile(fileName,
            parameters[CbcParam::DIRECTORY]->dirName());
          if (fileName == "") {
            fileName = parameters[CbcParam::SOLUTIONBINARYFILE]->fileName();
          } else {
            parameters[CbcParam::SOLUTIONBINARYFILE]->setFileName(fileName);
          }
          ClpParamUtils::saveSolution(lpSolver, fileName);
          break;
        case CbcParam::ENVIRONMENT: {
#if !defined(_MSC_VER) && !defined(__MSVCRT__)
          // Don't think it will work with Visual Studio
          char *input = getenv("CBC_ENVIRONMENT");
          if (input) {
            while (!inputQueue.empty()) {
              inputQueue.pop_front();
            }
            std::istringstream inputStream(input);
            CoinParamUtils::readFromStream(inputQueue, inputStream);
            dashOptional = true;
          }
#else
          std::cout << "** Parameter not valid on Windows with Visual Studio"
                    << std::endl;
#endif
        } break;
        case CbcParam::DUMMY:
          break;
        default:
          // abort();
          break;
        }
      }
    }
    delete coinModel;
  }
#if CBC_QUIET == 0
  buffer.str("");
  buffer << "Total time (CPU seconds):       " << CoinCpuTime() - time0_ << std::endl;
  buffer << "Total time (Wallclock seconds): " << CoinGetTimeOfDay() - time0Elapsed_ << std::endl;
  printGeneralMessage(model_, buffer.str());
#endif
#ifdef COINUTILS_HAS_GLPK
  if (coin_glp_prob_) {
    // free up as much as possible
    glp_free(coin_glp_prob_);
    glp_mpl_free_wksp(coin_glp_tran_);
    glp_free_env();
    coin_glp_prob_ = NULL;
    coin_glp_tran_ = NULL;
  }
#endif
  delete[] lotsize_;
  lotsize_ = NULL;
  if (statistics_.number_cuts != NULL)
    delete[] statistics_.number_cuts;

  if (statistics_.name_generators != NULL)
    delete[] statistics_.name_generators;
  if (statistics_.time_generators != NULL)
    delete[] statistics_.time_generators;
  statistics_.number_cuts = NULL;
  statistics_.name_generators = NULL;
  statistics_.time_generators = NULL;
  // By now all memory should be freed
#ifdef DMALLOC
  // dmalloc_log_unfreed();
  // dmalloc_shutdown();
#endif
  if (babModel_) {
    model_.moveInfo(*babModel_);
#ifndef CBC_OTHER_SOLVER
    OsiClpSolverInterface *clpSolver0 = getClpSolver(babModel_->solver());
    ClpSimplex *lpSolver0 = clpSolver0->getModelPtr();
    OsiClpSolverInterface *clpSolver = getClpSolver(model_.solver());
    ClpSimplex *lpSolver = clpSolver->getModelPtr();
    if (lpSolver0 != lpSolver && lpSolver != originalSolver->getModelPtr())
      lpSolver->moveInfo(*lpSolver0);
    // babModel_->setModelOwnsSolver(false);
#endif
  }

  delete babModel_;

  babModel_ = NULL;
  model_.solver()->setWarmStart(NULL);
  // Restore the member pointer (was temporarily pointed to local array)
  statusUserFunction_ = statusUserFunction_save;
  delete[] statusUserFunction_local;
  buffer.str("");
  buffer << "Total time " << CoinCpuTime() - time0_;
  // generalMessageHandler->message(CLP_GENERAL, generalMessages)
  //<< generalPrint
  //<< CoinMessageEol;
  return runStatus;
}

// ###########################################################################
// ###########################################################################

int cbcReadAmpl(ampl_info *info, int argc, char **argv, CbcModel &model)
{
  OsiSolverInterface *solver = model.solver();
  memset(info, 0, sizeof(*info));
  if (argc > 2 && !strcmp(argv[2], "-AMPL")) {
    // see if log in list
    bool noPrinting = true;
    for (int i = 1; i < argc; i++) {
      if (!strncmp(argv[i], "log", 3)) {
        const char *equals = strchr(argv[i], '=');
        if (equals && atoi(equals + 1) > 0) {
          noPrinting = false;
          info->logLevel = atoi(equals + 1);
          // mark so won't be overWritten
          info->numberRows = -1234567;
          break;
        }
      }
    }

    void *voidModel;
    int returnCode = readAmpl(info, argc, const_cast< char ** >(argv),
      &voidModel, "cbc");
    if (returnCode) {
      return returnCode;
    }
    // see if log in list (including environment)
    for (int i = 1; i < info->numberArguments; i++) {
      if (!strcmp(info->arguments[i], "log")) {
        if (i < info->numberArguments - 1 && atoi(info->arguments[i + 1]) > 0)
          noPrinting = false;
        break;
      }
    }
    if (noPrinting) {
      model.messageHandler()->setLogLevel(0);
    }
    if (!noPrinting) {
      printf("%d rows, %d columns and %d elements\n", info->numberRows,
        info->numberColumns, info->numberElements);
    }
  }
  return 0;
}

// ###########################################################################
//   Routines to print statistics.
// ###########################################################################

static void breakdown(const char *name, int numberLook, const double *region)
{
  double range[] = {
    -COIN_DBL_MAX, -1.0e15, -1.0e11, -1.0e8, -1.0e5, -1.0e4, -1.0e3,
    -1.0e2, -1.0e1, -1.0, -1.0e-1, -1.0e-2, -1.0e-3, -1.0e-4,
    -1.0e-5, -1.0e-8, -1.0e-11, -1.0e-15, 0.0, 1.0e-15, 1.0e-11,
    1.0e-8, 1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2, 1.0e-1, 1.0,
    1.0e1, 1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e8, 1.0e11,
    1.0e15, COIN_DBL_MAX
  };
  int nRanges = static_cast< int >(sizeof(range) / sizeof(double));
  int *number = new int[nRanges];
  memset(number, 0, nRanges * sizeof(int));
  int *numberExact = new int[nRanges];
  memset(numberExact, 0, nRanges * sizeof(int));
  int i;
  for (i = 0; i < numberLook; i++) {
    double value = region[i];
    for (int j = 0; j < nRanges; j++) {
      if (value == range[j]) {
        numberExact[j]++;
        break;
      } else if (value < range[j]) {
        number[j]++;
        break;
      }
    }
  }
  printf("\n%s has %d entries\n", name, numberLook);
  for (i = 0; i < nRanges; i++) {
    if (number[i])
      printf("%d between %g and %g", number[i], range[i - 1], range[i]);
    if (numberExact[i]) {
      if (number[i])
        printf(", ");
      printf("%d exactly at %g", numberExact[i], range[i]);
    }
    if (number[i] + numberExact[i])
      printf("\n");
  }
  delete[] number;
  delete[] numberExact;
}
static void sortOnOther(int *column, const CoinBigIndex *rowStart, int *order,
  int *other, int nRow, int nInRow, int where)
{
  if (nRow < 2 || where >= nInRow)
    return;
  // do initial sort
  int kRow;
  int iRow;
  for (kRow = 0; kRow < nRow; kRow++) {
    iRow = order[kRow];
    other[kRow] = column[rowStart[iRow] + where];
  }
  CoinSort_2(other, other + nRow, order);
  int first = 0;
  iRow = order[0];
  int firstC = column[rowStart[iRow] + where];
  kRow = 1;
  while (kRow < nRow) {
    int lastC = 9999999;
    ;
    for (; kRow < nRow + 1; kRow++) {
      if (kRow < nRow) {
        iRow = order[kRow];
        lastC = column[rowStart[iRow] + where];
      } else {
        lastC = 9999999;
      }
      if (lastC > firstC)
        break;
    }
    // sort
    sortOnOther(column, rowStart, order + first, other, kRow - first, nInRow,
      where + 1);
    firstC = lastC;
    first = kRow;
  }
}

// ###########################################################################
// ###########################################################################

static void clpStatistics(ClpSimplex *originalModel, ClpSimplex *model)
{
  int numberColumns = originalModel->numberColumns();
  const char *integerInformation = originalModel->integerInformation();
  const double *columnLower = originalModel->columnLower();
  const double *columnUpper = originalModel->columnUpper();
  int numberIntegers = 0;
  int numberBinary = 0;
  int iRow, iColumn;
  if (integerInformation) {
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (integerInformation[iColumn]) {
        if (columnUpper[iColumn] > columnLower[iColumn]) {
          numberIntegers++;
          if (columnLower[iColumn] == 0.0 && columnUpper[iColumn] == 1)
            numberBinary++;
        }
      }
    }
    printf("Original problem has %d integers (%d of which binary)\n",
      numberIntegers, numberBinary);
  }
  numberColumns = model->numberColumns();
  int numberRows = model->numberRows();
  columnLower = model->columnLower();
  columnUpper = model->columnUpper();
  const double *rowLower = model->rowLower();
  const double *rowUpper = model->rowUpper();
  const double *objective = model->objective();
  // see if all fixed
  bool hasIntegers = false;
  if (model->integerInformation()) {
    const char *integerInformation = model->integerInformation();
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (columnUpper[iColumn] > columnLower[iColumn]) {
        if (integerInformation[iColumn]) {
          hasIntegers = true;
          break;
        }
      }
    }
  }
  if (hasIntegers) {
    const char *integerInformation = model->integerInformation();
    int numberIntegers = 0;
    int numberBinary = 0;
    double *obj = new double[numberColumns];
    int *which = new int[numberColumns];
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (columnUpper[iColumn] > columnLower[iColumn]) {
        if (integerInformation[iColumn]) {
          numberIntegers++;
          if (columnLower[iColumn] == 0.0 && columnUpper[iColumn] == 1)
            numberBinary++;
        }
      }
    }
    if (numberColumns != originalModel->numberColumns())
      printf("Presolved problem has %d integers (%d of which binary)\n",
        numberIntegers, numberBinary);
    for (int ifInt = 0; ifInt < 2; ifInt++) {
      for (int ifAbs = 0; ifAbs < 2; ifAbs++) {
        int numberSort = 0;
        int numberZero = 0;
        int numberDifferentObj = 0;
        for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
          if (columnUpper[iColumn] > columnLower[iColumn]) {
            if (!ifInt || integerInformation[iColumn]) {
              obj[numberSort] = (ifAbs) ? fabs(objective[iColumn]) : objective[iColumn];
              which[numberSort++] = iColumn;
              if (!objective[iColumn])
                numberZero++;
            }
          }
        }
        CoinSort_2(obj, obj + numberSort, which);
        double last = obj[0];
        for (int jColumn = 1; jColumn < numberSort; jColumn++) {
          if (fabs(obj[jColumn] - last) > 1.0e-12) {
            numberDifferentObj++;
            last = obj[jColumn];
          }
        }
        numberDifferentObj++;
        printf("==== ");
        if (ifInt)
          printf("for integers ");
        if (!ifAbs)
          printf("%d zero objective ", numberZero);
        else
          printf("absolute objective values ");
        printf("%d different\n", numberDifferentObj);
        bool saveModel = false;
        int target = model->logLevel();
        if (target > 10000) {
          if (ifInt && !ifAbs)
            saveModel = true;
          target -= 10000;
        }

        if (target <= 100)
          target = 12;
        else
          target -= 100;
        if (numberDifferentObj < target) {
          int iLast = 0;
          double last = obj[0];
          for (int jColumn = 1; jColumn < numberSort; jColumn++) {
            if (fabs(obj[jColumn] - last) > 1.0e-12) {
              printf("%d variables have objective of %g\n", jColumn - iLast,
                last);
              iLast = jColumn;
              last = obj[jColumn];
            }
          }
          printf("%d variables have objective of %g\n", numberSort - iLast,
            last);
          if (saveModel) {
            int spaceNeeded = numberSort + numberDifferentObj;
            CoinBigIndex *columnAddDummy = new CoinBigIndex[numberDifferentObj + 1];
            int *columnAdd = new int[spaceNeeded];
            double *elementAdd = new double[spaceNeeded];
            CoinBigIndex *rowAdd = new CoinBigIndex[2 * numberDifferentObj + 1];
            int *newIsInteger = reinterpret_cast< int * >(rowAdd + numberDifferentObj + 1);
            double *objectiveNew = new double[3 * numberDifferentObj];
            double *lowerNew = objectiveNew + numberDifferentObj;
            double *upperNew = lowerNew + numberDifferentObj;
            memset(columnAddDummy, 0,
              (numberDifferentObj + 1) * sizeof(CoinBigIndex));
            ClpSimplex tempModel = *model;
            int iLast = 0;
            double last = obj[0];
            numberDifferentObj = 0;
            int numberElements = 0;
            rowAdd[0] = 0;
            double *objective = tempModel.objective();
            for (int jColumn = 1; jColumn < numberSort + 1; jColumn++) {
              if (jColumn == numberSort || fabs(obj[jColumn] - last) > 1.0e-12) {
                // not if just one
                if (jColumn - iLast > 1) {
                  bool allInteger = integerInformation != NULL;
                  int iColumn = which[iLast];
                  objectiveNew[numberDifferentObj] = objective[iColumn];
                  double lower = 0.0;
                  double upper = 0.0;
                  for (int kColumn = iLast; kColumn < jColumn; kColumn++) {
                    iColumn = which[kColumn];
                    objective[iColumn] = 0.0;
                    double lowerValue = columnLower[iColumn];
                    double upperValue = columnUpper[iColumn];
                    double elementValue = -1.0;
                    if (objectiveNew[numberDifferentObj] * objective[iColumn] < 0.0) {
                      lowerValue = -columnUpper[iColumn];
                      upperValue = -columnLower[iColumn];
                      elementValue = 1.0;
                    }
                    columnAdd[numberElements] = iColumn;
                    elementAdd[numberElements++] = elementValue;
                    if (integerInformation && !integerInformation[iColumn])
                      allInteger = false;
                    if (lower != -COIN_DBL_MAX) {
                      if (lowerValue != -COIN_DBL_MAX)
                        lower += lowerValue;
                      else
                        lower = -COIN_DBL_MAX;
                    }
                    if (upper != COIN_DBL_MAX) {
                      if (upperValue != COIN_DBL_MAX)
                        upper += upperValue;
                      else
                        upper = COIN_DBL_MAX;
                    }
                  }
                  columnAdd[numberElements] = numberColumns + numberDifferentObj;
                  elementAdd[numberElements++] = 1.0;
                  newIsInteger[numberDifferentObj] = (allInteger) ? 1 : 0;
                  lowerNew[numberDifferentObj] = lower;
                  upperNew[numberDifferentObj] = upper;
                  numberDifferentObj++;
                  rowAdd[numberDifferentObj] = numberElements;
                }
                iLast = jColumn;
                last = obj[jColumn];
              }
            }
            // add columns
            tempModel.addColumns(numberDifferentObj, lowerNew, upperNew,
              objectiveNew, columnAddDummy, NULL, NULL);
            // add constraints and make integer if all integer in group
            for (int iObj = 0; iObj < numberDifferentObj; iObj++) {
              lowerNew[iObj] = 0.0;
              upperNew[iObj] = 0.0;
              if (newIsInteger[iObj])
                tempModel.setInteger(numberColumns + iObj);
            }
            tempModel.addRows(numberDifferentObj, lowerNew, upperNew, rowAdd,
              columnAdd, elementAdd);
            delete[] columnAdd;
            delete[] columnAddDummy;
            delete[] elementAdd;
            delete[] rowAdd;
            delete[] objectiveNew;
            // save
            std::string tempName = model->problemName();
            if (ifInt)
              tempName += "_int";
            if (ifAbs)
              tempName += "_abs";
            tempName += ".mps";
            tempModel.writeMps(tempName.c_str());
          }
        }
      }
    }
    delete[] which;
    delete[] obj;
    printf("===== end objective counts\n");
  }
  CoinPackedMatrix *matrix = model->matrix();
  CoinBigIndex numberElements = matrix->getNumElements();
  const int *columnLength = matrix->getVectorLengths();
  // const CoinBigIndex * columnStart = matrix->getVectorStarts();
  const double *elementByColumn = matrix->getElements();
  int *number = new int[numberRows + 2];
  memset(number, 0, (numberRows + 2) * sizeof(int));
  int numberObjSingletons = 0;
  /* cType
        0 0/inf, 1 0/up, 2 lo/inf, 3 lo/up, 4 free, 5 fix, 6 -inf/0, 7 -inf/up,
        8 0/1
     */
  int cType[9];
  std::string cName[] = { "0.0->inf,", "0.0->up,", "lo->inf,",
    "lo->up,", "free,", "fixed,",
    "-inf->0.0,", "-inf->up,", "0.0->1.0" };
  int nObjective = 0;
  memset(cType, 0, sizeof(cType));
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    int length = columnLength[iColumn];
    if (length == 1 && objective[iColumn])
      numberObjSingletons++;
    number[length]++;
    if (objective[iColumn])
      nObjective++;
    if (columnLower[iColumn] > -1.0e20) {
      if (columnLower[iColumn] == 0.0) {
        if (columnUpper[iColumn] > 1.0e20)
          cType[0]++;
        else if (columnUpper[iColumn] == 1.0)
          cType[8]++;
        else if (columnUpper[iColumn] == 0.0)
          cType[5]++;
        else
          cType[1]++;
      } else {
        if (columnUpper[iColumn] > 1.0e20)
          cType[2]++;
        else if (columnUpper[iColumn] == columnLower[iColumn])
          cType[5]++;
        else
          cType[3]++;
      }
    } else {
      if (columnUpper[iColumn] > 1.0e20)
        cType[4]++;
      else if (columnUpper[iColumn] == 0.0)
        cType[6]++;
      else
        cType[7]++;
    }
  }
  /* rType
        0 E 0, 1 E 1, 2 E -1, 3 E other, 4 G 0, 5 G 1, 6 G other,
        7 L 0,  8 L 1, 9 L other, 10 Range 0/1, 11 Range other, 12 free
     */
  int rType[13];
  std::string rName[] = {
    "E 0.0,", "E 1.0,", "E -1.0,", "E other,", "G 0.0,",
    "G 1.0,", "G other,", "L 0.0,", "L 1.0,", "L other,",
    "Range 0.0->1.0,", "Range other,", "Free"
  };
  memset(rType, 0, sizeof(rType));
  for (iRow = 0; iRow < numberRows; iRow++) {
    if (rowLower[iRow] > -1.0e20) {
      if (rowLower[iRow] == 0.0) {
        if (rowUpper[iRow] > 1.0e20)
          rType[4]++;
        else if (rowUpper[iRow] == 1.0)
          rType[10]++;
        else if (rowUpper[iRow] == 0.0)
          rType[0]++;
        else
          rType[11]++;
      } else if (rowLower[iRow] == 1.0) {
        if (rowUpper[iRow] > 1.0e20)
          rType[5]++;
        else if (rowUpper[iRow] == rowLower[iRow])
          rType[1]++;
        else
          rType[11]++;
      } else if (rowLower[iRow] == -1.0) {
        if (rowUpper[iRow] > 1.0e20)
          rType[6]++;
        else if (rowUpper[iRow] == rowLower[iRow])
          rType[2]++;
        else
          rType[11]++;
      } else {
        if (rowUpper[iRow] > 1.0e20)
          rType[6]++;
        else if (rowUpper[iRow] == rowLower[iRow])
          rType[3]++;
        else
          rType[11]++;
      }
    } else {
      if (rowUpper[iRow] > 1.0e20)
        rType[12]++;
      else if (rowUpper[iRow] == 0.0)
        rType[7]++;
      else if (rowUpper[iRow] == 1.0)
        rType[8]++;
      else
        rType[9]++;
    }
  }
  // Basic statistics
  printf("\n\nProblem has %d rows, %d columns (%d with objective) and %d "
         "elements\n",
    numberRows, numberColumns, nObjective, numberElements);
  if (number[0] + number[1]) {
    printf("There are ");
    if (numberObjSingletons)
      printf("%d singletons with objective ", numberObjSingletons);
    int numberNoObj = number[1] - numberObjSingletons;
    if (numberNoObj)
      printf("%d singletons with no objective ", numberNoObj);
    if (number[0])
      printf("** %d columns have no entries", number[0]);
    printf("\n");
  }
  printf("Column breakdown:\n");
  int k;
  for (k = 0; k < static_cast< int >(sizeof(cType) / sizeof(int)); k++) {
    printf("%d of type %s ", cType[k], cName[k].c_str());
    if (((k + 1) % 3) == 0)
      printf("\n");
  }
  if ((k % 3) != 0)
    printf("\n");
  printf("Row breakdown:\n");
  for (k = 0; k < static_cast< int >(sizeof(rType) / sizeof(int)); k++) {
    printf("%d of type %s ", rType[k], rName[k].c_str());
    if (((k + 1) % 3) == 0)
      printf("\n");
  }
  if ((k % 3) != 0)
    printf("\n");
  // #define SYM
#ifndef SYM
  if (model->logLevel() < 2)
    return;
#endif
  int kMax = model->logLevel() > 3 ? 1000000 : 10;
  k = 0;
  for (iRow = 1; iRow <= numberRows; iRow++) {
    if (number[iRow]) {
      k++;
      printf("%d columns have %d entries\n", number[iRow], iRow);
      if (k == kMax)
        break;
    }
  }
  if (k < numberRows) {
    int kk = k;
    k = 0;
    for (iRow = numberRows; iRow >= 1; iRow--) {
      if (number[iRow]) {
        k++;
        if (k == kMax)
          break;
      }
    }
    if (k > kk) {
      printf("\n    .........\n\n");
      iRow = k;
      k = 0;
      for (; iRow < numberRows; iRow++) {
        if (number[iRow]) {
          k++;
          printf("%d columns have %d entries\n", number[iRow], iRow);
          if (k == kMax)
            break;
        }
      }
    }
  }
  delete[] number;
  printf("\n\n");
  if (model->logLevel() == 63
#ifdef SYM
    || true
#endif
  ) {
    // get column copy
    CoinPackedMatrix columnCopy = *matrix;
    const int *columnLength = columnCopy.getVectorLengths();
    number = new int[numberRows + 1];
    memset(number, 0, (numberRows + 1) * sizeof(int));
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int length = columnLength[iColumn];
      number[length]++;
    }
    k = 0;
    for (iRow = 1; iRow <= numberRows; iRow++) {
      if (number[iRow]) {
        k++;
      }
    }
    int *row = columnCopy.getMutableIndices();
    const CoinBigIndex *columnStart = columnCopy.getVectorStarts();
    double *element = columnCopy.getMutableElements();
    int *order = new int[numberColumns];
    int *other = new int[numberColumns];
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int length = columnLength[iColumn];
      order[iColumn] = iColumn;
      other[iColumn] = length;
      CoinBigIndex start = columnStart[iColumn];
      CoinSort_2(row + start, row + start + length, element + start);
    }
    CoinSort_2(other, other + numberColumns, order);
    int jColumn = number[0] + number[1];
    for (iRow = 2; iRow <= numberRows; iRow++) {
      if (number[iRow]) {
        printf("XX %d columns have %d entries\n", number[iRow], iRow);
        int kColumn = jColumn + number[iRow];
        sortOnOther(row, columnStart, order + jColumn, other, number[iRow],
          iRow, 0);
        // Now print etc
        if (iRow < 500000) {
          for (int lColumn = jColumn; lColumn < kColumn; lColumn++) {
            iColumn = order[lColumn];
            CoinBigIndex start = columnStart[iColumn];
            if (model->logLevel() == 63) {
              printf("column %d %g <= ", iColumn, columnLower[iColumn]);
              for (CoinBigIndex i = start; i < start + iRow; i++)
                printf("( %d, %g) ", row[i], element[i]);
              printf("<= %g\n", columnUpper[iColumn]);
            }
          }
        }
        jColumn = kColumn;
      }
    }
    delete[] order;
    delete[] other;
    delete[] number;
  }
  // get row copy
  CoinPackedMatrix rowCopy = *matrix;
  rowCopy.reverseOrdering();
  const int *rowLength = rowCopy.getVectorLengths();
  number = new int[numberColumns + 1];
  memset(number, 0, (numberColumns + 1) * sizeof(int));
  if (model->logLevel() > 3) {
    // get column copy
    CoinPackedMatrix columnCopy = *matrix;
    const int *columnLength = columnCopy.getVectorLengths();
    const int *row = columnCopy.getIndices();
    const CoinBigIndex *columnStart = columnCopy.getVectorStarts();
    const double *element = columnCopy.getElements();
    const double *elementByRow = rowCopy.getElements();
    const CoinBigIndex *rowStart = rowCopy.getVectorStarts();
    const int *column = rowCopy.getIndices();
    int nPossibleZeroCost = 0;
    int nPossibleNonzeroCost = 0;
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      int length = columnLength[iColumn];
      if (columnLower[iColumn] < -1.0e30 && columnUpper[iColumn] > 1.0e30) {
        if (length == 1) {
          printf("Singleton free %d - cost %g\n", iColumn, objective[iColumn]);
        } else if (length == 2) {
          int iRow0 = row[columnStart[iColumn]];
          int iRow1 = row[columnStart[iColumn] + 1];
          double element0 = element[columnStart[iColumn]];
          double element1 = element[columnStart[iColumn] + 1];
          int n0 = rowLength[iRow0];
          int n1 = rowLength[iRow1];
          printf("Doubleton free %d - cost %g - %g in %srow with %d entries "
                 "and %g in %srow with %d entries\n",
            iColumn, objective[iColumn], element0,
            (rowLower[iRow0] == rowUpper[iRow0]) ? "==" : "", n0, element1,
            (rowLower[iRow1] == rowUpper[iRow1]) ? "==" : "", n1);
        }
      }
      if (length == 1) {
        int iRow = row[columnStart[iColumn]];
        double value = COIN_DBL_MAX;
        for (CoinBigIndex i = rowStart[iRow];
          i < rowStart[iRow] + rowLength[iRow]; i++) {
          int jColumn = column[i];
          if (jColumn != iColumn) {
            if (value != elementByRow[i]) {
              if (value == COIN_DBL_MAX) {
                value = elementByRow[i];
              } else {
                value = -COIN_DBL_MAX;
                break;
              }
            }
          }
        }
        if (!objective[iColumn]) {
          if (model->logLevel() > 4)
            printf("Singleton %d with no objective in row with %d elements - "
                   "rhs %g,%g\n",
              iColumn, rowLength[iRow], rowLower[iRow], rowUpper[iRow]);
          nPossibleZeroCost++;
        } else if (value != -COIN_DBL_MAX) {
          if (model->logLevel() > 4)
            printf("Singleton %d (%s) with objective in row %d (%s) with %d "
                   "equal elements - rhs %g,%g\n",
              iColumn, model->getColumnName(iColumn).c_str(), iRow,
              model->getRowName(iRow).c_str(), rowLength[iRow],
              rowLower[iRow], rowUpper[iRow]);
          nPossibleNonzeroCost++;
        }
      }
    }
    if (nPossibleZeroCost || nPossibleNonzeroCost)
      printf("%d singletons with zero cost, %d with valid cost\n",
        nPossibleZeroCost, nPossibleNonzeroCost);
    // look for DW
    int *blockStart = new int[2 * (numberRows + numberColumns) + 1 + numberRows];
    int *columnBlock = blockStart + numberRows;
    int *nextColumn = columnBlock + numberColumns;
    int *blockCount = nextColumn + numberColumns;
    int *blockEls = blockCount + numberRows + 1;
    int direction[2] = { -1, 1 };
    int bestBreak = -1;
    double bestValue = 0.0;
    int iPass = 0;
    int halfway = (numberRows + 1) / 2;
    int firstMaster = -1;
    int lastMaster = -2;
    while (iPass < 2) {
      int increment = direction[iPass];
      int start = increment > 0 ? 0 : numberRows - 1;
      int stop = increment > 0 ? numberRows : -1;
      int numberBlocks = 0;
      int thisBestBreak = -1;
      double thisBestValue = COIN_DBL_MAX;
      int numberRowsDone = 0;
      int numberMarkedColumns = 0;
      int maximumBlockSize = 0;
      for (int i = 0; i < numberRows + 2 * numberColumns; i++)
        blockStart[i] = -1;
      for (int i = 0; i < numberRows + 1; i++)
        blockCount[i] = 0;
      for (int iRow = start; iRow != stop; iRow += increment) {
        int iBlock = -1;
        for (CoinBigIndex j = rowStart[iRow];
          j < rowStart[iRow] + rowLength[iRow]; j++) {
          int iColumn = column[j];
          int whichColumnBlock = columnBlock[iColumn];
          if (whichColumnBlock >= 0) {
            // column marked
            if (iBlock < 0) {
              // put row in that block
              iBlock = whichColumnBlock;
            } else if (iBlock != whichColumnBlock) {
              // merge
              blockCount[iBlock] += blockCount[whichColumnBlock];
              blockCount[whichColumnBlock] = 0;
              int jColumn = blockStart[whichColumnBlock];
              while (jColumn >= 0) {
                columnBlock[jColumn] = iBlock;
                iColumn = jColumn;
                jColumn = nextColumn[jColumn];
              }
              nextColumn[iColumn] = blockStart[iBlock];
              blockStart[iBlock] = blockStart[whichColumnBlock];
              blockStart[whichColumnBlock] = -1;
            }
          }
        }
        int n = numberMarkedColumns;
        if (iBlock < 0) {
          // new block
          if (rowLength[iRow]) {
            numberBlocks++;
            iBlock = numberBlocks;
            int jColumn = column[rowStart[iRow]];
            columnBlock[jColumn] = iBlock;
            blockStart[iBlock] = jColumn;
            numberMarkedColumns++;
            for (CoinBigIndex j = rowStart[iRow] + 1;
              j < rowStart[iRow] + rowLength[iRow]; j++) {
              int iColumn = column[j];
              columnBlock[iColumn] = iBlock;
              numberMarkedColumns++;
              nextColumn[jColumn] = iColumn;
              jColumn = iColumn;
            }
            blockCount[iBlock] = numberMarkedColumns - n;
          } else {
            // empty
            iBlock = numberRows;
          }
        } else {
          // put in existing block
          int jColumn = blockStart[iBlock];
          for (CoinBigIndex j = rowStart[iRow];
            j < rowStart[iRow] + rowLength[iRow]; j++) {
            int iColumn = column[j];
            assert(columnBlock[iColumn] < 0 || columnBlock[iColumn] == iBlock);
            if (columnBlock[iColumn] < 0) {
              columnBlock[iColumn] = iBlock;
              numberMarkedColumns++;
              nextColumn[iColumn] = jColumn;
              jColumn = iColumn;
            }
          }
          blockStart[iBlock] = jColumn;
          blockCount[iBlock] += numberMarkedColumns - n;
        }
        maximumBlockSize = std::max(maximumBlockSize, blockCount[iBlock]);
        numberRowsDone++;
        if (thisBestValue * numberRowsDone > maximumBlockSize && numberRowsDone > halfway) {
          thisBestBreak = iRow;
          thisBestValue = static_cast< double >(maximumBlockSize) / static_cast< double >(numberRowsDone);
        }
      }
      if (thisBestBreak == stop)
        thisBestValue = COIN_DBL_MAX;
      iPass++;
      if (iPass == 1) {
        bestBreak = thisBestBreak;
        bestValue = thisBestValue;
      } else {
        if (bestValue < thisBestValue) {
          firstMaster = 0;
          lastMaster = bestBreak;
        } else {
          firstMaster = thisBestBreak; // ? +1
          lastMaster = numberRows;
        }
      }
    }
    if (firstMaster < lastMaster) {
      printf("%d master rows %d <= < %d\n", lastMaster - firstMaster,
        firstMaster, lastMaster);
      for (int i = 0; i < numberRows + 2 * numberColumns; i++)
        blockStart[i] = -1;
      for (int i = firstMaster; i < lastMaster; i++)
        blockStart[i] = -2;
      int firstRow = 0;
      int numberBlocks = -1;
      while (true) {
        for (; firstRow < numberRows; firstRow++) {
          if (blockStart[firstRow] == -1)
            break;
        }
        if (firstRow == numberRows)
          break;
        int nRows = 0;
        numberBlocks++;
        int numberStack = 1;
        blockCount[0] = firstRow;
        while (numberStack) {
          int iRow = blockCount[--numberStack];
          for (CoinBigIndex j = rowStart[iRow];
            j < rowStart[iRow] + rowLength[iRow]; j++) {
            int iColumn = column[j];
            int iBlock = columnBlock[iColumn];
            if (iBlock < 0) {
              columnBlock[iColumn] = numberBlocks;
              for (CoinBigIndex k = columnStart[iColumn];
                k < columnStart[iColumn] + columnLength[iColumn]; k++) {
                int jRow = row[k];
                int rowBlock = blockStart[jRow];
                if (rowBlock == -1) {
                  nRows++;
                  blockStart[jRow] = numberBlocks;
                  blockCount[numberStack++] = jRow;
                }
              }
            }
          }
        }
        if (!nRows) {
          // empty!!
          numberBlocks--;
        }
        firstRow++;
      }
      // adjust
      numberBlocks++;
      for (int i = 0; i < numberBlocks; i++) {
        blockCount[i] = 0;
        nextColumn[i] = 0;
      }
      int numberEmpty = 0;
      int numberMaster = 0;
      memset(blockEls, 0, numberBlocks * sizeof(int));
      for (int iRow = 0; iRow < numberRows; iRow++) {
        int iBlock = blockStart[iRow];
        if (iBlock >= 0) {
          blockCount[iBlock]++;
          blockEls[iBlock] += rowLength[iRow];
        } else {
          if (iBlock == -2)
            numberMaster++;
          else
            numberEmpty++;
        }
      }
      int numberEmptyColumns = 0;
      int numberMasterColumns = 0;
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        int iBlock = columnBlock[iColumn];
        if (iBlock >= 0) {
          nextColumn[iBlock]++;
        } else {
          if (columnLength[iColumn])
            numberMasterColumns++;
          else
            numberEmptyColumns++;
        }
      }
      int largestRows = 0;
      int largestColumns = 0;
      for (int i = 0; i < numberBlocks; i++) {
        if (blockCount[i] + nextColumn[i] > largestRows + largestColumns) {
          largestRows = blockCount[i];
          largestColumns = nextColumn[i];
        }
      }
      bool useful = true;
      if (numberMaster > halfway || largestRows * 3 > numberRows)
        useful = false;
      printf("%s %d blocks (largest %d,%d), %d master rows (%d empty) out of "
             "%d, %d master columns (%d empty) out of %d\n",
        useful ? "**Useful" : "NoGood", numberBlocks, largestRows,
        largestColumns, numberMaster, numberEmpty, numberRows,
        numberMasterColumns, numberEmptyColumns, numberColumns);
      FILE *fp = NULL;
      bool justIntegers = true;
      bool oneFile = true;
      int logLevel = model->logLevel();
      if (logLevel > 19) {
        logLevel -= 2;
        oneFile = true;
        fp = fopen("fake.bnd", "w");
      }
      if (logLevel == 19)
        justIntegers = false;
      for (int i = 0; i < numberBlocks; i++)
        printf("Block %d has %d rows and %d columns (%d elements)\n", i,
          blockCount[i], nextColumn[i], blockEls[i]);
      if (logLevel >= 17 && logLevel <= 21) {
        int *whichRows = new int[numberRows + numberColumns];
        int *whichColumns = whichRows + numberRows;
        char name[20];
        for (int iBlock = 0; iBlock < numberBlocks; iBlock++) {
          sprintf(name, "block%d.mps", iBlock);
          int nRows = 0;
          for (int iRow = 0; iRow < numberRows; iRow++) {
            if (blockStart[iRow] == iBlock)
              whichRows[nRows++] = iRow;
          }
          int nColumns = 0;
          for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
            if (columnBlock[iColumn] == iBlock)
              whichColumns[nColumns++] = iColumn;
          }
          ClpSimplex subset(model, nRows, whichRows, nColumns, whichColumns);
          for (int jRow = 0; jRow < nRows; jRow++) {
            int iRow = whichRows[jRow];
            std::string name = model->getRowName(iRow);
            subset.setRowName(jRow, name);
          }
          int nInteger = 0;
          for (int jColumn = 0; jColumn < nColumns; jColumn++) {
            int iColumn = whichColumns[jColumn];
            if (model->isInteger(iColumn)) {
              subset.setInteger(jColumn);
              nInteger++;
            }
            std::string name = model->getColumnName(iColumn);
            subset.setColumnName(jColumn, name);
          }
          if (logLevel == 17) {
            subset.writeMps(name, 0, 1);
          } else if (nInteger) {
            OsiClpSolverInterface subset2(&subset);
            CbcModel smallModel(subset2);
            smallModel.branchAndBound();
            const double *solution = smallModel.bestSolution();
            if (solution) {
              if (!oneFile) {
                sprintf(name, "block%d.bnd", iBlock);
                fp = fopen(name, "w");
                assert(fp);
              }
              fprintf(fp, "BBB objective %g for block %d\n",
                smallModel.getObjValue(), iBlock);
              for (int jColumn = 0; jColumn < nColumns; jColumn++) {
                if (subset.isInteger(jColumn) || !justIntegers)
                  fprintf(fp, " FX BOUND1    %.8s  %g\n",
                    subset.getColumnName(jColumn).c_str(),
                    solution[jColumn]);
              }
              if (!oneFile)
                fclose(fp);
            } else {
              printf("***** Problem is infeasible\n");
              abort();
            }
          }
        }
        if (oneFile)
          fclose(fp);
        delete[] whichRows;
      }
    }
    delete[] blockStart;
  }
  for (iRow = 0; iRow < numberRows; iRow++) {
    int length = rowLength[iRow];
    number[length]++;
  }
  if (number[0])
    printf("** %d rows have no entries\n", number[0]);
  k = 0;
  for (iColumn = 1; iColumn <= numberColumns; iColumn++) {
    if (number[iColumn]) {
      k++;
      printf("%d rows have %d entries\n", number[iColumn], iColumn);
      if (k == kMax)
        break;
    }
  }
  if (k < numberColumns) {
    int kk = k;
    k = 0;
    for (iColumn = numberColumns; iColumn >= 1; iColumn--) {
      if (number[iColumn]) {
        k++;
        if (k == kMax)
          break;
      }
    }
    if (k > kk) {
      printf("\n    .........\n\n");
      iColumn = k;
      k = 0;
      for (; iColumn < numberColumns; iColumn++) {
        if (number[iColumn]) {
          k++;
          printf("%d rows have %d entries\n", number[iColumn], iColumn);
          if (k == kMax)
            break;
        }
      }
    }
  }
  if (model->logLevel() == 63
#ifdef SYM
    || true
#endif
  ) {
    int *column = rowCopy.getMutableIndices();
    const CoinBigIndex *rowStart = rowCopy.getVectorStarts();
    double *element = rowCopy.getMutableElements();
    int *order = new int[numberRows];
    int *other = new int[numberRows];
    for (iRow = 0; iRow < numberRows; iRow++) {
      int length = rowLength[iRow];
      order[iRow] = iRow;
      other[iRow] = length;
      CoinBigIndex start = rowStart[iRow];
      CoinSort_2(column + start, column + start + length, element + start);
    }
    CoinSort_2(other, other + numberRows, order);
    int jRow = number[0] + number[1];
    double *weight = new double[numberRows];
    double *randomColumn = new double[numberColumns + 1];
    double *randomRow = new double[numberRows + 1];
    int *sortRow = new int[numberRows];
    int *possibleRow = new int[numberRows];
    int *backRow = new int[numberRows];
    int *stackRow = new int[numberRows];
    int *sortColumn = new int[numberColumns];
    int *possibleColumn = new int[numberColumns];
    int *backColumn = new int[numberColumns];
    int *backColumn2 = new int[numberColumns];
    int *mapRow = new int[numberRows];
    int *mapColumn = new int[numberColumns];
    int *stackColumn = new int[numberColumns];
    double randomLower = CoinDrand48();
    double randomUpper = CoinDrand48();
    double randomInteger = CoinDrand48();
    CoinBigIndex *startAdd = new CoinBigIndex[numberRows + 1];
    int *columnAdd = new int[2 * numberElements];
    double *elementAdd = new double[2 * numberElements];
    int nAddRows = 0;
    startAdd[0] = 0;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      randomColumn[iColumn] = CoinDrand48();
      backColumn2[iColumn] = -1;
    }
    for (iColumn = 2; iColumn <= numberColumns; iColumn++) {
      if (number[iColumn]) {
        printf("XX %d rows have %d entries\n", number[iColumn], iColumn);
        int kRow = jRow + number[iColumn];
        sortOnOther(column, rowStart, order + jRow, other, number[iColumn],
          iColumn, 0);
        // Now print etc
        if (iColumn < 500000) {
          int nLook = 0;
          for (int lRow = jRow; lRow < kRow; lRow++) {
            iRow = order[lRow];
            CoinBigIndex start = rowStart[iRow];
            if (model->logLevel() == 63) {
              printf("row %d %g <= ", iRow, rowLower[iRow]);
              for (CoinBigIndex i = start; i < start + iColumn; i++)
                printf("( %d, %g) ", column[i], element[i]);
              printf("<= %g\n", rowUpper[iRow]);
            }
            int first = column[start];
            double sum = 0.0;
            for (CoinBigIndex i = start; i < start + iColumn; i++) {
              int jColumn = column[i];
              double value = element[i];
              jColumn -= first;
              assert(jColumn >= 0);
              sum += value * randomColumn[jColumn];
            }
            if (rowLower[iRow] > -1.0e30 && rowLower[iRow])
              sum += rowLower[iRow] * randomLower;
            else if (!rowLower[iRow])
              sum += 1.234567e-7 * randomLower;
            if (rowUpper[iRow] < 1.0e30 && rowUpper[iRow])
              sum += rowUpper[iRow] * randomUpper;
            else if (!rowUpper[iRow])
              sum += 1.234567e-7 * randomUpper;
            sortRow[nLook] = iRow;
            randomRow[nLook++] = sum;
            // best way is to number unique elements and bounds and use
            if (fabs(sum) > 1.0e4)
              sum *= 1.0e-6;
            weight[iRow] = sum;
          }
          assert(nLook <= numberRows);
          CoinSort_2(randomRow, randomRow + nLook, sortRow);
          randomRow[nLook] = COIN_DBL_MAX;
          double last = -COIN_DBL_MAX;
          int iLast = -1;
          for (int iLook = 0; iLook < nLook + 1; iLook++) {
            if (randomRow[iLook] > last) {
              if (iLast >= 0) {
                int n = iLook - iLast;
                if (n > 1) {
                  // printf("%d rows possible?\n",n);
                }
              }
              iLast = iLook;
              last = randomRow[iLook];
            }
          }
        }
        jRow = kRow;
      }
    }
    CoinPackedMatrix columnCopy = *matrix;
    const int *columnLength = columnCopy.getVectorLengths();
    const int *row = columnCopy.getIndices();
    const CoinBigIndex *columnStart = columnCopy.getVectorStarts();
    const double *elementByColumn = columnCopy.getElements();
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int length = columnLength[iColumn];
      CoinBigIndex start = columnStart[iColumn];
      double sum = objective[iColumn];
      if (columnLower[iColumn] > -1.0e30 && columnLower[iColumn])
        sum += columnLower[iColumn] * randomLower;
      else if (!columnLower[iColumn])
        sum += 1.234567e-7 * randomLower;
      if (columnUpper[iColumn] < 1.0e30 && columnUpper[iColumn])
        sum += columnUpper[iColumn] * randomUpper;
      else if (!columnUpper[iColumn])
        sum += 1.234567e-7 * randomUpper;
      if (model->isInteger(iColumn))
        sum += 9.87654321e-6 * randomInteger;
      for (CoinBigIndex i = start; i < start + length; i++) {
        int iRow = row[i];
        sum += elementByColumn[i] * weight[iRow];
      }
      sortColumn[iColumn] = iColumn;
      randomColumn[iColumn] = sum;
    }
    {
      CoinSort_2(randomColumn, randomColumn + numberColumns, sortColumn);
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        int i = sortColumn[iColumn];
        backColumn[i] = iColumn;
      }
      randomColumn[numberColumns] = COIN_DBL_MAX;
      double last = -COIN_DBL_MAX;
      int iLast = -1;
      for (int iLook = 0; iLook < numberColumns + 1; iLook++) {
        if (randomColumn[iLook] > last) {
          if (iLast >= 0) {
            int n = iLook - iLast;
            if (n > 1) {
              // printf("%d columns possible?\n",n);
            }
            for (int i = iLast; i < iLook; i++) {
              possibleColumn[sortColumn[i]] = n;
            }
          }
          iLast = iLook;
          last = randomColumn[iLook];
        }
      }
      for (iRow = 0; iRow < numberRows; iRow++) {
        CoinBigIndex start = rowStart[iRow];
        double sum = 0.0;
        int length = rowLength[iRow];
        for (CoinBigIndex i = start; i < start + length; i++) {
          int jColumn = column[i];
          double value = element[i];
          jColumn = backColumn[jColumn];
          sum += value * randomColumn[jColumn];
          // if (iColumn==23089||iRow==23729)
          // printf("row %d cola %d colb %d value %g rand %g sum %g\n",
          //   iRow,jColumn,column[i],value,randomColumn[jColumn],sum);
        }
        sortRow[iRow] = iRow;
        randomRow[iRow] = weight[iRow];
        randomRow[iRow] = sum;
      }
      CoinSort_2(randomRow, randomRow + numberRows, sortRow);
      for (iRow = 0; iRow < numberRows; iRow++) {
        int i = sortRow[iRow];
        backRow[i] = iRow;
      }
      randomRow[numberRows] = COIN_DBL_MAX;
      last = -COIN_DBL_MAX;
      iLast = -1;
      // Do backward indices from order
      for (iRow = 0; iRow < numberRows; iRow++) {
        other[order[iRow]] = iRow;
      }
      for (int iLook = 0; iLook < numberRows + 1; iLook++) {
        if (randomRow[iLook] > last) {
          if (iLast >= 0) {
            int n = iLook - iLast;
            if (n > 1) {
              // printf("%d rows possible?\n",n);
              // Within group sort as for original "order"
              for (int i = iLast; i < iLook; i++) {
                int jRow = sortRow[i];
                order[i] = other[jRow];
              }
              CoinSort_2(order + iLast, order + iLook, sortRow + iLast);
            }
            for (int i = iLast; i < iLook; i++) {
              possibleRow[sortRow[i]] = n;
            }
          }
          iLast = iLook;
          last = randomRow[iLook];
        }
      }
      // Temp out
      for (int iLook = 0; iLook < numberRows - 1000000; iLook++) {
        iRow = sortRow[iLook];
        CoinBigIndex start = rowStart[iRow];
        int length = rowLength[iRow];
        int numberPossible = possibleRow[iRow];
        for (CoinBigIndex i = start; i < start + length; i++) {
          int jColumn = column[i];
          if (possibleColumn[jColumn] != numberPossible)
            numberPossible = -1;
        }
        int n = numberPossible;
        if (numberPossible > 1) {
          // printf("pppppossible %d\n",numberPossible);
          for (int jLook = iLook + 1; jLook < iLook + numberPossible; jLook++) {
            int jRow = sortRow[jLook];
            CoinBigIndex start2 = rowStart[jRow];
            assert(numberPossible == possibleRow[jRow]);
            assert(length == rowLength[jRow]);
            for (CoinBigIndex i = start2; i < start2 + length; i++) {
              int jColumn = column[i];
              if (possibleColumn[jColumn] != numberPossible)
                numberPossible = -1;
            }
          }
          if (numberPossible < 2) {
            // switch off
            for (int jLook = iLook; jLook < iLook + n; jLook++)
              possibleRow[sortRow[jLook]] = -1;
          }
          // skip rest
          iLook += n - 1;
        } else {
          possibleRow[iRow] = -1;
        }
      }
      for (int iLook = 0; iLook < numberRows; iLook++) {
        iRow = sortRow[iLook];
        int numberPossible = possibleRow[iRow];
        // Only if any integers
        int numberIntegers = 0;
        CoinBigIndex start = rowStart[iRow];
        int length = rowLength[iRow];
        for (CoinBigIndex i = start; i < start + length; i++) {
          int jColumn = column[i];
          if (model->isInteger(jColumn))
            numberIntegers++;
        }
        if (numberPossible > 1 && !numberIntegers) {
          // printf("possible %d - but no integers\n",numberPossible);
        }
        if (numberPossible > 1 && (numberIntegers || false)) {
          //
          printf("possible %d - %d integers\n", numberPossible, numberIntegers);
          int lastLook = iLook;
          int nMapRow = -1;
          for (int jLook = iLook + 1; jLook < iLook + numberPossible; jLook++) {
            // stop if too many failures
            if (jLook > iLook + 10 && nMapRow < 0)
              break;
            // Create identity mapping
            int i;
            for (i = 0; i < numberRows; i++)
              mapRow[i] = i;
            for (i = 0; i < numberColumns; i++)
              mapColumn[i] = i;
            int offset = jLook - iLook;
            int nStackC = 0;
            // build up row and column mapping
            int nStackR = 1;
            stackRow[0] = iLook;
            bool good = true;
            while (nStackR) {
              nStackR--;
              int look1 = stackRow[nStackR];
              int look2 = look1 + offset;
              assert(randomRow[look1] == randomRow[look2]);
              int row1 = sortRow[look1];
              int row2 = sortRow[look2];
              assert(mapRow[row1] == row1);
              assert(mapRow[row2] == row2);
              mapRow[row1] = row2;
              mapRow[row2] = row1;
              CoinBigIndex start1 = rowStart[row1];
              CoinBigIndex offset2 = rowStart[row2] - start1;
              int length = rowLength[row1];
              assert(length == rowLength[row2]);
              for (CoinBigIndex i = start1; i < start1 + length; i++) {
                int jColumn1 = column[i];
                int jColumn2 = column[i + offset2];
                if (randomColumn[backColumn[jColumn1]] != randomColumn[backColumn[jColumn2]]) {
                  good = false;
                  break;
                }
                if (mapColumn[jColumn1] == jColumn1) {
                  // not touched
                  assert(mapColumn[jColumn2] == jColumn2);
                  if (jColumn1 != jColumn2) {
                    // Put on stack
                    mapColumn[jColumn1] = jColumn2;
                    mapColumn[jColumn2] = jColumn1;
                    stackColumn[nStackC++] = jColumn1;
                  }
                } else {
                  if (mapColumn[jColumn1] != jColumn2 || mapColumn[jColumn2] != jColumn1) {
                    // bad
                    good = false;
                    printf("bad col\n");
                    break;
                  }
                }
              }
              if (!good)
                break;
              while (nStackC) {
                nStackC--;
                int iColumn = stackColumn[nStackC];
                int iColumn2 = mapColumn[iColumn];
                assert(iColumn != iColumn2);
                int length = columnLength[iColumn];
                assert(length == columnLength[iColumn2]);
                CoinBigIndex start = columnStart[iColumn];
                CoinBigIndex offset2 = columnStart[iColumn2] - start;
                for (CoinBigIndex i = start; i < start + length; i++) {
                  int iRow = row[i];
                  int iRow2 = row[i + offset2];
                  if (mapRow[iRow] == iRow) {
                    // First (but be careful)
                    if (iRow != iRow2) {
                      // mapRow[iRow]=iRow2;
                      // mapRow[iRow2]=iRow;
                      int iBack = backRow[iRow];
                      int iBack2 = backRow[iRow2];
                      if (randomRow[iBack] == randomRow[iBack2] && iBack2 - iBack == offset) {
                        stackRow[nStackR++] = iBack;
                      } else {
                        // printf("randomRow diff - weights %g %g\n",
                        //     weight[iRow],weight[iRow2]);
                        // bad
                        good = false;
                        break;
                      }
                    }
                  } else {
                    if (mapRow[iRow] != iRow2 || mapRow[iRow2] != iRow) {
                      // bad
                      good = false;
                      printf("bad row\n");
                      break;
                    }
                  }
                }
                if (!good)
                  break;
              }
            }
            // then check OK
            if (good) {
              for (iRow = 0; iRow < numberRows; iRow++) {
                CoinBigIndex start = rowStart[iRow];
                int length = rowLength[iRow];
                if (mapRow[iRow] == iRow) {
                  for (CoinBigIndex i = start; i < start + length; i++) {
                    int jColumn = column[i];
                    backColumn2[jColumn] = static_cast< int >(i - start);
                  }
                  for (CoinBigIndex i = start; i < start + length; i++) {
                    int jColumn = column[i];
                    if (mapColumn[jColumn] != jColumn) {
                      int jColumn2 = mapColumn[jColumn];
                      CoinBigIndex i2 = backColumn2[jColumn2];
                      if (i2 < 0) {
                        good = false;
                      } else if (element[i] != element[i2 + start]) {
                        good = false;
                      }
                    }
                  }
                  for (CoinBigIndex i = start; i < start + length; i++) {
                    int jColumn = column[i];
                    backColumn2[jColumn] = -1;
                  }
                } else {
                  int row2 = mapRow[iRow];
                  assert(iRow = mapRow[row2]);
                  if (rowLower[iRow] != rowLower[row2] || rowLower[row2] != rowLower[iRow])
                    good = false;
                  CoinBigIndex offset2 = rowStart[row2] - start;
                  for (CoinBigIndex i = start; i < start + length; i++) {
                    int jColumn = column[i];
                    double value = element[i];
                    int jColumn2 = column[i + offset2];
                    double value2 = element[i + offset2];
                    if (value != value2 || mapColumn[jColumn] != jColumn2 || mapColumn[jColumn2] != jColumn)
                      good = false;
                  }
                }
              }
              if (good) {
                // check rim
                for (iColumn = 0; iColumn < numberColumns; iColumn++) {
                  if (mapColumn[iColumn] != iColumn) {
                    int iColumn2 = mapColumn[iColumn];
                    if (objective[iColumn] != objective[iColumn2])
                      good = false;
                    if (columnLower[iColumn] != columnLower[iColumn2])
                      good = false;
                    if (columnUpper[iColumn] != columnUpper[iColumn2])
                      good = false;
                    if (model->isInteger(iColumn) != model->isInteger(iColumn2))
                      good = false;
                  }
                }
              }
              if (good) {
                // temp
                if (nMapRow < 0) {
                  // const double * solution = model->primalColumnSolution();
                  // find mapped
                  int nMapColumn = 0;
                  for (int i = 0; i < numberColumns; i++) {
                    if (mapColumn[i] > i)
                      nMapColumn++;
                  }
                  nMapRow = 0;
                  int kRow = -1;
                  for (int i = 0; i < numberRows; i++) {
                    if (mapRow[i] > i) {
                      nMapRow++;
                      kRow = i;
                    }
                  }
                  printf("%d columns, %d rows\n", nMapColumn, nMapRow);
                  if (nMapRow == 1) {
                    CoinBigIndex start = rowStart[kRow];
                    int length = rowLength[kRow];
                    printf("%g <= ", rowLower[kRow]);
                    for (CoinBigIndex i = start; i < start + length; i++) {
                      int jColumn = column[i];
                      if (mapColumn[jColumn] != jColumn)
                        printf("* ");
                      printf("%d,%g ", jColumn, element[i]);
                    }
                    printf("<= %g\n", rowUpper[kRow]);
                  }
                }
                // temp
                int row1 = sortRow[lastLook];
                int row2 = sortRow[jLook];
                lastLook = jLook;
                CoinBigIndex start1 = rowStart[row1];
                CoinBigIndex offset2 = rowStart[row2] - start1;
                int length = rowLength[row1];
                assert(length == rowLength[row2]);
                CoinBigIndex put = startAdd[nAddRows];
                double multiplier = length < 11 ? 2.0 : 1.125;
                double value = 1.0;
                for (CoinBigIndex i = start1; i < start1 + length; i++) {
                  int jColumn1 = column[i];
                  int jColumn2 = column[i + offset2];
                  columnAdd[put] = jColumn1;
                  elementAdd[put++] = value;
                  columnAdd[put] = jColumn2;
                  elementAdd[put++] = -value;
                  value *= multiplier;
                }
                nAddRows++;
                startAdd[nAddRows] = put;
              } else {
                printf("ouch - did not check out as good\n");
              }
            }
          }
          // skip rest
          iLook += numberPossible - 1;
        }
      }
    }
    if (nAddRows) {
      double *lower = new double[nAddRows];
      double *upper = new double[nAddRows];
      int i;
      // const double * solution = model->primalColumnSolution();
      for (i = 0; i < nAddRows; i++) {
        lower[i] = 0.0;
        upper[i] = COIN_DBL_MAX;
      }
      printf("Adding %d rows with %d elements\n", nAddRows, startAdd[nAddRows]);
      // ClpSimplex newModel(*model);
      // newModel.addRows(nAddRows,lower,upper,startAdd,columnAdd,elementAdd);
      // newModel.writeMps("modified.mps");
      delete[] lower;
      delete[] upper;
    }
    delete[] startAdd;
    delete[] columnAdd;
    delete[] elementAdd;
    delete[] order;
    delete[] other;
    delete[] randomColumn;
    delete[] weight;
    delete[] randomRow;
    delete[] sortRow;
    delete[] backRow;
    delete[] possibleRow;
    delete[] sortColumn;
    delete[] backColumn;
    delete[] backColumn2;
    delete[] possibleColumn;
    delete[] mapRow;
    delete[] mapColumn;
    delete[] stackRow;
    delete[] stackColumn;
  }
  delete[] number;
  // Now do breakdown of ranges
  breakdown("Elements", static_cast< int >(numberElements), elementByColumn);
  breakdown("RowLower", numberRows, rowLower);
  breakdown("RowUpper", numberRows, rowUpper);
  breakdown("ColumnLower", numberColumns, columnLower);
  breakdown("ColumnUpper", numberColumns, columnUpper);
  breakdown("Objective", numberColumns, objective);
}

// ###########################################################################
// ###########################################################################

static bool maskMatches(const int *starts, char **masks, std::string &check)
{
  // back to char as I am old fashioned
  const char *checkC = check.c_str();
  size_t length = strlen(checkC);
  while (length > 0 && checkC[length - 1] == ' ')
    length--;
  for (int i = starts[length]; i < starts[length + 1]; i++) {
    char *thisMask = masks[i];
    size_t k;
    for (k = 0; k < length; k++) {
      if (thisMask[k] != '?' && thisMask[k] != checkC[k])
        break;
    }
    if (k == length)
      return true;
  }
  return false;
}

// ###########################################################################
// ###########################################################################

static void clean(char *temp)
{
  char *put = temp;
  while (*put >= ' ')
    put++;
  *put = '\0';
}

// ###########################################################################
// ###########################################################################

static void generateCode(CbcModel * /*model*/, const char *fileName, int type,
  int preProcess)
{
  // options on code generation
  bool sizecode = (type & 4) != 0;
  type &= 3;
  FILE *fp = fopen(fileName, "r");
  assert(fp);
  int numberLines = 0;
#define MAXLINES 5000
#define MAXONELINE 200
  char line[MAXLINES][MAXONELINE];
  strcpy(line[numberLines++], "0#if defined(_MSC_VER)");
  strcpy(line[numberLines++], "0// Turn off compiler warning about long names");
  strcpy(line[numberLines++], "0#  pragma warning(disable:4786)");
  strcpy(line[numberLines++], "0#endif\n");
  strcpy(line[numberLines++], "0#include <cassert>");
  strcpy(line[numberLines++], "0#include <iomanip>");
  strcpy(line[numberLines++], "0#include \"OsiClpSolverInterface.hpp\"");
  strcpy(line[numberLines++], "0#include \"CbcModel.hpp\"");
  strcpy(line[numberLines++], "0#include \"CbcCutGenerator.hpp\"");
  strcpy(line[numberLines++], "0#include \"CbcStrategy.hpp\"");
  strcpy(line[numberLines++], "0#include \"CglPreProcess.hpp\"");
  strcpy(line[numberLines++], "0#include \"CoinTime.hpp\"");
  if (preProcess > 0)
    strcpy(line[numberLines++],
      "0#include \"CglProbing.hpp\""); // possibly redundant
  // To allow generated 5's to be just before branchAndBound - do rest here
  strcpy(line[numberLines++], "5  cbcModel->initialSolve();");
  strcpy(line[numberLines++], "5  if (clpModel->tightenPrimalBounds()!=0) {");
  strcpy(line[numberLines++], "5    std::cout<<\"Problem is infeasible - "
                              "tightenPrimalBounds!\"<<std::endl;");
  strcpy(line[numberLines++], "5    exit(1);");
  strcpy(line[numberLines++], "5  }");
  strcpy(line[numberLines++], "5  clpModel->dual();  // clean up");
  if (sizecode) {
    // override some settings
    strcpy(line[numberLines++], "5  // compute some things using problem size");
    strcpy(line[numberLines++], "5  cbcModel->setMinimumDrop(std::min(5.0e-2,");
    strcpy(
      line[numberLines++],
      "5       fabs(cbcModel->getMinimizationObjValue())*1.0e-3+1.0e-4));");
    strcpy(line[numberLines++], "5  if (cbcModel->getNumCols()<500)");
    strcpy(line[numberLines++],
      "5    cbcModel->setMaximumCutPassesAtRoot(-100); // always do 100 "
      "if possible");
    strcpy(line[numberLines++], "5  else if (cbcModel->getNumCols()<5000)");
    strcpy(
      line[numberLines++],
      "5    cbcModel->setMaximumCutPassesAtRoot(100); // use minimum drop");
    strcpy(line[numberLines++], "5  else");
    strcpy(line[numberLines++],
      "5    cbcModel->setMaximumCutPassesAtRoot(20);");
    strcpy(line[numberLines++], "5  cbcModel->setMaximumCutPasses(1);");
  }
  if (preProcess <= 0) {
    // no preprocessing or strategy
    if (preProcess) {
      strcpy(line[numberLines++], "5  // Preprocessing using CbcStrategy");
      strcpy(line[numberLines++], "5  CbcStrategyDefault strategy(1,5,5);");
      strcpy(line[numberLines++], "5  strategy.setupPreProcessing(1);");
      strcpy(line[numberLines++], "5  cbcModel->setStrategy(strategy);");
    }
  } else {
    int translate[] = { 9999, 0, 0, -1, 2, 3, -2 };
    strcpy(line[numberLines++], "5  // Hand coded preprocessing");
    strcpy(line[numberLines++], "5  CglPreProcess process;");
    strcpy(line[numberLines++],
      "5  OsiSolverInterface * saveSolver=cbcModel->solver()->clone();");
    strcpy(line[numberLines++], "5  // Tell solver we are in Branch and Cut");
    strcpy(line[numberLines++],
      "5  saveSolver->setHintParam(OsiDoInBranchAndCut,true,OsiHintDo) ;");
    strcpy(line[numberLines++], "5  // Default set of cut generators");
    strcpy(line[numberLines++], "5  CglProbing generator1;");
    strcpy(line[numberLines++], "5  generator1.setUsingObjective(1);");
    strcpy(line[numberLines++], "5  generator1.setMaxPass(3);");
    strcpy(line[numberLines++],
      "5  generator1.setMaxProbeRoot(saveSolver->getNumCols());");
    strcpy(line[numberLines++], "5  generator1.setMaxElements(100);");
    strcpy(line[numberLines++], "5  generator1.setMaxLookRoot(50);");
    strcpy(line[numberLines++], "5  generator1.setRowCuts(3);");
    strcpy(line[numberLines++], "5  // Add in generators");
    strcpy(line[numberLines++], "5  process.addCutGenerator(&generator1);");
    strcpy(line[numberLines++],
      "5  process.messageHandler()->setLogLevel(cbcModel->logLevel());");
    strcpy(line[numberLines++], "5  OsiSolverInterface * solver2 = ");
    sprintf(line[numberLines++],
      "5    process.preProcessNonDefault(*saveSolver,%d,10);",
      translate[preProcess]);
    strcpy(line[numberLines++],
      "5  // Tell solver we are not in Branch and Cut");
    strcpy(
      line[numberLines++],
      "5  saveSolver->setHintParam(OsiDoInBranchAndCut,false,OsiHintDo) ;");
    strcpy(line[numberLines++], "5  if (solver2)");
    strcpy(line[numberLines++],
      "5    solver2->setHintParam(OsiDoInBranchAndCut,false,OsiHintDo) ;");
    strcpy(line[numberLines++], "5  if (!solver2) {");
    strcpy(line[numberLines++],
      "5    std::cout<<\"Pre-processing says infeasible!\"<<std::endl;");
    strcpy(line[numberLines++], "5    exit(1);");
    strcpy(line[numberLines++], "5  } else {");
    strcpy(line[numberLines++],
      "5    std::cout<<\"processed model has \"<<solver2->getNumRows()");
    strcpy(line[numberLines++],
      "5	     <<\" rows, \"<<solver2->getNumCols()");
    strcpy(line[numberLines++],
      "5	     <<\" columns and \"<<solver2->getNumElements()");
    strcpy(line[numberLines++],
      "5	     <<\" elements\"<<solver2->getNumElements()<<std::endl;");
    strcpy(line[numberLines++], "5  }");
    strcpy(line[numberLines++], "5  // we have to keep solver2 so pass clone");
    strcpy(line[numberLines++], "5  solver2 = solver2->clone();");
    strcpy(line[numberLines++], "5  cbcModel->assignSolver(solver2);");
    strcpy(line[numberLines++], "5  cbcModel->initialSolve();");
  }
  while (fgets(line[numberLines], MAXONELINE, fp)) {
    assert(numberLines < MAXLINES);
    clean(line[numberLines]);
    numberLines++;
  }
  fclose(fp);
  strcpy(line[numberLines++], "0\nint main (int argc, const char *argv[])\n{");
  strcpy(line[numberLines++], "0  OsiClpSolverInterface solver1;");
  strcpy(line[numberLines++], "0  int status=1;");
  strcpy(line[numberLines++], "0  if (argc<2)");
  strcpy(line[numberLines++],
    "0    std::cout<<\"Please give file name\"<<std::endl;");
  strcpy(line[numberLines++], "0  else");
  strcpy(line[numberLines++], "0    status=solver1.readMps(argv[1],\"\");");
  strcpy(line[numberLines++], "0  if (status) {");
  strcpy(line[numberLines++],
    "0    std::cout<<\"Bad readMps \"<<argv[1]<<std::endl;");
  strcpy(line[numberLines++], "0    exit(1);");
  strcpy(line[numberLines++], "0  }\n");
  strcpy(line[numberLines++], "0  double time1 = CoinCpuTime();");
  strcpy(line[numberLines++], "0  CbcModel model(solver1);");
  strcpy(line[numberLines++], "0  // Now do requested saves and modifications");
  strcpy(line[numberLines++], "0  CbcModel * cbcModel = & model;");
  strcpy(line[numberLines++],
    "0  OsiSolverInterface * osiModel = model.solver();");
  strcpy(line[numberLines++],
    "0  OsiClpSolverInterface * osiclpModel = dynamic_cast< "
    "OsiClpSolverInterface*> (osiModel);");
  strcpy(line[numberLines++],
    "0  ClpSimplex * clpModel = osiclpModel->getModelPtr();");
  // add in comments about messages
  strcpy(line[numberLines++],
    "3  // You can save some time by switching off message building");
  strcpy(line[numberLines++],
    "3  // clpModel->messagesPointer()->setDetailMessages(100,10000,(int "
    "*) NULL);");
  // add in actual solve
  strcpy(line[numberLines++], "5  cbcModel->branchAndBound();");
  strcpy(
    line[numberLines++],
    "8  std::cout<<argv[1]<<\" took \"<<CoinCpuTime()-time1<<\" seconds, \"");
  strcpy(line[numberLines++],
    "8	   <<cbcModel->getNodeCount()<<\" nodes with objective \"");
  strcpy(line[numberLines++], "8	   <<cbcModel->getObjValue()");
  strcpy(line[numberLines++], "8	   <<(!cbcModel->status() ? \" "
                              "Finished\" : \" Not finished\")");
  strcpy(line[numberLines++], "8	   <<std::endl;");
  strcpy(line[numberLines++], "5  // For best solution");
  strcpy(line[numberLines++], "5  int numberColumns = solver1.getNumCols();");
  strcpy(line[numberLines++],
    "5  if (cbcModel->getMinimizationObjValue()<1.0e50) {");
  if (preProcess > 0) {
    strcpy(line[numberLines++], "5    // post process");
    strcpy(line[numberLines++],
      "5    process.postProcess(*cbcModel->solver());");
    strcpy(line[numberLines++], "5    // Solution now back in saveSolver");
    strcpy(line[numberLines++], "5    cbcModel->assignSolver(saveSolver);");
    strcpy(line[numberLines++], "5    "
                                "memcpy(cbcModel->bestSolution(),cbcModel->"
                                "solver()->getColSolution(),");
    strcpy(line[numberLines++], "5	   numberColumns*sizeof(double));");
  }
  strcpy(line[numberLines++], "5    // put back in original solver");
  strcpy(line[numberLines++],
    "5    solver1.setColSolution(cbcModel->bestSolution());");
  strcpy(line[numberLines++],
    "5    const double * solution = solver1.getColSolution();");
  strcpy(line[numberLines++], "8  \n  // Now you would use solution etc etc\n");
  strcpy(line[numberLines++], "5");
  strcpy(line[numberLines++],
    "5    // Get names from solver1 (as OsiSolverInterface may lose)");
  strcpy(line[numberLines++], "5    std::vector<std::string> columnNames = "
                              "*solver1.getModelPtr()->columnNames();");
  strcpy(line[numberLines++], "5    ");
  strcpy(line[numberLines++], "5    int iColumn;");
  strcpy(line[numberLines++], "5    "
                              "std::cout<<std::setiosflags(std::ios::fixed|std:"
                              ":ios::showpoint)<<std::setw(14);");
  strcpy(line[numberLines++], "5    ");
  strcpy(
    line[numberLines++],
    "5    std::cout<<\"--------------------------------------\"<<std::endl;");
  strcpy(line[numberLines++],
    "5    for (iColumn=0;iColumn<numberColumns;iColumn++) {");
  strcpy(line[numberLines++], "5      double value=solution[iColumn];");
  strcpy(line[numberLines++],
    "5      if (fabs(value)>1.0e-7&&solver1.isInteger(iColumn)) ");
  strcpy(line[numberLines++],
    "5	std::cout<<std::setw(6)<<iColumn<<\" \"");
  strcpy(line[numberLines++],
    "5                 <<columnNames[iColumn]<<\" \"");
  strcpy(line[numberLines++], "5                 <<value<<std::endl;");
  strcpy(line[numberLines++], "5    }");
  strcpy(
    line[numberLines++],
    "5    std::cout<<\"--------------------------------------\"<<std::endl;");
  strcpy(line[numberLines++], "5  ");
  strcpy(line[numberLines++], "5    "
                              "std::cout<<std::resetiosflags(std::ios::fixed|"
                              "std::ios::showpoint|std::ios::scientific);");
  strcpy(line[numberLines++], "5  }");
  strcpy(line[numberLines++], "8  return 0;\n}");
  fp = fopen(fileName, "w");
  assert(fp);

  int wanted[9];
  memset(wanted, 0, sizeof(wanted));
  wanted[0] = wanted[3] = wanted[5] = wanted[8] = 1;
  if (type > 0)
    wanted[1] = wanted[6] = 1;
  if (type > 1)
    wanted[2] = wanted[4] = wanted[7] = 1;
  std::string header[9] = { "",
    "Save values",
    "Redundant save of default values",
    "Set changed values",
    "Redundant set default values",
    "Solve",
    "Restore values",
    "Redundant restore values",
    "Finish up" };
  for (int iType = 0; iType < 9; iType++) {
    if (!wanted[iType])
      continue;
    int n = 0;
    int iLine;
    for (iLine = 0; iLine < numberLines; iLine++) {
      if (line[iLine][0] == '0' + iType) {
        if (!n && header[iType] != "")
          fprintf(fp, "\n  // %s\n\n", header[iType].c_str());
        n++;
        // skip save and clp as cloned
        if (!strstr(line[iLine], "save") || (!strstr(line[iLine], "clpMo") && !strstr(line[iLine], "_Osi")))
          fprintf(fp, "%s\n", line[iLine] + 1);
      }
    }
  }
  fclose(fp);
  printf("C++ file written to %s\n", fileName);
}
// To allow old way of CbcMain1
// Primary CbcMain1 overload — delegates to CbcSolver::run()
int CbcMain1(std::deque< std::string > inputQueue, CbcModel &model,
  CbcParameters &parameters,
  int callBack(CbcModel *currentSolver, int whereFrom),
  ampl_info *info)
{
  // Heap-allocate and destroy after run. CbcMain0 modifies the caller's
  // model (signal handlers, parameter pointers to solver internals).
  // CbcParameters::operator= deep-copies all owned resources, so the inner
  // and outer parameters are fully independent and deletion is safe.
  CbcSolver *solver = new CbcSolver(model);
  solver->parameters() = parameters;
  int rc = solver->run(inputQueue, callBack, info);
  // Copy the results back to the caller's model
  CbcModel *solved = solver->model();
  if (solved->bestSolution()) {
    int n = solved->solver()->getNumCols();
    int nc = model.solver()->getNumCols();
    // Only copy solution back if the caller's model has a solver loaded.
    // Use false (don't check feasibility) — the solution was already
    // verified in the solved model which may have different structure.
    if (nc > 0)
      model.setBestSolution(solved->bestSolution(), std::min(n, nc),
        solved->getMinimizationObjValue(), false);
  }
  // CbcMain1 used to work on the caller's model and end with moveInfo()
  // from the branch-and-bound model, so callers rely on all of moveInfo()'s
  // results (such as the solution count and the best possible objective)
  // and on the parameters set by the command line (such as -maxNodes, which
  // isNodeLimitReached() compares against).
  model.moveInfo(*solved);
  for (int i = 0; i < CbcModel::CbcLastIntParam; i++) {
    CbcModel::CbcIntParam key = static_cast< CbcModel::CbcIntParam >(i);
    model.setIntParam(key, solved->getIntParam(key));
  }
  for (int i = 0; i < CbcModel::CbcLastDblParam; i++) {
    CbcModel::CbcDblParam key = static_cast< CbcModel::CbcDblParam >(i);
    model.setDblParam(key, solved->getDblParam(key));
  }
  model.setRootObjectiveAfterCuts(solved->rootObjectiveAfterCuts());
  // Count the nodes and iterations of complete fathoming inside Clp in the
  // totals, not separately
  model.setNodeCount(solved->getNodeCount() + solved->getExtraNodeCount());
  model.setIterationCount(solved->getIterationCount() + solved->numberExtraIterations());
  model.zeroExtra();
  {
    OsiClpSolverInterface *srcClp = dynamic_cast< OsiClpSolverInterface * >(solved->solver());
    OsiClpSolverInterface *dstClp = dynamic_cast< OsiClpSolverInterface * >(model.solver());
    if (srcClp && dstClp) {
      int nc = dstClp->getNumCols();
      if (nc > 0 && nc == srcClp->getNumCols())
        dstClp->setColSolution(srcClp->getColSolution());
    }
  }
  parameters = solver->parameters();
  delete solver;
  return rc;
}

int CbcMain1(int argc, const char *argv[],
  CbcModel &model,
  CbcParameters &parameterData,
  int callBack(CbcModel *currentSolver, int whereFrom),
  ampl_info *info)
{
  std::deque< std::string > inputQueue;
  CoinParamUtils::formInputQueue(inputQueue, "cbc", argc, const_cast< char ** >(argv));
  return CbcMain1(inputQueue, model, parameterData, callBack, info);
}

int CbcMain1(int argc, const char *argv[],
  CbcModel &model,
  int callBack(CbcModel *currentSolver, int whereFrom),
  CbcParameters &parameterData)
{
  std::deque< std::string > inputQueue;
  CoinParamUtils::formInputQueue(inputQueue, "cbc", argc, const_cast< char ** >(argv));
  return CbcMain1(inputQueue, model, parameterData, callBack, NULL);
}
// ###########################################################################
//  Print a general message
// ###########################################################################

static void printGeneralMessage(CbcModel &model, const char *message)
{
#ifndef DISALLOW_PRINTING
  model.messageHandler()->message(CBC_FPUMP1, model.messages())
    << message << CoinMessageEol;
#endif
}
#ifdef CBC_HAS_NAUTY
#include "CbcSymmetry.hpp"
// returns number of constraints added
static int nautiedConstraints(CbcModel &model, int maxPass)
{
  bool changed = true;
  int numberAdded = 0;
  int numberPasses = 0;
  int changeType = 0; //(more2&(128|256))>>7;
  OsiSolverInterface *solverOriginal = model.solver();
  // #define REALLY_CHANGE
#ifdef REALLY_CHANGE
  OsiSolverInterface *solver = solverOriginal;
#else
  int numberOriginalRows = solverOriginal->getNumRows();
  OsiSolverInterface *solver = solverOriginal->clone();
  model.swapSolver(solver);
#endif
  while (changed) {
    changed = false;
    CbcSymmetry symmetryInfo;
    // symmetryInfo.setModel(&model);
    // for now strong is just on counts - use user option
    // int maxN=5000000;
    // OsiSolverInterface * solver = model.solver();
    symmetryInfo.setupSymmetry(&model);
    int numberGenerators;
    if (!numberPasses) {
      numberGenerators = symmetryInfo.statsOrbits(&model, 0);
    } else {
      numberGenerators = symmetryInfo.getNtyInfo()->getNumGenerators();
    }
    if (numberGenerators) {
      const double *solution = solver->getColSolution();
      // symmetryInfo.Print_Orbits();
      int numberUsefulOrbits = symmetryInfo.numberUsefulOrbits();
      if (numberUsefulOrbits) {
        symmetryInfo.Compute_Symmetry();
        symmetryInfo.fillOrbits(/*true*/);
        const int *orbits = symmetryInfo.whichOrbit();
        int numberUsefulOrbits = symmetryInfo.numberUsefulOrbits();
        int *counts = new int[2 * numberUsefulOrbits];
        int *active = counts + numberUsefulOrbits;
        memset(counts, 0, 2 * numberUsefulOrbits * sizeof(int));
        int numberColumns = solver->getNumCols();
        int numberUseful = 0;
        if (changeType == 1) {
          // just 0-1
          for (int i = 0; i < numberColumns; i++) {
            int iOrbit = orbits[i];
            if (iOrbit >= 0) {
              if (solver->isBinary(i)) {
                counts[iOrbit]++;
                numberUseful++;
                double value = solution[i];
                if (fabs(value - floor(value + 0.5)) > 1.0e-5)
                  active[iOrbit]++;
              }
            }
          }
        } else if (changeType == 2) {
          // just integer
          for (int i = 0; i < numberColumns; i++) {
            int iOrbit = orbits[i];
            if (iOrbit >= 0) {
              if (solver->isInteger(i)) {
                counts[iOrbit]++;
                numberUseful++;
                double value = solution[i];
                if (fabs(value - floor(value + 0.5)) > 1.0e-5)
                  active[iOrbit]++;
              }
            }
          }
        } else {
          // all
          for (int i = 0; i < numberColumns; i++) {
            int iOrbit = orbits[i];
            if (iOrbit >= 0) {
              counts[iOrbit]++;
              numberUseful++;
              double value = solution[i];
              if (fabs(value - floor(value + 0.5)) > 1.0e-5)
                active[iOrbit]++;
            }
          }
        }
        int iOrbit = -1;
#define LONGEST 1
#if LONGEST
        // choose longest (and most active)
        int maxOrbit = 0;
        int maxActive = 0;
        for (int i = 0; i < numberUsefulOrbits; i++) {
          if (counts[i] > maxOrbit) {
            maxOrbit = counts[i];
            maxActive = active[i];
            iOrbit = i;
          } else if (counts[i] == maxOrbit && active[i] > maxActive) {
            maxActive = active[i];
            iOrbit = i;
          }
        }
#else
        // choose closest to 2
        int minOrbit = numberColumns + 1;
        for (int i = 0; i < numberUsefulOrbits; i++) {
          if (counts[i] > 1 && counts[i] < minOrbit) {
            minOrbit = counts[i];
            iOrbit = i;
          }
        }
#endif
        delete[] counts;
        if (!numberUseful)
          break;
        // take largest
        const double *solution = solver->getColSolution();
        double *size = new double[numberColumns];
        int *which = new int[numberColumns];
        int nIn = 0;
        for (int i = 0; i < numberColumns; i++) {
          if (orbits[i] == iOrbit) {
            size[nIn] = -solution[i];
            which[nIn++] = i;
          }
        }
        if (nIn > 1) {
          // printf("Using orbit length %d\n",nIn);
          CoinSort_2(size, size + nIn, which);
          size[0] = 1.0;
          size[1] = -1.0;
#if LONGEST == 0
          solver->addRow(2, which, size, 0.0, COIN_DBL_MAX);
          numberAdded++;
#elif LONGEST == 1
          for (int i = 0; i < nIn - 1; i++) {
            solver->addRow(2, which + i, size, 0.0, COIN_DBL_MAX);
            numberAdded++;
          }
#else
          for (int i = 0; i < nIn - 1; i++) {
            solver->addRow(2, which, size, 0.0, COIN_DBL_MAX);
            which[1] = which[2 + i];
            numberAdded++;
          }
#endif
          numberPasses++;
          if (numberPasses < maxPass)
            changed = true;
        }
        delete[] size;
        delete[] which;
      }
    }
  }
  if (numberAdded) {
    char general[100];
    if (numberPasses < maxPass)
      sprintf(general, "%d constraints added in %d passes", numberAdded,
        numberPasses);
    else
      sprintf(
        general,
        "%d constraints added in %d passes (maximum) - must be better way",
        numberAdded, numberPasses);
    model.messageHandler()->message(CBC_GENERAL, model.messages())
      << general << CoinMessageEol;
#ifdef SAVE_NAUTY
    OsiClpSolverInterface *clpSolver = getClpSolver(solver);
    ClpSimplex *lpSolver = clpSolver->getModelPtr();
    char name[100];
    strcpy(name, lpSolver->problemName().c_str());
    strcat(name, "_nauty");
    printf("saving model on %s\n", name);
    solver->writeMps(name);
#endif
  }
#ifndef REALLY_CHANGE
  CbcRowCuts *globalCuts = model.globalCuts();
  int numberRows = solver->getNumRows();
  if (numberRows > numberOriginalRows) {
    const CoinPackedMatrix *rowCopy = solver->getMatrixByRow();
    const int *column = rowCopy->getIndices();
    const int *rowLength = rowCopy->getVectorLengths();
    const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
    const double *elements = rowCopy->getElements();
    const double *rowLower = solver->getRowLower();
    const double *rowUpper = solver->getRowUpper();
    for (int iRow = numberOriginalRows; iRow < numberRows; iRow++) {
      OsiRowCut rc;
      rc.setLb(rowLower[iRow]);
      rc.setUb(rowUpper[iRow]);
      CoinBigIndex start = rowStart[iRow];
      rc.setRow(rowLength[iRow], column + start, elements + start, false);
      globalCuts->addCutIfNotDuplicate(rc);
    }
  }
  model.swapSolver(solverOriginal);
  delete solver;
#endif
  return numberAdded;
}
#endif

/*
  Version 1.00.00 November 16 2005.
  This is to stop me (JJF) messing about too much.
  Tuning changes should be noted here.
  The testing next version may be activated by CBC_NEXT_VERSION
  This applies to OsiClp, Clp etc
  Version 1.00.01 November 24 2005
  Added several classes for advanced users.  This can't affect code (if you
  don't use it) Made some tiny changes (for N way branching) which should not
  change anything. CbcNWay object class - for N way branching this also allows
  use of CbcConsequence class. CbcBranchAllDifferent object class - for
  branching on general integer variables to stop them having same value so
  branches are x >= y+1 and x <= y-1. Added two new Cgl classes -
  CglAllDifferent which does column fixing (too slowly) and CglStored which just
  has a list of cuts which can be activated. Modified preprocess option to SOS
  Version 1.00.02 December 9 2005
  Added use of CbcStrategy to do clean preprocessing
  Added use of referenceSolver for cleaner repetition of Cbc
  Version 1.01.00 February 2 2006
  Added first try at Ampl interface
  Version 1.04 June 2007
  Goes parallel
  Version 2.00 September 2007
  Improvements to feaspump
  Source code changes so up to 2.0
*/
