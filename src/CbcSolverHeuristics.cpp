// Copyright (C) 2007, International Business Machines
// Corporation and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).

/*! \file CbcSolverHeuristics.cpp
    \brief Second level routines for the cbc stand-alone solver.
*/

#include "CbcConfig.h"

#include "CoinPragma.hpp"
#include "CoinTime.hpp"

#include "OsiAuxInfo.hpp"
#include "OsiClpSolverInterface.hpp"

#include "ClpPresolve.hpp"
#include "ClpSimplexOther.hpp"

#include "CbcParam.hpp"
#include "CbcModel.hpp"
#include "CbcHeuristicLocal.hpp"
#include "CbcHeuristicPivotAndFix.hpp"
// #include "CbcHeuristicPivotAndComplement.hpp"
#include "CbcHeuristicDW.hpp"
#include "CbcHeuristicFPump.hpp"
#include "CbcHeuristicFeasibilityJump.hpp"
#include "CbcHeuristicKernelPump.hpp"
#include "CbcHeuristicGreedy.hpp"
#include "CbcHeuristicSppGrasp.hpp"
#include "CbcHeuristicRINS.hpp"
#include "CbcHeuristicRandRound.hpp"
#include "CbcHeuristicVND.hpp"
#include "CbcHeuristicDiveCoefficient.hpp"
#include "CbcHeuristicDiveFractional.hpp"
#include "CbcHeuristicDiveGuided.hpp"
#include "CbcHeuristicDiveLineSearch.hpp"
#include "CbcHeuristicDivePseudoCost.hpp"
#include "CbcHeuristicDiveVectorLength.hpp"
#include "CbcParameters.hpp"
#include "CbcProblemClassifier.hpp"
#include "CbcStrategy.hpp"
#include "CbcSolverHeuristics.hpp"

void configureSppGraspCoverageTuning(CbcHeuristicSppGrasp &heuristic, CbcParameters &parameters,
  const std::string &stage)
{
  const std::string path = parameters[CbcParam::SPPGRASPTUNINGPROFILE]->strVal();
  if (path.empty()) {
    heuristic.setCoverageTuningProfile(path, std::vector< std::string >(), NULL, stage);
    return;
  }
  const std::pair< CbcParam::CbcParamCode, const char * > options[] = {
    { CbcParam::SPPGRASPWORK, "maxwork" },
    { CbcParam::SPPGRASPWORK, "totalwork" },
    { CbcParam::SPPGRASPNOIMPROVE, "noimp" },
    { CbcParam::SPPGRASPARTIFICIAL, "artificial" },
    { CbcParam::SPPGRASPDESTROYROWS, "drows" },
    { CbcParam::SPPGRASPSTALL, "stall" },
    { CbcParam::SPPGRASPDESTROYGROW, "dgrow" },
    { CbcParam::SPPGRASPRELATEDROWS, "related" },
    { CbcParam::SPPGRASPREALSTALLWORK, "realstallwork" }
  };
  std::vector< std::string > explicitOverrides;
  for (size_t i = 0; i < sizeof(options) / sizeof(options[0]); ++i)
    if (parameters[options[i].first]->isUserSet())
      explicitOverrides.push_back(options[i].second);
  std::string reason;
  if (!heuristic.setCoverageTuningProfile(path, explicitOverrides, &reason, stage))
    fprintf(stderr, "%s; retaining legacy SppGrasp parameters\n", reason.c_str());
}

// Crunch down model
void crunchIt(ClpSimplex *model)
{
#ifdef JJF_ZERO
  model->dual();
#else
  int numberColumns = model->numberColumns();
  int numberRows = model->numberRows();
  // Use dual region
  double *rhs = model->dualRowSolution();
  int *whichRow = new int[3 * numberRows];
  int *whichColumn = new int[2 * numberColumns];
  int nBound;
  ClpSimplex *small = static_cast< ClpSimplexOther * >(model)->crunch(
    rhs, whichRow, whichColumn, nBound, false, false);
  if (small) {
    small->dual();
    if (small->problemStatus() == 0) {
      model->setProblemStatus(0);
      static_cast< ClpSimplexOther * >(model)->afterCrunch(*small, whichRow,
        whichColumn, nBound);
    } else if (small->problemStatus() != 3) {
      model->setProblemStatus(1);
    } else {
      if (small->problemStatus() == 3) {
        // may be problems
        small->computeObjectiveValue();
        model->setObjectiveValue(small->objectiveValue());
        model->setProblemStatus(3);
      } else {
        model->setProblemStatus(3);
      }
    }
    delete small;
  } else {
    model->setProblemStatus(1);
  }
  delete[] whichRow;
  delete[] whichColumn;
#endif
}
/*
  On input
  doAction - 0 just fix in original and return NULL
             1 return fixed non-presolved solver
             2 as one but use presolve Inside this
             3 use presolve and fix ones with large cost
             ? do heuristics and set best solution
             ? do BAB and just set best solution
             10+ then use lastSolution and relax a few
             -2 cleanup afterwards if using 2
  On output - number fixed
*/
OsiClpSolverInterface *fixVubs(CbcModel &model, int skipZero2, int &doAction,
  CoinMessageHandler * /*generalMessageHandler*/,
  const double *lastSolution, double dextra[6],
  int extra[5])
{
  if (doAction == 11 && !lastSolution)
    lastSolution = model.bestSolution();
  assert(((doAction >= 0 && doAction <= 3) && !lastSolution) || (doAction == 11 && lastSolution));
  double fractionIntFixed = dextra[3];
  double fractionFixed = dextra[4];
  double fixAbove = dextra[2];
  double fixAboveValue = (dextra[5] > 0.0) ? dextra[5] : 1.0;
#ifdef COIN_DETAIL
  double time1 = CoinCpuTime();
#endif
  int leaveIntFree = extra[1];
  OsiSolverInterface *originalSolver = model.solver();
  OsiClpSolverInterface *originalClpSolver = getClpSolver(originalSolver);
  ClpSimplex *originalLpSolver = originalClpSolver->getModelPtr();
  int *originalColumns = NULL;
  OsiClpSolverInterface *clpSolver;
  ClpSimplex *lpSolver;
  ClpPresolve pinfo;
  assert(originalSolver->getObjSense() > 0);
  if (doAction == 2 || doAction == 3) {
    double *saveLB = NULL;
    double *saveUB = NULL;
    int numberColumns = originalLpSolver->numberColumns();
    if (fixAbove > 0.0) {
#ifdef COIN_DETAIL
      double time1 = CoinCpuTime();
#endif
      originalClpSolver->initialSolve();
      COIN_DETAIL_PRINT(
        printf("first solve took %g seconds\n", CoinCpuTime() - time1));
      double *columnLower = originalLpSolver->columnLower();
      double *columnUpper = originalLpSolver->columnUpper();
      const double *solution = originalLpSolver->primalColumnSolution();
      saveLB = CoinCopyOfArray(columnLower, numberColumns);
      saveUB = CoinCopyOfArray(columnUpper, numberColumns);
      const double *objective = originalLpSolver->getObjCoefficients();
      int iColumn;
      int nFix = 0;
      int nArt = 0;
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (objective[iColumn] > fixAbove) {
          if (solution[iColumn] < columnLower[iColumn] + 1.0e-8) {
            columnUpper[iColumn] = columnLower[iColumn];
            nFix++;
          } else {
            nArt++;
          }
        } else if (objective[iColumn] < -fixAbove) {
          if (solution[iColumn] > columnUpper[iColumn] - 1.0e-8) {
            columnLower[iColumn] = columnUpper[iColumn];
            nFix++;
          } else {
            nArt++;
          }
        }
      }
      COIN_DETAIL_PRINT(
        printf("%d artificials fixed, %d left as in solution\n", nFix, nArt));
      lpSolver = pinfo.presolvedModel(*originalLpSolver, 1.0e-8, true, 10);
      if (!lpSolver || doAction == 2) {
        // take off fixing in original
        memcpy(columnLower, saveLB, numberColumns * sizeof(double));
        memcpy(columnUpper, saveUB, numberColumns * sizeof(double));
      }
      delete[] saveLB;
      delete[] saveUB;
      if (!lpSolver) {
        // try again
        pinfo.destroyPresolve();
        lpSolver = pinfo.presolvedModel(*originalLpSolver, 1.0e-8, true, 10);
        assert(lpSolver);
      }
    } else {
      lpSolver = pinfo.presolvedModel(*originalLpSolver, 1.0e-8, true, 10);
      assert(lpSolver);
    }
    clpSolver = new OsiClpSolverInterface(lpSolver, true);
    assert(lpSolver == clpSolver->getModelPtr());
    numberColumns = lpSolver->numberColumns();
    originalColumns = CoinCopyOfArray(pinfo.originalColumns(), numberColumns);
    doAction = 1;
  } else {
    OsiSolverInterface *solver = originalSolver->clone();
    clpSolver = getClpSolver(solver);
    lpSolver = clpSolver->getModelPtr();
  }
  // Tighten bounds
  lpSolver->tightenPrimalBounds(0.0, 11, true);
  int numberColumns = clpSolver->getNumCols();
  double *saveColumnLower = CoinCopyOfArray(lpSolver->columnLower(), numberColumns);
  double *saveColumnUpper = CoinCopyOfArray(lpSolver->columnUpper(), numberColumns);
  // char generalPrint[200];
  const double *objective = lpSolver->getObjCoefficients();
  double *columnLower = lpSolver->columnLower();
  double *columnUpper = lpSolver->columnUpper();
  int numberRows = clpSolver->getNumRows();
  int iRow, iColumn;

  // Row copy
  CoinPackedMatrix matrixByRow(*clpSolver->getMatrixByRow());
  const double *elementByRow = matrixByRow.getElements();
  const int *column = matrixByRow.getIndices();
  const CoinBigIndex *rowStart = matrixByRow.getVectorStarts();
  const int *rowLength = matrixByRow.getVectorLengths();

  // Column copy
  CoinPackedMatrix matrixByCol(*clpSolver->getMatrixByCol());
  // const double * element = matrixByCol.getElements();
  const int *row = matrixByCol.getIndices();
  const CoinBigIndex *columnStart = matrixByCol.getVectorStarts();
  const int *columnLength = matrixByCol.getVectorLengths();

  const double *rowLower = clpSolver->getRowLower();
  const double *rowUpper = clpSolver->getRowUpper();

  // Get maximum size of VUB tree
  // otherColumn is one fixed to 0 if this one zero
  CoinBigIndex nEl = matrixByCol.getNumElements();
  CoinBigIndex *fixColumn = new CoinBigIndex[numberColumns + 1];
  int *otherColumn = new int[nEl];
  int *fix = new int[numberColumns];
  char *mark = new char[numberColumns];
  memset(mark, 0, numberColumns);
  int numberInteger = 0;
  int numberOther = 0;
  fixColumn[0] = 0;
  double large = lpSolver->largeValue(); // treat bounds > this as infinite
#ifndef NDEBUG
  double large2 = 1.0e10 * large;
#endif
  double tolerance = lpSolver->primalTolerance();
  int *check = new int[numberRows];
  for (iRow = 0; iRow < numberRows; iRow++) {
    check[iRow] = -2; // don't check
    if (rowLower[iRow] < -1.0e6 && rowUpper[iRow] > 1.0e6)
      continue; // unlikely
    // possible row
    int numberPositive = 0;
    int iPositive = -1;
    int numberNegative = 0;
    int iNegative = -1;
    CoinBigIndex rStart = rowStart[iRow];
    CoinBigIndex rEnd = rowStart[iRow] + rowLength[iRow];
    CoinBigIndex j;
    int kColumn;
    for (j = rStart; j < rEnd; ++j) {
      double value = elementByRow[j];
      kColumn = column[j];
      if (columnUpper[kColumn] > columnLower[kColumn]) {
        if (value > 0.0) {
          numberPositive++;
          iPositive = kColumn;
        } else {
          numberNegative++;
          iNegative = kColumn;
        }
      }
    }
    if (numberPositive == 1 && numberNegative == 1)
      check[iRow] = -1; // try both
    if (numberPositive == 1 && rowLower[iRow] > -1.0e20)
      check[iRow] = iPositive;
    else if (numberNegative == 1 && rowUpper[iRow] < 1.0e20)
      check[iRow] = iNegative;
  }
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    fix[iColumn] = -1;
    if (columnUpper[iColumn] > columnLower[iColumn] + 1.0e-8) {
      if (clpSolver->isInteger(iColumn))
        numberInteger++;
      if (columnLower[iColumn] == 0.0) {
        bool infeasible = false;
        fix[iColumn] = 0;
        // fake upper bound
        double saveUpper = columnUpper[iColumn];
        columnUpper[iColumn] = 0.0;
        for (CoinBigIndex i = columnStart[iColumn];
          i < columnStart[iColumn] + columnLength[iColumn]; i++) {
          iRow = row[i];
          if (check[iRow] != -1 && check[iRow] != iColumn)
            continue; // unlikely
          // possible row
          int infiniteUpper = 0;
          int infiniteLower = 0;
          double maximumUp = 0.0;
          double maximumDown = 0.0;
          double newBound;
          CoinBigIndex rStart = rowStart[iRow];
          CoinBigIndex rEnd = rowStart[iRow] + rowLength[iRow];
          CoinBigIndex j;
          int kColumn;
          // Compute possible lower and upper ranges
          for (j = rStart; j < rEnd; ++j) {
            double value = elementByRow[j];
            kColumn = column[j];
            if (value > 0.0) {
              if (columnUpper[kColumn] >= large) {
                ++infiniteUpper;
              } else {
                maximumUp += columnUpper[kColumn] * value;
              }
              if (columnLower[kColumn] <= -large) {
                ++infiniteLower;
              } else {
                maximumDown += columnLower[kColumn] * value;
              }
            } else if (value < 0.0) {
              if (columnUpper[kColumn] >= large) {
                ++infiniteLower;
              } else {
                maximumDown += columnUpper[kColumn] * value;
              }
              if (columnLower[kColumn] <= -large) {
                ++infiniteUpper;
              } else {
                maximumUp += columnLower[kColumn] * value;
              }
            }
          }
          // Build in a margin of error
          maximumUp += 1.0e-8 * fabs(maximumUp);
          maximumDown -= 1.0e-8 * fabs(maximumDown);
          double maxUp = maximumUp + infiniteUpper * 1.0e31;
          double maxDown = maximumDown - infiniteLower * 1.0e31;
          if (maxUp <= rowUpper[iRow] + tolerance && maxDown >= rowLower[iRow] - tolerance) {
            // printf("Redundant row in vubs %d\n",iRow);
          } else {
            if (maxUp < rowLower[iRow] - 100.0 * tolerance || maxDown > rowUpper[iRow] + 100.0 * tolerance) {
              infeasible = true;
              break;
            }
            double lower = rowLower[iRow];
            double upper = rowUpper[iRow];
            for (j = rStart; j < rEnd; ++j) {
              double value = elementByRow[j];
              kColumn = column[j];
              double nowLower = columnLower[kColumn];
              double nowUpper = columnUpper[kColumn];
              if (value > 0.0) {
                // positive value
                if (lower > -large) {
                  if (!infiniteUpper) {
                    assert(nowUpper < large2);
                    newBound = nowUpper + (lower - maximumUp) / value;
                    // relax if original was large
                    if (fabs(maximumUp) > 1.0e8)
                      newBound -= 1.0e-12 * fabs(maximumUp);
                  } else if (infiniteUpper == 1 && nowUpper > large) {
                    newBound = (lower - maximumUp) / value;
                    // relax if original was large
                    if (fabs(maximumUp) > 1.0e8)
                      newBound -= 1.0e-12 * fabs(maximumUp);
                  } else {
                    newBound = -COIN_DBL_MAX;
                  }
                  if (newBound > nowLower + 1.0e-12 && newBound > -large) {
                    // Tighten the lower bound
                    // check infeasible (relaxed)
                    if (nowUpper < newBound) {
                      if (nowUpper - newBound < -100.0 * tolerance) {
                        infeasible = true;
                        break;
                      }
                    }
                  }
                }
                if (upper < large) {
                  if (!infiniteLower) {
                    assert(nowLower > -large2);
                    newBound = nowLower + (upper - maximumDown) / value;
                    // relax if original was large
                    if (fabs(maximumDown) > 1.0e8)
                      newBound += 1.0e-12 * fabs(maximumDown);
                  } else if (infiniteLower == 1 && nowLower < -large) {
                    newBound = (upper - maximumDown) / value;
                    // relax if original was large
                    if (fabs(maximumDown) > 1.0e8)
                      newBound += 1.0e-12 * fabs(maximumDown);
                  } else {
                    newBound = COIN_DBL_MAX;
                  }
                  if (newBound < nowUpper - 1.0e-12 && newBound < large) {
                    // Tighten the upper bound
                    // check infeasible (relaxed)
                    if (nowLower > newBound) {
                      if (newBound - nowLower < -100.0 * tolerance) {
                        infeasible = true;
                        break;
                      } else {
                        newBound = nowLower;
                      }
                    }
                    if (!newBound || (clpSolver->isInteger(kColumn) && newBound < 0.999)) {
                      // fix to zero
                      if (!mark[kColumn]) {
                        otherColumn[numberOther++] = kColumn;
                        mark[kColumn] = 1;
                        if (check[iRow] == -1)
                          check[iRow] = iColumn;
                        else
                          assert(check[iRow] == iColumn);
                      }
                    }
                  }
                }
              } else {
                // negative value
                if (lower > -large) {
                  if (!infiniteUpper) {
                    assert(nowLower < large2);
                    newBound = nowLower + (lower - maximumUp) / value;
                    // relax if original was large
                    if (fabs(maximumUp) > 1.0e8)
                      newBound += 1.0e-12 * fabs(maximumUp);
                  } else if (infiniteUpper == 1 && nowLower < -large) {
                    newBound = (lower - maximumUp) / value;
                    // relax if original was large
                    if (fabs(maximumUp) > 1.0e8)
                      newBound += 1.0e-12 * fabs(maximumUp);
                  } else {
                    newBound = COIN_DBL_MAX;
                  }
                  if (newBound < nowUpper - 1.0e-12 && newBound < large) {
                    // Tighten the upper bound
                    // check infeasible (relaxed)
                    if (nowLower > newBound) {
                      if (newBound - nowLower < -100.0 * tolerance) {
                        infeasible = true;
                        break;
                      } else {
                        newBound = nowLower;
                      }
                    }
                    if (!newBound || (clpSolver->isInteger(kColumn) && newBound < 0.999)) {
                      // fix to zero
                      if (!mark[kColumn]) {
                        otherColumn[numberOther++] = kColumn;
                        mark[kColumn] = 1;
                        if (check[iRow] == -1)
                          check[iRow] = iColumn;
                        else
                          assert(check[iRow] == iColumn);
                      }
                    }
                  }
                }
                if (upper < large) {
                  if (!infiniteLower) {
                    assert(nowUpper < large2);
                    newBound = nowUpper + (upper - maximumDown) / value;
                    // relax if original was large
                    if (fabs(maximumDown) > 1.0e8)
                      newBound -= 1.0e-12 * fabs(maximumDown);
                  } else if (infiniteLower == 1 && nowUpper > large) {
                    newBound = (upper - maximumDown) / value;
                    // relax if original was large
                    if (fabs(maximumDown) > 1.0e8)
                      newBound -= 1.0e-12 * fabs(maximumDown);
                  } else {
                    newBound = -COIN_DBL_MAX;
                  }
                  if (newBound > nowLower + 1.0e-12 && newBound > -large) {
                    // Tighten the lower bound
                    // check infeasible (relaxed)
                    if (nowUpper < newBound) {
                      if (nowUpper - newBound < -100.0 * tolerance) {
                        infeasible = true;
                        break;
                      }
                    }
                  }
                }
              }
            }
          }
        }
        for (CoinBigIndex i = fixColumn[iColumn]; i < numberOther; i++)
          mark[otherColumn[i]] = 0;
        // reset bound unless infeasible
        if (!infeasible || !clpSolver->isInteger(iColumn))
          columnUpper[iColumn] = saveUpper;
        else if (clpSolver->isInteger(iColumn))
          columnLower[iColumn] = 1.0;
      }
    }
    fixColumn[iColumn + 1] = numberOther;
  }
  delete[] check;
  delete[] mark;
  // Now do reverse way
  int *counts = new int[numberColumns];
  CoinZeroN(counts, numberColumns);
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    for (CoinBigIndex i = fixColumn[iColumn]; i < fixColumn[iColumn + 1]; i++)
      counts[otherColumn[i]]++;
  }
  numberOther = 0;
  CoinBigIndex *fixColumn2 = new CoinBigIndex[numberColumns + 1];
  int *otherColumn2 = new int[fixColumn[numberColumns]];
  fixColumn2[0] = 0;
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    numberOther += counts[iColumn];
    counts[iColumn] = 0;
    fixColumn2[iColumn + 1] = numberOther;
  }
  // Create other way
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    for (CoinBigIndex i = fixColumn[iColumn]; i < fixColumn[iColumn + 1]; i++) {
      int jColumn = otherColumn[i];
      CoinBigIndex put = fixColumn2[jColumn] + counts[jColumn];
      counts[jColumn]++;
      otherColumn2[put] = iColumn;
    }
  }
  // get top layer i.e. those which are not fixed by any other
  int kLayer = 0;
  while (true) {
    int numberLayered = 0;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (fix[iColumn] == kLayer) {
        for (CoinBigIndex i = fixColumn2[iColumn]; i < fixColumn2[iColumn + 1];
          i++) {
          int jColumn = otherColumn2[i];
          if (fix[jColumn] == kLayer) {
            fix[iColumn] = kLayer + 100;
          }
        }
      }
      if (fix[iColumn] == kLayer) {
        numberLayered++;
      }
    }
    if (numberLayered) {
      kLayer += 100;
    } else {
      break;
    }
  }
  for (int iPass = 0; iPass < 2; iPass++) {
    for (int jLayer = 0; jLayer < kLayer; jLayer++) {
      int check[] = { -1, 0, 1, 2, 3, 4, 5, 10,
        50, 100, 500, 1000, 5000, 10000, COIN_INT_MAX };
      int nCheck = static_cast< int >(sizeof(check) / sizeof(int));
      int countsI[20];
      int countsC[20];
      assert(nCheck <= 20);
      memset(countsI, 0, nCheck * sizeof(int));
      memset(countsC, 0, nCheck * sizeof(int));
      check[nCheck - 1] = numberColumns;
      int numberLayered = 0;
      int numberInteger = 0;
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (fix[iColumn] == jLayer) {
          numberLayered++;
          int nFix = static_cast< int >(fixColumn[iColumn + 1] - fixColumn[iColumn]);
          if (iPass) {
            // just integers
            nFix = 0;
            for (CoinBigIndex i = fixColumn[iColumn];
              i < fixColumn[iColumn + 1]; i++) {
              int jColumn = otherColumn[i];
              if (clpSolver->isInteger(jColumn))
                nFix++;
            }
          }
          int iFix;
          for (iFix = 0; iFix < nCheck; iFix++) {
            if (nFix <= check[iFix])
              break;
          }
          assert(iFix < nCheck);
          if (clpSolver->isInteger(iColumn)) {
            numberInteger++;
            countsI[iFix]++;
          } else {
            countsC[iFix]++;
          }
        }
      }
#ifdef COIN_DETAIL
      if (numberLayered) {
        printf("%d (%d integer) at priority %d\n", numberLayered, numberInteger,
          1 + (jLayer / 100));
        char buffer[50];
        for (int i = 1; i < nCheck; i++) {
          if (countsI[i] || countsC[i]) {
            if (i == 1)
              sprintf(buffer, " ==    zero            ");
            else if (i < nCheck - 1)
              sprintf(buffer, "> %6d and <= %6d ", check[i - 1], check[i]);
            else
              sprintf(buffer, "> %6d                ", check[i - 1]);
            printf("%s %8d integers and %8d continuous\n", buffer, countsI[i],
              countsC[i]);
          }
        }
      }
#endif
    }
  }
  delete[] counts;
  // Now do fixing
  {
    // switch off presolve and up weight
    ClpSolve solveOptions;
    // solveOptions.setPresolveType(ClpSolve::presolveOff,0);
    solveOptions.setSolveType(ClpSolve::usePrimalorSprint);
    // solveOptions.setSpecialOption(1,3,30); // sprint
    int numberColumns = lpSolver->numberColumns();
    int iColumn;
    bool allSlack = true;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (lpSolver->getColumnStatus(iColumn) == ClpSimplex::basic) {
        allSlack = false;
        break;
      }
    }
    if (allSlack)
      solveOptions.setSpecialOption(1, 2, 50); // idiot
    lpSolver->setInfeasibilityCost(1.0e11);
    lpSolver->defaultFactorizationFrequency();
    if (doAction != 11)
      lpSolver->initialSolve(solveOptions);
    double *columnLower = lpSolver->columnLower();
    double *columnUpper = lpSolver->columnUpper();
    double *fullSolution = lpSolver->primalColumnSolution();
    const double *dj = lpSolver->dualColumnSolution();
    int iPass = 0;
#define MAXPROB 2
    ClpSimplex models[MAXPROB];
    int kPass = -1;
    int kLayer = 0;
    int skipZero = 0;
    if (skipZero2 == -1)
      skipZero2 = 40; //-1;
    /* 0 fixed to 0 by choice
           1 lb of 1 by choice
           2 fixed to 0 by another
           3 as 2 but this go
           -1 free
        */
    char *state = new char[numberColumns];
    for (iColumn = 0; iColumn < numberColumns; iColumn++)
      state[iColumn] = -1;
    while (true) {
      double largest = -0.1;
      double smallest = 1.1;
      int iLargest = -1;
      int iSmallest = -1;
      int atZero = 0;
      int atOne = 0;
      int toZero = 0;
      int toOne = 0;
      int numberFree = 0;
      int numberGreater = 0;
      columnLower = lpSolver->columnLower();
      columnUpper = lpSolver->columnUpper();
      fullSolution = lpSolver->primalColumnSolution();
      if (doAction == 11) {
        {
          double *columnLower = lpSolver->columnLower();
          double *columnUpper = lpSolver->columnUpper();
          //	  lpSolver->dual();
          memcpy(columnLower, saveColumnLower, numberColumns * sizeof(double));
          memcpy(columnUpper, saveColumnUpper, numberColumns * sizeof(double));
          //	  lpSolver->dual();
          int iColumn;
          for (iColumn = 0; iColumn < numberColumns; iColumn++) {
            if (columnUpper[iColumn] > columnLower[iColumn] + 1.0e-8) {
              if (clpSolver->isInteger(iColumn)) {
                double value = lastSolution[iColumn];
                int iValue = static_cast< int >(value + 0.5);
                assert(fabs(value - static_cast< double >(iValue)) < 1.0e-3);
                assert(iValue >= columnLower[iColumn] && iValue <= columnUpper[iColumn]);
                columnLower[iColumn] = iValue;
                columnUpper[iColumn] = iValue;
              }
            }
          }
          lpSolver->initialSolve(solveOptions);
          memcpy(columnLower, saveColumnLower, numberColumns * sizeof(double));
          memcpy(columnUpper, saveColumnUpper, numberColumns * sizeof(double));
        }
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          if (columnUpper[iColumn] > columnLower[iColumn] + 1.0e-8) {
            if (clpSolver->isInteger(iColumn)) {
              double value = lastSolution[iColumn];
              int iValue = static_cast< int >(value + 0.5);
              assert(fabs(value - static_cast< double >(iValue)) < 1.0e-3);
              assert(iValue >= columnLower[iColumn] && iValue <= columnUpper[iColumn]);
              if (!fix[iColumn]) {
                if (iValue == 0) {
                  state[iColumn] = 0;
                  assert(!columnLower[iColumn]);
                  columnUpper[iColumn] = 0.0;
                } else if (iValue == 1) {
                  state[iColumn] = 1;
                  columnLower[iColumn] = 1.0;
                } else {
                  // leave fixed
                  columnLower[iColumn] = iValue;
                  columnUpper[iColumn] = iValue;
                }
              } else if (iValue == 0) {
                state[iColumn] = 10;
                columnUpper[iColumn] = 0.0;
              } else {
                // leave fixed
                columnLower[iColumn] = iValue;
                columnUpper[iColumn] = iValue;
              }
            }
          }
        }
        int jLayer = 0;
        int nFixed = -1;
#ifdef COIN_DETAIL
        int nTotalFixed = 0;
#endif
        while (nFixed) {
          nFixed = 0;
          for (iColumn = 0; iColumn < numberColumns; iColumn++) {
            if (columnUpper[iColumn] == 0.0 && fix[iColumn] == jLayer) {
              for (CoinBigIndex i = fixColumn[iColumn];
                i < fixColumn[iColumn + 1]; i++) {
                int jColumn = otherColumn[i];
                if (columnUpper[jColumn]) {
                  bool canFix = true;
                  for (CoinBigIndex k = fixColumn2[jColumn];
                    k < fixColumn2[jColumn + 1]; k++) {
                    int kColumn = otherColumn2[k];
                    if (state[kColumn] == 1) {
                      canFix = false;
                      break;
                    }
                  }
                  if (canFix) {
                    columnUpper[jColumn] = 0.0;
                    nFixed++;
                  }
                }
              }
            }
          }
#ifdef COIN_DETAIL
          nTotalFixed += nFixed;
#endif
          jLayer += 100;
        }
        COIN_DETAIL_PRINT(printf(
          "This fixes %d variables in lower priorities\n", nTotalFixed));
        break;
      }
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (!clpSolver->isInteger(iColumn) || fix[iColumn] > kLayer)
          continue;
        // skip if fixes nothing
        if (fixColumn[iColumn + 1] - fixColumn[iColumn] <= skipZero2)
          continue;
        double value = fullSolution[iColumn];
        if (value > 1.00001) {
          numberGreater++;
          continue;
        }
        double lower = columnLower[iColumn];
        double upper = columnUpper[iColumn];
        if (lower == upper) {
          if (lower)
            atOne++;
          else
            atZero++;
          continue;
        }
        if (value < 1.0e-7) {
          toZero++;
          columnUpper[iColumn] = 0.0;
          state[iColumn] = 10;
          continue;
        }
        if (value > 1.0 - 1.0e-7) {
          toOne++;
          columnLower[iColumn] = 1.0;
          state[iColumn] = 1;
          continue;
        }
        numberFree++;
        // skip if fixes nothing
        if (fixColumn[iColumn + 1] - fixColumn[iColumn] <= skipZero)
          continue;
        if (value < smallest) {
          smallest = value;
          iSmallest = iColumn;
        }
        if (value > largest) {
          largest = value;
          iLargest = iColumn;
        }
      }
      if (toZero || toOne)
        COIN_DETAIL_PRINT(
          printf("%d at 0 fixed and %d at one fixed\n", toZero, toOne));
      COIN_DETAIL_PRINT(printf("%d variables free, %d fixed to 0, %d to 1 - "
                               "smallest %g, largest %g\n",
        numberFree, atZero, atOne, smallest, largest));
      if (numberGreater && !iPass)
        COIN_DETAIL_PRINT(
          printf("%d variables have value > 1.0\n", numberGreater));
      // skipZero2=0; // leave 0 fixing
      int jLayer = 0;
      int nFixed = -1;
#ifdef COIN_DETAIL
      int nTotalFixed = 0;
#endif
      while (nFixed) {
        nFixed = 0;
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          if (columnUpper[iColumn] == 0.0 && fix[iColumn] == jLayer) {
            for (CoinBigIndex i = fixColumn[iColumn];
              i < fixColumn[iColumn + 1]; i++) {
              int jColumn = otherColumn[i];
              if (columnUpper[jColumn]) {
                bool canFix = true;
                for (CoinBigIndex k = fixColumn2[jColumn];
                  k < fixColumn2[jColumn + 1]; k++) {
                  int kColumn = otherColumn2[k];
                  if (state[kColumn] == 1) {
                    canFix = false;
                    break;
                  }
                }
                if (canFix) {
                  columnUpper[jColumn] = 0.0;
                  nFixed++;
                }
              }
            }
          }
        }
#ifdef COIN_DETAIL
        nTotalFixed += nFixed;
#endif
        jLayer += 100;
      }
      COIN_DETAIL_PRINT(
        printf("This fixes %d variables in lower priorities\n", nTotalFixed));
      if (iLargest < 0 || numberFree <= leaveIntFree)
        break;
      double movement;
      int way;
      if (smallest <= 1.0 - largest && smallest < 0.2 && largest < fixAboveValue) {
        columnUpper[iSmallest] = 0.0;
        state[iSmallest] = 0;
        movement = smallest;
        way = -1;
      } else {
        columnLower[iLargest] = 1.0;
        state[iLargest] = 1;
        movement = 1.0 - largest;
        way = 1;
      }
      double saveObj = lpSolver->objectiveValue();
      iPass++;
      kPass = iPass % MAXPROB;
      models[kPass] = *lpSolver;
      if (way == -1) {
        // fix others
        for (CoinBigIndex i = fixColumn[iSmallest];
          i < fixColumn[iSmallest + 1]; i++) {
          int jColumn = otherColumn[i];
          if (state[jColumn] == -1) {
            columnUpper[jColumn] = 0.0;
            state[jColumn] = 3;
          }
        }
      }
      double maxCostUp = COIN_DBL_MAX;
      objective = lpSolver->getObjCoefficients();
      if (way == -1)
        maxCostUp = (1.0 - movement) * objective[iSmallest];
      lpSolver->setDualObjectiveLimit(saveObj + maxCostUp);
      crunchIt(lpSolver);
      double moveObj = lpSolver->objectiveValue() - saveObj;
      COIN_DETAIL_PRINT(printf("movement %s was %g costing %g\n",
        (way == -1) ? "down" : "up", movement, moveObj));
      if (way == -1 && (moveObj >= maxCostUp || lpSolver->status())) {
        // go up
        columnLower = models[kPass].columnLower();
        columnUpper = models[kPass].columnUpper();
        columnLower[iSmallest] = 1.0;
        columnUpper[iSmallest] = saveColumnUpper[iSmallest];
        *lpSolver = models[kPass];
        columnLower = lpSolver->columnLower();
        columnUpper = lpSolver->columnUpper();
        fullSolution = lpSolver->primalColumnSolution();
        dj = lpSolver->dualColumnSolution();
        columnLower[iSmallest] = 1.0;
        columnUpper[iSmallest] = saveColumnUpper[iSmallest];
        state[iSmallest] = 1;
        // unfix others
        for (CoinBigIndex i = fixColumn[iSmallest];
          i < fixColumn[iSmallest + 1]; i++) {
          int jColumn = otherColumn[i];
          if (state[jColumn] == 3) {
            columnUpper[jColumn] = saveColumnUpper[jColumn];
            state[jColumn] = -1;
          }
        }
        crunchIt(lpSolver);
      }
      models[kPass] = *lpSolver;
    }
    lpSolver->dual();
    COIN_DETAIL_PRINT(
      printf("Fixing took %g seconds\n", CoinCpuTime() - time1));
    columnLower = lpSolver->columnLower();
    columnUpper = lpSolver->columnUpper();
    fullSolution = lpSolver->primalColumnSolution();
    dj = lpSolver->dualColumnSolution();
    int *sort = new int[numberColumns];
    double *dsort = new double[numberColumns];
    int chunk = 20;
    int iRelax = 0;
    // double fractionFixed=6.0/8.0;
    // relax while lots fixed
    while (true) {
      if (skipZero2 > 10 && doAction < 10)
        break;
      iRelax++;
      int n = 0;
      // double sum0 = 0.0;
      // double sum00 = 0.0;
      // double sum1 = 0.0;
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (!clpSolver->isInteger(iColumn) || fix[iColumn] > kLayer)
          continue;
        // skip if fixes nothing
        if (fixColumn[iColumn + 1] - fixColumn[iColumn] == 0 && doAction < 10)
          continue;
        double djValue = dj[iColumn];
        if (state[iColumn] == 1) {
          assert(columnLower[iColumn]);
          assert(fullSolution[iColumn] > 0.1);
          if (djValue > 0.0) {
            // printf("YY dj of %d at %g is %g\n",iColumn,value,djValue);
            // sum1 += djValue;
            sort[n] = iColumn;
            dsort[n++] = -djValue;
          } else {
            // printf("dj of %d at %g is %g\n",iColumn,value,djValue);
          }
        } else if (state[iColumn] == 0 || state[iColumn] == 10) {
          assert(fullSolution[iColumn] < 0.1);
          assert(!columnUpper[iColumn]);
          double otherValue = 0.0;
          int nn = 0;
          for (CoinBigIndex i = fixColumn[iColumn]; i < fixColumn[iColumn + 1];
            i++) {
            int jColumn = otherColumn[i];
            if (columnUpper[jColumn] == 0.0) {
              if (dj[jColumn] < -1.0e-5) {
                nn++;
                otherValue += dj[jColumn]; // really need to look at rest
              }
            }
          }
          if (djValue < -1.0e-2 || otherValue < -1.0e-2) {
            // printf("XX dj of %d at %g is %g - %d out of %d contribute
            // %g\n",iColumn,value,djValue,
            // nn,fixColumn[iColumn+1]-fixColumn[iColumn],otherValue);
            if (djValue < 1.0e-8) {
              // sum0 -= djValue;
              // sum00 -= otherValue;
              sort[n] = iColumn;
              if (djValue < -1.0e-2)
                dsort[n++] = djValue + otherValue;
              else
                dsort[n++] = djValue + 0.001 * otherValue;
            }
          } else {
            // printf("dj of %d at %g is %g - no contribution from
            // %d\n",iColumn,value,djValue,
            //   fixColumn[iColumn+1]-fixColumn[iColumn]);
          }
        }
      }
      CoinSort_2(dsort, dsort + n, sort);
      double *originalColumnLower = saveColumnLower;
      double *originalColumnUpper = saveColumnUpper;
      double *lo = CoinCopyOfArray(columnLower, numberColumns);
      double *up = CoinCopyOfArray(columnUpper, numberColumns);
      for (int k = 0; k < std::min(chunk, n); k++) {
        iColumn = sort[k];
        state[iColumn] = -2;
      }
      memcpy(columnLower, originalColumnLower, numberColumns * sizeof(double));
      memcpy(columnUpper, originalColumnUpper, numberColumns * sizeof(double));
      int nFixed = 0;
      int nFixed0 = 0;
      int nFixed1 = 0;
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (state[iColumn] == 0 || state[iColumn] == 10) {
          columnUpper[iColumn] = 0.0;
          assert(lo[iColumn] == 0.0);
          nFixed++;
          nFixed0++;
          for (CoinBigIndex i = fixColumn[iColumn]; i < fixColumn[iColumn + 1];
            i++) {
            int jColumn = otherColumn[i];
            if (columnUpper[jColumn]) {
              bool canFix = true;
              for (CoinBigIndex k = fixColumn2[jColumn];
                k < fixColumn2[jColumn + 1]; k++) {
                int kColumn = otherColumn2[k];
                if (state[kColumn] == 1 || state[kColumn] == -2) {
                  canFix = false;
                  break;
                }
              }
              if (canFix) {
                columnUpper[jColumn] = 0.0;
                assert(lo[jColumn] == 0.0);
                nFixed++;
              }
            }
          }
        } else if (state[iColumn] == 1) {
          columnLower[iColumn] = 1.0;
          nFixed1++;
        }
      }
      COIN_DETAIL_PRINT(
        printf("%d fixed %d orig 0 %d 1\n", nFixed, nFixed0, nFixed1));
      int jLayer = 0;
      nFixed = -1;
#ifdef COIN_DETAIL
      int nTotalFixed = 0;
#endif
      while (nFixed) {
        nFixed = 0;
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          if (columnUpper[iColumn] == 0.0 && fix[iColumn] == jLayer) {
            for (CoinBigIndex i = fixColumn[iColumn];
              i < fixColumn[iColumn + 1]; i++) {
              int jColumn = otherColumn[i];
              if (columnUpper[jColumn]) {
                bool canFix = true;
                for (CoinBigIndex k = fixColumn2[jColumn];
                  k < fixColumn2[jColumn + 1]; k++) {
                  int kColumn = otherColumn2[k];
                  if (state[kColumn] == 1 || state[kColumn] == -2) {
                    canFix = false;
                    break;
                  }
                }
                if (canFix) {
                  columnUpper[jColumn] = 0.0;
                  assert(lo[jColumn] == 0.0);
                  nFixed++;
                }
              }
            }
          }
        }
#ifdef COIN_DETAIL
        nTotalFixed += nFixed;
#endif
        jLayer += 100;
      }
      nFixed = 0;
      int nFixedI = 0;
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (columnLower[iColumn] == columnUpper[iColumn]) {
          if (clpSolver->isInteger(iColumn))
            nFixedI++;
          nFixed++;
        }
      }
      COIN_DETAIL_PRINT(
        printf("This fixes %d variables in lower priorities - total %d (%d "
               "integer) - all target %d, int target %d\n",
          nTotalFixed, nFixed, nFixedI,
          static_cast< int >(fractionFixed * numberColumns),
          static_cast< int >(fractionIntFixed * numberInteger)));
      int nBad = 0;
      int nRelax = 0;
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (lo[iColumn] < columnLower[iColumn] || up[iColumn] > columnUpper[iColumn]) {
          COIN_DETAIL_PRINT(printf("bad %d old %g %g, new %g %g\n", iColumn,
            lo[iColumn], up[iColumn],
            columnLower[iColumn], columnUpper[iColumn]));
          nBad++;
        }
        if (lo[iColumn] > columnLower[iColumn] || up[iColumn] < columnUpper[iColumn]) {
          nRelax++;
        }
      }
      COIN_DETAIL_PRINT(printf("%d relaxed\n", nRelax));
      if (iRelax > 20 && nRelax == chunk)
        nRelax = 0;
      if (iRelax > 50)
        nRelax = 0;
      assert(!nBad);
      delete[] lo;
      delete[] up;
      lpSolver->primal(1);
      if (nFixed < fractionFixed * numberColumns || nFixedI < fractionIntFixed * numberInteger || !nRelax)
        break;
    }
    delete[] state;
    delete[] sort;
    delete[] dsort;
  }
  delete[] fix;
  delete[] fixColumn;
  delete[] otherColumn;
  delete[] otherColumn2;
  delete[] fixColumn2;
  // See if was presolved
  if (originalColumns) {
    columnLower = lpSolver->columnLower();
    columnUpper = lpSolver->columnUpper();
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      saveColumnLower[iColumn] = columnLower[iColumn];
      saveColumnUpper[iColumn] = columnUpper[iColumn];
    }
    pinfo.postsolve(true);
    columnLower = originalLpSolver->columnLower();
    columnUpper = originalLpSolver->columnUpper();
    double *newColumnLower = lpSolver->columnLower();
    double *newColumnUpper = lpSolver->columnUpper();
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int jColumn = originalColumns[iColumn];
      columnLower[jColumn] = std::max(columnLower[jColumn], newColumnLower[iColumn]);
      columnUpper[jColumn] = std::min(columnUpper[jColumn], newColumnUpper[iColumn]);
    }
    numberColumns = originalLpSolver->numberColumns();
    delete[] originalColumns;
  }
  delete[] saveColumnLower;
  delete[] saveColumnUpper;
  if (!originalColumns) {
    // Basis
    memcpy(originalLpSolver->statusArray(), lpSolver->statusArray(),
      numberRows + numberColumns);
    memcpy(originalLpSolver->primalColumnSolution(),
      lpSolver->primalColumnSolution(), numberColumns * sizeof(double));
    memcpy(originalLpSolver->primalRowSolution(), lpSolver->primalRowSolution(),
      numberRows * sizeof(double));
    // Fix in solver
    columnLower = lpSolver->columnLower();
    columnUpper = lpSolver->columnUpper();
  }
  double *originalColumnLower = originalLpSolver->columnLower();
  double *originalColumnUpper = originalLpSolver->columnUpper();
  // number fixed
  doAction = 0;
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    originalColumnLower[iColumn] = columnLower[iColumn];
    originalColumnUpper[iColumn] = columnUpper[iColumn];
    if (columnLower[iColumn] == columnUpper[iColumn])
      doAction++;
  }
  COIN_DETAIL_PRINT(printf("%d fixed by vub preprocessing\n", doAction));
  if (originalColumns) {
    originalLpSolver->initialSolve();
  }
  delete clpSolver;
  return NULL;
}

namespace {
struct HeuristicControlIds {
  int schedule, every, decay, window, minSuccess, maxFail, timeShare, nodes;
};
#define CBC_HC_IDS(ID, N)                                                                          \
  const HeuristicControlIds hcIds##ID = { CbcParam::HC_##ID##_SCHEDULE, CbcParam::HC_##ID##_EVERY, \
    CbcParam::HC_##ID##_DECAY, CbcParam::HC_##ID##_WINDOW, CbcParam::HC_##ID##_MINSUCCESS,         \
    CbcParam::HC_##ID##_MAXFAIL, CbcParam::HC_##ID##_TIMESHARE, CbcParam::HC_##ID##_NODES };
CBC_HEUR_CONTROL_LIST(CBC_HC_IDS)

/** Overrides the built-in invocation control of a heuristic with every
    <prefix>* parameter the user set; `auto` leaves the built-in value. Call
    after the built-in setup, before model->addHeuristic(). */
void applyHeuristicControl(CbcHeuristic &h, CbcParameters &parameters, const HeuristicControlIds &id)
{
  CbcHeuristicControl &c = h.control();
  const int mode = parameters[id.schedule]->modeVal();
  if (mode != 0) {
    static const HeuristicScheduleMode modes[] = { HeuristicScheduleMode::Legacy, HeuristicScheduleMode::Legacy,
      HeuristicScheduleMode::EveryKDepth, HeuristicScheduleMode::EveryKNodes,
      HeuristicScheduleMode::EveryKNodesNoImprove };
    h.setScheduleMode(modes[mode], c.everyK);
  }
  if (!parameters[id.every]->isAuto()) {
    c.setEveryK(parameters[id.every]->intVal());
  }
  if (!parameters[id.decay]->isAuto()) {
    h.setDecayFactor(parameters[id.decay]->dblVal());
  }
  if (!parameters[id.window]->isAuto())
    c.window = parameters[id.window]->intVal();
  if (!parameters[id.minSuccess]->isAuto())
    c.minSuccess = parameters[id.minSuccess]->dblVal();
  if (!parameters[id.maxFail]->isAuto())
    c.maxFailures = parameters[id.maxFail]->intVal();
  if (!parameters[id.timeShare]->isAuto())
    c.timeShare = parameters[id.timeShare]->dblVal();
  if (!parameters[id.nodes]->isAuto())
    h.setNumberNodes(parameters[id.nodes]->intVal());
}

void addKernelPump(CbcModel &model, CbcParameters &parameters, int position)
{
  CbcHeuristicKernelPump heuristic(model);
  heuristic.setKernelObjective(static_cast< CbcHeuristicKernelPump::KernelObjective >(
    parameters[CbcParam::KERNELPUMPOBJECTIVE]->modeVal()));
  heuristic.setNumberLayers(parameters[CbcParam::KERNELPUMPLAYERS]->intVal());
  heuristic.setMaximumPasses(parameters[CbcParam::KERNELPUMPPASSES]->intVal());
  heuristic.setMaximumTime(parameters[CbcParam::KERNELPUMPTIME]->dblVal());
  heuristic.setRefineKernel(parameters[CbcParam::KERNELPUMPREFINE]->intVal() != 0);
  const bool onlyNoSol = parameters[CbcParam::KERNELPUMPONLYNOSOL]->intVal() != 0;
  heuristic.setSkipIfHasIncumbent(onlyNoSol);
  if (onlyNoSol)
    heuristic.setMaxSolutionsToStart(0);
  heuristic.setMaxInvocations(parameters[CbcParam::KERNELPUMPMAXCALLS]->intVal());
  const std::string &rootPlaces = parameters[CbcParam::KERNELPUMPROOTPLACES]->strVal();
  heuristic.setRootHooks(rootPlaces);
  // whereFrom 1 (between root cut rounds) is not in the default mask.
  if (rootPlaces.find('c') != std::string::npos)
    heuristic.setWhereFrom(heuristic.whereFrom() | (1 << 1));
  // In the tree only when a schedule was asked for; every node is too often.
  heuristic.control().setEveryK(100);
  applyHeuristicControl(heuristic, parameters, hcIdsKERNELPUMP);
  if (heuristic.scheduleMode() != HeuristicScheduleMode::Legacy)
    heuristic.enableTreeCalls();
  model.addHeuristic(&heuristic, NULL, position);
}
} // namespace

int doHeuristics(CbcModel *model, int type, CbcParameters &parameters,
  int noPrinting_, int initialPumpTune, int sppGraspOriginal,
  bool sppGraspOriginalSolution)
{
#ifdef JJF_ZERO // NEW_STYLE_SOLVER==0
  CbcParam *parameters_ = parameters;
  int numberParameters_ = numberParameters;
  bool noPrinting_ = noPrinting_;
#endif
  char generalPrint[10000];
  CoinMessages generalMessages = model->messages();
  CoinMessageHandler *generalMessageHandler = model->messageHandler();
  // generalMessageHandler->setPrefix(false);
  bool anyToDo = false;
  int logLevel = parameters[CbcParam::LPLOGLEVEL]->intVal();
  int useFpump = parameters[CbcParam::FPUMP]->modeVal();
  int useRounding = parameters[CbcParam::ROUNDING]->modeVal();
  int useGreedy = parameters[CbcParam::GREEDY]->modeVal();
  int useCombine = parameters[CbcParam::COMBINE]->modeVal();
  int useProximity = parameters[CbcParam::PROXIMITY]->modeVal();
  int useCrossover = parameters[CbcParam::CROSSOVER]->modeVal();
  // int usePivotC = parameters[CbcParam::PIVOTANDCOMPLEMENT,
  // parameters)]->modeVal();
  int usePivotF = parameters[CbcParam::PIVOTANDFIX]->modeVal();
  int useRand = parameters[CbcParam::RANDROUND]->modeVal();
  int useRINS = parameters[CbcParam::RINS]->modeVal();
  int useRENS = parameters[CbcParam::RENS]->modeVal();
  int useVND = parameters[CbcParam::VND]->modeVal();
  int useDINS = parameters[CbcParam::DINS]->modeVal();
  int useDIVING2 = parameters[CbcParam::DIVINGS]->modeVal();
  int useNaive = parameters[CbcParam::NAIVE]->modeVal();
  int useDW = parameters[CbcParam::DW]->modeVal();
  int useFeasibilityJump = parameters[CbcParam::FEASIBILITYJUMP]->modeVal();
  int useSppGrasp = parameters[CbcParam::SPPGRASP]->modeVal();
  const int sppRootSequence = parameters[CbcParam::SPPGRASPROOTSEQUENCE]->modeVal();
  const double sppTotalWork = 1.0e6 * parameters[CbcParam::SPPGRASPWORK]->dblVal();
  const bool effortPolicyRequested = sppRootSequence >= CbcParameters::SppSeqSppFpumpStaged && sppRootSequence <= CbcParameters::SppSeqSppFpumpShort;
  const bool effortPolicyConfigured = effortPolicyRequested && sppTotalWork > 0.0;
  const bool stagedSppConfigured = sppRootSequence == CbcParameters::SppSeqSppFpumpStaged && effortPolicyConfigured;
  const bool originalOnlySpp = (sppRootSequence == CbcParameters::SppSeqSppFpumpUpfront || sppRootSequence == CbcParameters::SppSeqSppFpumpShort)
    && effortPolicyConfigured;
  const bool experimentalSppRootSequence = sppRootSequence != CbcParameters::SppSeqLegacy
    && (!effortPolicyRequested || effortPolicyConfigured);
  int kType = (type < 10) ? type : 1;
  assert(kType == 1 || kType == 2);
  // Set partitioning/packing with a slack column on every partitioning row:
  // a trivial solution always exists and SppGrasp quickly finds good ones
  // (normally on the original model, before preprocessing, see
  // CbcSolver::babRunSppGraspOriginal), so it replaces the (expensive)
  // feasibility pump unless the user asked for the pump.
  // With artificial slacks (partitioning rows without a slack column) it
  // also runs, but the pump stays: feasibility is the hard part there.
  bool sppGraspDisablesFpump = false;
  bool sppOn = useSppGrasp >= kType && useSppGrasp <= kType + 1;
  std::string sppReason;
  const double sppArtificial = parameters[CbcParam::SPPGRASPARTIFICIAL]->dblVal();
  const int sppFpumpPolicy = parameters[CbcParam::SPPGRASPFPUMP]->modeVal();
  const double minimumNativeCoverage = parameters[CbcParam::SPPGRASPMINNATIVECOVERAGE]->dblVal();
  const int sppApplicability = sppOn
    ? CbcHeuristicSppGrasp::applicability(
        *model->solver(), sppArtificial, &sppReason, minimumNativeCoverage)
    : 0;
  if (sppOn && minimumNativeCoverage > 0.0 && generalMessageHandler->logLevel() > 1 && !noPrinting_)
    generalMessageHandler->message(CBC_GENERAL, generalMessages)
      << "SppGrasp root-entry " + sppReason << CoinMessageEol;
  bool sppApplicable = sppApplicability > 0;
  const bool fpumpEnabled = useFpump >= kType && useFpump <= kType + 1;
  model->setSppGraspRootSequence(
    experimentalSppRootSequence && !originalOnlySpp && sppApplicable
    && (fpumpEnabled || stagedSppConfigured));
  if (effortPolicyRequested && !effortPolicyConfigured
    && generalMessageHandler->logLevel() > 0 && !noPrinting_) {
    generalMessageHandler->message(CBC_GENERAL, generalMessages)
      << "SppGrasp effort policy requires a positive sppGraspWork limit; "
         "using legacy heuristic scheduling"
      << CoinMessageEol;
  }
  model->setSppGraspPumpGuide(
    sppRootSequence == CbcParameters::SppSeqFpumpSppGuide && sppApplicable && fpumpEnabled);
  model->setSppGraspFpumpOnlyWithoutIncumbent(
    sppRootSequence == CbcParameters::SppSeqSppFpumpIfNoFeasible && sppApplicable && fpumpEnabled);
  if (sppOn && !sppApplicable && !sppGraspOriginal
    && generalMessageHandler->logLevel() > 1 && !noPrinting_) {
    generalMessageHandler->message(CBC_GENERAL, generalMessages)
      << "SppGrasp not applicable: " + sppReason << CoinMessageEol;
  }
  if (experimentalSppRootSequence && sppApplicable && kType == 1
    && generalMessageHandler->logLevel() > 1 && !noPrinting_) {
    const char *sequenceName = sppRootSequence == CbcParameters::SppSeqSppFpump
      ? "SppGrasp then FPump"
      : sppRootSequence == CbcParameters::SppSeqSppFpumpIfNoFeasible
      ? "SppGrasp then FPump only without an incumbent"
      : sppRootSequence == CbcParameters::SppSeqFpumpSpp
      ? "FPump then SppGrasp seeded from the incumbent"
      : sppRootSequence == CbcParameters::SppSeqFpumpSppGuide
      ? "FPump then SppGrasp with an optional less-fractional pump guide"
      : sppRootSequence == CbcParameters::SppSeqSppFpumpStaged
      ? "staged SppGrasp with a post-cuts improvement pass"
      : sppRootSequence == CbcParameters::SppSeqSppFpumpUpfront
      ? "upfront original-model SppGrasp pass with a total-work cap"
      : "short original-model SppGrasp pass with no root repeat";
    const char *sequenceLabel = sppRootSequence >= CbcParameters::SppSeqSppFpumpStaged
      ? "SppGrasp effort policy: "
      : "SppGrasp root sequence: ";
    generalMessageHandler->message(CBC_GENERAL, generalMessages)
      << sequenceLabel << sequenceName << CoinMessageEol;
    if (sppRootSequence >= CbcParameters::SppSeqSppFpump && sppRootSequence <= CbcParameters::SppSeqFpumpSppGuide && fpumpEnabled
      && parameters[CbcParam::PUMPROOTPLACES]->strVal().empty()) {
      generalMessageHandler->message(CBC_GENERAL, generalMessages)
        << "  Ordered sequence FPump root placements: LC (improvement "
           "attempts allowed with an incumbent)"
        << CoinMessageEol;
    }
  }
  if (sppApplicable && !originalOnlySpp) {
    anyToDo = true;
    CbcHeuristicSppGrasp heuristicSpp(*model);
    heuristicSpp.setRootThreadLimit(parameters[CbcParam::SPPGRASPTHREADS]->intVal());
    heuristicSpp.setMinimumNativeCoverage(minimumNativeCoverage);
    heuristicSpp.setMaxTime(parameters[CbcParam::SPPGRASPTIME]->dblVal());
    heuristicSpp.setMaxWork(1.0e6 * parameters[CbcParam::SPPGRASPWORK]->dblVal());
    heuristicSpp.setMaxNoImprove(parameters[CbcParam::SPPGRASPNOIMPROVE]->intVal());
    CbcSppGrasp::RunParams sppParams = heuristicSpp.runParams();
    sppParams.destroyRows = parameters[CbcParam::SPPGRASPDESTROYROWS]->intVal();
    sppParams.stallIterations = parameters[CbcParam::SPPGRASPSTALL]->intVal();
    sppParams.destroyGrowProbability = parameters[CbcParam::SPPGRASPDESTROYGROW]->dblVal();
    sppParams.relatedRowProbability = parameters[CbcParam::SPPGRASPRELATEDROWS]->dblVal();
    sppParams.maxRealStallWork = 1.0e6 * parameters[CbcParam::SPPGRASPREALSTALLWORK]->dblVal();
    sppParams.relatedAfterFeasible = true;
    heuristicSpp.setRunParams(sppParams);
    configureSppGraspCoverageTuning(heuristicSpp, parameters, "root");
    if (sppApplicability == 2)
      heuristicSpp.setArtificialSlacks(sppArtificial);
    heuristicSpp.setOrder(sppRootSequence >= CbcParameters::SppSeqFpumpSpp ? -100 : -200);
    heuristicSpp.setRootHooks(stagedSppConfigured ? "C" : "LC");
    model->addHeuristic(&heuristicSpp);
  }
  bool sppShouldDisableFpump = false;
  if (!experimentalSppRootSequence && sppFpumpPolicy == CbcParameters::SppFpumpAuto)
    sppShouldDisableFpump = sppGraspOriginal == 1
      || (!sppGraspOriginal && sppApplicability == 1);
  else if (!experimentalSppRootSequence && sppFpumpPolicy == CbcParameters::SppFpumpAfter)
    sppShouldDisableFpump = sppGraspOriginalSolution;
  if (useSppGrasp && sppShouldDisableFpump
    && !parameters[CbcParam::FPUMP]->isUserSet() && useFpump != CbcParameters::CGOff) {
    sppGraspDisablesFpump = true;
    if (!noPrinting_ && kType == 1 && generalMessageHandler->logLevel() >= 2) {
      generalMessageHandler->message(CBC_GENERAL, generalMessages)
        << "SppGrasp: set partitioning with slacks - feasibility pump switched off"
        << CoinMessageEol;
    }
  }
#ifdef GET_ALL_SOLUTIONS
  // Very experimental
  if ((useDW == 13 || useDW == 33) && kType == 1) {
    CbcHeuristicDW heuristic13(*model);
    heuristic13.setHeuristicName("Dantzig-Wolfe-expansion");
    heuristic13.setNumberPasses(-100 - useDW);
    model->addHeuristic(&heuristic13);
  }
#endif
  // Feasibility Jump normally runs first: it's LP-free and fast, so it's
  // the cheapest way to try to get *some* incumbent as early as possible.
  // Like FPump, it is most valuable while there is still no solution at
  // all -- see feasibilityJumpOnlyNoSol.
  //
  // feasibilityJumpAfterFPump==2 flips this ordering: FJ is *not*
  // registered as its own standalone heuristic at all (it never gets a
  // turn on its own schedule), and is only ever invoked as FPump's
  // failure-recovery fallback (CbcHeuristicFPump::solveFromSeed(), wired
  // up below). This is the literal "run FJ only if FPump fails" mode --
  // as opposed to the default (1), where FJ still runs first standalone
  // *and* is additionally available as a fallback for the (now rare)
  // case where FJ's own standalone attempt also failed.
  int fjAfterFPump = parameters[CbcParam::FEASIBILITYJUMPAFTERFPUMP]->intVal();
  bool fjFallbackOnly = (fjAfterFPump >= 2);
  int fjCloneIndex = -1;
  bool fjWantsStandalone = !fjFallbackOnly
    && useFeasibilityJump >= kType && useFeasibilityJump <= kType + 1;
  bool fjWantsFallbackObject = fjFallbackOnly
    && useFeasibilityJump != CbcParameters::CGOff;
  if (fjWantsStandalone || fjWantsFallbackObject) {
    anyToDo = anyToDo || fjWantsStandalone;
    CbcHeuristicFeasibilityJump heuristicFJ(*model);
    heuristicFJ.setHeuristicName("FeasibilityJump");
    heuristicFJ.setMaxEffort(parameters[CbcParam::FEASIBILITYJUMPEFFORT]->intVal());
    heuristicFJ.setEffortMultiplier(parameters[CbcParam::FEASIBILITYJUMPEFFORTMULT]->intVal());
    heuristicFJ.setStallMultiplier(parameters[CbcParam::FEASIBILITYJUMPSTALL]->intVal());
    heuristicFJ.setMaxSolutions(parameters[CbcParam::FEASIBILITYJUMPMAXSOL]->intVal());
    heuristicFJ.setOnlyIfNoIncumbent(parameters[CbcParam::FEASIBILITYJUMPONLYNOSOL]->intVal() != 0);
    heuristicFJ.setMaxCalls(parameters[CbcParam::FEASIBILITYJUMPMAXCALLS]->intVal());
    int fjMinDepth = parameters[CbcParam::FEASIBILITYJUMPDEPTH]->intVal();
    heuristicFJ.setMinDepth(fjMinDepth); // enables tree calls internally when > 0
    if (fjMinDepth > 0 && !fjFallbackOnly)
      heuristicFJ.setWhen(3); // 3 = always (root + tree)
    heuristicFJ.setFeasibilityTolerance(
      parameters[CbcParam::INTEGERTOLERANCE]->dblVal());
    heuristicFJ.setIntegerTolerance(
      parameters[CbcParam::INTEGERTOLERANCE]->dblVal());
    // jumpRootPlaces (see CbcParameters.cpp) is an intuitive letter-coded
    // replacement for hand-tuning FJ's placement via whereFrom_ bit
    // arithmetic; it only affects the standard sequential root-heuristic
    // loops (doHeuristicsAtRoot()/doRootHeuristicsAfterCuts()) via
    // runsAtRootHook(), not tree execution or the FPump-failure fallback.
    const std::string &jumpRootPlaces = parameters[CbcParam::JUMPROOTPLACES]->strVal();
    if (!jumpRootPlaces.empty())
      heuristicFJ.setRootHooks(jumpRootPlaces);
    if (fjFallbackOnly)
      // Never run on its own schedule -- shouldHeurRun()/solution() both
      // bail out immediately on when()==0. Only reachable from here on via
      // the direct solveFromSeed() call FPump makes on failure, which
      // bypasses this throttle by design (see CbcHeuristicFeasibilityJump.hpp).
      heuristicFJ.setWhen(0);
    model->addHeuristic(&heuristicFJ);
    // Remember where the clone landed so FPump (below) can be wired up to
    // fall back to it -- see feasibilityJumpAfterFPump.
    fjCloneIndex = model->numberHeuristics() - 1;
  }
  // Kernel Pump: its position relative to FPump is the order of addition,
  // which the root heuristic loops preserve.
  const int useKernelPump = parameters[CbcParam::KERNELPUMP]->modeVal();
  const bool kernelPumpEnabled = useKernelPump >= kType && useKernelPump <= kType + 1;
  const bool kernelPumpAfterFPump = parameters[CbcParam::KERNELPUMPORDER]->modeVal() == 1;
  int kernelPumpPosition = model->numberHeuristics();
  // FPump done first as it only works if no solution
  if (fpumpEnabled && !sppGraspDisablesFpump) {
    anyToDo = true;
    CbcHeuristicFPump heuristic4(*model);
    double dextra3 = parameters[CbcParam::SMALLBAB]->dblVal();
    heuristic4.setFractionSmall(dextra3);
    double dextra1 = parameters[CbcParam::ARTIFICIALCOST]->dblVal();
    if (dextra1)
      heuristic4.setArtificialCost(dextra1);
    heuristic4.setMaximumPasses(
      parameters[CbcParam::FPUMPITS]->intVal());
    if (parameters[CbcParam::FPUMPITS]->intVal() == 21)
      heuristic4.setIterationRatio(1.0);
    int pumpTune = parameters[CbcParam::FPUMPTUNE]->intVal();
    int pumpTune2 = parameters[CbcParam::FPUMPTUNE2]->intVal();
    if (pumpTune > 0) {
      bool printStuff = (pumpTune != initialPumpTune || logLevel > 1 || pumpTune2 > 0) && !noPrinting_;
      if (printStuff) {
        generalMessageHandler->message(CBC_GENERAL, generalMessages)
          << "Options for feasibility pump - " << CoinMessageEol;
      }
      /*
            >=10000000 for using obj
            >=1000000 use as accumulate switch
            >=1000 use index+1 as number of large loops
            >=100 use dextra1 as cutoff
            %100 == 10,20 etc for experimentation
            1 == fix ints at bounds, 2 fix all integral ints, 3 and continuous
         at bounds 4 and static continuous, 5 as 3 but no internal integers 6 as
         3 but all slack basis!
            */
      double value = model->solver()->getObjSense() * model->solver()->getObjValue();
      int w = pumpTune / 10;
      int i = w % 10;
      w /= 10;
      int c = w % 10;
      w /= 10;
      int r = w;
      // printf("pumpTune %d i %d fakecutoff %d r %d\n",pumpTune,i,c,r);
      int accumulate = r / 1000;
      r -= 1000 * accumulate;
      // printf("r now %d accumulate %d\n",r,accumulate);
      if (accumulate >= 100) {
        int which = accumulate / 100;
        accumulate -= 100 * which;
        which--;
        // weights and factors
        double weight[] = { 0.01, 0.01, 0.1, 0.1, 0.5, 0.5, 1.0, 1.0, 5.0, 5.0 };
        double factor[] = { 0.1, 0.5, 0.1, 0.5, 0.1, 0.5, 0.1, 0.5, 0.1, 0.5 };
        heuristic4.setInitialWeight(weight[which]);
        heuristic4.setWeightFactor(factor[which]);
        if (printStuff) {
          sprintf(generalPrint,
            "Initial weight for objective %g, decay factor %g",
            weight[which], factor[which]);
          generalMessageHandler->message(CBC_GENERAL, generalMessages)
            << generalPrint << CoinMessageEol;
        }
      }
      // fake cutoff
      if (c) {
        double cutoff;
        model->solver()->getDblParam(OsiDualObjectiveLimit, cutoff);
        cutoff = std::min(cutoff, value + 0.05 * fabs(value) * c);
        double fakeCutoff = parameters[CbcParam::FAKECUTOFF]->dblVal();
        if (fakeCutoff)
          cutoff = fakeCutoff;
        heuristic4.setFakeCutoff(cutoff);
        if (printStuff) {
          sprintf(generalPrint, "Fake cutoff of %g", cutoff);
          generalMessageHandler->message(CBC_GENERAL, generalMessages)
            << generalPrint << CoinMessageEol;
        }
      }
      int offRandomEtc = 0;
      if (pumpTune2) {
        int temp = pumpTune2 % 1000000;
        if (temp >= 100000) {
          accumulate |= 256;
          pumpTune2 -= 100000;
        }
        if ((pumpTune2 / 1000) != 0) {
          offRandomEtc = 1000000 * (pumpTune2 / 1000);
          if (printStuff) {
            generalMessageHandler->message(CBC_GENERAL, generalMessages)
              << "Feasibility pump may run twice" << CoinMessageEol;
          }
          pumpTune2 = pumpTune2 % 1000;
        }
        if ((pumpTune2 / 100) != 0) {
          offRandomEtc += 100 * (pumpTune2 / 100);
          if (printStuff) {
            generalMessageHandler->message(CBC_GENERAL, generalMessages)
              << "Not using randomized objective" << CoinMessageEol;
          }
        }
        int maxAllowed = pumpTune2 % 100;
        if (maxAllowed) {
          offRandomEtc += 1000 * maxAllowed;
          if (printStuff) {
            sprintf(generalPrint, "Fixing if same for %d passes", maxAllowed);
            generalMessageHandler->message(CBC_GENERAL, generalMessages)
              << generalPrint << CoinMessageEol;
          }
        }
      }
      // printf("accumulate now %d\n",accumulate);
      if (accumulate) {
        heuristic4.setAccumulate(accumulate);
        if (printStuff) {
          if (accumulate) {
            sprintf(generalPrint, "Accumulate of %d", accumulate);
            generalMessageHandler->message(CBC_GENERAL, generalMessages)
              << generalPrint << CoinMessageEol;
          }
        }
      }
      if (r) {
        // also set increment
        // double increment = (0.01*i+0.005)*(fabs(value)+1.0e-12);
        double increment = 0.0;
        double fakeIncrement = parameters[CbcParam::FAKEINCREMENT]->dblVal();
        if (fakeIncrement)
          increment = fakeIncrement;
        if (increment >= 0.0)
          heuristic4.setAbsoluteIncrement(increment);
        else
          heuristic4.setRelativeIncrement(-increment);
        heuristic4.setMaximumRetries(r + 1);
        if (printStuff) {
          if (increment) {
            if (increment > 0.0)
              sprintf(generalPrint, "Absolute increment of %g", increment);
            else
              sprintf(generalPrint, "Relative increment of %g", -increment);
            generalMessageHandler->message(CBC_GENERAL, generalMessages)
              << generalPrint << CoinMessageEol;
          }
          sprintf(generalPrint, "%d retries", r + 1);
          generalMessageHandler->message(CBC_GENERAL, generalMessages)
            << generalPrint << CoinMessageEol;
        }
      }
      if (i + offRandomEtc) {
        heuristic4.setFeasibilityPumpOptions(i * 10 + offRandomEtc);
        if (printStuff) {
          sprintf(generalPrint, "Feasibility pump options of %d",
            i * 10 + offRandomEtc);
          generalMessageHandler->message(CBC_GENERAL, generalMessages)
            << generalPrint << CoinMessageEol;
        }
      }
      pumpTune = pumpTune % 100;
      if (pumpTune == 6)
        pumpTune = 13;
      heuristic4.setWhen((pumpTune % 10) + 10);
      if (printStuff) {
        sprintf(generalPrint, "Tuning (fixing) %d", pumpTune % 10);
        generalMessageHandler->message(CBC_GENERAL, generalMessages)
          << generalPrint << CoinMessageEol;
      }
    }
    heuristic4.setHeuristicName("feasibility pump");
    if (sppRootSequence > CbcParameters::SppSeqLegacy && sppRootSequence < CbcParameters::SppSeqSppFpumpStaged) {
      heuristic4.setOrder(sppRootSequence >= CbcParameters::SppSeqFpumpSpp ? -200 : -100);
    }
    // pumpRootPlaces (see CbcParameters.cpp) is an intuitive letter-coded
    // replacement for pumpTune/moreTune's cryptic kOption digit. Ordered
    // SppGrasp/FPump experiments default to "LC" so FPump can attempt
    // improvement with an incumbent; outside those experimental sequences,
    // an empty value preserves the classic behavior.
    const std::string &pumpRootPlaces = parameters[CbcParam::PUMPROOTPLACES]->strVal();
    if (!pumpRootPlaces.empty())
      heuristic4.setRootPlacesOverride(pumpRootPlaces);
    else if (sppRootSequence >= CbcParameters::SppSeqSppFpump && sppRootSequence <= CbcParameters::SppSeqFpumpSppGuide)
      heuristic4.setRootPlacesOverride("LC");
    // #define ROLF
#ifdef ROLF
    CbcHeuristicFPump pump(*model);
    pump.setMaximumTime(60);
    pump.setMaximumPasses(100);
    pump.setMaximumRetries(1);
    pump.setFixOnReducedCosts(0);
    pump.setHeuristicName("Feasibility pump");
    pump.setFractionSmall(1.0);
    pump.setWhen(13);
    model->addHeuristic(&pump);
#else
    model->addHeuristic(&heuristic4);
#endif
    // Wire up the Feasibility Jump fallback (point (d): recover from FPump
    // failing to find any feasible solution), if both heuristics are
    // enabled and feasibilityJumpAfterFPump requests it. Must be done via
    // the actual clones stored on the model -- addHeuristic() always
    // clones its argument, so pointing at the local stack objects here
    // would dangle once this function returns.
    if (fjCloneIndex >= 0 && fjAfterFPump != 0) {
      CbcHeuristicFeasibilityJump *fjClone = dynamic_cast< CbcHeuristicFeasibilityJump * >(model->heuristic(fjCloneIndex));
      CbcHeuristicFPump *fpumpClone = dynamic_cast< CbcHeuristicFPump * >(model->heuristic(model->numberHeuristics() - 1));
      if (fjClone && fpumpClone)
        fpumpClone->setFeasibilityJumpFallback(fjClone);
    }
  }
  if (kernelPumpEnabled) {
    if (kernelPumpAfterFPump)
      kernelPumpPosition = model->numberHeuristics();
    anyToDo = true;
  }
  if (useRounding >= type && useRounding >= kType && useRounding <= kType + 1) {
    CbcRounding heuristic1(*model);
    heuristic1.setHeuristicName("rounding");
    model->addHeuristic(&heuristic1);
    anyToDo = true;
  }
  if (useGreedy >= type && useGreedy >= kType && useGreedy <= kType + 1) {
    CbcHeuristicGreedyCover heuristic3(*model);
    heuristic3.setHeuristicName("greedy cover");
    CbcHeuristicGreedyEquality heuristic3a(*model);
    heuristic3a.setHeuristicName("greedy equality");
    model->addHeuristic(&heuristic3);
    model->addHeuristic(&heuristic3a);
    anyToDo = true;
  }
  // Rens 'dj' (in the tree) and 'djbefore' (in the doHeuristics pass) add two
  // RENS variants, then plain RENS as for 'on' and 'before'.
  if ((useRENS == CbcParameters::HeurDj && kType == 1)
    || (useRENS == CbcParameters::HeurDjBefore && kType == 2)) {
    useRENS = (useRENS == CbcParameters::HeurDj) ? CbcParameters::CGOn // 'on'
                                                 : CbcParameters::CGIfMove; // 'before'
    CbcHeuristicRENS heuristic6a(*model);
    heuristic6a.setHeuristicName("RENSdj");
    heuristic6a.setFractionSmall(0.6 /*3.4*/);
    heuristic6a.setFeasibilityPumpOptions(3);
    heuristic6a.setNumberNodes(10);
    heuristic6a.setWhereFrom(4 * 256 + 4 * 1);
    heuristic6a.setWhen(2);
    heuristic6a.setRensType(1 + 16);
    model->addHeuristic(&heuristic6a);
    heuristic6a.setHeuristicName("RENSub");
    heuristic6a.setFractionSmall(0.4);
    heuristic6a.setFeasibilityPumpOptions(1008003);
    heuristic6a.setNumberNodes(50);
    heuristic6a.setWhereFrom(4 * 256 + 4 * 1);
    heuristic6a.setWhen(2);
    heuristic6a.setRensType(2 + 16);
    model->addHeuristic(&heuristic6a);
  }
  // RENS's own keywords (200, 1000, 10000, dj, djbefore, usesolution) run it
  // in both passes, as 'both' does.
  if ((useRENS >= kType && useRENS <= kType + 1)
    || useRENS > CbcParameters::CGIfMove) {
    CbcHeuristicRENS heuristic6(*model);
    heuristic6.setHeuristicName("RENS");
    heuristic6.setFractionSmall(0.4);
    heuristic6.setFeasibilityPumpOptions(1008003);
    // 'dj' and 'djbefore' (in the pass where they don't add the variants)
    // take the 50 nodes of 'on'. 2.10's table gave them -1, but
    // smallBranchAndBound() reads a negative count as "numberNodes_ rows are
    // the original ones, the rest are cuts" (the restart's convention), and
    // with numberNodes_ = -1 it wrote outside its row-type array.
    int numberNodes = 50; // on, both, before, dj, djbefore
    switch (useRENS) {
    case CbcParameters::HeurTwoHundred:
    case CbcParameters::HeurUseSolution:
      numberNodes = 200;
      break;
    case CbcParameters::HeurOneThousand:
      numberNodes = 1000;
      break;
    case CbcParameters::HeurTenThousand:
      numberNodes = 10000;
      break;
    default:
      break;
    }
    heuristic6.setNumberNodes(numberNodes);
    heuristic6.setRensType(useRENS == CbcParameters::HeurUseSolution ? 32 : 0);
    model->addHeuristic(&heuristic6);
    anyToDo = true;
  }
  if (useVND >= kType && useVND <= kType + 1) {
    CbcHeuristicVND heuristic6b(*model);
    heuristic6b.setHeuristicName("VND");
    // fractionSmall_=1.0 (no restriction on which columns count as
    // "small"/eligible to fix) strictly dominated every other value tested
    // at every node budget in root-fixture benchmarking -- see
    // RINS-FIXTURES.md's "Primal-gap impact and VND parameter tuning"
    // section. Was 0.4.
    heuristic6b.setFractionSmall(1.0);
    heuristic6b.setFeasibilityPumpOptions(1008003);
    // Indices 1-3 are the only ones reachable given the useVND>=kType &&
    // useVND<=kType+1 guard above (kType is always 1 or 2, and VND has no
    // "200"/"1000"/"10000" keyword like RENS does). 200 nodes matched
    // RINS's own default and was the measured sweet spot: it captures
    // essentially all of the found-rate gain of a 1000-node budget while
    // costing ~25-30% less time. Was 50.
    int nodes[] = { -2, 200, 200, 200, 200, 1000, 10000 };
    heuristic6b.setNumberNodes(nodes[useVND]);
    // Share RINS's no-improvement-aware cadence: every 100 nodes and after
    // each new incumbent. Shared schedule state prevents worker threads from
    // redundantly running VND for the same trigger.
    heuristic6b.setScheduleMode(HeuristicScheduleMode::EveryKNodesNoImprove, 100);
    // Class-specific `auto' (screening on the 0-1 benchmark, with the
    // noimprove schedule): on pure set covering VND rarely finds anything,
    // so call it every 500 nodes with no back-off decay and give up after 3
    // failures on one incumbent. Anything the user set explicitly overrides
    // this in applyHeuristicControl().
    if (parameters[CbcParam::AUTOTUNECUTS]->modeVal() != 0) {
      CbcProblemClassifier::ClassificationResult cls = CbcProblemClassifier::classify(
        model->solver(), static_cast< CbcParameters::ProblemClassMode >(parameters[CbcParam::PROBLEMCLASS]->modeVal()));
      if (cls.problemClass == CbcProblemClassifier::PureSetCovering) {
        heuristic6b.setScheduleMode(HeuristicScheduleMode::EveryKNodesNoImprove, 500);
        heuristic6b.setDecayFactor(0.0);
        heuristic6b.control().maxFailures = 3;
      }
    }
    applyHeuristicControl(heuristic6b, parameters, hcIdsVND);
    model->addHeuristic(&heuristic6b);
    anyToDo = true;
  }
  if (useNaive >= kType && useNaive <= kType + 1) {
    CbcHeuristicNaive heuristic5b(*model);
    heuristic5b.setHeuristicName("Naive");
    heuristic5b.setFractionSmall(0.4);
    heuristic5b.setNumberNodes(50);
    model->addHeuristic(&heuristic5b);
    anyToDo = true;
  }
  int useDIVING = 0;
  {
    int useD;
    useD = parameters[CbcParam::DIVINGV]->modeVal();
    useDIVING |= 1 * ((useD >= kType) ? 1 : 0);
    useD = parameters[CbcParam::DIVINGG]->modeVal();
    useDIVING |= 2 * ((useD >= kType) ? 1 : 0);
    useD = parameters[CbcParam::DIVINGF]->modeVal();
    useDIVING |= 4 * ((useD >= kType) ? 1 : 0);
    useD = parameters[CbcParam::DIVINGC]->modeVal();
    useDIVING |= 8 * ((useD >= kType) ? 1 : 0);
    useD = parameters[CbcParam::DIVINGL]->modeVal();
    useDIVING |= 16 * ((useD >= kType) ? 1 : 0);
    useD = parameters[CbcParam::DIVINGP]->modeVal();
    useDIVING |= 32 * ((useD >= kType) ? 1 : 0);
  }
  if (useDIVING2 >= kType && useDIVING2 <= kType + 1) {
    int diveOptions = parameters[CbcParam::DIVEOPT]->intVal();
    if (diveOptions < 0 || diveOptions > 10)
      diveOptions = 2;
    CbcHeuristicJustOne heuristicJustOne(*model);
    heuristicJustOne.setHeuristicName("DiveAny");
    heuristicJustOne.setWhen(diveOptions);
    // add in others — when_ is propagated from the outer JustOne at call time
    // (see CbcHeuristicJustOne::solution), so we do not need to set it here.
    CbcHeuristicDiveCoefficient heuristicDC(*model);
    heuristicDC.setHeuristicName("DiveCoefficient");
    heuristicJustOne.addHeuristic(&heuristicDC, 1.0);
    CbcHeuristicDiveFractional heuristicDF(*model);
    heuristicDF.setHeuristicName("DiveFractional");
    heuristicJustOne.addHeuristic(&heuristicDF, 1.0);
    CbcHeuristicDiveGuided heuristicDG(*model);
    heuristicDG.setHeuristicName("DiveGuided");
    heuristicJustOne.addHeuristic(&heuristicDG, 1.0);
    CbcHeuristicDiveLineSearch heuristicDL(*model);
    heuristicDL.setHeuristicName("DiveLineSearch");
    heuristicJustOne.addHeuristic(&heuristicDL, 1.0);
    CbcHeuristicDivePseudoCost heuristicDP(*model);
    heuristicDP.setHeuristicName("DivePseudoCost");
    heuristicJustOne.addHeuristic(&heuristicDP, 1.0);
    CbcHeuristicDiveVectorLength heuristicDV(*model);
    heuristicDV.setHeuristicName("DiveVectorLength");
    heuristicJustOne.addHeuristic(&heuristicDV, 1.0);
    // Now normalize probabilities
    heuristicJustOne.normalizeProbabilities();
    model->addHeuristic(&heuristicJustOne);
  }

  if (useDIVING > 0) {
    int majorIterations = parameters[CbcParam::DIVEOPTSOLVES]->intVal();
    int diveOptions2 = parameters[CbcParam::DIVEOPT]->intVal();
    int diveOptions;
    if (diveOptions2 > 99) {
      // switch on various active set stuff
      diveOptions = diveOptions2 % 100;
      diveOptions2 /= 100;
    } else {
      diveOptions = diveOptions2;
      diveOptions2 = 0;
    }
    if (diveOptions < 0 || diveOptions > 29)
      diveOptions = 2;
    int diveOptionsNotC = diveOptions;
    if (diveOptions > 10) {
      if (diveOptions > 20) {
        diveOptions -= 20;
        diveOptionsNotC -= 20;
      } else {
        diveOptions -= 10;
        diveOptionsNotC = 4;
      }
      useDIVING = 63;
    }
    if ((useDIVING & 1) != 0) {
      CbcHeuristicDiveVectorLength heuristicDV(*model);
      heuristicDV.setHeuristicName("DiveVectorLength");
      heuristicDV.setWhen(diveOptionsNotC);
      heuristicDV.setMaxIterations(majorIterations);
      if (diveOptions2) {
        heuristicDV.setPercentageToFix(0.0);
        heuristicDV.setMaxSimplexIterations(COIN_INT_MAX);
        heuristicDV.setMaxSimplexIterationsAtRoot(COIN_INT_MAX - (diveOptions2 - 1));
      }
      model->addHeuristic(&heuristicDV);
    }
    if ((useDIVING & 2) != 0) {
      CbcHeuristicDiveGuided heuristicDG(*model);
      heuristicDG.setHeuristicName("DiveGuided");
      heuristicDG.setWhen(diveOptionsNotC);
      heuristicDG.setMaxIterations(majorIterations);
      if (diveOptions2) {
        heuristicDG.setPercentageToFix(0.0);
        heuristicDG.setMaxSimplexIterations(COIN_INT_MAX);
        heuristicDG.setMaxSimplexIterationsAtRoot(COIN_INT_MAX - (diveOptions2 - 1));
      }
      model->addHeuristic(&heuristicDG);
    }
    if ((useDIVING & 4) != 0) {
      CbcHeuristicDiveFractional heuristicDF(*model);
      heuristicDF.setHeuristicName("DiveFractional");
      heuristicDF.setWhen(diveOptionsNotC);
      heuristicDF.setMaxIterations(majorIterations);
      if (diveOptions2) {
        heuristicDF.setPercentageToFix(0.0);
        heuristicDF.setMaxSimplexIterations(COIN_INT_MAX);
        heuristicDF.setMaxSimplexIterationsAtRoot(COIN_INT_MAX - (diveOptions2 - 1));
      }
      model->addHeuristic(&heuristicDF);
    }
    if ((useDIVING & 8) != 0) {
      CbcHeuristicDiveCoefficient heuristicDC(*model);
      heuristicDC.setHeuristicName("DiveCoefficient");
      heuristicDC.setWhen(diveOptions);
      heuristicDC.setMaxIterations(majorIterations);
      if (diveOptions2) {
        heuristicDC.setPercentageToFix(0.0);
        heuristicDC.setMaxSimplexIterations(COIN_INT_MAX);
        heuristicDC.setMaxSimplexIterationsAtRoot(COIN_INT_MAX - (diveOptions2 - 1));
      }
      model->addHeuristic(&heuristicDC);
    }
    if ((useDIVING & 16) != 0) {
      CbcHeuristicDiveLineSearch heuristicDL(*model);
      heuristicDL.setHeuristicName("DiveLineSearch");
      heuristicDL.setWhen(diveOptionsNotC);
      heuristicDL.setMaxIterations(majorIterations);
      if (diveOptions2) {
        heuristicDL.setPercentageToFix(0.0);
        heuristicDL.setMaxSimplexIterations(COIN_INT_MAX);
        heuristicDL.setMaxSimplexIterationsAtRoot(COIN_INT_MAX - (diveOptions2 - 1));
      }
      model->addHeuristic(&heuristicDL);
    }
    if ((useDIVING & 32) != 0) {
      CbcHeuristicDivePseudoCost heuristicDP(*model);
      heuristicDP.setHeuristicName("DivePseudoCost");
      heuristicDP.setWhen(diveOptionsNotC /*+ diveOptions2*/);
      heuristicDP.setMaxIterations(majorIterations);
      if (diveOptions2) {
        heuristicDP.setPercentageToFix(0.0);
        heuristicDP.setMaxSimplexIterations(COIN_INT_MAX);
        heuristicDP.setMaxSimplexIterationsAtRoot(COIN_INT_MAX - (diveOptions2 - 1));
      }
      model->addHeuristic(&heuristicDP);
    }
    anyToDo = true;
  }
#ifdef JJF_ZERO
  if (usePivotC >= type && usePivotC <= kType + 1) {
    CbcHeuristicPivotAndComplement heuristic(*model);
    heuristic.setHeuristicName("pivot and complement");
    heuristic.setFractionSmall(10.0); // normally 0.5
    model->addHeuristic(&heuristic);
    anyToDo = true;
  }
#endif
  if (usePivotF >= type && usePivotF <= kType + 1) {
    CbcHeuristicPivotAndFix heuristic(*model);
    heuristic.setHeuristicName("pivot and fix");
    heuristic.setFractionSmall(10.0); // normally 0.5
    model->addHeuristic(&heuristic);
    anyToDo = true;
  }
  if (useRand >= type && useRand <= kType + 1) {
    CbcHeuristicRandRound heuristic(*model);
    heuristic.setHeuristicName("randomized rounding");
    heuristic.setFractionSmall(10.0); // normally 0.5
    model->addHeuristic(&heuristic);
    anyToDo = true;
  }
  // 'often' is 'on' with a smaller decay factor, so DINS backs off less
  // after unsuccessful calls.
  if ((useDINS >= kType && useDINS <= kType + 1)
    || (useDINS == CbcParameters::HeurOften && kType == 1)) {
    CbcHeuristicDINS heuristic5a(*model);
    heuristic5a.setHeuristicName("DINS");
    heuristic5a.setFractionSmall(0.6);
    if (useDINS != CbcParameters::HeurOften)
      heuristic5a.setDecayFactor(5.0);
    else
      heuristic5a.setDecayFactor(1.5);
    heuristic5a.setNumberNodes(1000);
    applyHeuristicControl(heuristic5a, parameters, hcIdsDINS);
    model->addHeuristic(&heuristic5a);
    anyToDo = true;
  }
  // 'often' is 'on' with a smaller decay factor, as for DINS.
  if ((useRINS >= kType && useRINS <= kType + 1)
    || (useRINS == CbcParameters::HeurOften && kType == 1)) {
    CbcHeuristicRINS heuristic5(*model);
    heuristic5.setHeuristicName("RINS");
    // fractionSmall_=1.0 (no restriction on which columns count as
    // "small"/eligible to fix) strictly dominated every other value tested
    // (0.3/0.5/0.7) at nodes=200 in root-fixture benchmarking -- higher
    // found-rate (33.8%->44.6%) and lower population median gap-vs-BKS
    // (27.0%->23.1%) monotonically as fractionSmall increases. See
    // RINS-FIXTURES.md's "Primal-gap impact and VND parameter tuning"
    // section. Was 0.5/0.6.
    if (useRINS != CbcParameters::HeurOften) {
      heuristic5.setFractionSmall(1.0);
      heuristic5.setDecayFactor(5.0);
    } else {
      heuristic5.setFractionSmall(1.0);
      heuristic5.setDecayFactor(1.5);
    }
    heuristic5.setFixCloseMaxDist(parameters[CbcParam::RINSCLOSEMAXDIST]->dblVal());
    // Default to the no-improvement-aware schedule: retry after 100 nodes or
    // immediately after a new incumbent. The shared thread schedule gate
    // avoids redundant worker runs, addressing the threaded behavior reported
    // in coin-or/Cbc#854. The 403-instance benchmark (MIPLIB 2017 plus
    // additional instances) also showed lower PDI and more optimal solves
    // than either upstream or patched Legacy.
    // `-rinsSchedule legacy` remains available to restore the previous policy.
    heuristic5.setScheduleMode(HeuristicScheduleMode::EveryKNodesNoImprove, 100);
    applyHeuristicControl(heuristic5, parameters, hcIdsRINS);
    model->addHeuristic(&heuristic5);
    anyToDo = true;
  }
  if (useDW >= kType && useDW <= kType + 1) {
    CbcHeuristicDW heuristic13(*model);
    heuristic13.setHeuristicName("Dantzig-Wolfe");
    heuristic13.setNumberPasses(100);
    heuristic13.setNumberBadPasses(10);
    int numberIntegers = 0;
    const OsiSolverInterface *solver = model->solver();
    int numberColumns = solver->getNumCols();
    for (int i = 0; i < numberColumns; i++) {
      if (solver->isInteger(i))
        numberIntegers++;
    }
    heuristic13.setNumberNeeded(std::min(200, numberIntegers / 10));
    model->addHeuristic(&heuristic13);
    anyToDo = true;
  }
  // 'onquick', 'bothquick' and 'beforequick' run when 'on', 'both' and
  // 'before' do, with the quick search.
  int combineWhen = useCombine;
  bool combineQuick = true;
  switch (useCombine) {
  case CbcParameters::HeurOnQuick:
    combineWhen = CbcParameters::CGOn; // 'on'
    break;
  case CbcParameters::HeurBothQuick:
    combineWhen = CbcParameters::CGRoot; // 'both'
    break;
  case CbcParameters::HeurBeforeQuick:
    combineWhen = CbcParameters::CGIfMove; // 'before'
    break;
  default:
    combineQuick = false;
    break;
  }
  if (combineWhen >= kType && combineWhen <= kType + 1) {
    CbcHeuristicLocal heuristic2(*model);
    heuristic2.setHeuristicName("combine solutions");
    heuristic2.setFractionSmall(0.5);
    int searchType = 1;
    if (combineQuick)
      searchType += 10; // experiment
    heuristic2.setSearchType(searchType);
    applyHeuristicControl(heuristic2, parameters, hcIdsCOMBINE);
    model->addHeuristic(&heuristic2);
    anyToDo = true;
  }
  if ((useProximity >= kType && useProximity <= kType + 1) || (kType == 1 && useProximity > 3)) {
    CbcHeuristicProximity heuristic2a(*model);
    heuristic2a.setHeuristicName("Proximity Search");
    heuristic2a.setFractionSmall(9999999.0);
    heuristic2a.setNumberNodes(30);
    heuristic2a.setFeasibilityPumpOptions(-2);
    // Map proximity keyword enum values to node counts.
    // HeurTen=10 nodes, HeurOneHundred=100 nodes, HeurThreeHundred=300 nodes.
    if (useProximity == CbcParameters::HeurTen) {
      heuristic2a.setNumberNodes(10);
    } else if (useProximity == CbcParameters::HeurOneHundred) {
      heuristic2a.setNumberNodes(100);
    } else if (useProximity == CbcParameters::HeurThreeHundred) {
      heuristic2a.setNumberNodes(300);
      heuristic2a.setFeasibilityPumpOptions(-3);
    }
    applyHeuristicControl(heuristic2a, parameters, hcIdsPROXIMITY);
    model->addHeuristic(&heuristic2a);
    anyToDo = true;
  }
  if (useCrossover >= kType && useCrossover <= kType + 1) {
    CbcHeuristicCrossover heuristic2a(*model);
    heuristic2a.setHeuristicName("crossover");
    heuristic2a.setFractionSmall(0.3);
    // just fix at lower
    heuristic2a.setWhen(11);
    applyHeuristicControl(heuristic2a, parameters, hcIdsCROSSOVER);
    model->addHeuristic(&heuristic2a);
    model->setMaximumSavedSolutions(5);
    anyToDo = true;
  }
  // Inserted last: addHeuristic seeds by position, so inserting it earlier
  // would change the random seed of every heuristic added after it.
  if (kernelPumpEnabled)
    addKernelPump(*model, parameters, kernelPumpPosition);
  int heurSwitches = parameters[CbcParam::HEUROPTIONS]->intVal() % 100;
  if (heurSwitches) {
    for (int iHeur = 0; iHeur < model->numberHeuristics(); iHeur++) {
      CbcHeuristic *heuristic = model->heuristic(iHeur);
      heuristic->setSwitches(heurSwitches);
    }
  }
  if (type == 2 && anyToDo) {
    // Do heuristics
#ifndef JJF_ONE
    // clean copy
    CbcModel model2(*model);
    // But get rid of heuristics in model
    model->doHeuristicsAtRoot(2);
    if (logLevel <= 1)
      model2.solver()->setHintParam(OsiDoReducePrint, true, OsiHintTry);
    OsiBabSolver defaultC;
    // solver_->setAuxiliaryInfo(&defaultC);
    model2.passInSolverCharacteristics(&defaultC);
    // Save bounds
    int numberColumns = model2.solver()->getNumCols();
    model2.createContinuousSolver();
    bool cleanModel = !model2.numberIntegers() && !model2.numberObjects();
    model2.findIntegers(false);
    int heurOptions = (parameters[CbcParam::HEUROPTIONS]->intVal() / 100) % 100;
    if (heurOptions == 0 || heurOptions == 2) {
      model2.doHeuristicsAtRoot(1);
    } else if (heurOptions == 1 || heurOptions == 3) {
      model2.setMaximumNodes(-1);
      CbcStrategyDefault strategy(0, 5, 5);
      strategy.setupPreProcessing(1, 0);
      model2.setStrategy(strategy);
      model2.branchAndBound();
    }
    if (cleanModel)
      model2.zapIntegerInformation(false);
    if (model2.bestSolution()) {
      double value = model2.getMinimizationObjValue();
      model->setCutoff(value);
      model->setBestSolution(model2.bestSolution(), numberColumns, value);
      model->setSolutionCount(1);
      model->setNumberHeuristicSolutions(1);
    }
#else
    if (logLevel <= 1)
      model->solver()->setHintParam(OsiDoReducePrint, true, OsiHintTry);
    OsiBabSolver defaultC;
    // solver_->setAuxiliaryInfo(&defaultC);
    model->passInSolverCharacteristics(&defaultC);
    // Save bounds
    int numberColumns = model->solver()->getNumCols();
    model->createContinuousSolver();
    bool cleanModel = !model->numberIntegers() && !model->numberObjects();
    model->findIntegers(false);
    model->doHeuristicsAtRoot(1);
    if (cleanModel)
      model->zapIntegerInformation(false);
#endif
    return 0;
  } else {
    return 0;
  }
}

/* vi: softtabstop=2 shiftwidth=2 expandtab tabstop=2
 */
